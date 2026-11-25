"""Build the Multan metadata inventory from a frozen STAC snapshot or a fresh query."""

import argparse
import csv
import gzip
import json
import subprocess
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta, timezone
from functools import partial
from pathlib import Path
from urllib.parse import urlencode, urlsplit

from pyproj import CRS, Geod, Transformer
from shapely.geometry import Polygon, mapping, shape
from shapely.ops import transform

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "inventory"
SNAPSHOT = OUT / "catalog_snapshot.json.gz"
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"
COLLECTIONS = {"landsat": "landsat-c2-l2", "sentinel": "sentinel-2-l2a"}
CENTER = (71.4753, 30.1575)
RADIUS_M = 25_000
START = date(2022, 1, 1)
END = date(2025, 12, 31)
MAX_GAP = 3
MAX_CLOUD = 20
MIN_COMMON = 0.95
SEASONS = ("DJF", "MAM", "JJA", "SON")
FIELDS = (
    "id", "geometry", "properties.datetime", "properties.platform",
    "properties.eo:cloud_cover", "properties.landsat:correction",
    "properties.landsat:collection_category", "properties.landsat:wrs_path",
    "properties.landsat:wrs_row", "properties.s2:mgrs_tile", "properties.s2:product_uri",
)


def make_aoi():
    geod = Geod(ellps="WGS84")
    # Counterclockwise outer ring sampled at one-degree azimuth intervals.
    return Polygon([geod.fwd(*CENTER, -angle, RADIUS_M)[:2] for angle in range(360)])


def season(day):
    return SEASONS[(day.month % 12) // 3]


def fetch_collection(name, bbox):
    pad = timedelta(days=MAX_GAP if name == "sentinel" else 0)
    params = {
        "collections": COLLECTIONS[name], "bbox": ",".join(map(str, bbox)),
        "datetime": f"{START - pad}T00:00:00Z/{END + pad}T23:59:59.999999Z",
        "limit": 250, "fields": ",".join(FIELDS),
    }
    query = f"{STAC}/search?{urlencode(params)}"
    url = query
    visited = set()
    records = {}
    while url:
        if url in visited or urlsplit(url).netloc != urlsplit(STAC).netloc:
            raise ValueError("Unexpected STAC pagination link")
        visited.add(url)
        result = subprocess.run(
            ["curl", "--fail", "--silent", "--show-error", "--max-time", "120",
             "--retry", "3", url], check=True, capture_output=True,
        )
        page = json.loads(result.stdout)
        for item in page["features"]:
            props = item["properties"]
            # Some deployments return extra default fields. Save only the search inputs.
            names = (field.removeprefix("properties.") for field in FIELDS
                     if field.startswith("properties."))
            subset = {key: props[key] for key in names if key in props}
            records[item["id"]] = {"id": item["id"], "geometry": item["geometry"],
                                   "properties": subset}
        next_links = [link for link in page["links"] if link["rel"] == "next"]
        if next_links and next_links[0].get("method", "GET").upper() != "GET":
            raise ValueError("This STAC page requires POST pagination")
        url = next_links[0]["href"] if next_links else None
        print(f"{name}: {len(records)} distinct catalog items retrieved", flush=True)
    return {"query": query, "pages": len(visited), "items": list(records.values())}


def prepare(items, sensor, area, project):
    usable = []
    for item in items:
        props = item["properties"]
        stamp = datetime.fromisoformat(props["datetime"].replace("Z", "+00:00"))
        if not START <= stamp.date() <= END:
            continue
        cloud = props.get("eo:cloud_cover")
        if cloud is None or not 0 <= cloud <= MAX_CLOUD:
            continue
        if sensor == "landsat" and (
            props["platform"] not in ("landsat-8", "landsat-9")
            or props.get("landsat:correction") != "L2SP"
            or props.get("landsat:collection_category") != "T1"
        ):
            continue
        footprint = area.intersection(project(shape(item["geometry"])))
        if footprint.area < area.area * MIN_COMMON:
            continue
        usable.append({"id": item["id"], "p": props, "stamp": stamp, "day": stamp.date(),
                       "footprint": footprint, "cloud": cloud})
    return usable


def pair_scenes(landsat, sentinel, area):
    by_date = defaultdict(list)
    for s in sentinel:
        by_date[s["day"]].append(s)
    candidates = defaultdict(list)
    for scene in landsat:
        for gap in range(-MAX_GAP, MAX_GAP + 1):
            for optical in by_date[scene["day"] + timedelta(days=gap)]:
                overlap = scene["footprint"].intersection(optical["footprint"]).area / area.area
                if overlap < MIN_COMMON:
                    continue
                lp, sp = scene["p"], optical["p"]
                rank = (abs(gap), max(scene["cloud"], optical["cloud"]), -overlap,
                        scene["cloud"] + optical["cloud"], scene["id"], optical["id"])
                delta = optical["stamp"] - scene["stamp"]
                record = {
                    "landsat_date": scene["day"].isoformat(), "season": season(scene["day"]),
                    "sentinel_date": optical["day"].isoformat(), "gap_days_s2_minus_landsat": gap,
                    "gap_hours_s2_minus_landsat": round(delta.total_seconds()/3600, 2),
                    "landsat_stac_id": scene["id"], "sentinel_stac_id": optical["id"],
                    "landsat_utc": lp["datetime"], "sentinel_utc": sp["datetime"],
                    "wrs_path_row": f'{lp["landsat:wrs_path"]}/{lp["landsat:wrs_row"]}',
                    "mgrs_tile": sp.get("s2:mgrs_tile", ""),
                    "landsat_scene_cloud_pct": scene["cloud"], "sentinel_tile_cloud_pct": optical["cloud"],
                    "common_aoi_footprint_pct": round(100*overlap, 3),
                    "visual_review": "pending",
                }
                candidates[scene["day"]].append((rank, record))
    if not candidates:
        raise ValueError("No qualifying dates. Inspect footprint and metadata filters.")
    rows = []
    for day in sorted(candidates):
        choices = sorted(candidates[day], key=lambda choice: choice[0])
        rows.append({**choices[0][1], "qualifying_scene_combinations": len(choices)})
    by_season_year = defaultdict(list)
    for row in rows:
        by_season_year[row["landsat_date"][:4], row["season"]].append(row)
    for group in by_season_year.values():
        ordered = sorted(group, key=lambda r: (abs(r["gap_days_s2_minus_landsat"]),
                         max(r["landsat_scene_cloud_pct"], r["sentinel_tile_cloud_pct"]),
                         r["landsat_date"]))
        for rank, row in enumerate(ordered, 1):
            row["review_rank_within_year_season"] = rank
    return rows


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows):
    output = []
    for year in range(START.year, END.year+1):
        for group in SEASONS:
            subset = [r for r in rows if r["landsat_date"].startswith(str(year)) and r["season"] == group]
            counts = Counter(abs(r["gap_days_s2_minus_landsat"]) for r in subset)
            output.append({"landsat_calendar_year": year, "season": group,
                           "candidate_dates": len(subset),
                           **{f"abs_gap_{i}d": counts[i] for i in range(MAX_GAP+1)}})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true", help="Query the public catalog again")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    polygon = make_aoi()
    if args.refresh:
        snapshot = {k: fetch_collection(k, polygon.bounds) for k in COLLECTIONS}
        snapshot["retrieved_utc"] = datetime.now(timezone.utc).isoformat()
        pending = SNAPSHOT.with_suffix(".tmp")
        with gzip.open(pending, "wt", encoding="utf-8") as f:
            json.dump(snapshot, f, separators=(",", ":"))
        pending.replace(SNAPSHOT)
    with gzip.open(SNAPSHOT, "rt", encoding="utf-8") as f:
        snapshot = json.load(f)
    aoi_file = {"type": "Feature", "properties": {"name": "Multan 25 km study circle",
                "center_longitude": CENTER[0], "center_latitude": CENTER[1],
                "radius_m": RADIUS_M, "ellipsoid": "WGS84"}, "geometry": mapping(polygon)}
    (OUT / "study_area.geojson").write_text(json.dumps(aoi_file, indent=2)+"\n", encoding="utf-8")
    crs = CRS.from_proj4(f"+proj=laea +lat_0={CENTER[1]} +lon_0={CENTER[0]} +ellps=WGS84 +units=m")
    project = partial(transform, Transformer.from_crs(4326, crs, always_xy=True).transform)
    area = project(polygon)
    scenes = {k: prepare(snapshot[k]["items"], k, area, project) for k in COLLECTIONS}
    rows = pair_scenes(scenes["landsat"], scenes["sentinel"], area)
    save_csv(OUT / "candidate_pairs.csv", rows)
    save_csv(OUT / "season_counts.csv", summarize(rows))
    print("AOI area (square kilometres):", round(area.area/1e6, 2))
    print("Cloud- and footprint-screened scenes:", {k: len(v) for k, v in scenes.items()})
    print("Unique paired Landsat dates:", len(rows))


if __name__ == "__main__":
    main()
