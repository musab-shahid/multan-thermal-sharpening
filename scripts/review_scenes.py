"""Fetch Earth Engine mask statistics, rainfall context and browse images for review."""

import argparse
import csv
import json
from datetime import date, timedelta
from pathlib import Path

import ee
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "review"
OUT = REVIEW / "evidence"
CRS = "EPSG:32642"
SIZE = 480
STEP = 108
S2_COLLECTION = "COPERNICUS/S2_SR_HARMONIZED"


def review_rows(dates):
    with (ROOT / "inventory/candidate_pairs.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    if dates:
        selected = [r for r in rows if r["landsat_date"] in dates]
        if len(selected) != len(set(dates)):
            raise ValueError("Date missing from the frozen inventory")
    else:
        selected = [r for r in rows if int(r["review_rank_within_year_season"]) <= 2
                    or r["landsat_date"][5:7] in ("07", "08")]
    return sorted(selected, key=lambda r: (r["landsat_date"][5:7] not in ("07", "08"),
                                           r["landsat_date"]))


def match_pair(row):
    platform, _, pathrow, stamp, _, _ = row["landsat_stac_id"].split("_")
    landsat_id = f"LANDSAT/{platform}/C02/T1_L2/{platform}_{pathrow}_{stamp}"
    satellite, _, sensing, orbit, tile, _ = row["sentinel_stac_id"].split("_")
    sentinel = (ee.ImageCollection(S2_COLLECTION)
                .filterDate(row["sentinel_date"], str(date.fromisoformat(row["sentinel_date"]) + timedelta(days=1)))
                .filter(ee.Filter.eq("MGRS_TILE", tile[1:]))
                .filter(ee.Filter.eq("SENSING_ORBIT_NUMBER", int(orbit[1:])))
                .filter(ee.Filter.eq("SPACECRAFT_NAME", f"Sentinel-2{satellite[-1]}")))
    matches = sentinel.aggregate_array("system:index").getInfo()
    exact = [item for item in matches if item.startswith(sensing + "_")]
    if len(exact) != 1:
        raise ValueError(f"Expected one exact Sentinel-2 acquisition, found {matches}")
    return landsat_id, f"{S2_COLLECTION}/{exact[0]}"


def masks(landsat, sentinel):
    land = (landsat.select("QA_PIXEL").bitwiseAnd(63).eq(0)
            .And(landsat.select("QA_RADSAT").eq(0))
            .And(landsat.select("ST_B10").gt(0))).unmask(0, False)
    scl = sentinel.select("SCL")
    optical_valid = sentinel.select(["B2", "B3", "B4", "B8", "B11"]).mask().reduce(ee.Reducer.min())
    optical = scl.gte(4).And(scl.lte(6)).And(optical_valid).unmask(0, False)
    return ee.Image.cat(land.rename("landsat"), optical.rename("sentinel"),
                        land.And(optical).rename("joint"))


def rain_context(row, aoi):
    first, last = sorted([row["landsat_date"], row["sentinel_date"]])
    end = str(date.fromisoformat(last) + timedelta(days=1))
    daily = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY").filterDate(first, end)
    def per_day(image):
        img = ee.Image(image)
        stats = img.reduceRegion(ee.Reducer.mean(), aoi, 5566)
        return ee.Dictionary({"date": img.date().format("YYYY-MM-dd"),
                              "aoi_mean_mm": stats.get("precipitation")})
    return daily.sort("system:time_start").toList(8).map(per_day)


def make_preview(landsat, sentinel, flags, aoi, centre, row, outfile):
    names = ["r", "g", "b", "nir", "swir"]
    land = landsat.select(["SR_B4", "SR_B3", "SR_B2", "SR_B5", "SR_B6"], names).multiply(0.0000275).subtract(0.2)
    optical = sentinel.select(["B4", "B3", "B2", "B8", "B11"], names).multiply(0.0001)
    bands = []
    for label, image in (("l", land), ("s", optical)):
        for name in names:
            # Identical reflectance stretches for both instruments and all dates.
            maximum = 0.35 if name in ("r","g","b") else 0.5
            channel = image.select(name).divide(maximum).clamp(0, 1).pow(0.7).multiply(255)
            bands.append(channel.toByte().rename(label + name))
    bands.extend([flags.toByte(), ee.Image.constant(1).clip(aoi).unmask(0, False).rename("aoi").toByte()])
    x, y = centre
    pixels = ee.data.computePixels({
        "expression": ee.Image.cat(*bands).unmask(0, False),
        "fileFormat": "NUMPY_NDARRAY",
        "grid": {"dimensions": {"width": SIZE, "height": SIZE}, "crsCode": CRS,
                 "affineTransform": {"scaleX": STEP, "scaleY": -STEP,
                                     "translateX": x-STEP*SIZE/2, "translateY": y+STEP*SIZE/2}}
    })
    inside = pixels["aoi"].astype(bool)
    panels = []
    for label, title in (("l","Landsat"),("s","Sentinel-2")):
        for channels, view in ((("r","g","b"), "true colour"), (("swir","nir","r"), "SWIR / NIR / red")):
            frame = np.stack([pixels[label+c] for c in channels], axis=-1)
            frame[~inside] = 245
            panels.append((title + "   " + view, Image.fromarray(frame)))
    key = pixels["landsat"].astype(int) + pixels["sentinel"].astype(int)*2
    palette = np.array([[21,25,32],[96,158,217],[244,183,70],[66,118,86]], dtype=np.uint8)
    view = palette[key]
    view[~inside] = 245
    panels.append(("Joint mask", Image.fromarray(view)))
    width, title_height = SIZE*3, 34
    sheet = Image.new("RGB", (width, (SIZE+title_height)*2), "#f5f5f5")
    draw = ImageDraw.Draw(sheet)
    try:
        font = ImageFont.truetype("arial.ttf", 18)
    except OSError:
        font = ImageFont.load_default()
    for (title, panel), (col, line) in zip(panels, [(0,0),(1,0),(0,1),(1,1),(2,0)]):
        left, top = col*SIZE, line*(SIZE+title_height)
        draw.text((left+8,top+4), title, fill="#182724", font=font)
        sheet.paste(panel,(left,top+title_height))
    left, top = SIZE*2+12, SIZE+title_height+12
    draw.text((left,top), f"Landsat    {row['landsat_date']}\nSentinel-2   {row['sentinel_date']}",
              fill="black",font=font,spacing=8)
    for index, text in enumerate(("Neither usable","Landsat only","Sentinel-2 only","Both usable")):
        pos = top+90+index*32
        draw.rectangle((left,pos,left+22,pos+18),fill=tuple(map(int,palette[index])))
        draw.text((left+34,pos-2),text,font=font,fill="black")
    sheet.save(outfile, quality=88)


def run(row, aoi, centre):
    key = row["landsat_date"]
    metadata, preview = OUT / (key+".json"), OUT / (key+".jpg")
    if metadata.exists() and preview.exists():
        return
    landsat_id, sentinel_id = match_pair(row)
    landsat, sentinel = ee.Image(landsat_id), ee.Image(sentinel_id)
    flags = masks(landsat, sentinel)
    stats = ee.Dictionary({
        "coverage_fraction": flags.reduceRegion(ee.Reducer.mean(), aoi, 30, crs=CRS,
                                                maxPixels=10000000, tileScale=2),
        "rain": rain_context(row, aoi), "landsat_product_id": landsat.get("LANDSAT_PRODUCT_ID"),
        "landsat_level": landsat.get("PROCESSING_LEVEL"), "sentinel_product_id": sentinel.get("PRODUCT_ID"),
    }).getInfo()
    gaps = stats["coverage_fraction"]
    if stats["landsat_level"] != "L2SP" or not 0 <= gaps["joint"] <= min(gaps["landsat"],gaps["sentinel"])+1e-8:
        raise ValueError("Unexpected Landsat level or coverage fractions")
    make_preview(landsat, sentinel, flags, aoi, centre, row, preview)
    stats.update({"landsat_date": key,"sentinel_date": row["sentinel_date"],
                  "landsat_ee_id": landsat_id,"sentinel_ee_id": sentinel_id})
    metadata.write_text(json.dumps(stats, indent=2)+"\n", encoding="utf-8")
    print(f"{key}  joint coverage {gaps['joint']:.1%}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True)
    parser.add_argument("--dates", nargs="+")
    args = parser.parse_args()
    ee.Initialize(project=args.project)
    feature = json.loads((ROOT/"inventory/study_area.geojson").read_text())
    aoi = ee.Geometry(feature["geometry"])
    point = feature["properties"]
    centre = Transformer.from_crs(4326,CRS,always_xy=True).transform(point["center_longitude"],point["center_latitude"])
    OUT.mkdir(parents=True, exist_ok=True)
    for row in review_rows(args.dates):
        run(row, aoi, centre)


if __name__ == "__main__":
    main()
