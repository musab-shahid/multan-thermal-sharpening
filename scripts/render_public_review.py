"""Measure usable area and render paired true-colour, false-colour and QA views."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from pyproj import Transformer
from shapely import contains_xy
from shapely.geometry import shape
from shapely.ops import transform
import tifffile

from public_review_crops import BOUNDS, ROOT


def polygon_mask(polygon, size):
    x0, y0, x1, y1 = BOUNDS
    x = x0 + (np.arange(size) + 0.5) * (x1-x0)/size
    y = y1 - (np.arange(size) + 0.5) * (y1-y0)/size
    return contains_xy(polygon, x[None,:], y[:,None])


def render_pair(row, folder, inside, browse_inside, destination):
    panels, valid = [], []
    info = json.loads((folder/"sentinel-record.json").read_text())
    baseline = float(info["properties"]["s2:processing_baseline"])
    for sensor in ("landsat","sentinel"):
        with Image.open(folder / (sensor+"-mask.png")) as im:
            valid.append(np.asarray(im) > 0)
        dn = tifffile.imread(folder/(sensor+"-browse.tif")).astype(float)
        if sensor == "landsat":
            refl = dn*0.0000275-0.2
        else:
            refl = (dn - (1000 if baseline >= 4 else 0)) / 10000
        data = (np.clip(refl / [0.35,0.35,0.35,0.5,0.5],0,1)**0.7*255).astype(np.uint8)
        for bands in ([0,1,2], [4,3,0]):
            rgb = data[:,:,bands].copy()
            rgb[~browse_inside] = 245
            panels.append(Image.fromarray(rgb))
    land, optical = valid
    counts = [int(np.count_nonzero(flag & inside)) for flag in (land, optical, land & optical)]
    denominator = int(inside.sum())
    state = land.astype("uint8") + 2*optical.astype("uint8")
    colours = np.array([[27,31,36],[93,152,214],[232,171,70],[65,118,88]],dtype=np.uint8)
    pixels = colours[state]
    pixels[~inside] = 245
    panels.append(Image.fromarray(pixels).resize((480,480),Image.Resampling.NEAREST))
    sheet = Image.new("RGB",(2400,527),"#f5f5f5")
    draw = ImageDraw.Draw(sheet)
    try:
        font = ImageFont.truetype("arial.ttf", 21)
    except OSError:
        font = ImageFont.load_default()
    names = [f"Landsat  {row['landsat_date']}  RGB","Landsat  SWIR / NIR / red",
             f"Sentinel-2  {row['sentinel_date']}  RGB","Sentinel-2  SWIR / NIR / red",
             f"Both usable   {100*counts[2]/denominator:.1f}%"]
    for i,(name,panel) in enumerate(zip(names,panels)):
        draw.text((i*480+8,9),name,fill="black",font=font)
        sheet.paste(panel,(i*480,45))
    sheet.save(destination/(row["landsat_date"]+".jpg"),quality=85,optimize=True)
    return dict(landsat_date=row["landsat_date"], sentinel_date=row["sentinel_date"],season=row["season"],
                rank=row["review_rank_within_year_season"], gap_days=row["gap_days_s2_minus_landsat"],
                landsat_stac_id=row["landsat_stac_id"], sentinel_stac_id=row["sentinel_stac_id"],
                aoi_30m_cells=denominator,landsat_usable_cells=counts[0],sentinel_usable_cells=counts[1],
                joint_usable_cells=counts[2],joint_usable_pct=round(counts[2]*100/denominator,3),
                sentinel_processing_baseline=info["properties"]["s2:processing_baseline"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    args=parser.parse_args()
    feature=json.loads((ROOT/"inventory/study_area.geojson").read_text())
    project=Transformer.from_crs(4326,32642,always_xy=True)
    polygon=transform(project.transform,shape(feature["geometry"]))
    inside=polygon_mask(polygon,1728)
    browse_inside=polygon_mask(polygon,480)
    destination=ROOT/"review/previews"
    destination.mkdir(exist_ok=True,parents=True)
    with (ROOT/"inventory/candidate_pairs.csv").open() as f:
        rows = list(csv.DictReader(f))
    summary=[]
    for row in rows:
        folder=args.cache / row["landsat_date"]
        if (folder/"sentinel-record.json").is_file():
            summary.append(render_pair(row,folder,inside,browse_inside,destination))
    if not summary:
        raise ValueError("No completed public crops in cache")
    with (ROOT/"review/mask_coverage.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    print("Rendered",len(summary),"pairs on",int(inside.sum()),"AOI cells.")


if __name__ == "__main__":
    main()
