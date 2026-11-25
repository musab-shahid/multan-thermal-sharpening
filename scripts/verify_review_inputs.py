"""Verify reviewed STAC acquisitions in Earth Engine and measure daily CHIRPS over the AOI."""

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta

import ee

from public_review_crops import BOUNDS
from review_scenes import CRS, ROOT, S2_COLLECTION, masks

RAIN = 'UCSB-CHG/CHIRPS/DAILY'


def match_and_check_rain(row, aoi):
    platform, _, pathrow, day, _, _ = row['landsat_stac_id'].split('_')
    sat, _, sensing, orbit, tile, _ = row['sentinel_stac_id'].split('_')
    first, last = sorted(date.fromisoformat(row[key]) for key in ('landsat_date', 'sentinel_date'))
    land_id = f'LANDSAT/{platform}/C02/T1_L2/{platform}_{pathrow}_{day}'
    land = ee.Image(land_id)
    s2_date = date.fromisoformat(row['sentinel_date'])
    s2 = (ee.ImageCollection(S2_COLLECTION)
          .filterDate(str(s2_date), str(s2_date + timedelta(days=1)))
          .filter(ee.Filter.eq('SPACECRAFT_NAME', 'Sentinel-2' + sat[-1]))
          .filter(ee.Filter.eq('MGRS_TILE', tile[1:]))
          .filter(ee.Filter.eq('SENSING_ORBIT_NUMBER', int(orbit[1:])))
          .filter(ee.Filter.stringStartsWith('PRODUCT_ID', f'{sat}_MSIL2A_{sensing}_')))
    rain = ee.ImageCollection(RAIN).filterDate(str(first), str(last + timedelta(days=1))).sort('system:time_start')
    reducer = ee.Reducer.mean().unweighted().combine(ee.Reducer.max(), sharedInputs=True).combine(ee.Reducer.count(), sharedInputs=True)

    def summarize(image):
        image = ee.Image(image).select('precipitation')
        stats = image.reduceRegion(reducer, aoi, crs=image.projection(), maxPixels=10000)
        return stats.set('date', image.date().format('YYYY-MM-dd'))

    data = ee.Dictionary({'landsat_product': land.get('LANDSAT_PRODUCT_ID'), 'level': land.get('PROCESSING_LEVEL'),
                          'sentinel_indices': s2.aggregate_array('system:index'), 'sentinel_products': s2.aggregate_array('PRODUCT_ID'),
                          'rain': rain.toList(8).map(summarize)}).getInfo()
    product = data['landsat_product'].split('_')
    if data['level'] != 'L2SP' or '_'.join(product[:4] + product[-2:]) != row['landsat_stac_id']:
        raise ValueError(f'Landsat product mismatch for {day}')
    if len(data['sentinel_indices']) != 1 or len(data['sentinel_products']) != 1:
        raise ValueError(f'Expected one matching Sentinel acquisition on {s2_date}, found {data["sentinel_indices"]}')
    data['landsat_ee_id'] = land_id
    data['sentinel_ee_id'] = S2_COLLECTION + '/' + data.pop('sentinel_indices')[0]
    data['landsat_stac_id'] = row['landsat_stac_id']
    data['sentinel_stac_id'] = row['sentinel_stac_id']
    data['chirps_collection'] = RAIN
    return data


def acquire(row, aoi, directory):
    outfile = directory / (row['landsat_date'] + '.json')
    data = json.loads(outfile.read_text()) if outfile.exists() else match_and_check_rain(row, aoi)
    if 'grid_counts' in data:
        return
    land = ee.Image(data['landsat_ee_id'])
    optical = ee.Image(data['sentinel_ee_id'])
    flags = masks(land, optical).addBands(ee.Image.constant(1).rename('aoi'))
    affine = [30, 0, BOUNDS[0], 0, -30, BOUNDS[3]]
    counts = flags.reduceRegion(ee.Reducer.sum().unweighted(), aoi, crs=CRS,
                                crsTransform=affine, maxPixels=10000000, tileScale=2).getInfo()
    if not 0 <= counts['joint'] <= min(counts['landsat'], counts['sentinel']) <= counts['aoi']:
        raise ValueError(f'Invalid common-grid counts for {row["landsat_date"]}')
    data['grid_counts'] = counts
    data['grid_crs'] = CRS
    data['grid_transform'] = affine
    temp = outfile.with_suffix('.tmp')
    temp.write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')
    temp.replace(outfile)
    print(row['landsat_date'], len(data['rain']), 'rain days', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', required=True)
    parser.add_argument('--dates', nargs='+')
    args = parser.parse_args()
    ee.Initialize(project=args.project)
    geometry = json.loads((ROOT/'inventory/study_area.geojson').read_text())['geometry']
    aoi = ee.Geometry(geometry)
    directory = ROOT/'review/ee_checks'
    directory.mkdir(parents=True, exist_ok=True)
    with (ROOT/'review/mask_coverage.csv').open() as handle:
        records = list(csv.DictReader(handle))
    if args.dates:
        records = [r for r in records if r['landsat_date'] in args.dates]
        if len(records) != len(set(args.dates)):
            raise ValueError('Requested date is missing from the reviewed mask inventory')
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(lambda row: acquire(row, aoi, directory), records))


if __name__ == '__main__':
    main()
