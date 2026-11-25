"""Build the two seven-band pilot GeoTIFFs and verify them against the thermal grids."""

import argparse
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import tifffile

from .optical_window import check_window
from .pilot import ROOT, NODATA
from .predictors import BANDS, FEATURES, build_stacks


def thermal_template(path, grid, size):
    with tifffile.TiffFile(path) as tif:
        tags = tif.pages[0].tags
        meta = tif.geotiff_metadata
        if int(meta['ProjectedCSTypeGeoKey']) != int(grid['crs'].split(':')[1]) or int(meta['GTRasterTypeGeoKey']) != 1:
            raise ValueError('Unexpected temperature CRS or pixel convention')
        np.testing.assert_array_equal(tags[33550].value, (size, size, 0))
        np.testing.assert_array_equal(tags[33922].value, (0, 0, 0, grid['west'], grid['north'], 0))
        pixels = tif.asarray()
        expected = (grid['height_30m']*30//size, grid['width_30m']*30//size)
        if pixels.shape != expected or float(tags[42113].value) != NODATA:
            raise ValueError('Unexpected temperature dimensions or missing-data value')
        geo = {key: tags[key].value for key in (33550, 33922, 34735)}
    return np.isfinite(pixels) & (pixels != NODATA), geo


def write_stack(path, features, geo, band_names=FEATURES):
    metadata = ET.Element('GDALMetadata')
    for i, name in enumerate(band_names):
        ET.SubElement(metadata, 'Item', name='DESCRIPTION', sample=str(i), role='description').text = name
    tags = [(key, 'H' if key == 34735 else 'd', len(value), value, False) for key, value in geo.items()]
    tags.extend([(42112, 's', 0, ET.tostring(metadata, encoding='ascii').decode(), False),
                 (42113, 's', 0, str(int(NODATA)), False)])
    values = np.where(np.isfinite(features), features, NODATA).astype(np.float32)
    tifffile.imwrite(path, values, planarconfig='separate', photometric='minisblack',
                     metadata=None, compression='deflate', extratags=tags)
    with tifffile.TiffFile(path) as tif:
        page = tif.pages[0]
        np.testing.assert_array_equal(page.asarray(), values)
        for key, value in geo.items():
            np.testing.assert_array_equal(page.tags[key].value, value)
        labels = ET.fromstring(page.tags[42112].value)
        if (tuple(el.text for el in labels) != tuple(band_names) or page.samplesperpixel != len(band_names)
                or float(page.tags[42113].value) != NODATA):
            raise ValueError('Incorrect raster band labels or nodata')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path)
    args = parser.parse_args()
    pilot = ROOT / 'pilot'
    grid = json.loads((pilot / 'grid.json').read_text())
    scene = json.loads((ROOT / 'review/ee_checks' / (grid['date'] + '.json')).read_text())
    report = build_predictors(args.input, grid, scene, pilot/'rasters')
    (pilot / 'predictor_checks.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(f"Full cells at 90 m: {report['90m']['all_predictors']}; at 270 m: {report['270m']['all_predictors']}")
    print(f"Paired 90 m cells: {report['paired_90m_cells']}")


def build_predictors(input_path, grid, scene, directory):
    """Rebuild a pair's optical stacks against its own persisted thermal grids."""
    with np.load(input_path, allow_pickle=False) as cache:
        if json.loads(cache['grid'].item()) != grid or cache['sentinel'].item() != scene['sentinel_ee_id']:
            raise ValueError('Wrong grid or scene in the optical cache')
        means = cache['means']
        projections = json.loads(cache['projections'].item())
        window = check_window(grid, projections, cache['window_origin'], cache['native_10'],
                              cache['native_20'], means)
    thermal90, geo90 = thermal_template(directory / 'reference_90m_K.tif', grid, 90)
    thermal270, geo270 = thermal_template(directory / 'coarse_270m_K.tif', grid, 270)
    if means.shape != thermal90.shape or not np.isin(means['invalid'], [0, 1]).all():
        raise ValueError('Invalid optical shape or mask')
    optical = means['invalid'] == 0
    dn = np.stack([means[name] for name in BANDS]).astype(np.float64)
    if not np.isfinite(dn[:, optical]).all() or (dn[:, optical] < 0).any():
        raise ValueError('Unexpected reflectance sample')
    fine, coarse, paired = build_stacks(dn, optical, thermal90, thermal270)
    report = {'date': grid['date'], 'sentinel': scene['sentinel_ee_id'], 'source_projections': projections,
              'band_order': FEATURES, 'native_overlap_check': window}
    for size, cube, surface, geo in ((90, fine, thermal90, geo90), (270, coarse, thermal270, geo270)):
        eligible = np.isfinite(cube[0])
        if (eligible & ~surface).any():
            raise ValueError('Invalid predictor coverage')
        np.testing.assert_array_equal(np.isfinite(cube), np.broadcast_to(eligible, cube.shape))
        if (np.abs(cube[3:, eligible]) > 1 + 1e-12).any():
            raise ValueError('Index out of range')
        write_stack(directory / f'predictors_{size}m.tif', cube, geo)
        count = int(eligible.sum())
        bounds = {name: [float(b[eligible].min()), float(b[eligible].max())] if count else None
                  for name, b in zip(FEATURES, cube)}
        report[f'{size}m'] = {'thermal_cells': int(surface.sum()), 'all_predictors': count, 'min_max': bounds}
    report.update({'lost_90m_to_optical_mask': int((thermal90 & ~optical).sum()),
                   'lost_90m_to_undefined_indices': int((thermal90 & optical & ~np.isfinite(fine[0])).sum()),
                   'paired_90m_cells': int(paired.sum()), 'thermal_only_paired_90m_cells': int(thermal270.sum()*9)})
    return report


if __name__ == '__main__':
    main()
