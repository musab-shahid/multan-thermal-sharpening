"""Fetch the thermal and optical inputs for one date in the evaluation manifest."""

import argparse
import json
from pathlib import Path

import ee
import numpy as np

from scripts import fetch_pilot, fetch_predictors
from .evaluation_pair import evaluation_pair


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    parser.add_argument('--project', required=True)
    parser.add_argument('--cache-dir', type=Path, required=True)
    args = parser.parse_args()
    grid, pair = evaluation_pair(args.date)
    directory = args.cache_dir/args.date
    ee.Initialize(project=args.project)
    for name, fetch in [('inputs', fetch_pilot.download), ('optical', fetch_predictors.download)]:
        path = directory/f'{name}.npz'
        if path.exists():
            with np.load(path, allow_pickle=False) as cache:
                if (json.loads(cache['grid'].item()) != grid or cache['sentinel'].item() != pair['sentinel_ee_id']
                        or (name == 'inputs' and cache['landsat'].item() != pair['landsat_ee_id'])):
                    raise ValueError(f'Cached pair or grid mismatch in {path}')
            print(f'Reusing {path.name} for {args.date}', flush=True)
        else:
            fetch(grid, pair, path)


if __name__ == '__main__':
    main()
