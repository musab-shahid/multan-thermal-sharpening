from pathlib import Path

import numpy as np

from multan_thermal.aggregation import OFFSET_K, SCALE_K, complete_mean, landsat_valid


def test_real_pilot_window_matches_saved_reference_and_coarse_cells():
    path = Path(__file__).resolve().parents[1] / 'pilot/sample.npz'
    with np.load(path, allow_pickle=False) as sample:
        raw = sample['raw']
        valid = (raw['aoi'].astype(bool) & raw['sentinel'].astype(bool)
                 & landsat_valid(raw['dn'], raw['qa'], raw['saturation']))
        kelvin = np.where(valid, raw['dn'] * SCALE_K + OFFSET_K, np.nan)
        reference, _ = complete_mean(kelvin)
        coarse, n90 = complete_mean(reference)
        np.testing.assert_allclose(reference, sample['reference_K'], rtol=0, atol=1e-10)
        np.testing.assert_allclose(coarse, sample['coarse_K'], rtol=0, atol=1e-10)
        np.testing.assert_array_equal(n90, [[6, 8, 9], [0, 7, 9], [6, 9, 4]])
        # Check the north-east coarse cell from its 81 original samples.
        direct = raw['dn'][:9, 18:27].mean() * SCALE_K + OFFSET_K
        np.testing.assert_allclose(coarse[0, 2], direct, rtol=0, atol=1e-10)
