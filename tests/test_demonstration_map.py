import numpy as np

from multan_thermal.demonstration_map import sharpen_strip, spatial_summary
from multan_thermal.fetch_demo_optical import MISSING, NAMES


class RedModel:
    def predict(self, x):
        return 300 + 10*x[:, 0]


def test_complete_mask_residual_and_float32_roundtrip():
    # Six parents spanning valid detail, cloud, a missing band, a zero index
    # denominator, a rejected 90 m optical parent and a missing temperature.
    pixels = np.zeros((18, 27), dtype=[(band, "u2") for band in NAMES])
    for band in NAMES[:-1]:
        pixels[band] = 1200
    pixels["SCL"] = 4
    pixels["B4"][:9, :9] = np.arange(81).reshape(9, 9) + 1200
    pixels["SCL"][0, 9] = 9
    pixels["B11"][0, 18] = MISSING
    pixels["B4"][9, 0] = pixels["B8"][9, 0] = 0
    observed = np.array([[306., 308., 305.], [303., 304., np.nan]])
    eligible = np.ones_like(observed, dtype=bool)
    eligible[1, 1] = False
    image, raw = sharpen_strip(pixels, observed, eligible, RedModel())
    valid = np.array([[True, False, False], [False, False, False]])
    np.testing.assert_array_equal(np.isfinite(image), np.kron(valid, np.ones((9, 9), bool)))
    assert image.dtype == np.float32
    np.testing.assert_allclose(raw[valid], 301.24)
    expected = 306 + (np.arange(81).reshape(9, 9)-40)*.001
    np.testing.assert_array_equal(image[:9, :9], expected.astype(np.float32))
    stats = spatial_summary(image, observed, valid)
    assert stats["max_abs_K"] < 5e-5
    np.testing.assert_allclose(stats["within_parent_sd_K"], expected.std(), atol=2e-6)


def test_empty_strip_never_asks_forest_for_predictions():
    pixels = np.zeros((9, 18), dtype=[(band, "u2") for band in NAMES])
    image, raw = sharpen_strip(pixels, np.ones((1, 2)), np.ones((1, 2), bool), None)
    assert np.isnan(image).all() and np.isnan(raw).all()
