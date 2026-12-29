import warnings

import numpy as np
import pytest

from pandexo.engine.bintools import binning
from pandexo.engine.hst_smooth import smooth


def _spectrum():
    x = np.linspace(1.0, 5.0, 2000)
    y = np.full_like(x, 2.0)
    dy = np.full_like(x, 0.1)
    return x, y, dy


def _log_spacing(bin_x):
    return np.diff(np.log10(bin_x))


def test_log_binning_ratio_above_one_unchanged():
    x, y, dy = _spectrum()
    out = binning(x, y, dy=dy, binwidth=1.05, log=True)
    expected = 10 ** np.arange(np.log10(1.0), np.log10(5.0), np.log10(1.05))
    np.testing.assert_allclose(out['bin_x'], expected[:len(out['bin_x'])])
    np.testing.assert_allclose(out['bin_y'], 2.0)


def test_log_binning_ratio_below_one():
    x, y, dy = _spectrum()
    out = binning(x, y, dy=dy, binwidth=1 / 1.05, log=True)
    ref = binning(x, y, dy=dy, binwidth=1.05, log=True)
    assert len(out['bin_x']) == len(ref['bin_x']) > 10
    np.testing.assert_allclose(out['bin_x'], ref['bin_x'])
    np.testing.assert_allclose(out['bin_y'], 2.0)


def test_log_binning_negative_binwidth_is_log10_spacing():
    x, y, dy = _spectrum()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        out = binning(x, y, dy=dy, binwidth=-0.02, log=True)
    assert len(out['bin_x']) > 10
    np.testing.assert_allclose(_log_spacing(out['bin_x']), 0.02)
    np.testing.assert_allclose(out['bin_y'], 2.0)


def test_log_binning_rejects_zero_spacing():
    x, y, dy = _spectrum()
    with pytest.raises(Exception, match="logarithmic bin spacing"):
        binning(x, y, dy=dy, binwidth=1.0, log=True)


def test_smooth_flat_window_is_moving_average():
    x = np.full(100, 3.0)
    flat = smooth(x, window_len=10, window='flat')
    hanning = smooth(x, window_len=10, window='hanning')
    assert flat.shape == hanning.shape
    np.testing.assert_allclose(flat, 3.0)


@pytest.mark.parametrize("kwargs", [
    {"binwidth": 0.1},
    {"r": 100},
    {"newx": np.linspace(1.0, 5.0, 10)},
    {"binwidth": 1.05, "log": True},
])
def test_binning_without_errors_keeps_bins(kwargs):
    x, y, _ = _spectrum()
    out = binning(x, y, **kwargs)
    with_dy = binning(x, y, dy=np.full_like(x, 0.1), **kwargs)
    assert len(out['bin_x']) == len(with_dy['bin_x']) > 5
    np.testing.assert_allclose(out['bin_x'], with_dy['bin_x'])
    np.testing.assert_allclose(out['bin_y'], 2.0)
    assert np.all(np.isnan(out['bin_dy']))
