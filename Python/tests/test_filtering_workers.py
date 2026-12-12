"""Tests for the threaded FDK/FBP filtering step (CPU only, no GPU call)."""
import numpy as np
import pytest

import tigre
import tigre.utilities.filtering as filtering_module
from tigre.utilities.filtering import default_workers, filter as make_filter, filtering, nextpow2
from tigre.utilities.filtering import ramp_flat


def _geo(nangles, nv, nu, filt=None):
    geo = tigre.geometry(mode="cone", nVoxel=np.array([8, 8, 8]), default=True)
    geo.nDetector = np.array([nv, nu])
    geo.dDetector = np.array([0.8, 0.8])
    geo.sDetector = geo.nDetector * geo.dDetector
    angles = np.linspace(0, 2 * np.pi, nangles, endpoint=False, dtype=np.float32)
    geo.check_geo(angles)
    geo.filter = filt
    return geo, angles


def _proj(nangles, nv, nu):
    return np.random.default_rng(nangles + nv + nu).random((nangles, nv, nu), dtype=np.float32)


def _plain_filter(proj, geo, angles):
    """One projection at a time, float64, no packing, no blocks, no threads."""
    nu = int(geo.nDetector[1])
    filt_len = max(64, 2 ** nextpow2(2 * nu))
    filt = make_filter(geo.filter, ramp_flat(filt_len)[0], filt_len, 1).astype(np.float64)
    padding = (filt_len - nu) // 2
    scale = (geo.DSD[0] / geo.DSO[0]) * (2 * np.pi / len(angles)) / (4 * geo.dDetector[1])
    out = np.empty(proj.shape, dtype=np.float64)
    for i in range(proj.shape[0]):
        padded = np.zeros((proj.shape[1], filt_len))
        padded[:, padding:padding + nu] = proj[i]
        filtered = np.fft.ifft(np.fft.fft(padded, axis=1) * filt, axis=1).real
        out[i] = filtered[:, padding:padding + nu] * scale
    return out


@pytest.mark.parametrize("shape", [(6, 40, 64), (7, 40, 64), (1, 3, 50), (9, 1, 200), (4, 300, 256)])
@pytest.mark.parametrize("filt", [None, "ram_lak", "shepp_logan", "cosine", "hamming", "hann"])
def test_matches_a_plain_per_projection_filter(shape, filt):
    geo, angles = _geo(*shape, filt=filt)
    proj = _proj(*shape)
    expected = _plain_filter(proj, geo, angles)
    out = filtering(proj.copy(), geo, angles, parker=False)
    assert out.dtype == np.float32
    np.testing.assert_allclose(out, expected, rtol=0, atol=2e-6 * np.abs(expected).max())


@pytest.mark.parametrize("shape", [(6, 40, 64), (7, 13, 33), (9, 1, 200), (5, 300, 256)])
def test_same_bits_whatever_the_number_of_workers(shape, monkeypatch):
    geo, angles = _geo(*shape)
    proj = _proj(*shape)
    serial = filtering(proj.copy(), geo, angles, parker=False, workers=1)
    for workers in (None, 2, 3, 8):
        assert np.array_equal(serial, filtering(proj.copy(), geo, angles, parker=False,
                                                workers=workers))
    # the smallest blocks the function will use: many blocks per projection
    monkeypatch.setattr(filtering_module, "BLOCK_BYTES", 1)
    for workers in (1, 4):
        assert np.array_equal(serial, filtering(proj.copy(), geo, angles, parker=False,
                                                workers=workers))


def test_filters_in_place_and_returns_its_argument():
    geo, angles = _geo(4, 20, 32)
    proj = _proj(4, 20, 32)
    before = proj.copy()
    out = filtering(proj, geo, angles, parker=False)
    assert out is proj
    assert not np.array_equal(before, proj)


def test_error_in_a_worker_thread_reaches_the_caller():
    geo, angles = _geo(8, 600, 512)
    with pytest.raises(ValueError):
        filtering(_proj(8, 600, 500), geo, angles, parker=False, workers=4)


def test_default_workers(monkeypatch):
    assert 1 <= default_workers() <= filtering_module.MAX_WORKERS
    monkeypatch.setattr(filtering_module, "MAX_WORKERS", 1)
    assert default_workers() == 1


@pytest.mark.parametrize("nv", [1, 40])  # one-row detectors go through the thin-detector path
@pytest.mark.parametrize("method", ["reflect", "cylinder", "edge"])
def test_truncation_correction(nv, method):
    # Rows that do not end at zero (an object wider than the detector) end in a step after the zero padding,
    # which the ramp filter turns into an overshoot at the edges: a bright ring in FDK. Continuing the rows
    # past the edges removes it; truncation=None is the plain zero padding.
    geo, angles = _geo(4, nv, 200)
    rows = np.ones((4, nv, 200), dtype=np.float32)
    plain = filtering(rows.copy(), geo, angles, parker=False, truncation=None)
    corrected = filtering(rows.copy(), geo, angles, parker=False, truncation=method)
    assert np.abs(corrected).max() < 0.5 * np.abs(plain).max()
    # projections that end at zero (over more than the extension's width) do not change
    proj = _proj(4, nv, 200)
    proj[..., :60] = proj[..., -60:] = 0
    np.testing.assert_array_equal(
        filtering(proj.copy(), geo, angles, parker=False, truncation=method, truncation_width=0.25),
        filtering(proj.copy(), geo, angles, parker=False, truncation=None))


def test_truncation_cylinder_continues_a_cylinder():
    # "cylinder" fits a cylinder of the given attenuation to each edge: a truncated cylinder comes back whole
    from tigre.utilities.filtering import _row_extension

    mu, nu, du, radius, centre = 0.02, 200, 1.0, 150.0, 30.0
    size, ext = 1024, 150
    pad = (size - nu) // 2
    t = (np.arange(size) - pad - nu / 2 + 0.5) * du
    whole = 2 * mu * np.sqrt(np.maximum(radius**2 - (t - centre) ** 2, 0))
    row = np.zeros((1, size))
    row[0, pad:pad + nu] = whole[pad:pad + nu]
    _row_extension(pad, nu, ext, "cylinder", np.array([du]), mu)(row, 0)
    np.testing.assert_allclose(row[0], whole, atol=0.05 * whole.max())
