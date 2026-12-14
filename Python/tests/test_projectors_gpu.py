"""GPU tests for the forward projectors (tigre.Ax) and backprojectors (tigre.Atb).

TIGRE's projector pairs are not exact adjoints of each other (the default "FDK"
backprojector is not meant to be, and "matched" is only approximately matched),
so most tests do not check <Ax, y> == <x, A^T y>. They check properties every
pair must have: shapes, linearity, non-negativity, determinism, known line
integrals, agreement between the two forward projectors, and that splitting the
work over several GPUs does not change the result. One test checks the scale of
the "matched" pair, <Ax, y> / <x, A^T y>, in cone and parallel beam.

Run them locally on a machine with a GPU:  pytest -m gpu Python/tests
"""
import functools
import os
import subprocess
import sys

import numpy as np
import pytest

import tigre
from tigre.utilities import sample_loader
from tigre.utilities.gpu import GpuIds

pytestmark = pytest.mark.gpu

N = 64
N_ANGLES = 36

FORWARD_TYPES = ["Siddon", "interpolated"]
BACKWARD_TYPES = ["FDK", "matched"]


def cone_geometry():
    # Low-resolution default: 64^3 volume of 256 mm, 128x128 detector that sees all of it.
    return tigre.geometry(mode="cone", default=True, high_resolution=False)


def parallel_geometry():
    # 64^3 volume with 1 mm voxels and a 64x64 detector with 1 mm pixels.
    return tigre.geometry(mode="parallel", nVoxel=np.array([N, N, N]))


GEOMETRIES = {"cone": cone_geometry, "parallel": parallel_geometry}


def angles(n=N_ANGLES):
    return np.linspace(0, 2 * np.pi, n, endpoint=False, dtype=np.float32)


def head(geo):
    return sample_loader.load_head_phantom(geo.nVoxel).astype(np.float32)


def random_volume(geo, seed):
    return np.random.default_rng(seed).random(tuple(geo.nVoxel), dtype=np.float32)


def random_projections(geo, n_angles, seed):
    shape = (n_angles, int(geo.nDetector[0]), int(geo.nDetector[1]))
    return np.random.default_rng(seed).random(shape, dtype=np.float32)


def rel_diff(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


@pytest.fixture(params=sorted(GEOMETRIES))
def geo(request):
    return GEOMETRIES[request.param]()


# --- shapes and trivial inputs -----------------------------------------------------------


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_shape_and_dtype(geo, ptype):
    a = angles()
    proj = tigre.Ax(head(geo), geo, a, ptype)
    assert proj.shape == (len(a), geo.nDetector[0], geo.nDetector[1])
    assert proj.dtype == np.float32
    assert np.isfinite(proj).all()


@pytest.mark.parametrize("btype", BACKWARD_TYPES)
def test_backward_shape_and_dtype(geo, btype):
    a = angles()
    vol = tigre.Atb(random_projections(geo, len(a), 0), geo, a, btype)
    assert vol.shape == tuple(geo.nVoxel)
    assert vol.dtype == np.float32
    assert np.isfinite(vol).all()


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_of_zero_is_zero(geo, ptype):
    a = angles()
    proj = tigre.Ax(np.zeros(tuple(geo.nVoxel), np.float32), geo, a, ptype)
    assert not proj.any()


@pytest.mark.parametrize("btype", BACKWARD_TYPES)
def test_backward_of_zero_is_zero(geo, btype):
    a = angles()
    shape = (len(a), geo.nDetector[0], geo.nDetector[1])
    vol = tigre.Atb(np.zeros(shape, np.float32), geo, a, btype)
    assert not vol.any()


# --- linearity and positivity ------------------------------------------------------------


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_is_linear(geo, ptype):
    a = angles()
    x, y = random_volume(geo, 1), random_volume(geo, 2)
    lhs = tigre.Ax(2 * x + 3 * y, geo, a, ptype)
    rhs = 2 * tigre.Ax(x, geo, a, ptype) + 3 * tigre.Ax(y, geo, a, ptype)
    assert rel_diff(lhs, rhs) < 1e-5


@pytest.mark.parametrize("btype", BACKWARD_TYPES)
def test_backward_is_linear(geo, btype):
    a = angles()
    p, q = random_projections(geo, len(a), 3), random_projections(geo, len(a), 4)
    lhs = tigre.Atb(2 * p + 3 * q, geo, a, btype)
    rhs = 2 * tigre.Atb(p, geo, a, btype) + 3 * tigre.Atb(q, geo, a, btype)
    assert rel_diff(lhs, rhs) < 1e-5


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_preserves_nonnegativity(geo, ptype):
    proj = tigre.Ax(random_volume(geo, 5), geo, angles(), ptype)
    assert proj.min() >= 0
    assert proj.max() > 0


@pytest.mark.parametrize("btype", BACKWARD_TYPES)
def test_backward_preserves_nonnegativity(geo, btype):
    a = angles()
    vol = tigre.Atb(random_projections(geo, len(a), 6), geo, a, btype)
    assert vol.min() >= 0
    assert vol.max() > 0


# --- determinism -------------------------------------------------------------------------


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_is_deterministic(geo, ptype):
    a = angles()
    x = head(geo)
    np.testing.assert_array_equal(tigre.Ax(x, geo, a, ptype), tigre.Ax(x, geo, a, ptype))


@pytest.mark.parametrize("btype", BACKWARD_TYPES)
def test_backward_is_deterministic(geo, btype):
    a = angles()
    p = random_projections(geo, len(a), 7)
    np.testing.assert_array_equal(tigre.Atb(p, geo, a, btype), tigre.Atb(p, geo, a, btype))


# --- known values ------------------------------------------------------------------------


@pytest.mark.parametrize("ptype,rtol", [("Siddon", 1e-4), ("interpolated", 2e-2)])
@pytest.mark.parametrize("angle", [0.0, np.pi / 2, np.pi, 3 * np.pi / 2])
def test_parallel_line_integral_through_uniform_cube(ptype, rtol, angle):
    """With 1 mm voxels, every central ray crosses N voxels of value 1 along an axis."""
    geo = parallel_geometry()
    a = np.array([angle], dtype=np.float32)
    proj = tigre.Ax(np.ones((N, N, N), np.float32), geo, a, ptype)
    centre = proj[0, N // 2 - 4 : N // 2 + 4, N // 2 - 4 : N // 2 + 4]
    np.testing.assert_allclose(centre, N, rtol=rtol)


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_parallel_offdetector_shifts_rays(ptype):
    """An integer detector offset translates each parallel projection by whole pixels."""
    geo = tigre.geometry(mode="parallel", nVoxel=np.array([32, 32, 32]))
    geo.DSO, geo.DSD = 100.0, 200.0
    volume = np.zeros(tuple(geo.nVoxel), dtype=np.float32)
    volume[8:17, 19:25, 20:28] = 1
    a = angles(4)
    reference = tigre.Ax(volume, geo, a, ptype)

    # A detector shift of (+1, -2) pixels moves image features by (-1, +2) in (row, column).
    geo.offDetector = np.array([[1.0, -2.0], [-1.0, 2.0]] * 2)
    shifted = tigre.Ax(volume, geo, a, ptype)
    for actual, expected in (
        (shifted[::2, :-1, 2:], reference[::2, 1:, :-2]),
        (shifted[1::2, 1:, :-2], reference[1::2, :-1, 2:]),
    ):
        assert np.isfinite(actual).all() and np.isfinite(expected).all()
        assert expected.max() > 0
        np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=1e-6 * expected.max())


def test_siddon_and_interpolated_agree(geo):
    a = angles()
    x = head(geo)
    siddon = tigre.Ax(x, geo, a, "Siddon")
    interp = tigre.Ax(x, geo, a, "interpolated")
    assert rel_diff(interp, siddon) < 0.05


@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_is_invariant_to_a_full_turn(geo, ptype):
    x = head(geo)
    a = np.array([0.3, 1.1], dtype=np.float32)
    first = tigre.Ax(x, geo, a, ptype)
    turned = tigre.Ax(x, geo, a + np.float32(2 * np.pi), ptype)
    assert rel_diff(turned, first) < 1e-4


# --- multi-GPU ---------------------------------------------------------------------------


def _two_or_more_gpus():
    try:
        return len(GpuIds()) >= 2
    except Exception:
        return False


multi_gpu = pytest.mark.skipif(not _two_or_more_gpus(), reason="needs at least 2 GPUs")


# Whole-result tolerance (relative L2) when the devices are of different kinds; see below.
MIXED_DEVICES_RTOL = 1e-5


@functools.lru_cache(maxsize=None)
def _mixed_device_kinds():
    # SYCL build with TIGRE_SYCL_ALL_DEVICES set: GPUs and other devices (e.g. the CPU) are
    # listed together exactly when the list is longer than without the variable.
    if os.environ.get("TIGRE_SYCL_ALL_DEVICES", "0") in ("", "0"):
        return False
    env = dict(os.environ)
    del env["TIGRE_SYCL_ALL_DEVICES"]
    code = "from tigre.utilities.gpu import getGpuNames; print(len(getGpuNames()))"
    out = subprocess.run(
        [sys.executable, "-c", code], env=env, capture_output=True, text=True, check=True
    )
    return int(out.stdout.split()[-1]) < len(GpuIds())


def _assert_multi_matches_single(geo, multi, single):
    if geo.mode == "cone" and _mixed_device_kinds():
        # Each device computes its share of angles or slices exactly as it does alone, but a GPU
        # and a CPU round the cone kernels' float32 arithmetic differently (a few Siddon rays can
        # even cross different voxels), so only the whole result is compared to the single device.
        assert rel_diff(multi, single) < MIXED_DEVICES_RTOL
    else:
        np.testing.assert_allclose(multi, single, rtol=1e-6, atol=1e-6 * np.abs(single).max())


@multi_gpu
@pytest.mark.parametrize("ptype", FORWARD_TYPES)
def test_forward_multi_gpu_matches_single_gpu(geo, ptype):
    a = angles()
    x = head(geo)
    single = tigre.Ax(x, geo, a, ptype, gpuids=GpuIds()[0])
    multi = tigre.Ax(x, geo, a, ptype, gpuids=GpuIds())
    _assert_multi_matches_single(geo, multi, single)


@multi_gpu
@pytest.mark.parametrize("btype", BACKWARD_TYPES)
def test_backward_multi_gpu_matches_single_gpu(geo, btype):
    a = angles()
    p = random_projections(geo, len(a), 8)
    single = tigre.Atb(p, geo, a, btype, gpuids=GpuIds()[0])
    multi = tigre.Atb(p, geo, a, btype, gpuids=GpuIds())
    _assert_multi_matches_single(geo, multi, single)


# --- scale of the "matched" backprojector ---------------------------------------------------

def _anisotropic_geometry(mode):
    # One 64x64 slice of 0.5 x 0.5 mm voxels, 1 mm thick, and one row of 96 pixels of 1.5 x 2 mm (u x v).
    # default=True: without it, mode="cone" gives an empty geometry (ignored for "parallel").
    geo = tigre.geometry(mode=mode, nVoxel=np.array([1, 64, 64]), default=True)
    geo.nVoxel = np.array([1, 64, 64])
    geo.DSO, geo.DSD = 200.0, 400.0  # magnification 2 (cone beam)
    geo.dVoxel = np.array([1.0, 0.5, 0.5])
    geo.sVoxel = geo.nVoxel * geo.dVoxel
    geo.nDetector = np.array([1, 96])
    geo.dDetector = np.array([2.0, 1.5])
    geo.sDetector = geo.nDetector * geo.dDetector
    geo.offOrigin = np.zeros(3)
    geo.offDetector = np.zeros(2)
    geo.rotDetector = np.zeros(3)
    return geo


@pytest.mark.parametrize("mode", ["cone", "parallel"])
def test_matched_adjoint_scale(mode):
    # "matched" weights each voxel by voxel volume / pixel area, which assumes magnification * dVoxelZ / dDetecV
    # rays cross it in v. With many slices and rows that averages out and <Ax, y> / <x, Atb y> is about 1. Here,
    # one slice and one row, only one ray does, so the ratio is dDetecV / (magnification * dVoxelZ), as astra's:
    # 1 in cone beam, 2 in parallel beam. Parallel beam was dVoxelX * dVoxelY / dDetecU (0.17 here) before #997.
    geo = _anisotropic_geometry(mode)
    a = angles(90)
    x = random_volume(geo, seed=0)
    y = random_projections(geo, len(a), seed=1)
    ax_y = np.vdot(tigre.Ax(x, geo, a, "interpolated").astype(np.float64), y)
    x_aty = np.vdot(x.astype(np.float64), tigre.Atb(y, geo, a, "matched"))
    mag = geo.DSD / geo.DSO if mode == "cone" else 1.0
    expected = geo.dDetector[0] / (mag * geo.dVoxel[0])
    assert ax_y / x_aty == pytest.approx(expected, rel=0.01)


def test_parallel_backprojection_scale():
    # "FDK" (used by FBP) is unscaled: backprojecting ones adds 1 per angle to every voxel the detector sees.
    # "matched" is the same times the voxel volume over the pixel area.
    geo = _anisotropic_geometry("parallel")
    a = angles(90)
    ones = np.ones((len(a), 1, 96), dtype=np.float32)
    fdk = tigre.Atb(ones, geo, a, "FDK")
    np.testing.assert_allclose(fdk, len(a), rtol=1e-5)
    scale = np.prod(geo.dVoxel) / np.prod(geo.dDetector)
    np.testing.assert_allclose(tigre.Atb(ones, geo, a, "matched"), fdk * scale, rtol=1e-5)
