"""The interpolated projector agrees with Siddon for non-integer and anisotropic voxel sizes.

With theta or psi nonzero, the interpolated projector skips the start of each
ray by a distance computed on the host from the largest voxel size. If that
size is rounded to an integer, sampling starts too far along the ray: voxel
sizes above 1 drop part or all of the object, and sizes below 1 divide by
zero.

Each ray also used to stop at a distance estimated from DSO and the voxel
size. In parallel beam, with voxels much thinner in y than in x (or in z,
with theta), that was before the ray had crossed the image, so some views
came out zero; in cone beam it was when the image is far from the origin
compared with DSO. Rays are now sampled where they cross the image.

Needs a GPU. 64^3 at 12 views.
"""
import numpy as np
import pytest

import tigre

pytestmark = pytest.mark.gpu

N = 64


@pytest.fixture(scope="module")
def phantom():
    z, y, x = np.mgrid[:N, :N, :N].astype(np.float32)
    img = np.zeros((N, N, N), dtype=np.float32)
    img[((x - 30) ** 2 + (y - 32) ** 2 + (z - 32) ** 2) < 14 ** 2] = 1.0
    img[((x - 40) ** 2 + (y - 38) ** 2 + (z - 30) ** 2) < 6 ** 2] = 2.0
    return img


def _projections(phantom, mode, dvoxel, angles, **geo_fields):
    geo = tigre.geometry(mode=mode, nVoxel=np.array([N, N, N]), default=True)
    geo.DSO = np.float32(1000)
    geo.DSD = np.float32(1536)
    geo.dVoxel = np.array(dvoxel)
    geo.sVoxel = geo.nVoxel * geo.dVoxel
    geo.nDetector = np.array([2 * N, 2 * N])
    geo.dDetector = np.array([1.6, 1.6]) * max(dvoxel)
    geo.sDetector = geo.nDetector * geo.dDetector
    for name, value in geo_fields.items():
        setattr(geo, name, value)

    siddon = tigre.Ax(phantom, geo, angles, "Siddon")
    interp = tigre.Ax(phantom, geo, angles, "interpolated")

    assert np.isfinite(interp).all()
    return siddon, interp


@pytest.mark.parametrize("mode", ["cone", "parallel"])
@pytest.mark.parametrize(
    "dvoxel", [(0.8, 0.8, 0.8), (1.5, 1.5, 1.5), (1.0, 0.2, 1.0)], ids=["0.8", "1.5", "thin-y"]
)
def test_interpolated_matches_siddon_with_euler_angles(phantom, mode, dvoxel):
    n = 12
    angles = np.stack(
        [np.linspace(0, 2 * np.pi, n, endpoint=False), np.full(n, 0.3), np.full(n, 0.2)], axis=1
    ).astype(np.float32)
    siddon, interp = _projections(phantom, mode, dvoxel, angles)
    err = float(np.linalg.norm(interp - siddon) / np.linalg.norm(siddon))
    assert err < 0.05, f"interpolated vs Siddon relative error {err:.3f}"


def _assert_view_sums(siddon, interp):
    # No view may lose part of the image: the sum of each view is compared with Siddon's (the
    # projections differ more, with rays along the voxel grid). The image is uniform, so its
    # faces are not zero and the samples next to them count too.
    ratio = interp.sum(axis=(1, 2)) / siddon.sum(axis=(1, 2))
    assert np.all(np.abs(ratio - 1) < 0.03), f"view sums interpolated / Siddon {np.round(ratio, 3)}"


@pytest.mark.parametrize("mode", ["cone", "parallel"])
@pytest.mark.parametrize(
    "dvoxel, theta",
    [((1.0, 0.2, 1.0), 0.0), ((0.2, 1.0, 1.0), 1.0)],
    ids=["thin-y", "thin-z-theta"],
)
def test_interpolated_view_sums_thin_voxels(mode, dvoxel, theta):
    n = 12
    angles = np.stack(
        [np.linspace(0, 2 * np.pi, n, endpoint=False), np.full(n, theta), np.zeros(n)], axis=1
    ).astype(np.float32)
    uniform = np.ones((N, N, N), dtype=np.float32)
    _assert_view_sums(*_projections(uniform, mode, dvoxel, angles))


def test_interpolated_view_sums_cone_image_far_from_origin():
    # The image is 150 from the origin and DSO is 100: it lies 218 to 282 from the source.
    angles = np.linspace(-0.4, 0.4, 5, dtype=np.float32)
    uniform = np.ones((N, N, N), dtype=np.float32)
    far = dict(DSO=np.float32(100), DSD=np.float32(400), offOrigin=np.array([0.0, 0.0, -150.0]))
    _assert_view_sums(*_projections(uniform, "cone", (1.0, 1.0, 1.0), angles, **far))
