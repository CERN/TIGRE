"""Conversion between TIGRE cone-beam geometries and per-view (source, detector centre, u, v) vectors.

The CPU tests check round trips in both directions, the first-pixel option, a plain circular scan, the case
shared with MATLAB's test, and the refusal of vector geometries TIGRE cannot describe. The GPU test checks the
conversion against the projector itself: line integrals of Gaussian blobs, computed exactly from the pixel
positions the vectors give, must match ``Ax``. That check does not depend on TIGRE's angle conventions, so it
catches convention errors the round trips cannot.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from tigre.utilities.vector_geometry import from_TIGRE_to_vector, from_vector_to_TIGRE


def base_geo(n_detector=(40, 48), d_detector=(1.3, 1.1)):
    return SimpleNamespace(
        mode="cone",
        nVoxel=np.array([32, 32, 32]),
        sVoxel=np.array([64.0, 64.0, 64.0]),
        dVoxel=np.array([2.0, 2.0, 2.0]),
        nDetector=np.array(n_detector),
        dDetector=np.array(d_detector, dtype=np.float64),
        sDetector=np.array(n_detector) * np.array(d_detector),
    )


def random_tigre_geo(rng, n):
    geo = base_geo()
    geo.DSO = rng.uniform(250, 350, n)
    geo.DSD = geo.DSO + rng.uniform(150, 250, n)
    geo.angles = np.stack(
        [rng.uniform(0, 2 * np.pi, n), rng.uniform(-0.4, 0.4, n), rng.uniform(-0.4, 0.4, n)], axis=1
    )
    geo.offDetector = rng.uniform(-8, 8, (n, 2))
    geo.rotDetector = rng.uniform(-0.25, 0.25, (n, 3))
    geo.offOrigin = rng.uniform(-4, 4, (n, 3))
    geo.COR = rng.uniform(-3, 3, n)
    return geo


def random_rotation(rng, max_angle):
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    angle = rng.uniform(-max_angle, max_angle)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k


def facing_detector(rng, source, distance, du, dv, tilt):
    """Detector centre and (u, v) for a detector on the far side of the image, tilted by up to ``tilt``."""
    s = source / np.linalg.norm(source)
    up = np.array([0.0, 0.0, 1.0]) if abs(s[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e_u = np.cross(up, s)
    e_u /= np.linalg.norm(e_u)
    e_up = np.cross(s, e_u)
    frame = random_rotation(rng, tilt) @ np.stack([s, e_u, e_up], axis=1)
    centre = -s * distance + rng.uniform(-8, 8) * e_u + rng.uniform(-8, 8) * e_up
    return centre, du * frame[:, 1], dv * frame[:, 2]


def random_vectors(rng, n, du=1.1, dv=1.3):
    vectors = np.zeros((n, 12))
    for i in range(n):
        direction = rng.normal(size=3)
        direction[2] *= 0.3
        source = direction / np.linalg.norm(direction) * rng.uniform(250, 350)
        centre, u, v = facing_detector(rng, source, rng.uniform(150, 250), du, dv, 0.3)
        vectors[i] = np.concatenate([source, centre, u, v])
    return vectors


def static_source_array_vectors(rng, n, du=1.1, dv=1.3):
    """Static linear source array facing one fixed tilted detector: no common rotation centre."""
    source = np.stack([np.full(n, 300.0), np.linspace(-120, 120, n), np.linspace(-10, 10, n)], axis=1)
    centre, u, v = facing_detector(rng, np.array([300.0, 0.0, 0.0]), 200.0, du, dv, 0.2)
    return np.concatenate([source, np.tile(centre, (n, 1)), np.tile(u, (n, 1)), np.tile(v, (n, 1))], axis=1)


def test_tigre_to_vector_to_tigre_describes_same_geometry():
    for seed in range(3):
        rng = np.random.default_rng(seed)
        geo = random_tigre_geo(rng, 25)
        vectors = from_TIGRE_to_vector(geo)
        geo2 = from_vector_to_TIGRE(geo, vectors)
        np.testing.assert_allclose(from_TIGRE_to_vector(geo2), vectors, rtol=0, atol=1e-9)
        np.testing.assert_allclose(geo2.dDetector, geo.dDetector, rtol=1e-12)


def test_vector_to_tigre_to_vector_is_identity():
    for make in (random_vectors, static_source_array_vectors):
        vectors = make(np.random.default_rng(0), 30)
        geo = from_vector_to_TIGRE(base_geo(), vectors)
        assert geo.angles.shape == (30, 3)
        assert geo.offOrigin.shape == (30, 3) and not geo.offOrigin.any()
        assert not geo.COR.any()
        np.testing.assert_allclose(geo.dDetector, [1.3, 1.1], rtol=1e-12)
        np.testing.assert_allclose(from_TIGRE_to_vector(geo), vectors, rtol=0, atol=1e-9)


def test_first_pixel_reference():
    geo = random_tigre_geo(np.random.default_rng(0), 10)
    n_v, n_u = geo.nDetector
    centre = from_TIGRE_to_vector(geo)
    first = from_TIGRE_to_vector(geo, detector_reference="first_pixel")
    u, v = centre[:, 6:9], centre[:, 9:12]
    np.testing.assert_allclose(first[:, 3:6], centre[:, 3:6] - u * (n_u - 1) / 2 - v * (n_v - 1) / 2, atol=1e-9)
    geo2 = from_vector_to_TIGRE(geo, first, detector_reference="first_pixel")
    np.testing.assert_allclose(from_TIGRE_to_vector(geo2), centre, atol=1e-9)


def test_circular_scan_values():
    geo = base_geo()
    geo.DSO, geo.DSD = 300.0, 500.0
    angles = np.linspace(0, 2 * np.pi, 12, endpoint=False)
    vectors = from_TIGRE_to_vector(geo, angles)
    c, s = np.cos(angles), np.sin(angles)
    z = np.zeros_like(angles)
    expected = np.stack(
        [300 * c, 300 * s, z, -200 * c, -200 * s, z, -1.1 * s, 1.1 * c, z, z, z, 1.3 + z], axis=1
    )
    np.testing.assert_allclose(vectors, expected, atol=1e-12)

    # A source in the x-y plane comes back as a rotation about z only, with no detector offset or rotation.
    geo2 = from_vector_to_TIGRE(geo, vectors)
    np.testing.assert_allclose(np.unwrap(geo2.angles[:, 0]), angles, atol=1e-12)
    np.testing.assert_allclose(geo2.angles[:, 1:], 0, atol=1e-12)
    np.testing.assert_allclose(geo2.rotDetector, 0, atol=1e-12)
    np.testing.assert_allclose(geo2.offDetector, 0, atol=1e-12)


def test_matches_matlab_fixture():
    """Same case and values as MATLAB/Tests/test_vectorGeometry.m, so both languages use one convention."""
    geo = base_geo()
    geo.DSO, geo.DSD, geo.COR = 300.0, 480.0, 1.5
    geo.offOrigin = np.array([3.0, -2.0, 1.0])  # (z, y, x)
    geo.offDetector = np.array([4.0, -6.0])  # (v, u)
    geo.rotDetector = np.array([0.1, -0.2, 0.3])
    angles = np.array([[0.7, 0.2, -0.3], [2.5, -0.1, 0.4]])
    expected = [
        [2.699824759324622e02, 1.162923904853032e02, -5.993881829360623e01, -1.621642623444666e02,
         -6.973146434746344e01, 3.543582209769166e01, -7.050992103620070e-01, 8.371232783412641e-01,
         1.098167583115110e-01, 8.360878861563337e-02, -9.926385137791681e-02, 1.293505414861434e00],
        [-2.920792266289853e02, 7.174692812602419e01, 2.458579979142952e01, 1.739759740279454e02,
         -3.619112849413428e01, -1.533820143203991e01, 9.139008720326046e-02, -1.095637089932312e00,
         3.503168745057018e-02, 3.499071258227064e-01, 6.915757727574623e-02, 1.250112888024055e00],
    ]
    np.testing.assert_allclose(from_TIGRE_to_vector(geo, angles), expected, rtol=0, atol=1e-9)


def test_refuses_what_tigre_cannot_describe():
    vectors = random_vectors(np.random.default_rng(0), 4)
    u, v = vectors[2, 6:9], vectors[2, 9:12]
    bent = vectors.copy()
    bent[2, 9:12] = np.cos(0.01) * v + np.sin(0.01) * np.linalg.norm(v) / np.linalg.norm(u) * u  # same length
    with pytest.raises(ValueError, match="not perpendicular in view 2"):
        from_vector_to_TIGRE(base_geo(), bent)
    resized = vectors.copy()
    resized[3, 6:9] *= 1.001
    with pytest.raises(ValueError, match="pixel size"):
        from_vector_to_TIGRE(base_geo(), resized)


def phantom(geo, blobs):
    """Gaussian blobs sampled at the voxel centres. Image array order is (z, y, x)."""
    n = np.asarray(geo.nVoxel)
    d = np.asarray(geo.dVoxel, dtype=np.float64)
    s = np.asarray(geo.sVoxel, dtype=np.float64)
    axes = [-s[k] / 2 + d[k] * (np.arange(n[k]) + 0.5) for k in range(3)]
    z, y, x = np.meshgrid(*axes, indexing="ij")
    img = np.zeros(z.shape)
    for (cx, cy, cz), sigma, value in blobs:
        img += value * np.exp(-((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2) / (2 * sigma**2))
    return img.astype(np.float32)


def exact_projections(vectors, n_detector, blobs):
    """Line integrals of the blobs from each source to each pixel centre the vectors define."""
    rows, columns = np.arange(n_detector[0]), np.arange(n_detector[1])
    out = np.zeros((len(vectors), n_detector[0], n_detector[1]))
    for i, vec in enumerate(vectors):
        source, centre, u, v = vec[0:3], vec[3:6], vec[6:9], vec[9:12]
        first = centre - u * (n_detector[1] - 1) / 2 - v * (n_detector[0] - 1) / 2
        pixels = first + rows[:, None, None] * v + columns[None, :, None] * u
        ray = pixels - source
        ray /= np.linalg.norm(ray, axis=-1, keepdims=True)
        for c, sigma, value in blobs:
            w = np.asarray(c) - source
            distance2 = w @ w - np.sum(ray * w, axis=-1) ** 2  # squared distance from the blob centre to the ray
            out[i] += value * sigma * np.sqrt(2 * np.pi) * np.exp(-distance2 / (2 * sigma**2))
    return out


@pytest.mark.gpu
def test_conversions_match_projector():
    import tigre

    # Blobs (centre x, y, z in mm, sigma in mm, peak value) placed off-centre, so a mirrored or swapped axis
    # changes the result. Smooth, so voxelising them costs little accuracy, and their line integrals are exact.
    blobs = [((10.0, -6.0, 4.0), 7.0, 1.0), ((-14.0, 12.0, -9.0), 5.0, 2.0), ((4.0, 16.0, 15.0), 4.0, 3.0)]
    geo = tigre.geometry(mode="cone", default=True, nVoxel=np.array([64, 64, 64]))
    geo.sVoxel = np.array([80.0, 80.0, 80.0])
    geo.dVoxel = geo.sVoxel / geo.nVoxel
    geo.nDetector = np.array([60, 72])
    geo.dDetector = np.array([1.3, 1.1])
    geo.sDetector = geo.nDetector * geo.dDetector
    img = phantom(geo, blobs)

    # TIGRE -> vectors: a random TIGRE geometry, with every per-view field set
    random_geo = random_tigre_geo(np.random.default_rng(7), 12)
    for name in ("DSO", "DSD", "offOrigin", "offDetector", "rotDetector", "COR"):
        setattr(geo, name, getattr(random_geo, name))
    cases = [(geo, random_geo.angles, from_TIGRE_to_vector(geo, random_geo.angles))]
    # vectors -> TIGRE: a static source array facing one tilted detector
    vectors = static_source_array_vectors(np.random.default_rng(3), 12)
    geo_static = from_vector_to_TIGRE(geo, vectors)
    cases.append((geo_static, geo_static.angles, vectors))

    for g, angles, vec in cases:
        proj = tigre.Ax(img, g, angles, projection_type="interpolated")
        exact = exact_projections(vec, g.nDetector, blobs)
        # Sampling the blobs on the voxel grid and the projector leave about 0.8%; a detector off by half a pixel
        # gives 4-5%, and a wrong sign or axis tens of percent or more.
        error = np.linalg.norm(proj - exact) / np.linalg.norm(exact)
        assert error < 0.015, error
