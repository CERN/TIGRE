"""The geometry helpers in tigre.utilities.common_geometry build the scans they describe.

Each test reads the source and detector of every view back with from_TIGRE_to_vector (checked against the projector
in test_vector_geometry.py) and compares them with what the helper's documentation promises.
"""
import numpy as np

import tigre
from tigre.utilities.common_geometry import (
    ArbitrarySourceDetectorFixedObject,
    ArbitrarySourceDetMoveGeo,
    rotation_from_vecs,
    staticDetLinearSourceGeo,
)
from tigre.utilities.vector_geometry import from_TIGRE_to_vector, rz


def small_geo():
    geo = tigre.geometry(mode="cone", default=True, nVoxel=np.array([32, 32, 32]))
    geo.DSO, geo.DSD = 300.0, 500.0
    return geo


def test_linear_source_fixed_detector():
    geo = small_geo()  # the default geometry's rotDetector is an integer array
    s = np.linspace(-120, 120, 9)
    out = staticDetLinearSourceGeo(geo, s, s_rot=20, rot=30)
    vec = from_TIGRE_to_vector(out, out.angles)
    central = from_TIGRE_to_vector(geo, np.zeros((1, 3)))[0]
    r = rz(np.radians(30))
    source = central[0:3] + np.stack([s * np.sin(np.radians(20)), s * np.cos(np.radians(20)), 0 * s], 1)
    np.testing.assert_allclose(vec[:, 0:3], source @ r.T, atol=1e-9)
    for k in (3, 6, 9):
        np.testing.assert_allclose(vec[:, k:k + 3], np.tile(r @ central[k:k + 3], (9, 1)), atol=1e-9)


def test_arbitrary_sources_around_object():
    a = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    src = np.stack([300 * np.cos(a), 300 * np.sin(a), np.linspace(-30, 30, 8)], 1)
    det = -src * (200 / 300)
    geo = small_geo()
    geo.offOrigin = np.array([2.0, -3.0, 4.0])  # (z, y, x)
    out = ArbitrarySourceDetMoveGeo(geo, src, d_pos=det)
    vec = from_TIGRE_to_vector(out, out.angles)
    np.testing.assert_allclose(vec[:, 0:3], src - geo.offOrigin[::-1], atol=1e-9)
    np.testing.assert_allclose(vec[:, 3:6], det - geo.offOrigin[::-1], atol=1e-9)
    normal = np.cross(vec[:, 6:9], vec[:, 9:12])
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    np.testing.assert_allclose(normal, -det / np.linalg.norm(det, axis=1, keepdims=True), atol=1e-9)
    np.testing.assert_allclose(vec[:, 8], 0, atol=1e-9)  # detector rows stay horizontal


def test_arbitrary_detector_rotation_is_rotDetector():
    d_rot = np.array([[4.0, -6.0, 10.0]])
    out = ArbitrarySourceDetMoveGeo(small_geo(), np.array([[300.0, 0, 0]]), d_rot=d_rot)
    expected = small_geo()
    expected.rotDetector = np.radians(d_rot[0])
    np.testing.assert_allclose(
        from_TIGRE_to_vector(out, out.angles), from_TIGRE_to_vector(expected, np.zeros((1, 3))), atol=1e-9
    )


def test_fixed_object_reproduces_vectors():
    geo = small_geo()
    geo.offDetector = np.array([4.0, -6.0])
    geo.rotDetector = np.array([0.05, -0.1, 0.2])
    angles = np.array([np.pi, 0.0, 1.0, 2.5, 4.0])  # pi: the source on the -x axis
    vec = from_TIGRE_to_vector(geo, angles)
    out = ArbitrarySourceDetectorFixedObject(
        small_geo(), vec[:, 0:3], vec[:, 3:6], vec[:, 6:9], vec[:, 9:12], use_center_correction=False
    )
    np.testing.assert_allclose(from_TIGRE_to_vector(out, out.angles), vec, atol=1e-8)


def test_rotation_from_opposite_vectors():
    v = np.array([0.3, -0.4, 0.5])
    r = rotation_from_vecs(v, -v)
    np.testing.assert_allclose(r @ r.T, np.eye(3), atol=1e-12)
    assert np.isclose(np.linalg.det(r), 1.0)
    np.testing.assert_allclose(r @ v, -v, atol=1e-12)
