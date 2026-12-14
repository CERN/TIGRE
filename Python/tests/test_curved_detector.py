import math
import sys
import types
import unittest.mock

# Without the compiled CUDA modules, `import tigre` fails; mock them so this
# NumPy-only test still runs.
try:
    import tigre  # noqa: F401
except ImportError:
    for _name in [m for m in sys.modules if m == "tigre" or m.startswith("tigre.")]:
        del sys.modules[_name]
    for _ext in ("_Ax", "_Atb", "_gpuUtils", "_tv_proximal", "_minTV", "_minPICCS", "_AwminTV",
                 "_RandomNumberGenerator"):
        sys.modules["tigre.utilities.cuda_interface." + _ext] = unittest.mock.MagicMock()

import numpy as np
import pytest

from tigre.utilities.curved_detector import flatten_detector


def test_flatten_detector_follows_the_rays():
    """Each flat pixel gets the value of the curved detector where its ray hits it: fan angle
    atan(u/DSD) and height v*cos(fan angle). The curved data are linear in both pixel indices,
    so bilinear interpolation must be exact; this catches a half-pixel shift and rows that are
    not rescaled with the fan angle."""
    DSD, arc, nu, nv, dv = 1000.0, math.radians(50), 101, 40, 1.5
    pixel_angle = arc / nu
    fan = (np.arange(nu) + 0.5 - nu / 2) * pixel_angle
    height = (np.arange(nv) + 0.5 - nv / 2) * dv
    curved = (height[:, None] + 100 * fan[None, :]).astype(np.float32)
    proj = np.stack([curved, 2 * curved])
    geo = types.SimpleNamespace(DSD=DSD, sDetector=np.array([nv * dv, arc]),
                                dDetector=np.array([dv, 0.0]), offDetector=np.array([0.0, 0.0]))

    flat = flatten_detector(proj, geo, oversample=2)

    nflat = flat.shape[2]
    assert np.array_equal(geo.nDetector, [nv, nflat])
    assert geo.dDetector[0] == dv
    assert geo.dDetector[1] == pytest.approx(DSD * math.tan(pixel_angle / 2))
    assert nflat * geo.dDetector[1] <= 2 * DSD * math.tan(arc / 2)
    u = (np.arange(nflat) + 0.5 - nflat / 2) * geo.dDetector[1]
    v = (np.arange(nv) + 0.5 - nv / 2) * dv
    g = np.arctan2(u, DSD)
    inside = np.abs(g) <= fan[-1]  # the last half pixel at each edge is clamped
    expected = v[:, None] * np.cos(g)[None, :] + 100 * g[None, :]
    np.testing.assert_allclose(flat[0][:, inside], expected[:, inside], atol=1e-4)
    np.testing.assert_allclose(flat[1], 2 * flat[0], atol=1e-4)

    with pytest.raises(ValueError):
        flatten_detector(proj, types.SimpleNamespace(DSD=DSD, sDetector=np.array([60.0, 300.0]),
                                                     dDetector=np.array([dv, 1.0])))
