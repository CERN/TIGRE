"""Proton CT plugin (built with TIGRE_PLUGINS=pct): 100 straight protons through
the centres of a 4x4 optimised radiography, no hull. Each pixel is the mean WEPL
of its protons, so pixel [iy, ix] must be 10+ix+4*iy, as in MATLAB's
test_pCT_plugin.m. Fewer than 256 protons used to fail to launch the kernel.
Skipped when the plugin is not built or there is no GPU.
"""

import types

import numpy as np
import pytest

pytestmark = pytest.mark.gpu
try:
    import tigre.plugins.pct as pct
except ImportError as err:  # not built (TIGRE_PLUGINS=pct): pytest >= 9's importorskip
    # skips only ModuleNotFoundError, and the plugin raises a plain ImportError.
    pytest.skip(str(err), allow_module_level=True)


def test_straight_protons_give_mean_wepl_per_pixel():
    geo = types.SimpleNamespace(
        dDetector=np.array([0.5, 0.5]),  # (y, x)
        sDetector=np.array([2.0, 2.0]),
        DSID=245.0,
        DSO=300.0,
        DSD=355.0,
        hull=np.zeros(4),
        mode="parallel",
    )
    k = np.arange(100)
    ix = (k % 16) % 4
    iy = (k % 16) // 4
    pos = np.stack([(ix + 0.5 - 2) * 0.5, (iy + 0.5 - 2) * 0.5])  # row 0: x, row 1: y
    direction = np.zeros((2, 100))  # straight along z
    proj = pct.pCTCubicSpline(pos, pos, direction, direction, 10 + ix + 4 * iy, 100, geo)

    expected = 10 + np.arange(4)[None, :] + 4 * np.arange(4)[:, None]
    assert proj.shape == (4, 4)
    np.testing.assert_allclose(proj, expected, atol=1e-4)
