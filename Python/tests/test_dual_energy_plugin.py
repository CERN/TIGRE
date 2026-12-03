"""Dual-energy plugin (tigre.plugins.dual_energy) on tiny synthetic data, CPU only. Same
numbers as MATLAB's test_DualEnergy_plugin.m:
- DeDecompose maps each pixel pair (L, H) with the calibration polynomial, matches low-kV
  projections by angle ('nearest', 'linear', 'skip') and uses the kV pair it is given.
- MakeVMproj at 100 keV, a tabulated energy, gives exactly the NIST values.
"""


import numpy as np
from tigre.plugins.dual_energy import DeDecompose, MakeVMproj
from tigre.plugins.dual_energy._data import load_data

ARGS = {"scanner": "VarianTrueBeam", "material1": "Al", "material2": "PMMA"}


def poly(c, L, H):
    return (c[0] * L + c[1] * H + c[2] * L**2 + c[3] * L * H + c[4] * H**2
            + c[5] * L**3 + c[6] * H * L**2 + c[7] * L * H**2 + c[8] * H**3)


def test_dual_energy_plugin():
    cal = load_data("dual_energy_calibrations.json")
    # (angle, v, u); MATLAB's L(:,:,k) is L[k] here
    L = np.array([[[0.1, 0.2], [0.3, 0.4]], [[0.5, 0.6], [0.7, 0.8]], [[0.9, 1.0], [1.1, 1.2]]])
    H = 0.6 * L + 0.05
    angles_l = np.array([0.02, 1.02, 2.02])
    angles_h = np.array([0.0, 1.0, 2.0])

    # nearest, 80/140 kV (default)
    m1, m2, ang = DeDecompose(L, angles_l, H, angles_h, **ARGS)
    c, d = cal["VarianTrueBeam"]["V_80_140"]["Al"], cal["VarianTrueBeam"]["V_80_140"]["PMMA"]
    np.testing.assert_array_equal(ang, angles_h)
    np.testing.assert_allclose(m1, poly(c, L, H), rtol=0, atol=1e-12)
    np.testing.assert_allclose(m2, poly(d, L, H), rtol=0, atol=1e-12)

    # the kV pair given is used
    m1_90, _, _ = DeDecompose(L, angles_l, H, angles_h, kVl=90, kVh=140, **ARGS)
    np.testing.assert_allclose(m1_90[0], poly(cal["VarianTrueBeam"]["V_90_140"]["Al"], L[0], H[0]), rtol=0, atol=1e-12)

    # linear: halfway between two low-kV projections
    m1_lin, _, _ = DeDecompose(L, [0, 1, 2], H[:1], [0.5], interpolation="linear", **ARGS)
    np.testing.assert_allclose(m1_lin[0], poly(c, (L[0] + L[1]) / 2, H[0]), rtol=0, atol=1e-12)

    # skip: nothing within 0.01 rad, everything within 0.05 rad
    m1_skip, _, ang_skip = DeDecompose(L, angles_l, H, angles_h, interpolation="skip", tolerance=0.01, **ARGS)
    assert m1_skip.shape[0] == 0 and ang_skip.size == 0
    _, _, ang_skip = DeDecompose(L, angles_l, H, angles_h, interpolation="skip", tolerance=0.05, **ARGS)
    np.testing.assert_array_equal(ang_skip, angles_h)

    # virtual monoenergetic projection at a tabulated energy
    vm = MakeVMproj(m1, m2, 100, material1="Al", material2="PMMA")
    np.testing.assert_allclose(vm, 0.046 * m1 + 0.0194 * m2, rtol=0, atol=1e-9)
