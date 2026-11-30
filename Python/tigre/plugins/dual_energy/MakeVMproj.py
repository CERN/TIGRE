import warnings

import numpy as np
from scipy.interpolate import CubicSpline

from ._data import load_data


def MakeVMproj(material1_proj, material2_proj, energy, material1=None, material2=None):
    """Virtual monoenergetic (VM) projections from basis material thickness projections.

    ``VM_proj = mu1(energy) * material1_proj + mu2(energy) * material2_proj``, with the
    attenuation coefficients mu from ``Common/data/NIST_material_attenuation.json``,
    interpolated with a cubic spline (as MATLAB's ``spline``). Reconstruct ``VM_proj`` with any
    TIGRE algorithm to get a VM image.

    Method: Keeler A. et al., Technical note: TIGRE-DE for the creation of virtual
    monoenergetic images from dual-energy cone-beam CT, Med Phys 2024,
    https://doi.org/10.1002/mp.17002.

    Args:
        material1_proj, material2_proj: thickness projections from :func:`DeDecompose`.
        energy (float): energy in keV.
        material1 (str): default ``"Al"``.
        material2 (str): default ``"PMMA"``.

    Returns:
        The VM projections, the same shape as ``material1_proj``.
    """
    if material1 is None:
        warnings.warn("Assuming Al for material1")
        material1 = "Al"
    if material2 is None:
        warnings.warn("Assuming PMMA for material2")
        material2 = "PMMA"
    nist = load_data("NIST_material_attenuation.json")
    for material in (material1, material2):
        if material not in nist:
            raise ValueError(
                f"{material} is not (yet) a supported material in the NIST data. "
                f"Supported materials: {', '.join(nist)}"
            )
    if not np.isscalar(energy) or isinstance(energy, (str, bool)):
        raise ValueError("energy must be a number (keV).")
    e1, e2 = nist[material1]["energy"], nist[material2]["energy"]
    if energy < max(min(e1), min(e2)) or energy > min(max(e1), max(e2)):
        warnings.warn("Requested energy is outside of expected range.  Results may be unreliable.")

    # attenuation coefficients of the basis materials at the selected energy
    mu1 = float(_spline(e1, nist[material1]["mu"], energy))
    mu2 = float(_spline(e2, nist[material2]["mu"], energy))
    return mu1 * np.asarray(material1_proj) + mu2 * np.asarray(material2_proj)


def _spline(x, y, xi):
    order = np.argsort(x)  # MATLAB's spline sorts x too
    return CubicSpline(np.asarray(x, dtype=float)[order], np.asarray(y, dtype=float)[order])(xi)
