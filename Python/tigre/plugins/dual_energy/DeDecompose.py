import warnings

import numpy as np

from ._data import load_data


def DeDecompose(
    proj_l,
    angles_l,
    proj_h,
    angles_h,
    scanner=None,
    kVl=80,
    kVh=140,
    material1=None,
    material2=None,
    interpolation="nearest",
    tolerance=None,
):
    """Map CBCT projections taken at two kV settings to equivalent thicknesses of two materials.

    For each high-kV projection, the low-kV projection at the same angle is found (see
    ``interpolation``), and every pixel pair (L, H) is mapped to two thicknesses with
    third-degree transfer functions whose coefficients come from the scanner's calibration
    (``Common/data/dual_energy_calibrations.json``). Other scanners, kV pairs or basis
    materials need calibration data added there.

    Method: Keeler A. et al., Technical note: TIGRE-DE for the creation of virtual
    monoenergetic images from dual-energy cone-beam CT, Med Phys 2024,
    https://doi.org/10.1002/mp.17002 (BibTeX: entry ``TIGRE-DE`` in
    ``tigre/utilities/TIGRE.bib``).

    Args:
        proj_l, angles_l: projections ``(angle, v, u)`` and angles (radians) of the low-kV scan.
        proj_h, angles_h: the same for the high-kV scan. Both scans must have the same
            detector size.
        scanner (str): calibration to use. Default ``"VarianTrueBeam"``, with a warning:
            results are only quantitative with your own scanner's calibration.
        kVl, kVh (float): kV of the low- and high-kV scans. Default 80 and 140.
        material1 (str): default ``"Al"``.
        material2 (str): default ``"PMMA"``.
        interpolation (str): how to get the low-kV projection at a high-kV angle:
            ``"nearest"`` (default) the low-kV projection with the closest angle;
            ``"linear"`` linear interpolation between the low-kV projections either side;
            ``"skip"`` like ``"nearest"``, but high-kV projections with no low-kV projection
            within ``tolerance`` are skipped.
        tolerance (float): for ``"skip"``, the largest angle difference in radians.
            Default: half the low-kV angular step.

    Returns:
        tuple: ``(material1_proj, material2_proj, angles)``: the thicknesses of material1 and
        material2, ``(angle, v, u)``, at ``angles`` (the high-kV angles, minus any skipped).
    """
    proj_l = np.asarray(proj_l)
    proj_h = np.asarray(proj_h)
    angles_l = np.asarray(angles_l, dtype=np.float64).ravel()
    angles_h = np.asarray(angles_h).ravel()

    interpolation = str(interpolation).lower()
    if interpolation not in ("nearest", "linear", "skip"):
        raise ValueError("interpolation must be 'nearest', 'linear' or 'skip'.")
    if tolerance is not None and not (np.isscalar(tolerance) and tolerance >= 0):
        raise ValueError("tolerance must be a non-negative number (radians).")
    if scanner is None:
        warnings.warn(
            "You have not given a scanner for DE calibration. Dual Energy Calibration is strictly "
            "dependant on scanner calibration, so do not use the results here for quantitative "
            "analysis. Assuming VarianTrueBeam"
        )
        scanner = "VarianTrueBeam"
    if material1 is None:
        warnings.warn("Assuming Al for material1")
        material1 = "Al"
    if material2 is None:
        warnings.warn("Assuming PMMA for material2")
        material2 = "PMMA"

    calibration_data = load_data("dual_energy_calibrations.json")
    if scanner not in calibration_data:
        raise ValueError(
            f"Scanner {scanner} has no calibration data. "
            f"Scanners with calibration data: {', '.join(calibration_data)}"
        )
    scanner_data = calibration_data[scanner]
    kVl, kVh = round(kVl), round(kVh)
    pair = f"V_{kVl}_{kVh}"
    if pair not in scanner_data:
        raise ValueError(
            f"No calibration for {kVl} and {kVh} kV for scanner {scanner}. "
            f"Calibrated kV pairs: {', '.join(k.replace('V_', '') for k in scanner_data)}"
        )
    pair_data = scanner_data[pair]
    for material in (material1, material2):
        if material not in pair_data:
            raise ValueError(
                f"{material} is not (yet) a supported material for scanner {scanner} at {kVl} and "
                f"{kVh} kV. Supported materials: {', '.join(pair_data)}"
            )
    c = [float(x) for x in pair_data[material1]]
    d = [float(x) for x in pair_data[material2]]

    if proj_l.ndim != 3 or proj_h.ndim != 3 or proj_l.shape[1:] != proj_h.shape[1:]:
        raise ValueError(
            "High- and low-kV projections must be (angle, v, u) with the same detector size "
            f"(got {proj_h.shape} and {proj_l.shape})."
        )
    if angles_h.size != proj_h.shape[0] or angles_l.size != proj_l.shape[0]:
        raise ValueError("There must be one angle per projection in each scan.")
    if tolerance is None:
        tolerance = _angular_step(angles_l) / 2

    material1_proj = np.zeros_like(proj_h)
    material2_proj = np.zeros_like(proj_h)
    angles_out = np.zeros_like(angles_h)
    kept = 0
    for k in range(proj_h.shape[0]):
        L = _proj_interp(proj_l, angles_l, angles_h[k], interpolation, tolerance)
        if L is None:
            print(f"No low-kV projection within {tolerance:g} rad of high-kV projection {k}. Skipping.")
            continue
        H = proj_h[k]
        # map each pixel pair (L, H) to equivalent thicknesses
        material1_proj[kept] = _transfer(c, L, H)
        material2_proj[kept] = _transfer(d, L, H)
        angles_out[kept] = angles_h[k]
        kept += 1
    return material1_proj[:kept], material2_proj[:kept], angles_out[:kept]


def _transfer(c, L, H):
    return (
        c[0] * L + c[1] * H + c[2] * L**2 + c[3] * L * H + c[4] * H**2
        + c[5] * L**3 + c[6] * H * L**2 + c[7] * L * H**2 + c[8] * H**3
    )


def _angular_step(angles):
    a = np.sort(np.mod(angles, 2 * np.pi))
    if a.size < 2:
        return 2 * np.pi
    return float(np.median(np.diff(a)))


def _proj_interp(proj_in, angles_in, target_angle, model, tolerance):
    """Low-kV projection at target_angle (None if 'skip' finds none within tolerance).

    Angles are compared modulo 2*pi, so 0 and 2*pi are the same angle.
    """
    # signed angle differences, wrapped to [-pi, pi)
    delta = np.mod(angles_in - target_angle + np.pi, 2 * np.pi) - np.pi
    idx = int(np.argmin(np.abs(delta)))
    dmin = abs(delta[idx])
    if model == "skip" and dmin > tolerance:
        return None
    if model != "linear" or dmin == 0:
        return proj_in[idx]
    other = np.flatnonzero(np.sign(delta) == -np.sign(delta[idx]))
    if other.size == 0:
        return proj_in[idx]
    j = other[np.argmin(np.abs(delta[other]))]
    dother = abs(delta[j])
    if angles_in.size > 1 and dmin + dother <= 2 * _angular_step(angles_in):
        w = dmin / (dmin + dother)  # weight of the projection on the other side
        return (1 - w) * proj_in[idx] + w * proj_in[j]
    return proj_in[idx]
