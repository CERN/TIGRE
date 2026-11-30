"""Optimised proton radiography: the TIGRE proton CT plugin."""

import numpy as np

from ._pct import _particle_projections


def _protons(name, value, n):
    """Return a C-contiguous float32 copy of a 2*N position/direction input."""
    arr = np.asarray(value)
    if arr.ndim == 2 and arr.shape[0] == 2:
        arr = arr.reshape(-1)  # row 0: x of every proton, row 1: y
    if arr.ndim != 1 or arr.size != 2 * n:
        raise ValueError(
            f"{name} must have shape (2, N) (x of every proton, then y) or be a vector of length 2*N, "
            f"with N = {n} protons (the length of Wepl); got shape {np.shape(value)}"
        )
    return np.ascontiguousarray(arr, dtype=np.float32)


def _geo_values(geo, name, n):
    if not hasattr(geo, name):
        raise ValueError(f"geo.{name} is missing")
    arr = np.asarray(getattr(geo, name), dtype=np.float64).reshape(-1)
    if arr.size != n:
        raise ValueError(f"geo.{name} must have {n} value(s); got {arr.size}")
    return arr


def pCTCubicSpline(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo):
    """Optimised proton radiography from single-proton data.

    Estimates each proton's path through the object with a cubic spline and bins its
    water-equivalent path length (WEPL) along it (Collins-Fekete et al., Phys. Med. Biol.
    61 (2016) 8232). Same function and arguments as MATLAB ``pCTCubicSpline``.

    Parameters
    ----------
    posIn, posOut : array_like, shape (2, N) or (2*N,)
        Entry and exit positions in mm: x of every proton, then y.
    dirIn, dirOut : array_like, shape (2, N) or (2*N,)
        Entry and exit directions (x and y, with the z component equal to 1).
    Wepl : array_like, shape (N,)
        WEPL of each proton, in mm.
    eIn : float
        Initial beam energy, in MeV.
    geo : object
        With ``dDetector`` (pixel size) and ``sDetector`` (size of the radiography), both
        in (y, x) order like other TIGRE detector fields in Python (MATLAB: [x; y]);
        ``DSO``, ``DSID`` (source to entry detector), ``DSD`` (source to exit detector);
        ``hull`` = [a, b, alpha, h] (h = 0: no hull); ``mode``, ``"parallel"`` or
        ``"cone"``. Lengths in mm.

    Returns
    -------
    numpy.ndarray, float32, shape (ny, nx)
        The radiography, indexed [y, x] (MATLAB: proj(y, x)). Pixels no proton crossed
        are NaN.
    """
    wepl = np.ascontiguousarray(np.asarray(Wepl).reshape(-1), dtype=np.float32)
    n = wepl.size
    if n == 0 or n > 2**30 - 1:
        raise ValueError("Wepl must have between 1 and 2^30-1 elements (one per proton)")
    pos_in = _protons("posIn", posIn, n)
    pos_out = _protons("posOut", posOut, n)
    dir_in = _protons("dirIn", dirIn, n)
    dir_out = _protons("dirOut", dirOut, n)
    e_in = np.asarray(eIn, dtype=np.float32).reshape(-1)
    if e_in.size != 1:
        raise ValueError("eIn must be a single number (the initial beam energy in MeV)")

    # geo detector fields are (y, x) in Python; the CUDA code takes (x, y).
    pix = _geo_values(geo, "dDetector", 2)[::-1].astype(np.float32)
    det = _geo_values(geo, "sDetector", 2)[::-1].astype(np.float32)
    hull = _geo_values(geo, "hull", 4).astype(np.float32)
    dsd = np.float32(_geo_values(geo, "DSD", 1)[0])
    dsid = np.float32(_geo_values(geo, "DSID", 1)[0])
    dso = np.float32(_geo_values(geo, "DSO", 1)[0])
    mode = getattr(geo, "mode", None)
    if mode not in ("parallel", "cone"):
        raise ValueError("geo.mode must be 'parallel' or 'cone'")
    with np.errstate(divide="ignore", invalid="ignore"):
        size = det / pix
    if np.any(pix <= 0) or not np.all(np.isfinite(size)) or np.any(size < 1):
        raise ValueError(
            "geo.sDetector and geo.dDetector must be positive, with sDetector >= dDetector"
        )
    size_x, size_y = int(size[0]), int(size[1])

    if hull[3] == 0:
        print(
            "Info: Calculation of optimized proton radiographies will be performed without object hull!"
        )
    if hull[2] > 6.28318530717958648:
        print(
            "Info: Hull rotation angle exceeds 2 Pi. Please check the input! Continuing with calculation..."
        )

    out = _particle_projections(
        pos_in,
        pos_out,
        dir_in,
        dir_out,
        wepl,
        size_x,
        size_y,
        np.ascontiguousarray(pix),
        float(dsid - dso),
        float(dsd - dso),
        float(-dso),
        float(e_in[0]),
        np.ascontiguousarray(hull),
        mode == "cone",
    )
    # Pixel (iy, ix) is at iy + ix*size_y: a (size_x, size_y) C array, transposed to [y, x].
    return np.ascontiguousarray(out.reshape(size_x, size_y).T)
