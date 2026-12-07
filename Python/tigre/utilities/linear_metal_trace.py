"""Bounded linear interpolation of a user-supplied CT metal trace."""

import numpy as np


def linear_metal_trace(proj, trace):
    """Replace bracketed metal-trace values along each detector row.

    Parameters
    ----------
    proj : array_like
        Real float32 or float64 log projections, shape (angle, v, u) or
        (v, u) for one view. Unmasked values must be finite.
    trace : array_like
        Boolean array on the same grid; True marks an unreliable sample.

    Returns
    -------
    corrected : numpy.ndarray
        A copy with linear interpolation across each interior trace.
        Edge gaps and rows without valid samples on both sides are unchanged.
    filled : numpy.ndarray
        Boolean array marking exactly the replaced samples. The remaining
        unreliable samples are ``trace & ~filled``.

    Notes
    -----
    This is the projection interpolation step of LI-MAR (Kalender et al.,
    Radiology 164 (1987), doi:10.1148/radiology.164.2.3602406), not a full
    artifact-reduction pipeline. Rows and views are independent. Samples
    must be equally spaced along u; no extrapolation is performed.
    """
    proj, trace = np.asarray(proj), np.asarray(trace)
    if proj.ndim not in (2, 3) or proj.size == 0 or proj.dtype.kind != "f" or (
        proj.dtype.itemsize not in (4, 8)
    ):
        raise ValueError("proj must be a nonempty float32 or float64 2-D or 3-D array")
    if trace.shape != proj.shape or trace.dtype != bool:
        raise ValueError("trace must be a Boolean array with the same shape as proj")

    # C-order makes every detector row contiguous, including for sliced views.
    corrected = np.array(proj, order="C", copy=True)
    filled = np.zeros(proj.shape, dtype=bool)
    width = proj.shape[-1]
    masks = trace.reshape(-1, width)
    for row, bad, done in zip(corrected.reshape(-1, width), masks, filled.reshape(-1, width)):
        if not np.all(np.isfinite(row) | bad):
            raise ValueError("unmasked projection samples must be finite")
        if not np.any(bad):
            continue
        boundaries = np.flatnonzero(np.diff(np.r_[False, bad, False]))
        for start, stop in boundaries.reshape(-1, 2):
            # Use only original measured endpoints, never a previously filled value.
            if start == 0 or stop == width:
                continue
            t = np.arange(1, stop - start + 1, dtype=np.float64) / (stop - start + 1)
            row[start:stop] = (1 - t) * np.float64(row[start - 1]) + t * np.float64(row[stop])
            done[start:stop] = True
    return corrected, filled
