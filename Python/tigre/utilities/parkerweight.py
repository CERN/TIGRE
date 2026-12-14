from __future__ import division
from __future__ import print_function

import warnings

import numpy as np

# Wesarg, Stefan, Matthias Ebert, and Thomas Bortfeld. 
# "Parker weights revisited." Medical physics 29.3 (2002): 372-378.

# @article{wesarg2002parker,
#   title={Parker weights revisited},
#   author={Wesarg, Stefan and Ebert, Matthias and Bortfeld, Thomas},
#   journal={Medical physics},
#   volume={29},
#   number={3},
#   pages={372--378},
#   year={2002},
#   publisher={American Association of Physicists in Medicine}
# }


def parkerweight(proj, geo, angles, q):
    """Multiply projections by Parker short-scan redundancy weights, in place.

    proj has shape (nangles, V, U); the fan of a circular scan runs along U.
    q is the smoothing parameter of Wesarg et al. (q=1 gives Parker's weights).
    Each projection's fan angles take its own offDetector, COR, DSD and DSO.
    Follows MATLAB's ParkerWeight.m.
    """
    angles = np.asarray(angles, dtype=float)
    if angles.ndim > 1:
        angles = angles[:, 0]
    n = angles.size
    start = -geo.sDetector[1] / 2 + geo.dDetector[1] / 2
    step = geo.dDetector[1]
    us = start + step * np.arange(int(geo.nDetector[1]))
    dsd = np.broadcast_to(np.ravel(np.asarray(geo.DSD, dtype=float)), (n,))
    dso = np.broadcast_to(np.ravel(np.asarray(geo.DSO, dtype=float)), (n,))
    off = np.broadcast_to(np.asarray(getattr(geo, "offDetector", np.zeros(2)), dtype=float)[..., 1], (n,))
    cor = np.broadcast_to(np.ravel(np.asarray(getattr(geo, "COR", 0.0), dtype=float)), (n,))
    shifted = np.any(off != 0) or np.any(cor != 0) or np.any(dsd != dsd[0])
    if not shifted:
        alpha = np.arctan(us / np.mean(geo.DSD))
        alphas = np.broadcast_to(alpha, (n, us.size))
    else:
        # fan angle of each column of each projection, from the ray through the rotation axis: offDetector
        # moves the detector, COR moves the source and the detector (that ray then meets the detector at
        # -COR * DSD / DSO from the point closest to the source)
        alphas = np.arctan((us[np.newaxis, :] + off[:, np.newaxis]) / dsd[:, np.newaxis]) \
            + np.arctan(cor / dso)[:, np.newaxis]
    if angles[-1] >= angles[0]:
        # for increasing angles, flip alpha left-right (as MATLAB does). The direction is that of the
        # whole scan: a real gantry can step back by a few thousandths of a degree where it stops
        alphas = -alphas
    # half the fan angle
    delta = abs(alphas[0, 0] - alphas[0, -1]) / 2 if not shifted else np.abs(alphas).max()
    totangles = abs(angles[0] - angles[-1])

    if totangles >= 2 * np.pi:
        warnings.warn(
            "Computing Parker weights for scanning angle equal or bigger than 2*pi "
            "Consider disabling Parker weights."
        )
    if totangles < np.pi + 2 * delta:
        warnings.warn(
            f"The scan covers {np.degrees(totangles):.1f} degrees, less than 180 degrees plus "
            f"the fan angle ({np.degrees(np.pi + 2 * delta):.1f} degrees): rays near the edges "
            "of the fan have no opposite ray. Parker weights are still applied; expect errors "
            "near the edge of the field of view."
        )
    epsilon = max(totangles - (np.pi + 2 * delta), 0)

    for ii in range(proj.shape[0]):
        beta = abs(angles[ii] - angles[0])
        # at the edge column of a scan of exactly pi + fan angle, b is 0: the 0/0
        # gives NaN, which s_function maps to 0, as in MATLAB
        with np.errstate(divide="ignore", invalid="ignore"):
            w = _weights(beta, alphas[ii], delta, epsilon, q)
        # w varies along U, the last axis
        proj[ii] *= w[np.newaxis, :].astype(proj.dtype)

    return proj


def _weights(beta, alpha, delta, epsilon, q):
    return 0.5 * (
            s_function(beta / b_subf(alpha, delta, epsilon, q) - 0.5)
            + s_function(
                (beta - 2 * delta + 2 * alpha - epsilon) / b_subf(alpha, delta, epsilon, q) + 0.5
            )
            - s_function((beta - np.pi + 2 * alpha) / b_subf(-alpha, delta, epsilon, q) - 0.5)
            - s_function(
                (beta - np.pi - 2 * delta - epsilon) / b_subf(-alpha, delta, epsilon, q) + 0.5
            )
        )


def s_function(abeta):
    w = np.zeros(abeta.shape)
    w[abeta <= -0.5] = 0
    w[abs(abeta) < 0.5] = 0.5 * (1 + np.sin(np.pi * abeta[abs(abeta) < 0.5]))
    w[abeta >= 0.5] = 1
    return w


# b_function = B
def b_function(alpha, delta, epsilon):
    return 2 * delta - 2 * alpha + epsilon


# b_subf = b
def b_subf(alpha, delta, epsilon, q):
    return q * b_function(alpha, delta, epsilon)
