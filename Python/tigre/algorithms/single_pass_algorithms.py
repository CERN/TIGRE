from __future__ import absolute_import
from __future__ import division
from __future__ import print_function

import copy

import numpy as np
from tigre.utilities.Atb import Atb
from tigre.utilities.filtering import filtering


def is_short_scan(angles):
    """True when the projection angles do not cover a full circle.

    Same test as MATLAB's FDK.m uses to decide Parker weighting: the arc
    ``max - min`` of the in-plane angle (first Euler column for (n, 3) input)
    is shorter than ``2*pi`` by more than 1.5 angular steps, so a full circle
    sampled with ``endpoint=False`` (arc = 2*pi - one step) is NOT short.
    """
    a = np.asarray(angles, dtype=float)
    if a.ndim > 1:
        a = a[:, 0]
    if a.size < 2:
        return True
    step = float(np.max(np.abs(np.diff(a))))
    return float(np.max(a) - np.min(a)) < 2 * np.pi - 1.5 * step


def FDK(proj, geo, angles, **kwargs):
    """FDK: filtered backprojection for cone-beam CT.

    The Feldkamp-Davis-Kress algorithm. One pass, so it is fast, and usually
    the best choice for well-sampled circular scans. Available as
    ``tigre.algorithms.fdk``.

    Parameters
    ----------
    proj : numpy.ndarray
        Projections (line integrals), float32, shape ``(len(angles), *geo.nDetector)``.
    geo : tigre.utilities.geometry.Geometry
        The scanner geometry (cone beam).
    angles : numpy.ndarray
        Projection angles in radians, shape ``(N,)``. FDK assumes a circular
        trajectory, so do not use it with arbitrary rotation axes.

    Returns
    -------
    numpy.ndarray
        The reconstruction, float32, shape ``geo.nVoxel``.

    Other Parameters
    ----------------
    filter : {"ram_lak", "shepp_logan", "cosine", "hamming", "hann"}, optional
        Filter applied to the projections. Default ``"ram_lak"``. Smoother
        filters reduce noise at the cost of resolution.
    parker : bool or float, optional
        Parker weights for short scans, so that rays measured twice are not
        counted twice. Default: on when the scan is circular and covers less
        than a full circle (the same rule as MATLAB). A number sets the
        smoothing parameter q of Wesarg et al. (True means q=1).
    truncation : {"reflect", "cylinder", "edge"} or None, optional
        Truncation correction, for objects wider than the detector: before the
        ramp filter, each detector row is continued past both edges instead of
        padded with zeros, which would give a bright ring at the edge of the
        field of view. ``"reflect"`` (the default): Ohnesorge et al. 2000
        (doi:10.1118/1.598855), as in their paper: on edges that are truncated (above about 5 mm of
        water), the row reflected through its edge value (2*edge minus the
        values inside), with a cos**0.75 taper, over at most
        ``truncation_width``. ``"cylinder"``: the projection of a cylinder of
        attenuation ``truncation_mu`` matching the row's value and slope at the
        edge (Hsieh et al. 2004, doi:10.1118/1.1776673). ``"edge"``: the edge value, fading to zero;
        it continues heavily truncated rows too far, which darkens the image.
        None turns it off (plain FDK). When
        the object fits on the detector, the rows end near zero and so does the
        extension.
    truncation_width : float, optional
        How far the rows are continued at most, as a fraction of the detector
        width. Default 0.35. (Ohnesorge et al. used about 1/15, which leaves
        heavily truncated scans, such as small-field CBCT, too bright.)
    truncation_mu : float, optional
        Attenuation of the ``"cylinder"`` model, in the inverse of the
        geometry's length unit. Default 0.02 (water, per mm, at about 70 keV).
        Too large a value corrects too little (the ring partly comes back); too
        small a value corrects a little too much. Change it for objects that are
        not mostly water, or geometries not in mm.
    dowang : bool, optional
        Wang weights for a detector shifted with ``geo.offDetector`` (half-fan
        scans), each projection with its own offset. Default True; skipped on
        short scans and when the detector is centred on the rotation axis.
    workers : int, optional
        CPU threads used to filter the projections. Default: chosen automatically.
    verbose : bool, optional
        Print progress. Default False.
    gpuids : tigre.utilities.gpu.GpuIds, optional
        GPUs to use. Default: all available.

    See Also
    --------
    fbp : the parallel-beam version.

    Examples
    --------
    >>> import numpy as np
    >>> import tigre
    >>> import tigre.algorithms as algs
    >>> from tigre.utilities import sample_loader
    >>> geo = tigre.geometry_default(high_resolution=False)
    >>> angles = np.linspace(0, 2 * np.pi, 100, endpoint=False)
    >>> proj = tigre.Ax(sample_loader.load_head_phantom(geo.nVoxel), geo, angles)
    >>> img = algs.fdk(proj, geo, angles, filter="hann")
    """
    verbose = kwargs["verbose"] if "verbose" in kwargs else False
    workers = kwargs.get("workers")

    gpuids = kwargs["gpuids"] if "gpuids" in kwargs else None
    dowang = kwargs["dowang"] if "dowang" in kwargs else True
    truncation = kwargs["truncation"] if "truncation" in kwargs else "reflect"
    truncation_width = kwargs["truncation_width"] if "truncation_width" in kwargs else 0.35
    truncation_mu = kwargs["truncation_mu"] if "truncation_mu" in kwargs else 0.02
    parker = kwargs.get("parker")
    if parker is None:
        # Same default as MATLAB's FDK: Parker weights for short circular scans
        a = np.asarray(angles)
        circular = a.ndim == 1 or not np.any(a[:, 1:])
        parker = circular and is_short_scan(angles)

    geo = copy.deepcopy(geo)
    geo.check_geo(angles)  # from here on DSD, DSO, COR, offDetector are given per projection
    geo.checknans()
    geo.filter = kwargs["filter"] if "filter" in kwargs else None

    # Wang's displaced-detector weights assume a FULL circle: they ramp one
    # side of the detector down and rely on the opposing (beta + pi) views to
    # bring the coverage back to uniform. On a short scan those views do not
    # exist, so the ramp survives into the image as a one-sided "teardrop"
    # shading - and ANY non-zero detector offset (a sub-pixel calibration value
    # is enough) switches the weights on. Skip them on short scans.
    if dowang and not np.any(_axis_offset(geo)):
        dowang = False
    if dowang and is_short_scan(angles):
        if verbose:
            print("FDK: short scan - Wang detector-offset weights not applied "
                  "(they assume a full 360-degree circle)")
        dowang = False

    if dowang:
        if verbose:
            print("FDK: applying detector offset weights")
        proj, geo = _wang_weights(proj, geo)

    # cosine weights. When every projection has the same, the filtering applies them while it copies each
    # block into its FFT buffer (no pass of their own over all the data)
    proj_filt = np.empty(proj.shape, dtype=np.float32)
    if _same_for_all(geo.DSD) and _same_for_all(geo.offDetector):
        weights = _cosine_weights(geo, 0)
    else:
        for i in range(proj.shape[0]):
            np.multiply(proj[i], _cosine_weights(geo, i), out=proj_filt[i], casting="same_kind")
        proj, weights = proj_filt, None
    proj_filt = filtering(proj, geo, angles, parker=parker, verbose=verbose, workers=workers, weights=weights,
                          out=proj_filt if weights is not None else None, truncation=truncation,
                          truncation_width=truncation_width, truncation_mu=truncation_mu)

    return Atb(proj_filt, geo, geo.angles, "FDK", gpuids=gpuids)


def _same_for_all(values):
    values = np.asarray(values)
    return bool(np.all(values == values[:1]))


def _axis_offset(geo):
    """Per projection: how far the detector centre is from where the ray through the rotation axis meets the
    detector, along u (mm). offDetector moves the detector; COR moves source and detector together, which
    moves that ray by COR * DSD / DSO. Needs a checked geometry (per-projection values)."""
    return geo.offDetector[:, 1] + geo.DSD / geo.DSO * geo.COR


def _cosine_weights(geo, i):
    """FDK's cosine weights for projection i: DSD over the distance from the source to each pixel, measured
    from the point of the detector closest to the source (which offDetector moves; COR does not)."""
    u = (np.arange(geo.nDetector[1]) - geo.nDetector[1] / 2 + 0.5) * geo.dDetector[1] + geo.offDetector[i, 1]
    v = (np.arange(geo.nDetector[0]) - geo.nDetector[0] / 2 + 0.5) * geo.dDetector[0] + geo.offDetector[i, 0]
    return geo.DSD[i] / np.sqrt(geo.DSD[i] ** 2 + v[:, np.newaxis] ** 2 + u[np.newaxis, :] ** 2)


def _wang_weights(proj, geo):
    """Wang's weights for a detector displaced to one side of the rotation axis (Wang, Med. Phys. 29(7), 2002),
    each projection with its own offset, COR, DSD and DSO. Pads the short side of the detector with zeros, so
    that the filtered projections reach the whole field of view, and returns the padded projections (new
    array) and geometry. A pixel at distance t from the axis ray (at the isocentre, positive on the long
    side) gets twice 0 / 0.5 (1 + sin(pi/2 atan(t/DSO) / atan(T/DSO))) / 1 for t < -T / |t| <= T / t > T,
    where T is how far the detector reaches on its short side: the least of all projections, so that the
    weights of a ray and of the same ray seen from the other side add up to 2 also when the offset changes."""
    off = _axis_offset(geo)
    side = 1.0 if off.mean() > 0 else -1.0  # the side the detector is moved to
    du = geo.dDetector[1]
    pad = int(max(0.0, (2 * side * off).max()) / du)  # columns that make the longest projection symmetric
    nu = int(geo.nDetector[1])
    reach = geo.sDetector[1] / 2 - side * off  # how far each projection reaches on the short side, mm
    big_t = np.abs(reach * geo.DSO / geo.DSD).min()  # the same ramp for all projections, at the isocentre

    zgeo = copy.deepcopy(geo)
    zgeo.nDetector[1] = nu + pad
    zgeo.sDetector[1] = zgeo.nDetector[1] * du
    zgeo.offDetector = geo.offDetector.astype(float)  # a copy, also when the input was integer
    zgeo.offDetector[:, 1] -= side * pad * du / 2
    zproj = np.zeros((proj.shape[0], proj.shape[1], nu + pad), dtype=proj.dtype)
    cols = slice(pad, None) if side > 0 else slice(0, nu)

    uz = (np.arange(nu + pad) - (nu + pad) / 2 + 0.5) * du
    for i in range(proj.shape[0]):
        dso, dsd = geo.DSO[i], geo.DSD[i]
        t = side * (uz + (zgeo.offDetector[i, 1] + dsd / dso * geo.COR[i])) * dso / dsd
        w = np.ones(nu + pad)
        ramp = np.abs(t) <= big_t
        w[ramp] = 0.5 * (np.sin((np.pi / 2) * np.arctan(t[ramp] / geo.DSO[i])
                                / np.arctan(big_t / geo.DSO[i])) + 1)
        w[t < -big_t] = 0
        zproj[i][:, cols] = proj[i] * (2 * w[cols])
    return zproj, zgeo


fdk = FDK


def fbp(proj, geo, angles, **kwargs):
    """FBP: filtered backprojection for parallel-beam CT.

    Parameters
    ----------
    proj : numpy.ndarray
        Projections (line integrals), float32, shape ``(len(angles), *geo.nDetector)``.
    geo : tigre.utilities.geometry.Geometry
        The scanner geometry; ``geo.mode`` must be ``"parallel"``.
    angles : numpy.ndarray
        Projection angles in radians, shape ``(N,)``.

    Returns
    -------
    numpy.ndarray
        The reconstruction, float32, shape ``geo.nVoxel``.

    Other Parameters
    ----------------
    filter : {"ram_lak", "shepp_logan", "cosine", "hamming", "hann"}, optional
        Filter applied to the projections. Default ``"ram_lak"``.
    truncation, truncation_width, truncation_mu : optional
        Truncation correction, as in ``fdk``. Default ``"reflect"``; None turns it off.
    workers : int, optional
        CPU threads used to filter the projections. Default: chosen automatically.
    verbose : bool, optional
        Print progress. Default False.
    gpuids : tigre.utilities.gpu.GpuIds, optional
        GPUs to use. Default: all available.

    Raises
    ------
    ValueError
        If ``geo.mode`` is not ``"parallel"``.

    See Also
    --------
    fdk : the cone-beam version.
    """
    if geo.mode != "parallel":
        raise ValueError("Only use FBP for parallel beam. Check geo.mode.")
    geox = copy.deepcopy(geo)
    geox.check_geo(angles)
    verbose = kwargs["verbose"] if "verbose" in kwargs else False
    workers = kwargs.get("workers")
    gpuids = kwargs["gpuids"] if "gpuids" in kwargs else None
    geox.filter = kwargs["filter"] if "filter" in kwargs else None
    truncation = kwargs["truncation"] if "truncation" in kwargs else "reflect"
    truncation_width = kwargs["truncation_width"] if "truncation_width" in kwargs else 0.35
    truncation_mu = kwargs["truncation_mu"] if "truncation_mu" in kwargs else 0.02

    proj_filt = filtering(copy.deepcopy(proj), geox, angles, parker=False, verbose=verbose, workers=workers,
                          truncation=truncation, truncation_width=truncation_width, truncation_mu=truncation_mu)
    if not isinstance(geo.DSO, np.ndarray):
        weight= np.float32(geo.DSO / geo.DSD)
    else:
        weight = np.float32(geo.DSO[0] / geo.DSD[0])

    return Atb(proj_filt, geo, angles, gpuids=gpuids) * weight
