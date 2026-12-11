from __future__ import division
from __future__ import print_function
import numpy as np
from scipy.fft  import fft, ifft

import os
import threading
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from tigre.utilities.parkerweight import parkerweight

# bytes of padded complex data a thread filters at a time, small enough to stay in cache
BLOCK_BYTES = 2**21
# threads used when the caller does not choose; more than this was not faster where measured
MAX_WORKERS = 16
# detectors with fewer rows than this are filtered several projections per FFT call (_filter_thin), in
# blocks of about THIN_BLOCK_BYTES of padded complex data
THIN_ROWS = 16
THIN_BLOCK_BYTES = 2**21


def filtering(proj, geo, angles, parker, verbose=False, workers=None, weights=None, out=None, truncation=None,
              truncation_width=0.5, truncation_mu=0.02):
    # parker: False, True (q=1) or the smoothing parameter q of the Parker weights
    # truncation: None (zero padding, plain FDK) or how the rows are continued past both edges of the detector
    #   before the ramp filter: "reflect", "cylinder" or "edge" (see _row_extension). truncation_width: how far, at
    #   most, as a fraction of the detector width (default 0.5).
    #   truncation_mu: the attenuation the "cylinder" model assumes, in
    #   the inverse of geo's length unit (0.02/mm: water at about 70 keV)
    # weights: optional (nDetecV, nDetecU) array the projections are multiplied by first (FDK's cosine weights),
    #   while each block is copied into the FFT buffer, instead of in a pass of its own over all the projections
    # out: optional float32 array of proj's shape for the result; proj is then not changed. Default: in place
    if weights is not None and parker:
        # the Parker weights act on the weighted projections: weight them all first, as before
        proj=np.multiply(proj,weights,out=out if out is not None else np.empty(proj.shape,dtype=np.float32))
        weights=out=None
    if parker:
        proj=parkerweight(proj,geo,angles,float(parker))
        out=None
    src=proj
    if out is not None:
        proj=out

    nu=int(geo.nDetector[1])
    if truncation in (None, False, "none"):
        truncation=None
    elif truncation not in TRUNCATION_METHODS:
        raise ValueError("truncation must be None or one of "+", ".join(repr(m) for m in TRUNCATION_METHODS))
    if truncation_width is None:
        truncation_width=0.5
    fit=isinstance(truncation_width,str)
    if fit and (truncation_width!="fit" or truncation!="reflect"):
        raise ValueError('truncation_width "fit" goes with truncation="reflect" only')
    if fit:
        truncation_width=FIT_MAX_WIDTH
    if truncation_width<0:
        raise ValueError("truncation_width must be 0 or more (a fraction of the detector width), or \"fit\"")
    ext=0 if truncation is None else int(round(truncation_width*nu))
    filt_len=max(64,2**nextpow2(2*nu))
    while (filt_len-nu)//2<ext:  # room for the extension on both sides (the default, 0.5, always fits)
        filt_len*=2
    ramp_kernel=ramp_flat(filt_len)

    d=1
    filt=filter(geo.filter,ramp_kernel[0],filt_len,d,verbose=verbose)

    padding = int((filt_len-geo.nDetector[1])//2 )
    nangles=angles.shape[0]
    # per projection: its share of the angle range, and DSD/DSO (as MATLAB's filtering.m)
    ratio=np.broadcast_to(np.ravel(geo.DSD)/np.ravel(geo.DSO),(nangles,))
    scale_factor=ratio*angular_weights(angles,parker)/(4*geo.dDetector[1])

    nrows=int(geo.nDetector[0])
    cols=slice(padding,padding+geo.nDetector[1])
    # detector pixel size at the isocentre, for the "cylinder" model
    du_iso=np.broadcast_to(geo.dDetector[1]*np.ravel(geo.DSO)/np.ravel(geo.DSD),(nangles,))
    extend=_row_extension(padding,nu,ext,truncation,du_iso,truncation_mu,fit)
    if workers is None:
        workers=default_workers()

    #detector rows are filtered independently of each other: cut them in blocks that fit
    #in cache and share the blocks among threads (numpy and scipy.fft release the GIL).
    #A multiple of 16 rows, so that the FFT packs the same rows in a SIMD vector as it
    #does on a whole projection, and rounds the same way
    block=max(16,BLOCK_BYTES//(8*filt_len)//16*16)
    if nrows<THIN_ROWS or (nrows%THIN_ROWS==0 and 2*nrows<=block):
        # few rows: several projection pairs per FFT call. With a multiple of 16 rows the FFT packs the same
        # rows in its SIMD vectors as one pair at a time does, so the values are the same as below
        return _filter_thin(src,proj,weights,nangles,nrows,filt_len,filt,cols,scale_factor,workers,extend)
    local=threading.local()

    def copy_rows(dst,i,r0,r1):
        """Rows r0:r1 of projection i into dst (part of the FFT buffer), times the cosine weights if given."""
        if weights is None:
            dst[...]=src[i,r0:r1]
        else:
            np.multiply(src[i,r0:r1],weights[r0:r1],out=dst,casting="same_kind")

    def filter_blocks(tasks):
        if not hasattr(local,"fproj"):
            local.fproj=np.empty((block,filt_len),dtype=np.complex64)

        for i,r0,r1 in tasks:
            #filter 2 projection at a time packing in to complex container
            fproj=local.fproj[:r1-r0]
            fproj.fill(0)
            copy_rows(fproj.real[:,cols],i,r0,r1)
            extend(fproj.real,i)
            #if odd number of projections filter last solo
            if i+1<nangles:
                copy_rows(fproj.imag[:,cols],i+1,r0,r1)
                extend(fproj.imag,i+1)

            fproj=fft(fproj,axis=1,overwrite_x=True)
            fproj*=filt
            fproj=ifft(fproj,axis=1,overwrite_x=True)

            proj[i,r0:r1]=fproj.real[:,cols] * scale_factor[i]
            if i+1<nangles:
                proj[i+1,r0:r1]=fproj.imag[:,cols] * scale_factor[i+1]

    tasks=[(i,r0,min(r0+block,nrows)) for i in range(0,nangles,2) for r0 in range(0,nrows,block)]
    #a detector with few rows gives small tasks: hand them to the threads several at a time
    batch=max(1,block//nrows)
    batches=[tasks[k:k+batch] for k in range(0,len(tasks),batch)]
    workers=min(workers,len(batches))
    if workers>1:
        with ThreadPoolExecutor(workers) as pool:
            #list() so that an exception raised in a thread is raised here
            list(pool.map(filter_blocks,batches))
    else:
        filter_blocks(tasks)

    return proj


def _filter_thin(src,proj,weights,nangles,nrows,filt_len,filt,cols,scale_factor,workers,extend):
    """Filtering for detectors with fewer than THIN_ROWS rows (fan beam has one): several projection pairs per
    FFT call, about THIN_BLOCK_BYTES of them, instead of one pair (a few rows) per call. Same pairs (projection
    i in the real part, i+1 in the imaginary part), same filter; on a one-row detector the Python work around
    each call was most of the time (fan beam 512 x 360: 15 ms of filtering for 0.2 M samples, now 3 ms). The
    FFT now packs rows of different projections in its SIMD vectors, so the values can differ from before in
    the last bit (relative 3e-7); they do not depend on the number of workers."""
    pairs=max(1,THIN_BLOCK_BYTES//(8*filt_len)//nrows)
    starts=list(range(0,nangles,2*pairs))

    def filter_pairs(i0):
        i1=min(i0+2*pairs,nangles)
        even=src[i0:i1:2]
        odd=src[i0+1:i1:2]
        if weights is not None:
            even=even*weights
            odd=odd*weights
        fproj=np.zeros((even.shape[0],nrows,filt_len),dtype=np.complex64)
        fproj.real[:,:,cols]=even
        fproj.imag[:odd.shape[0],:,cols]=odd
        extend(fproj.real,np.arange(i0,i1,2))
        extend(fproj.imag[:odd.shape[0]],np.arange(i0+1,i1,2))
        f=fproj.reshape(-1,filt_len)
        f=fft(f,axis=1,overwrite_x=True)
        f*=filt
        f=ifft(f,axis=1,overwrite_x=True)
        f=f.reshape(even.shape[0],nrows,filt_len)
        proj[i0:i1:2]=f.real[:,:,cols]*scale_factor[i0:i1:2,None,None]
        proj[i0+1:i1:2]=f.imag[:odd.shape[0],:,cols]*scale_factor[i0+1:i1:2,None,None]

    workers=min(workers,len(starts))
    if workers>1:
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(filter_pairs,starts))
    else:
        for i0 in starts:
            filter_pairs(i0)
    return proj


TRUNCATION_METHODS = ("reflect", "ellipse", "cylinder", "edge")
# "reflect" with truncation_width="fit", and "ellipse": samples next to each edge that the square of the row is
# fitted to (a parabola: exact for a homogeneous ellipse), and the most they may extend, as with a width
FIT_SAMPLES = 16
FIT_MAX_WIDTH = 0.5
# "reflect" corrects an edge only when the mean of its last nu/100 samples is above this line integral (about
# 5 mm of water), as Ohnesorge et al.'s Eq. (1)
REFLECT_THRESHOLD = 0.1
EDGE_FIT = 8  # samples at each edge the "cylinder" model fits its value and slope to


def _row_extension(padding, nu, ext, method, du_iso, mu, fit=False):
    """Truncation correction: a function extend(rows, i) that continues the rows of projection(s) i in the FFT
    buffer past both edges of the detector, in place, instead of leaving zeros there. ext is the most pixels it
    may fill on each side.

    Plain FDK pads the rows with zeros. When the object is wider than the detector, the rows then end in a
    step, which the ramp filter turns into a bright ring at the edge of the field of view and too-high values
    near it. The rows are filtered with the extension and cropped back to the detector: only measured pixels
    are backprojected. When the object is inside, the rows end near zero, and so does every extension here.

    - "edge": the row's edge value, falling to zero over ext pixels with half a cosine. Removes the ring;
      treats the object as if it went on as thick as at the edge, so values come out a little low.
    - "reflect": Ohnesorge et al., Med. Phys. 27(1):39-46, 2000, doi:10.1118/1.598855 ("symmetric mirroring";
      TIGRE.bib: Ohnesorge2000truncation), Eqs. (1)-(5): only
      edges whose last nu/100 samples average more than REFLECT_THRESHOLD; there, k pixels outside goes
      2*edge - (the value k pixels inside), so value and slope continue, up to the first pixel inside that is
      more than twice the edge value (where the reflection would go negative) and at most ext pixels, times
      a cos**0.75 taper from 1 on the first pixel outside to 0 on the last one filled. Their ext is about a
      fifteenth of the detector width; TIGRE's default (truncation_width=0.5) is longer, because with a
      fifteenth heavily truncated scans (small-field CBCT) stay too bright: on a CBCT scan simulated from a CT
      and cut to a real detector's width, the mean error was 16 HU with 0.5 and 117 HU with 1/15 (PR #1040).
    - "reflect" with fit=True (truncation_width="fit"; experimental): as "reflect", but the reflection ends
      where the object is estimated to end, row by row and edge by edge, instead of at most ext pixels (ext is
      only a cap). The estimate: the square of a homogeneous ellipse's projection is a parabola across the
      detector, p(u)**2 = a*u**2 + b*u + c, whatever the ellipse's size, position and attenuation. A parabola is
      fitted to the squares of the last FIT_SAMPLES samples; where it reaches zero outside the detector, the
      object ends. Where the fit is not an ellipse's (a >= 0, or no zero outside), "reflect" as usual.
    - "ellipse" (experimental): the fitted ellipse itself, sqrt(a*u**2 + b*u + c), down to its zero, with the
      same gate as "reflect"; "reflect" where the fit is not an ellipse's. When the zero is further than ext
      pixels, a half cosine over the last fifth of ext brings it to zero there.
    - "cylinder": the projection of a cylinder of attenuation mu whose projection has the row's value and slope
      at the edge (a line fitted to its last EDGE_FIT samples): the local fit of Hsieh et al., Med. Phys.
      31(9):2385-2391, 2004, doi:10.1118/1.1776673 (TIGRE.bib: Hsieh2004truncation), Eqs. (7)-(8) and (A1)-(A4),
      without their correction across views (Eqs. (3)-(10)), which needs views that are not truncated. It falls to zero where that cylinder ends; when that is further
      than ext pixels, a half cosine over the last fifth of ext brings it to zero there.
    """
    if ext == 0 or method is None:
        return lambda rows, i: None
    first, last = padding, padding + nu - 1
    k = np.arange(1, ext + 1)
    if method in ("cylinder", "ellipse"):
        fall = np.ones(ext)
        tail = k > 0.8 * ext
        fall[tail] = 0.5 * (1 + np.cos(np.pi * (k[tail] - 0.8 * ext) / (0.2 * ext + 1)))
    elif method == "reflect":
        fall = np.ones(ext)  # the reflection is tapered by its own length, below
    else:
        fall = 0.5 * (1 + np.cos(np.pi * k / (ext + 1)))  # from almost 1 to almost 0
    fall = fall.astype(np.float32)
    m = min(EDGE_FIT, nu)
    nth = max(1, int(round(nu / 100)))
    x = np.arange(m) - (m - 1) / 2  # positions of the fitted samples, centred
    nf = min(FIT_SAMPLES, nu)
    # least squares of a parabola through nf samples at t = 0, -1, ..., -(nf-1) pixels (t outwards, 0 at the edge)
    tf = -np.arange(nf, dtype=np.float64)
    fit_solve = np.linalg.pinv(np.stack([tf * tf, tf, np.ones(nf)], 1))  # (3, nf): (a, b, c) from the squares
    sides = (  # (where the extension goes, the measured samples next to the edge going inwards)
        (slice(last + 1, last + 1 + ext), lambda r, n: r[..., last - n + 1:last + 1][..., ::-1]),
        (slice(first - ext, first), lambda r, n: r[..., first:first + n]),
    )

    def cylinder(inner, du):
        """inner[..., j]: the measured samples going inwards from the edge (j = 0 at the edge).
        Returns the extension going outwards, ext samples."""
        y = inner[..., :m].astype(np.float64)[..., ::-1]  # outwards: the edge sample last
        # value and slope (outwards) of a line fitted to the samples, at their middle, where they are most exact
        p0 = y.mean(-1)
        slope = (y * x).sum(-1) / (x * x).sum() / du if m > 1 else np.zeros(y.shape[:-1])
        q = np.maximum(p0, 0) / (2 * mu)  # half the chord through the cylinder there
        d = -slope * q / (2 * mu)  # how far that point is beyond the cylinder's centre, outwards
        r2 = q * q + d * d
        u = du[..., None] * (k + x[-1])  # distance outwards from the middle of the fitted samples
        chord = r2[..., None] - (u + d[..., None]) ** 2
        return 2 * mu * np.sqrt(np.maximum(chord, 0))

    def parabola(inner):
        """a, b, c of the parabola fitted to the squares of the last nf samples, t in pixels outwards from the
        edge, and the t > 0 where it reaches zero (nan where the fit is not an ellipse's)."""
        y = inner[..., :nf].astype(np.float64) ** 2
        a, b, c = np.moveaxis(y @ fit_solve.T, -1, 0)[..., None]
        disc = b * b - 4 * a * c
        ok = (a < 0) & (c > 0) & (disc > 0)
        end = np.where(ok, (-b - np.sqrt(np.where(ok, disc, 0))) / (2 * np.where(ok, a, -1)), np.nan)
        return a, b, c, np.where(end > 0, end, np.nan)

    def reflection(rows, inner, n, end=None):
        """Ohnesorge's reflection over k = 1..n pixels outwards, ending at the first sample inside above twice the
        edge value, or at end (pixels) where given and nearer."""
        inn = inner(rows, n + 1)
        s, q = inn[..., :1], inn[..., 1:]  # the edge value; k = 1, 2, ... pixels inside it
        length = (np.cumsum(q > 2 * s, -1) == 0).sum(-1, keepdims=True)  # before the first q > 2*edge
        if end is not None:
            length = np.where(np.isnan(end), length, np.minimum(length, np.floor(np.nan_to_num(end))))
        kk = k[:n]
        # Ohnesorge's Eq. (5): 1 on the first pixel outside, 0 on the last one the reflection fills
        ramp = np.cos(np.pi / 2 * (kk - 1) / np.maximum(length - 1, 1))
        taper = np.where((kk <= length) & (length >= 2), np.maximum(ramp, 0) ** 0.75, 0)
        e = (2 * s - q) * taper
        if e.shape[-1] < ext:
            e = np.concatenate([e, np.zeros(e.shape[:-1] + (ext - e.shape[-1],), e.dtype)], -1)
        return e

    def extend(rows, i):
        du = np.asarray(du_iso[i], dtype=np.float64)
        du = du.reshape(du.shape + (1,) * (rows.ndim - 1 - du.ndim))
        for out, inner in sides:
            if method == "edge":
                e = inner(rows, 1)  # the edge value
            elif method in ("reflect", "ellipse"):
                n = min(nu - 1, ext)
                # Eq. (1): the edge counts as truncated only if its last nu/100 samples are above the threshold
                gate = inner(rows, nth).mean(-1, keepdims=True) > REFLECT_THRESHOLD
                if method == "reflect" and not fit:
                    e = reflection(rows, inner, n)
                else:
                    a, b, c, end = parabola(inner(rows, nf))
                    e = reflection(rows, inner, n, end if method == "reflect" else None)
                    if method == "ellipse":
                        t = k.astype(np.float64)
                        ell = np.sqrt(np.maximum(a * t * t + b * t + c, 0))
                        e = np.where(np.isnan(end), e, ell)
                e = (e * gate).astype(rows.dtype)
            else:
                e = cylinder(inner(rows, m), du)
            if out.start < first:
                rows[..., out] = (e * fall)[..., ::-1]
            else:
                rows[..., out] = e * fall

    return extend


def angular_weights(angles, parker):
    """Weight of each projection in FDK's backprojection: its share of the angle range.

    Each projection gets half the angle between its two neighbours, so scans whose angles are not equally
    spaced (a gantry that speeds up and slows down, repeated angles) are weighted right. At the ends of a
    short scan a projection gets the angle to its one neighbour; on a full circle the steps wrap around
    2*pi. With Parker weights, which make the redundant rays add up to one, the weight is twice the step;
    without, the steps are scaled to add up to 2*pi. For equally spaced angles these are 2*step and
    2*pi/nangles, as before. Uses the first Euler angle of (nangles, 3) angles.
    """
    a=np.asarray(angles,dtype=float)
    a=a[:,0] if a.ndim>1 else a
    n=a.size
    if n<2:
        return np.full(n,4*np.pi if parker else 2*np.pi)
    order=np.argsort(a,kind="stable")
    gaps=np.diff(a[order])
    if 2*np.pi-(a[order[-1]]-a[order[0]])<=1.5*gaps.max():
        # full circle (the same test as FDK's is_short_scan): steps around 2*pi
        order=np.argsort(np.mod(a,2*np.pi),kind="stable")
        s=np.mod(a,2*np.pi)[order]
        gaps=np.diff(np.append(s,s[0]+2*np.pi))
        step=(gaps+np.roll(gaps,1))/2
    else:
        step=(np.append(gaps[0],gaps)+np.append(gaps,gaps[-1]))/2
    w=np.empty(n)
    w[order]=step
    return 2*w if parker else w*(2*np.pi/w.sum())


def default_workers():
    try:
        ncpu = len(os.sched_getaffinity(0))  # the cores this process is allowed to use
    except AttributeError:  # not available on Windows and macOS
        ncpu = os.cpu_count() or 1
    return min(ncpu, MAX_WORKERS)


def ramp_flat(n, verbose=False):
    nn = np.arange(-n / 2, n / 2)
    h = np.zeros(nn.shape, dtype=np.float32)
    h[int(n / 2)] = 1 / 4
    odd = nn % 2 == 1
    h[odd] = -1 / (np.pi * nn[odd]) ** 2
    return h, nn


def filter(filter, kernel, order, d, verbose=False):
    f_kernel = abs(np.fft.fft(kernel)) * 2

    filt = f_kernel[: int((order / 2) + 1)]
    w = 2 * np.pi * np.arange(len(filt)) / order

    if filter in {"ram_lak", None}:
        if filter is None and verbose:
            warnings.warn("no filter selected, using default ram_lak")
    elif filter == "shepp_logan":
        filt[1:] *= np.sin(w[1:] / (2 * d)) / (w[1:] / (2 * d))
    elif filter == "cosine":
        filt[1:] *= np.cos(w[1:] / (2 * d))
    elif filter == "hamming":
        filt[1:] *= 0.54 + 0.46 * np.cos(w[1:] / d)
    elif filter == "hann":
        filt[1:] *= (1 + np.cos(w[1:] / d)) / 2
    else:
        raise ValueError("filter not recognized: " + str(filter))

    filt[w > np.pi * d] = 0
    filt = np.hstack((filt, filt[1:-1][::-1]))
    return filt.astype(np.float32)


def nextpow2(n):
    i = 1
    while (2 ** i) <= n:
        i += 1
    return i
