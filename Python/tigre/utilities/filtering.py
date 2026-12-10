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


def filtering(proj, geo, angles, parker, verbose=False, workers=None, weights=None, out=None, truncation=0.0):
    # parker: False, True (q=1) or the smoothing parameter q of the Parker weights
    # truncation: how far past each side of the detector the rows are continued before the ramp filter, as a
    #   fraction of the detector width (0: not at all, the zero padding of plain FDK). See _row_extension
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
    if truncation<0:
        raise ValueError("truncation must be 0 or more (a fraction of the detector width)")
    ext=int(round(truncation*nu))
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
    extend=_row_extension(padding,nu,ext)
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
            extend(fproj.real)
            #if odd number of projections filter last solo
            if i+1<nangles:
                copy_rows(fproj.imag[:,cols],i+1,r0,r1)
                extend(fproj.imag)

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
        extend(fproj.real)
        extend(fproj.imag[:odd.shape[0]])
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


def _row_extension(padding, nu, ext):
    """Truncation correction: a function that continues every row of the FFT buffer past both edges of the
    detector, in place, instead of leaving zeros there. Each side takes the row's value at that edge and lets
    it fall to zero over ext pixels with half a cosine (like the symmetric extrapolation of Ohnesorge et al.,
    Med. Phys. 27(1):39-46, 2000, but simpler: the edge value, not the mirrored data).

    Plain FDK pads the rows with zeros. When the object is wider than the detector, the rows then end in a
    step, which the ramp filter turns into a bright ring at the edge of the field of view and too-high values
    near it. When the object is inside, the rows already end near zero, and so does their extension. The rows
    are filtered with the extension and cropped back to the detector: only measured pixels are backprojected.
    """
    if ext == 0:
        return lambda rows: None
    k = np.arange(1, ext + 1)
    fall = (0.5 * (1 + np.cos(np.pi * k / (ext + 1)))).astype(np.float32)  # from almost 1 to almost 0
    first, last = padding, padding + nu - 1
    right = slice(last + 1, last + 1 + ext)
    left = slice(first - ext, first)

    def extend(rows):
        rows[..., right] = rows[..., last:last + 1] * fall
        rows[..., left] = rows[..., first:first + 1] * fall[::-1]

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
