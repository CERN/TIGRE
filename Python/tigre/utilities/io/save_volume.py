"""Save reconstructed volumes to files that other software can open."""

import gzip
import os
import warnings

import numpy as np

# NumPy dtype -> NRRD type name. Values are written as they are, without conversion.
_NRRD_TYPES = {
    np.dtype(np.int8): "int8",
    np.dtype(np.uint8): "uint8",
    np.dtype(np.int16): "int16",
    np.dtype(np.uint16): "uint16",
    np.dtype(np.int32): "int32",
    np.dtype(np.uint32): "uint32",
    np.dtype(np.float32): "float",
    np.dtype(np.float64): "double",
}

# Data are written this many bytes at a time, so a large volume is never copied whole.
_CHUNK_BYTES = 64 * 2**20


def save_volume(img, geo, filename, compress=False):
    """Save a reconstructed volume, with its voxel size and position, to a file.

    The format is chosen from the extension of ``filename``:

    - ``.nrrd``: NRRD, header and data in one file.
    - ``.nhdr``: NRRD with the data in a separate file next to it, with the
      same name and extension ``.raw`` (``.raw.gz`` if ``compress``).

    NRRD files open in 3D Slicer, StradView, ParaView, ITK/SimpleITK and
    Python's ``pynrrd``. More formats are planned: see
    https://github.com/CERN/TIGRE/issues/979.

    Parameters
    ----------
    img : numpy.ndarray
        The volume, shape ``geo.nVoxel``, indexed ``img[z, y, x]``. Values
        are saved in the array's own type (``float32`` for TIGRE
        reconstructions), without conversion. Boolean arrays are saved as
        ``uint8``.
    geo : tigre.utilities.geometry.Geometry or None
        Geometry of the volume. The file stores the voxel size
        ``geo.dVoxel`` and the position of the volume, centred on
        ``geo.offOrigin``, in millimetres. If ``geo.offOrigin`` changes with
        the angle, the first one is used, with a warning. With ``None``, the
        voxel size is 1 and the first voxel is at the origin.
    filename : str or os.PathLike
        File to write, ending in ``.nrrd`` or ``.nhdr``. Existing files are
        overwritten.
    compress : bool, optional
        Compress the data with gzip. Smaller files, but much slower to write
        and read. Default False.

    Notes
    -----
    The file's x, y and z axes are TIGRE's x, y and z axes (z is the rotation
    axis), written as the ``left-posterior-superior`` space that medical
    software expects. TIGRE has no patient orientation, so a viewer may show
    the volume mirrored compared with the scanner's own reconstruction.

    Examples
    --------
    >>> img = tigre.algorithms.fdk(proj, geo, angles)
    >>> tigre.utilities.io.save_volume(img, geo, "reconstruction.nrrd")
    """
    img = np.asarray(img)
    if img.dtype == np.bool_:
        img = img.view(np.uint8)
    if img.dtype.newbyteorder("=") not in _NRRD_TYPES:
        raise TypeError(
            f"save_volume: cannot save arrays of type {img.dtype}; use one of "
            + ", ".join(str(t) for t in _NRRD_TYPES)
        )
    if img.ndim != 3:
        raise ValueError(f"save_volume: img must be 3D (z, y, x), got shape {img.shape}")

    spacing, origin = _spacing_and_origin(img, geo)

    filename = os.fspath(filename)
    ext = os.path.splitext(filename)[1].lower()
    if ext not in (".nrrd", ".nhdr"):
        raise ValueError(
            f"save_volume: unsupported file extension '{ext}'. Supported: .nrrd, .nhdr. "
            "Other formats are planned, see https://github.com/CERN/TIGRE/issues/979"
        )
    _write_nrrd(img, spacing, origin, filename, detached=(ext == ".nhdr"), compress=compress)


def _spacing_and_origin(img, geo):
    """Voxel size and centre of the first voxel, both in (x, y, z) order."""
    shape_xyz = np.array(img.shape[::-1], dtype=np.float64)
    if geo is None:
        return np.ones(3), np.zeros(3)

    nvoxel = tuple(int(n) for n in np.asarray(geo.nVoxel).ravel())
    if nvoxel != img.shape:
        raise ValueError(
            f"save_volume: img has shape {img.shape} but geo.nVoxel is {nvoxel}"
        )
    # TIGRE's Python geometry is in (z, y, x) order; files use (x, y, z).
    spacing = np.asarray(geo.dVoxel, dtype=np.float64).ravel()[::-1]
    offorigin = np.atleast_2d(np.asarray(getattr(geo, "offOrigin", np.zeros(3)), dtype=np.float64))
    if not np.allclose(offorigin, offorigin[0]):
        warnings.warn(
            "save_volume: geo.offOrigin changes with the angle; the file uses the first one.",
            stacklevel=3,
        )
    centre = offorigin[0][::-1]
    origin = centre - shape_xyz * spacing / 2 + spacing / 2
    return spacing, origin


def _fmt(x):
    return "%.10g" % float(x)


def _write_nrrd(img, spacing, origin, filename, detached, compress):
    nx, ny, nz = img.shape[::-1]
    lines = [
        "NRRD0004",
        "# Complete NRRD file format specification at:",
        "# http://teem.sourceforge.net/nrrd/format.html",
        "# Written by TIGRE (https://github.com/CERN/TIGRE)",
        f"type: {_NRRD_TYPES[img.dtype.newbyteorder('=')]}",
        "dimension: 3",
        "space: left-posterior-superior",
        f"sizes: {nx} {ny} {nz}",
        "space directions: ({},0,0) (0,{},0) (0,0,{})".format(*map(_fmt, spacing)),
        "kinds: domain domain domain",
    ]
    if img.dtype.itemsize > 1:
        lines.append("endian: little")
    lines.append("encoding: " + ("gzip" if compress else "raw"))
    lines.append("space origin: ({},{},{})".format(*map(_fmt, origin)))
    lines.append('space units: "mm" "mm" "mm"')

    if detached:
        datafile = os.path.splitext(filename)[0] + (".raw.gz" if compress else ".raw")
        lines.append("data file: " + os.path.basename(datafile))
    header = ("\n".join(lines) + "\n\n").encode("ascii")

    with open(filename, "wb") as f:
        f.write(header)
        if not detached:
            _write_data(f, img, compress)
    if detached:
        with open(datafile, "wb") as f:
            _write_data(f, img, compress)


def _write_data(f, img, compress):
    """Write img x-fastest, little-endian, a slab of z-slices at a time."""
    out = gzip.GzipFile(fileobj=f, mode="wb", compresslevel=6, mtime=0) if compress else f
    little = img.dtype.newbyteorder("<")
    slice_bytes = max(1, img[0].nbytes)
    step = max(1, _CHUNK_BYTES // slice_bytes)
    for k in range(0, img.shape[0], step):
        out.write(np.ascontiguousarray(img[k : k + step], dtype=little).tobytes())
    if compress:
        out.close()
