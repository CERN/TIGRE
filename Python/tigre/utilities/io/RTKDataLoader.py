"""Load scans saved in the format of RTK, the Reconstruction Toolkit (https://www.openrtk.org).

RTK stores a scan as its projections in an ITK MetaImage file (``.mha`` or
``.mhd``) and its geometry in an XML file (``ThreeDCircularProjectionGeometry``,
usually ``geometry.xml``). RTK writes this format for every scanner it reads
(Elekta, Varian, medPhoton and others), and the COBRA2026 dataset uses it.
"""

from pathlib import Path
import warnings

import numpy as np

from .metaimage import read_metaimage
from ..rtk_geometry import rtk_geo_to_tigre_geo


def RTKDataLoader(filepath, **kwargs):
    """Load a scan in RTK's format: projections, geometry and angles.

    Reads the RTK geometry file, loads the projections and converts them to
    line integrals, ready to reconstruct. See :doc:`/user-guide/loading-data`.

    Parameters
    ----------
    filepath : str
        Folder of the scan, or its geometry ``.xml`` file. In a folder, the
        geometry is ``geometry.xml`` (or the only ``.xml`` file) and the
        projections are ``projections.mha`` or ``projections.mhd``.
    projections : str, optional
        The projections file, if it is not ``projections.mha`` /
        ``projections.mhd`` in the folder. A path relative to the folder, or a
        full path.
    I0 : float, optional
        The intensity of the unattenuated beam, used to convert the
        projections to line integrals, ``-log(I / I0)``. Default: the largest
        value in the projections plus 1. Projections stored as floating-point
        numbers are taken to be line integrals already and are not converted,
        unless ``I0`` is given.
    sampling : {"equidistant", "step", "continuous"}, optional
        Which projections to load. ``"equidistant"`` (default): ``num_angles``
        projections spread evenly over the scan. ``"step"``: every
        ``sampling_step``-th projection. ``"continuous"``: the first
        ``num_angles`` projections.
    num_angles : int, optional
        Number of projections to load. Default: all.
    sampling_step : int, optional
        Step for ``sampling="step"``. Default 1.
    vendor_corrections : bool, optional
        Default True. If the folder also holds the scanner's own files for
        correcting the projections, use them instead of ``I0``. Varian scans
        (``Scan.xml`` and the ``Calibrations`` folder, as TrueBeam writes
        them; COBRA2026's Varian cases have them): the corrections of
        :func:`VarianDataLoader`, by
        ``tigre.utilities.io.VarianDataLoader.correct_projections`` (blank
        scans, detector and kernel-based scatter, rings), slower than ``I0``.
        Not used if ``I0`` is given or the projections are floating-point.

    Returns
    -------
    proj : numpy.ndarray
        Projections (line integrals), float32, shape ``(N, v, u)``.
    geo : tigre.utilities.geometry.Geometry
        The scanner geometry.
    angles : numpy.ndarray
        Projection angles in radians.
    """
    projections = kwargs["projections"] if "projections" in kwargs else None
    vendor_corrections = kwargs["vendor_corrections"] if "vendor_corrections" in kwargs else True
    geometry_file, projection_file = findFiles(filepath, projections)
    geo, angles = readRTKGeometry(geometry_file, projection_file)

    # A Varian scan folder (Scan.xml and Calibrations, as TrueBeam writes them) with the raw counts
    folder = Path(geometry_file).parent
    element_type = read_metaimage(projection_file, header_only=True)[1]["ElementType"]
    if (vendor_corrections and "I0" not in kwargs and element_type not in ("MET_FLOAT", "MET_DOUBLE")
            and (folder / "Scan.xml").is_file() and (folder / "Calibrations").is_dir()):
        from .VarianDataLoader import correct_projections

        print(f"{folder}: a Varian scan folder: applying Varian's corrections (blank scans, detector and "
              "kernel-based scatter, rings). vendor_corrections=False to skip them.")
        counts, indices = loadRTKProjections(projection_file, **dict(kwargs, convert=False))
        if indices.max() >= len(angles):
            raise ValueError(
                f"{geometry_file} and {projection_file} have different numbers of projections"
            )
        # Varian's kV source angle (gantry angle + 90, as VarianDataLoader) is RTK's gantry angle - 180
        gantry = np.degrees(angles[indices, 0] if np.ndim(angles) == 2 else angles[indices])
        proj = correct_projections(counts, gantry - 180, folder, geo)
    else:
        proj, indices = loadRTKProjections(projection_file, **kwargs)
    if proj.shape[0] > len(angles) or indices.max() >= len(angles):
        raise ValueError(
            f"{geometry_file} and {projection_file} have different numbers of projections"
        )
    for name in ("DSD", "DSO", "offOrigin", "offDetector", "rotDetector"):
        if np.ndim(getattr(geo, name)) > 0:
            setattr(geo, name, getattr(geo, name)[indices])
    return proj, geo, angles[indices]


def readRTKGeometry(filepath, projections):
    """Read an RTK geometry file (``ThreeDCircularProjectionGeometry`` XML) into TIGRE's geometry.

    Converts every parameter RTK stores for each projection: gantry,
    out-of-plane and in-plane angles, source and detector offsets, and the
    two distances. RTK's definitions are in its documentation,
    https://docs.openrtk.org/en/latest/documentation/docs/Geometry.html. The
    projection matrix that RTK stores with each projection is checked against
    the converted parameters.

    The axes map as TIGRE (x, y, z) = RTK (z, x, y), so TIGRE's rotation axis
    is RTK's y axis and TIGRE's angles are RTK's gantry angles. The
    projections are used as stored: no flips are needed. The conversion is
    ``tigre.utilities.rtk_geometry.rtk_geo_to_tigre_geo``.

    Parameters
    ----------
    filepath : str
        The geometry ``.xml`` file.
    projections : str
        The projections file (``.mha`` or ``.mhd``). Only its header is read,
        for the detector size, pixel size and position.

    Returns
    -------
    geo : tigre.utilities.geometry.Geometry
        The scanner geometry. The file does not say which volume to
        reconstruct: the default covers the field of view, in cubic voxels
        the size of a detector pixel at the isocentre, but at most 512 voxels
        across. Change ``geo.nVoxel``, ``geo.dVoxel`` and ``geo.sVoxel`` for
        another grid.
    angles : numpy.ndarray
        Projection angles in radians, shape ``(N,)``, unwrapped so they do not
        jump by 2 pi. Shape ``(N, 3)`` if the scan has out-of-plane angles.
    """
    p = readParameters(filepath)

    # The detector: size, pixel size, and where its first pixel is in RTK's detector coordinates
    _, header = read_metaimage(projections, header_only=True)
    dims = [int(n) for n in header["DimSize"].split()]
    spacing = [float(x) for x in header.get("ElementSpacing", "1 1 1").split()]
    origin = header.get("Offset", header.get("Origin", header.get("Position", "0 0 0")))
    origin = [float(x) for x in origin.split()]
    direction = header.get("TransformMatrix", header.get("Rotation", header.get("Orientation")))
    if direction is not None:
        ndim = len(dims)
        d = np.array([float(x) for x in direction.split()]).reshape(ndim, ndim)
        if not np.allclose(d[:2, :2], np.eye(2), atol=1e-6):
            raise NotImplementedError(
                f"{projections}: rotated or flipped detector axes are not supported"
            )
    return rtk_geo_to_tigre_geo(p, (dims[1], dims[0]), (spacing[1], spacing[0]), origin[:2])


def readParameters(filepath):
    """RTK's parameters for each projection, as arrays, checked against the stored matrices."""
    import xml.etree.ElementTree as ET

    # RTK's per-projection parameters and their defaults (RTK stores a parameter once, at the top of
    # the file, when all projections share it, and leaves it out when it has its default value)
    defaults = {
        "GantryAngle": 0.0,
        "OutOfPlaneAngle": 0.0,
        "InPlaneAngle": 0.0,
        "SourceOffsetX": 0.0,
        "SourceOffsetY": 0.0,
        "ProjectionOffsetX": 0.0,
        "ProjectionOffsetY": 0.0,
        "SourceToIsocenterDistance": None,
        "SourceToDetectorDistance": 0.0,
    }

    root = ET.parse(filepath).getroot()
    if root.tag != "RTKThreeDCircularGeometry":
        raise ValueError(f"{filepath}: not an RTK geometry file (root element {root.tag})")
    shared = {e.tag: e.text for e in root if e.tag != "Projection"}
    if float(shared.get("RadiusCylindricalDetector", 0)) != 0:
        raise NotImplementedError(f"{filepath}: cylindrical detectors are not supported")
    projections = root.findall("Projection")
    if not projections:
        raise ValueError(f"{filepath}: no projections")

    p = {}
    for name, default in defaults.items():
        values = []
        for projection in projections:
            text = projection.findtext(name, shared.get(name))
            if text is None:
                if default is None:
                    raise ValueError(f"{filepath}: no {name}")
                values.append(default)
            else:
                values.append(float(text))
        p[name] = np.array(values)

    for i, projection in enumerate(projections):
        text = projection.findtext("Matrix")
        if text is None:
            continue
        stored = np.array(text.split(), dtype=float).reshape(3, 4)
        computed = rtkMatrix({k: v[i] for k, v in p.items()})
        if not np.allclose(stored, computed, rtol=1e-6, atol=1e-6 * np.abs(stored).max()):
            raise ValueError(
                f"{filepath}: projection {i}: the stored matrix does not match the parameters"
            )
    return p


def rtkMatrix(p):
    """RTK's 3x4 projection matrix for one cone-beam projection, as its documentation defines it."""

    def rot(axis, a):
        c, s = np.cos(a), np.sin(a)
        r = np.eye(4)
        i, j = {"x": (1, 2), "y": (2, 0), "z": (0, 1)}[axis]
        r[i, i], r[i, j], r[j, i], r[j, j] = c, -s, s, c
        return r

    rotation = (
        rot("z", -np.radians(p["InPlaneAngle"]))
        @ rot("x", -np.radians(p["OutOfPlaneAngle"]))
        @ rot("y", -np.radians(p["GantryAngle"]))
    )
    sox, soy = p["SourceOffsetX"], p["SourceOffsetY"]
    pox, poy = p["ProjectionOffsetX"], p["ProjectionOffsetY"]
    sid, sdd = p["SourceToIsocenterDistance"], p["SourceToDetectorDistance"]
    offsets = np.array([[1, 0, sox - pox], [0, 1, soy - poy], [0, 0, 1]])
    perspective = np.array([[-sdd, 0, 0, 0], [0, -sdd, 0, 0], [0, 0, 1, -sid]])
    source = np.eye(4)
    source[0, 3], source[1, 3] = -sox, -soy
    return offsets @ perspective @ source @ rotation


def loadRTKProjections(filepath, **kwargs):
    """Load the projections of a scan in RTK's format, as line integrals.

    Parameters
    ----------
    filepath : str
        The projections file (``.mha`` or ``.mhd``).
    I0, sampling, num_angles, sampling_step
        As in :func:`RTKDataLoader`.
    convert : bool, optional
        Default True: convert the projections to line integrals. False: return
        them as stored in the file (for example raw detector counts).

    Returns
    -------
    proj : numpy.ndarray
        Projections (line integrals), float32, shape ``(N, v, u)``, in the
        order they are stored in the file.
    indices : numpy.ndarray
        Which projections of the file were loaded (0-based).
    """
    I0 = kwargs["I0"] if "I0" in kwargs else None
    convert = kwargs["convert"] if "convert" in kwargs else True
    data, header = read_metaimage(filepath)
    if data.ndim == 2:  # a single projection
        data = data[np.newaxis]
    if data.ndim != 3:
        raise ValueError(
            f"{filepath}: expected a stack of 2D projections, got {data.ndim} dimensions"
        )

    indices = parse_inputs(data.shape[0], **kwargs)
    if indices.size != data.shape[0]:
        data = data[indices]
    if not convert:
        return data, indices

    if I0 is None and data.dtype.kind == "f":
        print(f"{filepath}: stored as floating-point numbers, taken to be line integrals already.")
        return np.ascontiguousarray(data, dtype=np.float32), indices

    if data.dtype.kind in "ui" and data.dtype.itemsize <= 4:
        top = np.iinfo(data.dtype).max
        saturated = int(np.count_nonzero(data == top))
        if saturated:
            warnings.warn(
                f"{saturated} pixels ({100 * saturated / data.size:.1f} %) are at the largest "
                f"value their type can store ({top}): the detector or the file was saturated "
                "there, so their line integrals are too small."
            )
    if I0 is None:
        I0 = float(data.max()) + 1
    zeros = int(np.count_nonzero(data <= 0))
    if zeros:
        warnings.warn(
            f"{zeros} pixels are zero or negative: they are set to 1 before taking the log."
        )
    above = int(np.count_nonzero(data > I0))
    if above:
        warnings.warn(
            f"{above} pixels are brighter than I0 = {I0:g}: their line integrals are negative."
        )

    proj = np.empty(data.shape, dtype=np.float32)
    for i in range(data.shape[0]):  # one projection at a time, to keep memory low
        proj[i] = -np.log(np.maximum(data[i].astype(np.float32), 1) / np.float32(I0))
    return proj, indices


def findFiles(filepath, projections):
    path = Path(filepath)
    if path.suffix.lower() == ".xml":
        folder, geometry_file = path.parent, path
    else:
        folder = path
        if (folder / "geometry.xml").exists():
            geometry_file = folder / "geometry.xml"
        else:
            xml_files = sorted(folder.glob("*.xml"))
            if len(xml_files) != 1:
                raise ValueError(
                    f"No geometry.xml in {folder}, and not exactly one other .xml file"
                )
            geometry_file = xml_files[0]

    if projections is not None:
        projection_file = folder / projections
    else:
        candidates = [folder / name for name in ("projections.mha", "projections.mhd")]
        found = [c for c in candidates if c.exists()]
        if not found:
            raise ValueError(
                f"No projections.mha or projections.mhd in {folder}: "
                "give the projections file with projections=..."
            )
        projection_file = found[0]
    return geometry_file, projection_file


def parse_inputs(n, **kwargs):
    """Which of the n projections to load, as in the other TIGRE data loaders."""
    sampling = kwargs["sampling"] if "sampling" in kwargs else "equidistant"
    nangles = int(kwargs["num_angles"]) if "num_angles" in kwargs else n
    step = int(kwargs["sampling_step"]) if "sampling_step" in kwargs else 1

    indices = np.arange(n)
    if sampling == "equidistant":
        # exactly nangles projections, spread evenly over the scan
        indices = np.round(np.linspace(0, n - 1, min(nangles, n))).astype(int)
    elif sampling == "continuous":
        indices = indices[:nangles]
    elif sampling == "step":
        indices = indices[::step]
    else:
        raise ValueError("Unknown sampling type: " + str(sampling))
    return indices
