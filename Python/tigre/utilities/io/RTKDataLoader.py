"""Load scans saved in the format of RTK, the Reconstruction Toolkit (https://www.openrtk.org).

RTK stores a scan as its projections in an ITK MetaImage file (``.mha`` or
``.mhd``) and its geometry in an XML file (``ThreeDCircularProjectionGeometry``,
usually ``geometry.xml``). RTK writes this format for every scanner it reads
(Elekta, Varian, medPhoton and others), and the COBRA2026 dataset uses it.

Written for TIGRE from the format descriptions; no RTK or ITK code is used,
and neither is needed to run it.
"""

from pathlib import Path
import warnings

import numpy as np

from .metaimage import read_metaimage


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

    Returns
    -------
    proj : numpy.ndarray
        Projections (line integrals), float32, shape ``(N, v, u)``.
    geo : tigre.utilities.geometry.Geometry
        The scanner geometry.
    angles : numpy.ndarray
        Projection angles in radians.
    """
    projections = kwargs.pop("projections", None)
    geometry_file, projection_file = _find_files(filepath, projections)
    geo, angles = readRTKGeometry(geometry_file)
    proj, indices = loadRTKProjections(projection_file, **kwargs)
    # TODO (#1026): keep the geometry of the projections that were loaded only
    return proj, geo, angles[indices]


def readRTKGeometry(filepath):
    """Read an RTK geometry file (``ThreeDCircularProjectionGeometry`` XML).

    Not written yet: see https://github.com/CERN/TIGRE/issues/1026.
    """
    raise NotImplementedError(
        "Converting RTK geometry files to TIGRE is not written yet: "
        "see https://github.com/CERN/TIGRE/issues/1026. "
        "loadRTKProjections() already loads the projections."
    )


def loadRTKProjections(filepath, **kwargs):
    """Load the projections of a scan in RTK's format, as line integrals.

    Parameters
    ----------
    filepath : str
        The projections file (``.mha`` or ``.mhd``).
    I0, sampling, num_angles, sampling_step
        As in :func:`RTKDataLoader`.

    Returns
    -------
    proj : numpy.ndarray
        Projections (line integrals), float32, shape ``(N, v, u)``, in the
        order they are stored in the file.
    indices : numpy.ndarray
        Which projections of the file were loaded (0-based).
    """
    I0 = kwargs.pop("I0", None)
    data, header = read_metaimage(filepath)
    if data.ndim == 2:  # a single projection
        data = data[np.newaxis]
    if data.ndim != 3:
        raise ValueError(
            f"{filepath}: expected a stack of 2D projections, got {data.ndim} dimensions"
        )

    indices = _sampling_indices(data.shape[0], **kwargs)
    if indices.size != data.shape[0]:
        data = data[indices]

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


def _find_files(filepath, projections):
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


def _sampling_indices(n, sampling="equidistant", num_angles=None, sampling_step=1):
    """Which of the n projections to load, as in the other TIGRE data loaders."""
    num_angles = n if num_angles is None else int(num_angles)
    indices = np.arange(n)
    if sampling == "equidistant":
        return indices[:: max(1, int(round(n / num_angles)))]
    if sampling == "continuous":
        return indices[:num_angles]
    if sampling == "step":
        return indices[:: int(sampling_step)]
    raise ValueError("Unknown sampling type: " + str(sampling))
