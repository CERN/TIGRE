import math
import numpy as np


def flatten_detector(proj, geo, oversample=1, arclength=None):
    """Resample projections from a curved (cylindrical) detector onto a flat one.

    TIGRE's projectors assume a flat detector. Resample curved-detector data
    with this function, then reconstruct as usual: ``geo`` is updated in place
    to describe the flat detector returned.

    The curved detector is a cylinder centred on the source, with its axis
    parallel to the rotation axis and radius ``geo.DSD``, and centred on the
    central ray (``geo.offDetector`` must be zero). A ray that hits the curved
    detector at fan angle ``g`` and height ``h`` hits a flat detector at the
    same distance at ``u = DSD*tan(g)`` and ``v = h/cos(g)``; each flat pixel
    takes the bilinear interpolation of the curved pixels around that ray.

    The flat detector keeps the curved one's rows (number and pitch). Its
    columns cover the width of the curved detector projected on the plane,
    with the pitch of the central curved pixel divided by ``oversample``.

    Parameters
    ----------
    proj : numpy.ndarray
        Projections measured on the curved detector, shape ``(N, v, u)``.
    geo : Geometry
        The scanner geometry. ``geo.DSD`` is the radius of the detector arc and
        ``geo.dDetector[0]`` the row pitch in mm.
    oversample : int, optional
        Flat-detector columns per curved-detector column. Default 1.
    arclength : float, optional
        Angle covered by the detector arc (all columns, edge to edge), in
        radians. Default ``geo.sDetector[1]``, which assumes ``sDetector`` was
        given as an angle.

    Returns
    -------
    numpy.ndarray
        Projections on the flat detector, float32, shape ``(N, v, u_flat)``.
    """
    if arclength is None:
        arclength = geo.sDetector[1]
    arclength = float(arclength)
    if not 0 < arclength < math.pi:
        raise ValueError(
            "flatten_detector: the detector arc must be an angle in radians, between 0 and pi; got "
            + str(arclength) + ". Give it with arclength=, or as geo.sDetector[1]."
        )
    if np.any(np.asarray(getattr(geo, "offDetector", 0)) != 0):
        raise ValueError(
            "flatten_detector: the curved detector must be centred (geo.offDetector = 0)."
        )
    if np.ptp(np.asarray(geo.DSD, dtype=float)) != 0:
        raise ValueError(
            "flatten_detector: geo.DSD, the radius of the detector arc, must be the same for all "
            "angles."
        )

    (num_angles, num_rows, num_columns) = np.shape(proj)
    DSD = float(np.ravel(geo.DSD)[0])
    pixel_angle = arclength / num_columns
    row_pitch = float(geo.dDetector[0])

    # Flat columns: centred, pitch of the central curved pixel / oversample,
    # all inside the width the curved detector covers on the plane.
    column_pitch = 2 * DSD * math.tan(pixel_angle / 2) / oversample
    num_flat_columns = int(math.floor(2 * DSD * math.tan(arclength / 2) / column_pitch))
    u_flat = (np.arange(num_flat_columns) + 0.5 - num_flat_columns / 2) * column_pitch
    v_flat = (np.arange(num_rows) + 0.5 - num_rows / 2) * row_pitch

    # Where each flat pixel's ray hits the curved detector, in curved pixel
    # indices (pixel centres at integers).
    fan_angle = np.arctan2(u_flat, DSD)
    column = np.clip(fan_angle / pixel_angle + num_columns / 2 - 0.5, 0, num_columns - 1)
    row = v_flat[:, None] * np.cos(fan_angle)[None, :] / row_pitch + num_rows / 2 - 0.5
    row = np.clip(row, 0, num_rows - 1)

    column0 = np.minimum(np.floor(column).astype(np.intp), max(num_columns - 2, 0))
    column1 = np.minimum(column0 + 1, num_columns - 1)
    column_weight = (column - column0).astype(np.float32)
    row0 = np.minimum(np.floor(row).astype(np.intp), max(num_rows - 2, 0))
    row1 = np.minimum(row0 + 1, num_rows - 1)
    row_weight = (row - row0).astype(np.float32)

    flattened_proj = np.empty((num_angles, num_rows, num_flat_columns), dtype=np.float32)
    for i in range(num_angles):
        # Along u on each curved row, then along v on each flat column.
        p = np.asarray(proj[i], dtype=np.float32)
        p = p[:, column0] * (1 - column_weight) + p[:, column1] * column_weight
        p0 = np.take_along_axis(p, row0, axis=0)
        p1 = np.take_along_axis(p, row1, axis=0)
        flattened_proj[i] = p0 * (1 - row_weight) + p1 * row_weight

    # Update geometry
    geo.nDetector = np.array([num_rows, num_flat_columns])
    geo.dDetector = np.array([row_pitch, column_pitch])
    geo.sDetector = geo.nDetector * geo.dDetector

    return flattened_proj
