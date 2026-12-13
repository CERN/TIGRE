"""Convert scanner geometries between TIGRE and RTK (the Reconstruction Toolkit, openrtk.org).

RTK describes each projection of a circular cone-beam scan with nine parameters
(``ThreeDCircularProjectionGeometry``, as stored in its ``geometry.xml``): the gantry,
out-of-plane and in-plane angles (degrees), the source and projection offsets along the
detector's two axes, and the source-to-isocentre and source-to-detector distances (mm).
Their definitions are in RTK's documentation,
https://docs.openrtk.org/en/latest/documentation/docs/Geometry.html.

The axes map as TIGRE (x, y, z) = RTK (z, x, y), so TIGRE's rotation axis is RTK's y axis and
TIGRE's angles are RTK's gantry angles. Detector pixels are in the same order in both: no
flips are needed.
"""

import numpy as np

from tigre.utilities.geometry import Geometry


def rtk_geo_to_tigre_geo(rtk, nDetector, dDetector, detector_origin=None):
    """Convert RTK's geometry of a circular cone-beam scan to TIGRE's geometry and angles.

    Parameters
    ----------
    rtk : dict
        RTK's parameters, named as in its ``geometry.xml``, one value per projection or one
        value for all: ``GantryAngle``, ``OutOfPlaneAngle``, ``InPlaneAngle`` (degrees),
        ``SourceOffsetX``, ``SourceOffsetY``, ``ProjectionOffsetX``, ``ProjectionOffsetY``,
        ``SourceToIsocenterDistance`` and ``SourceToDetectorDistance`` (mm). Missing
        parameters take RTK's default, 0, except the two distances, which are needed.
    nDetector : array_like
        Number of detector pixels, (nv, nu), as in TIGRE's ``geo.nDetector``.
    dDetector : array_like
        Pixel size in mm, (dv, du), as in TIGRE's ``geo.dDetector``.
    detector_origin : array_like, optional
        Where the first pixel is in RTK's detector coordinates, (u, v) in mm: the ``Offset``
        (or ``Origin``) of the projections' MetaImage file. Default: the detector centred,
        ``-(n - 1) / 2 * d`` along each axis.

    Returns
    -------
    geo : tigre.utilities.geometry.Geometry
        TIGRE's geometry. RTK's detector offsets become ``offDetector``, its in-plane angle
        ``rotDetector``, and its source offset ``COR`` when it is a constant shift along u
        with no in-plane or out-of-plane angles, and ``offOrigin`` otherwise. ``DSD`` and
        ``DSO`` are one number when all projections share them. The volume covers the field
        of view, in cubic voxels the size of a detector pixel at the isocentre, but at most
        512 voxels across: change ``geo.nVoxel``, ``geo.dVoxel`` and ``geo.sVoxel`` for
        another grid.
    angles : numpy.ndarray
        Projection angles in radians, shape ``(N,)``, unwrapped so they do not jump by 2 pi.
        Shape ``(N, 3)`` if the scan has out-of-plane angles.

    See also
    --------
    tigre_geo_to_rtk_geo : the reverse conversion.
    """
    names = [
        "GantryAngle",
        "OutOfPlaneAngle",
        "InPlaneAngle",
        "SourceOffsetX",
        "SourceOffsetY",
        "ProjectionOffsetX",
        "ProjectionOffsetY",
        "SourceToIsocenterDistance",
        "SourceToDetectorDistance",
    ]
    for name in ("SourceToIsocenterDistance", "SourceToDetectorDistance"):
        if name not in rtk:
            raise ValueError(f"rtk_geo_to_tigre_geo: RTK's {name} is needed")
    n = max(np.size(rtk[name]) for name in names if name in rtk)
    p = {
        name: np.broadcast_to(np.ravel(np.asarray(rtk.get(name, 0.0), dtype=float)), (n,))
        for name in names
    }
    if np.any(p["SourceToDetectorDistance"] == 0):
        raise NotImplementedError(
            "rtk_geo_to_tigre_geo: parallel-beam RTK geometries (SourceToDetectorDistance = 0) "
            "are not supported yet"
        )

    nv, nu = (int(x) for x in nDetector)
    dv, du = (float(x) for x in dDetector)
    if detector_origin is None:
        detector_origin = (-(nu - 1) / 2 * du, -(nv - 1) / 2 * dv)
    # where the detector's centre is in RTK's detector coordinates
    centre_u = detector_origin[0] + (nu - 1) / 2 * du
    centre_v = detector_origin[1] + (nv - 1) / 2 * dv

    gantry = np.radians(p["GantryAngle"])
    out_of_plane = np.radians(p["OutOfPlaneAngle"])
    in_plane = np.radians(p["InPlaneAngle"])
    sox, soy = p["SourceOffsetX"], p["SourceOffsetY"]
    pox, poy = p["ProjectionOffsetX"], p["ProjectionOffsetY"]

    # RTK's in-plane angle turns source and detector about the line through the isocentre; in
    # TIGRE it turns the detector about its centre (rotDetector), so the offsets are turned with it.
    c, s = np.cos(in_plane), np.sin(in_plane)
    off_u = centre_u + pox - sox
    off_v = centre_v + poy - soy
    src_u = c * sox - s * soy
    src_v = s * sox + c * soy
    # TIGRE's source is on that line, so RTK's source offset becomes a shift of the volume. A
    # constant offset along u with no rotations is a centre-of-rotation shift, which TIGRE's
    # projectors and backprojectors only agree on without detector rotation or out-of-plane angles.
    cor = 0.0
    if not np.any(in_plane) and not np.any(out_of_plane) and np.all(src_u == src_u[0]):
        cor, src_u = src_u[0], np.zeros_like(src_u)
    # The rest of the source offset in TIGRE's world: Rz(gantry) Ry(out_of_plane) (0, src_u, src_v)
    cg, sg = np.cos(gantry), np.sin(gantry)
    co, so = np.cos(out_of_plane), np.sin(out_of_plane)
    x = so * src_v
    shift = np.stack([cg * x - sg * src_u, sg * x + cg * src_u, co * src_v], axis=1)

    geo = Geometry()
    geo.mode = "cone"
    # one value when all projections share it, as in the other loaders
    dso, dsd = p["SourceToIsocenterDistance"], p["SourceToDetectorDistance"]
    geo.DSO = dso[0] if np.all(dso == dso[0]) else dso.copy()
    geo.DSD = dsd[0] if np.all(dsd == dsd[0]) else dsd.copy()
    geo.nDetector = np.array([nv, nu])
    geo.dDetector = np.array([dv, du], dtype=float)
    geo.sDetector = geo.nDetector * geo.dDetector
    geo.offDetector = np.stack([c * off_v + s * off_u, c * off_u - s * off_v], axis=1)
    geo.offOrigin = -shift[:, ::-1]  # TIGRE's Python order is (z, y, x)
    geo.rotDetector = np.stack([in_plane, np.zeros(n), np.zeros(n)], axis=1)
    geo.COR = cor
    geo.accuracy = 0.5

    # Default volume: the field of view, in cubic voxels the size of a pixel at the isocentre,
    # but at most 512 across
    magnification = np.mean(geo.DSD / geo.DSO)
    radius = (np.max(np.abs(geo.offDetector[:, 1])) + nu * du / 2) / magnification
    height = nv * dv / magnification
    voxel = max(min(du, dv) / magnification, 2 * radius / 512)
    n_xy = int(np.ceil(2 * radius / voxel))
    geo.nVoxel = np.array([int(np.ceil(height / voxel)), n_xy, n_xy])
    geo.dVoxel = np.array([voxel, voxel, voxel])
    geo.sVoxel = geo.nVoxel * geo.dVoxel

    angles = np.unwrap(gantry)
    if np.any(out_of_plane != 0):
        angles = np.stack([angles, out_of_plane, np.zeros(n)], axis=1)
    return geo, angles


def tigre_geo_to_rtk_geo(geo, angles):
    """Convert TIGRE's cone-beam geometry and angles to RTK's parameters.

    Every flat-detector cone-beam geometry TIGRE describes has an RTK equivalent: each
    projection's source and detector are placed as TIGRE's projectors place them (angles,
    ``offOrigin``, ``offDetector``, ``rotDetector`` and ``COR``), and RTK's nine parameters are
    found from those positions.

    Parameters
    ----------
    geo : tigre.utilities.geometry.Geometry
        TIGRE's geometry, with ``mode = "cone"``.
    angles : numpy.ndarray
        Projection angles in radians, shape ``(N,)``, or ``(N, 3)`` for TIGRE's ZYZ angles.

    Returns
    -------
    rtk : dict
        RTK's parameters, one value per projection, named as in its ``geometry.xml``:
        ``GantryAngle``, ``OutOfPlaneAngle``, ``InPlaneAngle`` (degrees, the gantry angle
        between 0 and 360), ``SourceOffsetX``, ``SourceOffsetY``, ``ProjectionOffsetX``,
        ``ProjectionOffsetY``, ``SourceToIsocenterDistance`` and ``SourceToDetectorDistance``
        (mm).
    detector_origin : tuple of float
        Where the first pixel is in RTK's detector coordinates, (u, v) in mm, for the
        projections' MetaImage file (its ``Offset``): the detector centred.

    See also
    --------
    rtk_geo_to_tigre_geo : the reverse conversion.
    """
    if getattr(geo, "mode", "cone") != "cone":
        raise NotImplementedError("tigre_geo_to_rtk_geo: only cone-beam geometries are supported")
    angles = np.asarray(angles, dtype=float)
    if angles.ndim == 1:
        angles = np.stack([angles, np.zeros_like(angles), np.zeros_like(angles)], axis=1)
    n = angles.shape[0]

    def per_projection(value, k):
        return np.broadcast_to(np.asarray(value, dtype=float).reshape(-1, k), (n, k))

    off_origin = per_projection(geo.offOrigin, 3)[:, ::-1]  # (x, y, z)
    off_detector = per_projection(geo.offDetector, 2)  # (v, u)
    rot_detector = per_projection(geo.rotDetector, 3)  # (yaw, pitch, roll)
    dso = per_projection(geo.DSO, 1)[:, 0]
    dsd = per_projection(geo.DSD, 1)[:, 0]
    cor = per_projection(getattr(geo, "COR", 0.0), 1)[:, 0]
    (nv, nu), (dv, du) = geo.nDetector, geo.dDetector

    def rx(a):
        return np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])

    def ry(a):
        return np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])

    def rz(a):
        return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])

    to_rtk = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])  # RTK (x, y, z) = TIGRE (y, z, x)
    names = [
        "GantryAngle",
        "OutOfPlaneAngle",
        "InPlaneAngle",
        "SourceOffsetX",
        "SourceOffsetY",
        "ProjectionOffsetX",
        "ProjectionOffsetY",
        "SourceToIsocenterDistance",
        "SourceToDetectorDistance",
    ]
    rtk = {name: np.zeros(n) for name in names}
    for i in range(n):
        # Source, detector centre and detector axes, placed as TIGRE's projectors place them
        # (computeDeltas_Siddon in Common/CUDA/Siddon_projection.cu)
        alpha, theta, psi = angles[i]
        euler = rz(alpha) @ ry(theta) @ rz(psi)
        yaw, pitch, roll = rot_detector[i]
        detector = euler @ rz(roll) @ ry(pitch) @ rx(yaw)
        shift = off_origin[i] - cor[i] * np.array([-np.sin(alpha), np.cos(alpha), 0])
        source = euler @ [dso[i], 0, 0] - shift
        centre = euler @ [dso[i] - dsd[i], off_detector[i, 1], off_detector[i, 0]] - shift

        # RTK's rotation takes the detector's u and v axes to x and y, and its normal (towards
        # the source) to z: its rows are those three directions, in RTK's axes
        u_axis, v_axis = to_rtk @ detector[:, 1], to_rtk @ detector[:, 2]
        rotation = np.stack([u_axis, v_axis, np.cross(u_axis, v_axis)])
        # rotation = Rz(-in plane) Rx(-out of plane) Ry(-gantry)
        out_of_plane = -np.arcsin(np.clip(rotation[2, 1], -1, 1))
        gantry = -np.arctan2(-rotation[2, 0], rotation[2, 2])
        in_plane = -np.arctan2(-rotation[0, 1], rotation[1, 1])

        # In the rotated frame the source is at (SourceOffsetX, SourceOffsetY, SID), the detector
        # plane at z = SID - SDD, and the detector's centre at (ProjectionOffsetX,
        # ProjectionOffsetY)
        s = rotation @ to_rtk @ source
        d = rotation @ to_rtk @ centre
        rtk["GantryAngle"][i] = np.degrees(gantry) % 360
        rtk["OutOfPlaneAngle"][i] = np.degrees(out_of_plane)
        rtk["InPlaneAngle"][i] = np.degrees(in_plane)
        rtk["SourceOffsetX"][i], rtk["SourceOffsetY"][i] = s[0], s[1]
        rtk["ProjectionOffsetX"][i], rtk["ProjectionOffsetY"][i] = d[0], d[1]
        rtk["SourceToIsocenterDistance"][i] = s[2]
        rtk["SourceToDetectorDistance"][i] = s[2] - d[2]
    detector_origin = (-(nu - 1) / 2 * du, -(nv - 1) / 2 * dv)
    return rtk, detector_origin
