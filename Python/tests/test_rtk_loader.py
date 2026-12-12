"""RTKDataLoader: reading MetaImage projections and converting them to line integrals (CPU only).

The files are written here with numpy and zlib, in the layouts RTK and ITK
write: a single .mha (compressed or not) and a .mhd header with a separate
data file.
"""

import zlib

import numpy as np
import pytest

from tigre.utilities.io import loadRTKProjections, read_metaimage


def write_scan_file(tmp_path, data, kind):
    """Write data (shape (n, nv, nu)) as a MetaImage file of the given kind; return its path."""
    big_endian = kind == "mhd big-endian"
    raw = data.astype(data.dtype.newbyteorder(">" if big_endian else "<")).tobytes()
    if kind == "mha compressed":
        raw = zlib.compress(raw)
    header = [
        "ObjectType = Image",
        "NDims = 3",
        f"BinaryDataByteOrderMSB = {big_endian}",
        f"CompressedData = {kind == 'mha compressed'}",
        "ElementSpacing = 0.8 0.8 1",
        "DimSize = " + " ".join(str(n) for n in data.shape[::-1]),
        "ElementType = " + {"u2": "MET_USHORT", "f4": "MET_FLOAT"}[data.dtype.str[1:]],
    ]
    if kind.startswith("mhd"):
        (tmp_path / "proj.raw").write_bytes(raw)
        path = tmp_path / "proj.mhd"
        path.write_text("\n".join(header + ["ElementDataFile = proj.raw"]) + "\n")
    else:
        path = tmp_path / "proj.mha"
        path.write_bytes(("\n".join(header + ["ElementDataFile = LOCAL"]) + "\n").encode() + raw)
    return path


@pytest.mark.parametrize("kind", ["mha", "mha compressed", "mhd big-endian"])
def test_read_metaimage(tmp_path, kind):
    data = np.arange(4 * 3 * 5, dtype=np.uint16).reshape(4, 3, 5) * 7
    out, header = read_metaimage(write_scan_file(tmp_path, data, kind))
    assert out.shape == (4, 3, 5)
    np.testing.assert_array_equal(out, data)
    assert header["ElementSpacing"] == "0.8 0.8 1"


def test_projections_to_line_integrals(tmp_path):
    counts = np.full((6, 3, 5), 1000, dtype=np.uint16)
    counts[:, 1, 2] = 100
    path = write_scan_file(tmp_path, counts, "mha compressed")

    proj, indices = loadRTKProjections(path, I0=1000.0, sampling="step", sampling_step=2)
    np.testing.assert_array_equal(indices, [0, 2, 4])
    assert proj.dtype == np.float32 and proj.shape == (3, 3, 5)
    np.testing.assert_allclose(proj[:, 1, 2], np.log(10), rtol=1e-6)
    np.testing.assert_allclose(proj[:, 0, 0], 0, atol=1e-7)

    # floating-point projections are line integrals already, unless I0 is given
    path = write_scan_file(tmp_path, proj, "mha")
    again, _ = loadRTKProjections(path)
    np.testing.assert_array_equal(again, proj)


def write_rtk_scan(tmp_path, params, nu=40, nv=30, origin=(-14.0, -9.0)):
    """Write an RTK geometry file, with RTK's matrices, and a projections header."""
    from tigre.utilities.io.RTKDataLoader import rtkMatrix

    rows = []
    for p in params:
        tags = "".join(f"<{k}>{v!r}</{k}>" for k, v in p.items() if k not in ("sid", "sdd"))
        matrix = " ".join(repr(float(x)) for x in rtkMatrix(full_parameters(p)).ravel())
        rows.append(f"<Projection>{tags}<Matrix>{matrix}</Matrix></Projection>")
    (tmp_path / "geometry.xml").write_text(
        '<?xml version="1.0"?><!DOCTYPE RTKGEOMETRY><RTKThreeDCircularGeometry version="3">'
        "<SourceToIsocenterDistance>1000</SourceToIsocenterDistance>"
        "<SourceToDetectorDistance>1500</SourceToDetectorDistance>"
        + "".join(rows)
        + "</RTKThreeDCircularGeometry>"
    )
    (tmp_path / "projections.mhd").write_text(
        f"NDims = 3\nDimSize = {nu} {nv} {len(params)}\nElementSpacing = 0.7 0.9 1\n"
        f"Offset = {origin[0]} {origin[1]} 0\nElementType = MET_USHORT\nElementDataFile = p.raw\n"
    )
    return tmp_path, nu, nv, origin


def full_parameters(p):
    names = ["GantryAngle", "OutOfPlaneAngle", "InPlaneAngle", "SourceOffsetX", "SourceOffsetY"]
    names += ["ProjectionOffsetX", "ProjectionOffsetY"]
    full = {k: p.get(k, 0.0) for k in names}
    full.update(SourceToIsocenterDistance=1000.0, SourceToDetectorDistance=1500.0)
    return full


def tigre_pixel(geo, angles, i, point):
    """Where the ray from TIGRE's source through point (x, y, z) meets the detector: (column, row).

    Follows how TIGRE's projectors place the source and detector (computeDeltas_Siddon in
    Common/CUDA/Siddon_projection.cu): detector rotated about its centre (rotDetector), moved by
    offDetector, then everything rotated by the ZYZ angles, moved by -offOrigin, and source and
    detector moved by COR along (-sin(alpha), cos(alpha), 0).
    """

    def rz(a):
        return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])

    def ry(a):
        return np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])

    def rx(a):
        return np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])

    a = np.atleast_2d(angles)[i] if np.ndim(angles) == 2 else (angles[i], 0, 0)
    euler = rz(a[0]) @ ry(a[1]) @ rz(a[2])
    yaw, pitch, roll = geo.rotDetector[i]
    detector = euler @ rz(roll) @ ry(pitch) @ rx(yaw)
    shift = geo.offOrigin[i][::-1] - geo.COR * np.array([-np.sin(a[0]), np.cos(a[0]), 0])
    dso, dsd = (np.ravel(d)[i if np.size(d) > 1 else 0] for d in (geo.DSO, geo.DSD))
    source = euler @ [dso, 0, 0] - shift
    centre = euler @ [dso - dsd, geo.offDetector[i][1], geo.offDetector[i][0]] - shift
    # source + t (point - source) = centre + a u + b v
    a_, b_, t = np.linalg.solve(
        np.stack([detector[:, 1], detector[:, 2], source - point], axis=1), source - centre
    )
    (nv, nu), (dv, du) = geo.nDetector, geo.dDetector
    return a_ / du + (nu - 1) / 2, b_ / dv + (nv - 1) / 2


@pytest.mark.parametrize(
    "extra",
    [
        {},
        {"SourceOffsetX": 6.0, "SourceOffsetY": -3.0},
        {"InPlaneAngle": 4.0, "SourceOffsetX": 6.0, "SourceOffsetY": -3.0},
        {"OutOfPlaneAngle": 7.0, "InPlaneAngle": -2.5, "SourceOffsetX": -4.0},
    ],
    ids=["detector offsets", "source offset (COR)", "in-plane angle", "out-of-plane angle"],
)
def test_rtk_geometry_matches_rtk_matrices(tmp_path, extra):
    """Rays through TIGRE's converted geometry hit the same pixels as RTK's projection matrices."""
    from tigre.utilities.io.RTKDataLoader import rtkMatrix, readRTKGeometry

    params = [
        dict(GantryAngle=g, ProjectionOffsetX=ox, ProjectionOffsetY=oy, **extra)
        for g, ox, oy in [(350.0, -110.0, 1.5), (10.0, -111.0, 0.5), (185.0, -109.0, 2.5)]
    ]
    folder, nu, nv, origin = write_rtk_scan(tmp_path, params)
    geo, angles = readRTKGeometry(folder / "geometry.xml", folder / "projections.mhd")
    np.testing.assert_allclose(
        np.ravel(angles)[:1] if angles.ndim == 1 else angles[0, 0], [np.radians(350)]
    )
    assert angles.ndim == (2 if "OutOfPlaneAngle" in extra else 1)
    assert geo.COR == (6.0 if set(extra) == {"SourceOffsetX", "SourceOffsetY"} else 0)
    if angles.ndim == 1:
        assert np.all(np.diff(angles) > 0)  # unwrapped through 360 degrees

    rng = np.random.default_rng(0)
    for i, p in enumerate(params):
        matrix = rtkMatrix(full_parameters(p))
        for x, y, z in rng.uniform(-60, 60, size=(5, 3)):  # TIGRE (x, y, z) = RTK (z, x, y)
            h = matrix @ [y, z, x, 1]
            expected = ((h[0] / h[2] - origin[0]) / 0.7, (h[1] / h[2] - origin[1]) / 0.9)
            np.testing.assert_allclose(
                tigre_pixel(geo, angles, i, np.array([x, y, z])), expected, atol=1e-6
            )


def test_tigre_geo_to_rtk_geo_and_back():
    """A TIGRE geometry with every per-projection parameter, converted to RTK's and back, keeps
    every ray on the same pixel."""
    from tigre.utilities.geometry import Geometry
    from tigre.utilities.io.RTKDataLoader import rtkMatrix
    from tigre.utilities.rtk_geometry import rtk_geo_to_tigre_geo, tigre_geo_to_rtk_geo

    rng = np.random.default_rng(1)
    n = 4
    geo = Geometry()
    geo.mode = "cone"
    geo.DSO, geo.DSD = 1000.0, np.array([1500.0, 1490.0, 1510.0, 1500.0])
    geo.nDetector, geo.dDetector = np.array([30, 40]), np.array([0.9, 0.7])
    geo.offDetector = rng.uniform(-20, 20, (n, 2))
    geo.offOrigin = rng.uniform(-10, 10, (n, 3))
    geo.rotDetector = rng.uniform(-0.1, 0.1, (n, 3))
    geo.COR = 3.0
    angles = np.stack([np.radians([10, 100, 200, 300]), rng.uniform(-0.2, 0.2, n),
                       rng.uniform(-0.2, 0.2, n)], axis=1)

    rtk, origin = tigre_geo_to_rtk_geo(geo, angles)
    back, back_angles = rtk_geo_to_tigre_geo(rtk, geo.nDetector, geo.dDetector, origin)
    for i in range(n):
        matrix = rtkMatrix({k: v[i] for k, v in rtk.items()})
        for x, y, z in rng.uniform(-40, 40, size=(5, 3)):
            h = matrix @ [y, z, x, 1]  # TIGRE (x, y, z) = RTK (z, x, y)
            in_rtk = ((h[0] / h[2] - origin[0]) / 0.7, (h[1] / h[2] - origin[1]) / 0.9)
            point = np.array([x, y, z])
            np.testing.assert_allclose(tigre_pixel(geo, angles, i, point), in_rtk, atol=1e-6)
            np.testing.assert_allclose(tigre_pixel(back, back_angles, i, point), in_rtk, atol=1e-6)
