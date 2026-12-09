"""RTKDataLoader: reading MetaImage projections and converting them to line integrals (CPU only).

The files are written here with numpy and zlib, in the layouts RTK and ITK
write: a single .mha (compressed or not) and a .mhd header with a separate
data file.
"""

import zlib

import numpy as np
import pytest

from tigre.utilities.io import loadRTKProjections, read_metaimage


def _write(tmp_path, data, kind):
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
    out, header = read_metaimage(_write(tmp_path, data, kind))
    assert out.shape == (4, 3, 5)
    np.testing.assert_array_equal(out, data)
    assert header["ElementSpacing"] == "0.8 0.8 1"


def test_projections_to_line_integrals(tmp_path):
    counts = np.full((6, 3, 5), 1000, dtype=np.uint16)
    counts[:, 1, 2] = 100
    path = _write(tmp_path, counts, "mha compressed")

    proj, indices = loadRTKProjections(path, I0=1000.0, sampling="step", sampling_step=2)
    np.testing.assert_array_equal(indices, [0, 2, 4])
    assert proj.dtype == np.float32 and proj.shape == (3, 3, 5)
    np.testing.assert_allclose(proj[:, 1, 2], np.log(10), rtol=1e-6)
    np.testing.assert_allclose(proj[:, 0, 0], 0, atol=1e-7)

    # floating-point projections are line integrals already, unless I0 is given
    path = _write(tmp_path, proj, "mha")
    again, _ = loadRTKProjections(path)
    np.testing.assert_array_equal(again, proj)
