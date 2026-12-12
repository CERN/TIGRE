"""Read ITK MetaImage files (``.mha``, or ``.mhd`` with a separate data file).

Written for TIGRE from ITK's MetaIO documentation,
https://docs.itk.org/en/latest/learn/metaio.html. The documentation does not
describe compressed data: ITK writes it as one zlib stream, which is how this
reads it (checked against files written by ITK).
Used by :func:`RTKDataLoader`.
"""

from pathlib import Path
import zlib

import numpy as np

def read_metaimage(filename, header_only=False):
    """Read an ITK MetaImage file into a numpy array.

    Reads ``.mha`` files (header and data in one file) and ``.mhd`` files
    (header only, data in the file named by ``ElementDataFile``), compressed
    (zlib) or not, in either byte order. Data stored in a list of files,
    images with more than one value per pixel and ASCII data are not
    supported.

    Parameters
    ----------
    filename : str or pathlib.Path
        The ``.mha`` or ``.mhd`` file.
    header_only : bool, optional
        Read the header only, and return ``None`` for the data. Default False.

    Returns
    -------
    data : numpy.ndarray or None
        The image, in the type it is stored in. Its axes are reversed from
        the order in ``DimSize``, so for a stack of projections with
        ``DimSize = nu nv n`` the shape is ``(n, nv, nu)``.
    header : dict
        The header fields as strings, for example ``header["ElementSpacing"]``.
    """
    filename = Path(filename)
    header, data_start = _read_header(filename)
    if header_only:
        return None, header

    # MetaImage element types and the numpy types they are stored as
    element_types = {
        "MET_CHAR": "i1",
        "MET_UCHAR": "u1",
        "MET_SHORT": "i2",
        "MET_USHORT": "u2",
        "MET_INT": "i4",
        "MET_UINT": "u4",
        "MET_LONG": "i4",
        "MET_ULONG": "u4",
        "MET_LONG_LONG": "i8",
        "MET_ULONG_LONG": "u8",
        "MET_FLOAT": "f4",
        "MET_DOUBLE": "f8",
    }
    for key in ("NDims", "DimSize", "ElementType", "ElementDataFile"):
        if key not in header:
            raise ValueError(f"{filename}: MetaImage header has no {key}")
    if header["ElementType"] not in element_types:
        raise ValueError(f"{filename}: unsupported ElementType {header['ElementType']}")
    if int(header.get("ElementNumberOfChannels", "1")) != 1:
        raise ValueError(f"{filename}: images with more than one value per pixel are not supported")
    if not _is_true(header.get("BinaryData", "True")):
        raise ValueError(f"{filename}: ASCII MetaImage data is not supported")

    shape = tuple(int(n) for n in header["DimSize"].split())[::-1]
    if len(shape) != int(header["NDims"]):
        raise ValueError(f"{filename}: DimSize does not have NDims values")
    msb = header.get("BinaryDataByteOrderMSB", header.get("ElementByteOrderMSB", "False"))
    dtype = np.dtype((">" if _is_true(msb) else "<") + element_types[header["ElementType"]])
    count = int(np.prod(shape))
    compressed = _is_true(header.get("CompressedData", "False"))

    data_file = header["ElementDataFile"]
    if data_file == "LOCAL":
        path, offset = filename, data_start
    elif data_file.startswith("LIST") or "%" in data_file:
        raise ValueError(f"{filename}: data split over several files is not supported")
    else:
        path = filename.parent / data_file
        offset = int(header.get("HeaderSize", "0"))
        if offset == -1:  # the data is at the end of the file
            offset = path.stat().st_size - count * dtype.itemsize

    if compressed:
        data = _read_compressed(path, offset, count, dtype)
    else:
        data = np.fromfile(path, dtype=dtype, count=count, offset=offset)
        if data.size != count:
            raise ValueError(f"{path}: file is shorter than the header says")
    return data.reshape(shape), header


def _read_header(filename):
    """Header fields up to ElementDataFile, and where the data starts in the file."""
    header = {}
    with open(filename, "rb") as f:
        while True:
            line = f.readline()
            if not line:
                raise ValueError(f"{filename}: not a MetaImage file (no ElementDataFile line)")
            key, sep, value = line.decode("latin-1").partition("=")
            if not sep:
                continue
            header[key.strip()] = value.strip()
            if key.strip() == "ElementDataFile":
                return header, f.tell()


def _read_compressed(path, offset, count, dtype):
    """Decompress zlib data into a preallocated array, a chunk at a time."""
    out = np.empty(count, dtype=dtype)
    buf = out.view(np.uint8)
    pos = 0
    inflater = zlib.decompressobj()
    with open(path, "rb") as f:
        f.seek(offset)
        while not inflater.eof:
            chunk = f.read(16 * 2**20)  # 16 MB at a time
            if not chunk:
                break
            while chunk:
                piece = inflater.decompress(chunk, buf.size - pos + 1)
                if pos + len(piece) > buf.size:
                    raise ValueError(f"{path}: compressed data is longer than the header says")
                buf[pos : pos + len(piece)] = np.frombuffer(piece, np.uint8)
                pos += len(piece)
                chunk = inflater.unconsumed_tail
    if pos != buf.size:
        raise ValueError(f"{path}: compressed data is shorter than the header says")
    return out


def _is_true(value):
    return value.strip().lower() == "true"
