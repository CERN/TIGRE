"""save_volume writes NRRD files with the right values, voxel size and origin (CPU only)."""

import gzip
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

path = Path(__file__).resolve().parents[1] / "tigre/utilities/io/save_volume.py"
spec = importlib.util.spec_from_file_location("save_volume_under_test", path)
save_volume_module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(save_volume_module)


def _read_nrrd(filename):
    raw = Path(filename).read_bytes()
    head, data = raw.split(b"\n\n", 1)
    fields = dict(
        line.split(": ", 1) for line in head.decode().splitlines()[1:] if not line.startswith("#")
    )
    if "data file" in fields:
        data = (Path(filename).parent / fields["data file"]).read_bytes()
    if fields["encoding"] == "gzip":
        data = gzip.decompress(data)
    nx, ny, nz = map(int, fields["sizes"].split())
    img = np.frombuffer(data, dtype="<f4").reshape(nz, ny, nx)
    vec = lambda s: np.array(s.strip("()").split(","), dtype=float)
    spacing = np.array([vec(d)[i] for i, d in enumerate(fields["space directions"].split())])
    return img, spacing, vec(fields["space origin"])


@pytest.mark.parametrize("name, compress", [("vol.nrrd", False), ("vol.nhdr", True)])
def test_round_trip(tmp_path, name, compress):
    img = np.random.default_rng(0).random((4, 5, 6), dtype=np.float32)  # (z, y, x)
    geo = SimpleNamespace(
        nVoxel=np.array([4, 5, 6]),
        dVoxel=np.array([3.0, 2.0, 1.0]),  # (z, y, x)
        offOrigin=np.array([10.0, 0.0, -5.0]),  # image centre, (z, y, x)
    )
    save_volume_module.save_volume(img, geo, tmp_path / name, compress=compress)

    back, spacing, origin = _read_nrrd(tmp_path / name)
    np.testing.assert_array_equal(back, img)
    np.testing.assert_allclose(spacing, [1.0, 2.0, 3.0])  # (x, y, z)
    # first voxel centre = centre - size/2 + voxel/2, in (x, y, z)
    np.testing.assert_allclose(origin, [-5 - 3 + 0.5, 0 - 5 + 1, 10 - 6 + 1.5])
