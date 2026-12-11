"""SYCL build: the TV regularisers and Ax/Atb with little device memory.

TIGRE_SYCL_MEMORY_LIMIT_MB caps the memory the SYCL build plans with, so the
image-splitting and "out of memory" paths of #864 (TV) and 1a36447 (Ax/Atb)
run on any SYCL device, including the CPU device in CI. Each case runs in a
subprocess, since the limit is read from the environment.

What a split result should be (as in test_tv_low_memory.py for the CUDA build):
- minTV/AwminTV: close to the unsplit result; each piece is normalised by its
  own gradient norm, as in the CUDA build.
- tvdenoise: the unsplit result (every voxel's update depends only on its
  neighbours; split halos as in #863, test_tv_low_memory.py for the CUDA build).
- Ax (interpolated), Atb: the unsplit result.
- Ax (Siddon): the unsplit result up to rounding, since the pieces add up in a
  different order (as in test_siddon_split.py for the CUDA build, #859). A ray
  that runs exactly in the plane between two pieces is still dropped (CUDA and
  SYCL alike): with pieces of 2 slices, the central detector row lies in one.
"""

import os
import subprocess
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.gpu

_gpuUtils = pytest.importorskip("tigre.utilities.cuda_interface._gpuUtils")
if getattr(_gpuUtils, "getBackend", lambda: "cuda")() != "sycl":
    pytest.skip("SYCL build only (TIGRE_SYCL_MEMORY_LIMIT_MB)", allow_module_level=True)

SCRIPT = r"""
import sys
import numpy as np
import tigre
from tigre.utilities.cuda_interface._minTV import minTV
from tigre.utilities.cuda_interface._AwminTV import AwminTV
from tigre.utilities.cuda_interface._tv_proximal import tvdenoise

img = np.random.default_rng(0).random((64, 256, 256), dtype=np.float32)  # 16 MB, 256 kB per slice
geo = tigre.geometry(mode="cone", default=True, nVoxel=np.array(img.shape))
geo.sVoxel = np.array([64.0, 256.0, 256.0])
geo.dVoxel = geo.sVoxel / geo.nVoxel
geo.nDetector = np.array([61, 67])
geo.dDetector = geo.sDetector / geo.nDetector
angles = np.linspace(0, 2 * np.pi, 8, endpoint=False, dtype=np.float32)
calls = {
    "minTV": lambda: minTV(img, 0.05, 5),
    "AwminTV": lambda: AwminTV(img, 0.05, 5, -0.005),
    "tvdenoise": lambda: tvdenoise(img, 10, 15.0),
    "Ax": lambda: tigre.Ax(img, geo, angles, "interpolated"),
    "AxSiddon": lambda: tigre.Ax(img, geo, angles, "Siddon"),
    "Atb": lambda: tigre.Atb(np.ones((len(angles), 61, 67), dtype=np.float32), geo, angles),
}
out = {}
for name, call in calls.items():
    try:
        out[name] = call()
    except RuntimeError as err:
        out[name] = np.array(str(err))
np.savez(sys.argv[1], **out)
"""


def _run(tmp_path, limit_mb):
    script = tmp_path / "low_memory.py"
    script.write_text(SCRIPT)
    out = tmp_path / "out_{}.npz".format(limit_mb)
    env = dict(os.environ)
    env.pop("TIGRE_SYCL_MEMORY_LIMIT_MB", None)
    if limit_mb is not None:
        env["TIGRE_SYCL_MEMORY_LIMIT_MB"] = str(limit_mb)
    subprocess.run([sys.executable, str(script), str(out)], env=env, check=True, timeout=600)
    return dict(np.load(out))


@pytest.fixture(scope="module")
def unlimited(tmp_path_factory):
    return _run(tmp_path_factory.mktemp("unlimited"), None)


def _assert_close(name, result, ref, finite_only=()):
    assert result.dtype == np.float32, (name, str(result))
    assert np.isfinite(result).all(), name
    assert result.shape == ref.shape, name
    if name in finite_only:
        return  # see the module docstring
    diff = np.abs(result - ref).max() / np.abs(ref).max()
    tolerance = {"minTV": 5e-2, "AwminTV": 5e-2, "AxSiddon": 1e-4, "tvdenoise": 1e-6}.get(
        name, 1e-5
    )
    assert diff < tolerance, (name, diff)


def _assert_out_of_memory(name, result):
    assert result.dtype.kind == "U", (name, "did not raise")
    assert "out of memory" in str(result), (name, str(result))


def test_split_results_match_the_unsplit_ones(tmp_path, unlimited):
    # 24 MB: the TV functions (3 or 5 images) and Ax (image and projection buffers) split.
    split = _run(tmp_path, 24)
    for name, ref in unlimited.items():
        _assert_close(name, split[name], ref)


def test_many_image_pieces(tmp_path, unlimited):
    # 2 MB: Ax splits the 64 slices into 11 pieces of 6 (12 pieces of 6 would leave the
    # last one with a negative number of slices), Atb splits too. The TV functions'
    # smallest working set (about 4 MB) does not fit.
    result = _run(tmp_path, 2)
    for name in ("Ax", "AxSiddon", "Atb"):
        _assert_close(name, result[name], unlimited[name])
    for name in ("minTV", "AwminTV", "tvdenoise"):
        _assert_out_of_memory(name, result[name])


def test_too_little_memory_raises_out_of_memory(tmp_path, unlimited):
    # 1 MB: less than Atb's smallest working set too (projection buffers and one slice).
    # Ax still fits its buffers and one slice, in pieces of 2 slices; the central detector
    # row then runs in the plane between two pieces, which Siddon drops.
    result = _run(tmp_path, 1)
    for name in ("minTV", "AwminTV", "tvdenoise", "Atb"):
        _assert_out_of_memory(name, result[name])
    for name in ("Ax", "AxSiddon"):
        _assert_close(name, result[name], unlimited[name], finite_only=("AxSiddon",))


# A 16 MB image (64 slices, 256 kB each) and the small detector of SCRIPT.
# PROJ_PER_BLOCK is 9 in the cone projectors; one block is then ~0.14 MB.
_MEM_IMAGE = 64 * 256 * 256 * 4
_MEM_SLICE = 256 * 256 * 4
_MEM_PROJ_BLOCK = 9 * 61 * 67 * 4


def _expected_splits(mem_budget, max_alloc):
    # Same rule as tigreSyclImageSplits, then the no-empty-piece rounding the
    # projectors apply before allocating.
    n_voxel_z = 64
    if (
        _MEM_IMAGE + 2 * _MEM_PROJ_BLOCK < mem_budget
        and _MEM_IMAGE <= max_alloc
        and _MEM_PROJ_BLOCK <= max_alloc
    ):
        splits = 1
    else:
        if _MEM_SLICE > max_alloc or _MEM_PROJ_BLOCK > max_alloc:
            raise AssertionError("cannot even allocate one slice")
        if mem_budget <= 4 * _MEM_PROJ_BLOCK + _MEM_SLICE:
            raise AssertionError("budget too small for one slice")
        max_piece = min(mem_budget - 4 * _MEM_PROJ_BLOCK, max_alloc)
        splits = (_MEM_IMAGE + max_piece - 1) // max_piece
        splits = min(max(splits, 1), n_voxel_z)
    splits = (
        n_voxel_z
        + (n_voxel_z + splits - 1) // splits
        - 1
    ) // ((n_voxel_z + splits - 1) // splits)
    return splits


def _run_logged(tmp_path, name, limit_mb=None, max_alloc_mb=None):
    script = tmp_path / "low_memory.py"
    script.write_text(SCRIPT)
    out = tmp_path / "out_{}.npz".format(name)
    env = dict(os.environ)
    env.pop("TIGRE_SYCL_MEMORY_LIMIT_MB", None)
    env.pop("TIGRE_SYCL_MAX_ALLOC_MB", None)
    env["TIGRE_SYCL_SPLIT_LOG"] = "1"
    if limit_mb is not None:
        env["TIGRE_SYCL_MEMORY_LIMIT_MB"] = str(limit_mb)
    if max_alloc_mb is not None:
        env["TIGRE_SYCL_MAX_ALLOC_MB"] = str(max_alloc_mb)
    result = subprocess.run(
        [sys.executable, str(script), str(out)],
        env=env,
        check=True,
        timeout=600,
        capture_output=True,
        text=True,
    )
    logged = [
        int(line.split("=", 1)[1])
        for line in result.stderr.splitlines()
        if line.startswith("TIGRE_SYCL_SPLITS=")
    ]
    atb_logged = [
        tuple(int(x) for x in line.split("=", 1)[1].split(","))
        for line in result.stderr.splitlines()
        if line.startswith("TIGRE_SYCL_ATB_SPLITS=")
    ]
    return dict(np.load(out)), logged, atb_logged


def test_max_alloc_cap_splits_without_over_splitting_the_budget(tmp_path, unlimited):
    # 8 MB is enough for half the 16 MB image as a single allocation, so two
    # pieces suffice. Treating 8 MB as the total budget (MEMORY_LIMIT_MB)
    # leaves less after the projection buffers and needs a third piece.
    split, logged, atb_logged = _run_logged(tmp_path, "maxalloc8", max_alloc_mb=8)
    expected = _expected_splits(mem_budget=(1 << 62), max_alloc=8 << 20)
    assert expected == 2, expected
    assert logged == [expected, expected], logged  # interpolated and Siddon
    assert atb_logged == [(2, 1)], atb_logged
    # Interpolated and Atb match the unsplit result. Two equal pieces put the
    # split exactly on the mid-plane of this centred cone geometry, so Siddon
    # drops the centre detector row in both pieces (the same mid-plane miss as
    # in the CUDA split path, #859). Check Siddon against a 3-piece budget cap.
    _assert_close("Ax", split["Ax"], unlimited["Ax"])
    _assert_close("Atb", split["Atb"], unlimited["Atb"])

    budget, budget_logged, budget_atb = _run_logged(tmp_path, "limit8", limit_mb=8)
    for name, ref in unlimited.items():
        _assert_close(name, budget[name], ref)
    expected_budget = _expected_splits(mem_budget=8 << 20, max_alloc=(1 << 62))
    assert expected_budget > expected, (expected_budget, expected)
    assert budget_logged == [expected_budget, expected_budget], budget_logged
    assert budget_atb == [(3, 1)], budget_atb


def test_large_max_alloc_does_not_split_when_the_budget_fits(tmp_path, unlimited):
    # A generous per-allocation cap must not force a split of a 16 MB image
    # that already fits in the total budget.
    result, logged, atb_logged = _run_logged(tmp_path, "maxalloc64", max_alloc_mb=64)
    for name, ref in unlimited.items():
        _assert_close(name, result[name], ref)
    assert logged == [1, 1], logged
    assert atb_logged == [(1, 1)], atb_logged


def test_atb_splits_projections_to_respect_max_alloc(tmp_path):
    # 4 MB image and 2 MB projections (8 angles of 256x256): with max_alloc=1 MB,
    # both image and projections split even though the total budget easily fits.
    script = tmp_path / "atb_proj_split.py"
    script.write_text(
        "import sys, numpy as np, tigre\n"
        "geo = tigre.geometry(mode='cone', default=True, nVoxel=np.array([64, 128, 128]))\n"
        "geo.sVoxel = np.array([64.0, 128.0, 128.0])\n"
        "geo.dVoxel = geo.sVoxel / geo.nVoxel\n"
        "geo.nDetector = np.array([256, 256])\n"
        "geo.dDetector = geo.sDetector / geo.nDetector\n"
        "angles = np.linspace(0, 2 * np.pi, 8, endpoint=False, dtype=np.float32)\n"
        "proj = np.random.default_rng(1).random((8, 256, 256), dtype=np.float32)\n"
        "np.savez(sys.argv[1], Atb=tigre.Atb(proj, geo, angles))\n"
    )

    def run(tag, max_alloc_mb=None):
        out = tmp_path / f"{tag}.npz"
        env = dict(os.environ)
        env.pop("TIGRE_SYCL_MEMORY_LIMIT_MB", None)
        env.pop("TIGRE_SYCL_MAX_ALLOC_MB", None)
        env["TIGRE_SYCL_SPLIT_LOG"] = "1"
        if max_alloc_mb is not None:
            env["TIGRE_SYCL_MAX_ALLOC_MB"] = str(max_alloc_mb)
        r = subprocess.run(
            [sys.executable, str(script), str(out)],
            env=env,
            check=True,
            timeout=600,
            capture_output=True,
            text=True,
        )
        atb = [
            tuple(int(x) for x in ln.split("=", 1)[1].split(","))
            for ln in r.stderr.splitlines()
            if ln.startswith("TIGRE_SYCL_ATB_SPLITS=")
        ]
        return np.load(out)["Atb"], atb

    ref, ref_splits = run("ref")
    split, cap_splits = run("cap1", max_alloc_mb=1)
    assert ref_splits == [(1, 1)], ref_splits
    assert cap_splits == [(4, 2)], cap_splits
    _assert_close("Atb", split, ref)


TWO_DEVICES_SCRIPT = r"""
import numpy as np
from tigre.utilities.gpu import GpuIds
from tigre.utilities.cuda_interface._tv_proximal import tvdenoise

img = np.random.default_rng(1).random((128, 128, 128), dtype=np.float32)  # 8 MB
one = GpuIds()
one.devices = one.devices[:1]
two = GpuIds()
two.devices = [one.devices[0], one.devices[0]]  # the same device twice: two pieces, one split
ref = tvdenoise(img.copy(), 20, 15.0, gpuids=one)
out = tvdenoise(img.copy(), 20, 15.0, gpuids=two)
print("diff", float(np.abs(out - ref).max() / np.abs(ref).max()))
"""


def test_tvdenoise_two_devices_one_split(tmp_path):
    # 24 MB: 5 images do not fit, but with two devices one split does, with halos of 5
    # slices. The host buffers of the halo exchange between the devices must hold all 5.
    script = tmp_path / "two_devices.py"
    script.write_text(TWO_DEVICES_SCRIPT)
    env = dict(os.environ, TIGRE_SYCL_MEMORY_LIMIT_MB="24")
    result = subprocess.run(
        [sys.executable, str(script)], env=env, capture_output=True, text=True, timeout=600
    )
    assert result.returncode == 0, result.stdout + result.stderr
    diff = float(result.stdout.rsplit("diff", 1)[1])
    assert diff < 1e-6, diff
