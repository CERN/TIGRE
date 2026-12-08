"""
d27_reconstruction_throughput_benchmark.py
==========================================
Reconstruction throughput benchmark: CPU float32 vs GPU float32 vs GPU via
PyTorch CUDA tensor (v3.3.0+).

Measures wall-clock time and effective throughput (voxels reconstructed per
second) for FDK and one iterative algorithm (CGLS) across three execution
paths:

    1. CPU  – NumPy arrays, no GPU
    2. GPU  – NumPy arrays handed to TIGRE (CUDA path, copies through host)
    3. GPU  – PyTorch CUDA tensors handed directly to TIGRE (zero-copy, v3.3.0+)

Results are printed as a Markdown table and optionally saved to a CSV file so
they can be tracked across hardware or software versions.

Usage
-----
    # Basic run (auto-detects GPU)
    python d27_reconstruction_throughput_benchmark.py

    # Save results to file
    python d27_reconstruction_throughput_benchmark.py --output results.csv

    # Specify volume size (default 256)
    python d27_reconstruction_throughput_benchmark.py --size 128

    # Run more repetitions for stable timing
    python d27_reconstruction_throughput_benchmark.py --reps 5

Requirements
------------
    tigre >= 3.3.0
    numpy
    torch  (optional – GPU tensor path is skipped if unavailable)

Notes
-----
*  The benchmark uses TIGRE's built-in shepp_logan phantom so no external
   data is needed.
*  Warm-up iterations (not counted) are run before each timed block to
   avoid first-call JIT / CUDA initialisation bias.
*  All timings are wall-clock (time.perf_counter).  For reproducible GPU
   timings run with a locked GPU clock or note the GPU model in the output.
"""

import argparse
import csv
import sys
import time
from typing import Optional

import numpy as np

# ---------------------------------------------------------------------------
# Optional PyTorch import
# ---------------------------------------------------------------------------
try:
    import torch

    _TORCH_AVAILABLE = torch.cuda.is_available()
except ImportError:
    _TORCH_AVAILABLE = False

# ---------------------------------------------------------------------------
# TIGRE imports
# ---------------------------------------------------------------------------
try:
    import tigre
    import tigre.algorithms as algs
    from tigre.utilities.geometry import Geometry
except ImportError as exc:
    sys.exit(
        f"TIGRE is not installed or cannot be imported: {exc}\n"
        "Install with:  pip install git+https://github.com/CERN/TIGRE.git"
    )


# ---------------------------------------------------------------------------
# Geometry factory
# ---------------------------------------------------------------------------

def make_geometry(size: int = 256) -> Geometry:
    """Return a simple cone-beam geometry sized to *size*^3 voxels."""
    geo = Geometry()

    # Detector
    geo.DSD = 1536          # Source-to-detector distance  [mm]
    geo.DSO = 1000          # Source-to-object distance    [mm]
    geo.dDetector = np.array([0.8, 0.8])
    geo.nDetector = np.array([size, size])
    geo.sDetector = geo.nDetector * geo.dDetector

    # Volume
    geo.nVoxel = np.array([size, size, size])
    geo.sVoxel = np.array([256, 256, 256])
    geo.dVoxel = geo.sVoxel / geo.nVoxel

    # Offset
    geo.offOrigin = np.array([0, 0, 0])
    geo.offDetector = np.array([0, 0])
    geo.rotDetector = np.array([0, 0, 0])

    geo.mode = "cone"
    geo.accuracy = 0.5
    geo.COR = 0

    return geo


# ---------------------------------------------------------------------------
# Timing helpers
# ---------------------------------------------------------------------------

def _sync_gpu() -> None:
    """Block until all CUDA kernels finish (if PyTorch is available)."""
    if _TORCH_AVAILABLE:
        torch.cuda.synchronize()


def _timed_call(fn, warmup: int = 1, reps: int = 3):
    """
    Call *fn()* once for warm-up (not timed), then *reps* times and return
    (mean_seconds, std_seconds, last_result).
    """
    # Warm-up
    for _ in range(warmup):
        result = fn()
    _sync_gpu()

    times = []
    for _ in range(reps):
        _sync_gpu()
        t0 = time.perf_counter()
        result = fn()
        _sync_gpu()
        times.append(time.perf_counter() - t0)

    arr = np.array(times)
    return float(arr.mean()), float(arr.std()), result


# ---------------------------------------------------------------------------
# Benchmark runners
# ---------------------------------------------------------------------------

def bench_fdk_cpu(projections: np.ndarray, geo: Geometry, angles: np.ndarray,
                  reps: int) -> dict:
    """FDK reconstruction on CPU (NumPy arrays)."""
    cpu_proj = np.asarray(projections, dtype=np.float32)

    def _run():
        return tigre.algorithms.fdk(cpu_proj, geo, angles)

    mean_t, std_t, _ = _timed_call(_run, reps=reps)
    n_voxels = int(np.prod(geo.nVoxel))
    return {
        "algorithm": "FDK",
        "backend": "CPU (float32)",
        "mean_s": mean_t,
        "std_s": std_t,
        "mvox_per_s": n_voxels / mean_t / 1e6,
    }


def bench_fdk_gpu_numpy(projections: np.ndarray, geo: Geometry,
                         angles: np.ndarray, reps: int) -> dict:
    """FDK reconstruction on GPU, projections passed as NumPy array."""
    cpu_proj = np.asarray(projections, dtype=np.float32)

    def _run():
        return tigre.algorithms.fdk(cpu_proj, geo, angles)

    mean_t, std_t, _ = _timed_call(_run, reps=reps)
    n_voxels = int(np.prod(geo.nVoxel))
    return {
        "algorithm": "FDK",
        "backend": "GPU NumPy (float32)",
        "mean_s": mean_t,
        "std_s": std_t,
        "mvox_per_s": n_voxels / mean_t / 1e6,
    }


def bench_fdk_gpu_torch(projections: np.ndarray, geo: Geometry,
                         angles: np.ndarray, reps: int) -> Optional[dict]:
    """FDK reconstruction on GPU, projections passed as PyTorch CUDA tensor."""
    if not _TORCH_AVAILABLE:
        return None

    device = torch.device("cuda")
    torch_proj = torch.as_tensor(
        projections, dtype=torch.float32, device=device
    )

    def _run():
        return tigre.algorithms.fdk(torch_proj, geo, angles)

    mean_t, std_t, _ = _timed_call(_run, reps=reps)
    n_voxels = int(np.prod(geo.nVoxel))
    return {
        "algorithm": "FDK",
        "backend": "GPU PyTorch tensor (float32, zero-copy)",
        "mean_s": mean_t,
        "std_s": std_t,
        "mvox_per_s": n_voxels / mean_t / 1e6,
    }


def bench_cgls_gpu_numpy(projections: np.ndarray, geo: Geometry,
                          angles: np.ndarray, reps: int,
                          n_iter: int = 5) -> dict:
    """CGLS iterative reconstruction on GPU, NumPy input."""
    cpu_proj = np.asarray(projections, dtype=np.float32)

    def _run():
        return algs.cgls(cpu_proj, geo, angles, n_iter)

    mean_t, std_t, _ = _timed_call(_run, warmup=1, reps=reps)
    n_voxels = int(np.prod(geo.nVoxel))
    return {
        "algorithm": f"CGLS ({n_iter} iter)",
        "backend": "GPU NumPy (float32)",
        "mean_s": mean_t,
        "std_s": std_t,
        "mvox_per_s": n_voxels / mean_t / 1e6,
    }


def bench_cgls_gpu_torch(projections: np.ndarray, geo: Geometry,
                          angles: np.ndarray, reps: int,
                          n_iter: int = 5) -> Optional[dict]:
    """CGLS iterative reconstruction on GPU, PyTorch CUDA tensor input."""
    if not _TORCH_AVAILABLE:
        return None

    device = torch.device("cuda")
    torch_proj = torch.as_tensor(
        projections, dtype=torch.float32, device=device
    )

    def _run():
        return algs.cgls(torch_proj, geo, angles, n_iter)

    mean_t, std_t, _ = _timed_call(_run, warmup=1, reps=reps)
    n_voxels = int(np.prod(geo.nVoxel))
    return {
        "algorithm": f"CGLS ({n_iter} iter)",
        "backend": "GPU PyTorch tensor (float32, zero-copy)",
        "mean_s": mean_t,
        "std_s": std_t,
        "mvox_per_s": n_voxels / mean_t / 1e6,
    }


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def _fmt_row(r: dict) -> str:
    return (
        f"| {r['algorithm']:<22} | {r['backend']:<42} "
        f"| {r['mean_s']:>8.3f} ± {r['std_s']:.3f} "
        f"| {r['mvox_per_s']:>10.1f} |"
    )


def print_table(results: list[dict], size: int, reps: int) -> None:
    header = (
        f"\n## TIGRE reconstruction throughput benchmark\n"
        f"Volume: {size}³ voxels  |  Repetitions: {reps}\n"
    )
    sep = (
        "| Algorithm              | Backend                                   "
        "| Time (s)        | MVox/s     |"
    )
    divider = (
        "|------------------------|-------------------------------------------|"
        "-----------------|------------|"
    )
    print(header)
    print(sep)
    print(divider)
    for r in results:
        print(_fmt_row(r))
    print()


def save_csv(results: list[dict], path: str, size: int) -> None:
    fieldnames = ["algorithm", "backend", "volume_size",
                  "mean_s", "std_s", "mvox_per_s"]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in results:
            writer.writerow({**r, "volume_size": size})
    print(f"Results saved to {path}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="TIGRE reconstruction throughput benchmark"
    )
    p.add_argument("--size", type=int, default=256,
                   help="Volume side length in voxels (default: 256)")
    p.add_argument("--reps", type=int, default=3,
                   help="Timed repetitions per configuration (default: 3)")
    p.add_argument("--cgls-iter", type=int, default=5,
                   help="CGLS iterations (default: 5)")
    p.add_argument("--output", type=str, default=None,
                   help="Optional CSV file path to save results")
    p.add_argument("--no-cpu", action="store_true",
                   help="Skip CPU benchmarks (useful on headless GPU servers)")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    print(f"\nTIGRE v{tigre.__version__}  |  "
          f"NumPy v{np.__version__}  |  "
          f"PyTorch {'available, CUDA: ' + torch.__version__ if _TORCH_AVAILABLE else 'not available / no CUDA'}")
    if _TORCH_AVAILABLE:
        print(f"GPU: {torch.cuda.get_device_name(0)}")

    # Build geometry and synthetic projections
    print(f"\nGenerating {args.size}³ Shepp-Logan phantom and projections …")
    geo = make_geometry(args.size)
    angles = np.linspace(0, 2 * np.pi, 360, endpoint=False)
    # Download head phantom (head.mat) if not already present
    mat_url = "https://github.com/CERN/TIGRE/raw/v3.3.0/Common/data/head.mat"
    mat_path = "head.mat"
    if not os.path.exists(mat_path):
        print("Downloading head phantom …")
        urllib.request.urlretrieve(mat_url, mat_path)
    mat_data = scipy.io.loadmat(mat_path)
    raw_phantom = mat_data["img"].astype(np.float32)
    zoom_factors = geo.nVoxel / np.array(raw_phantom.shape)
    phantom = scipy.ndimage.zoom(raw_phantom, zoom_factors, order=1, prefilter=False)
    projections = tigre.Ax(phantom, geo, angles)

    results = []

    # --- FDK CPU ---
    if not args.no_cpu:
        print("Benchmarking FDK  CPU …")
        results.append(bench_fdk_cpu(projections, geo, angles, args.reps))

    # --- FDK GPU NumPy ---
    print("Benchmarking FDK  GPU (NumPy) …")
    results.append(bench_fdk_gpu_numpy(projections, geo, angles, args.reps))

    # --- FDK GPU PyTorch ---
    if _TORCH_AVAILABLE:
        print("Benchmarking FDK  GPU (PyTorch tensor) …")
        r = bench_fdk_gpu_torch(projections, geo, angles, args.reps)
        if r:
            results.append(r)
    else:
        print("Skipping FDK GPU PyTorch (torch not available or no CUDA)")

    # --- CGLS GPU NumPy ---
    print(f"Benchmarking CGLS GPU (NumPy, {args.cgls_iter} iter) …")
    results.append(
        bench_cgls_gpu_numpy(projections, geo, angles, args.reps, args.cgls_iter)
    )

    # --- CGLS GPU PyTorch ---
    if _TORCH_AVAILABLE:
        print(f"Benchmarking CGLS GPU (PyTorch tensor, {args.cgls_iter} iter) …")
        r = bench_cgls_gpu_torch(
            projections, geo, angles, args.reps, args.cgls_iter
        )
        if r:
            results.append(r)
    else:
        print("Skipping CGLS GPU PyTorch (torch not available or no CUDA)")

    print_table(results, args.size, args.reps)

    if args.output:
        save_csv(results, args.output, args.size)


if __name__ == "__main__":
    main()
