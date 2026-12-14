---
og:description: "Install TIGRE for Python: prebuilt wheels for Linux and Windows with one pip command, or building from source."
myst:
  html_meta:
    description: "Install TIGRE for Python: prebuilt wheels for Linux and Windows with one pip command, or building from source."
---

# Python

TIGRE supports Python 3.11 to 3.15 on Windows and Linux. We recommend
installing it in its own virtual environment (venv or conda).

## Prebuilt wheels

Each [GitHub release](https://github.com/CERN/TIGRE/releases) has prebuilt
wheels for x86-64 Linux and Windows, and (since 3.3.3) for ARM64 Linux. They bundle the CUDA runtime, so you need
no CUDA toolkit or compiler: only an NVIDIA GPU and its driver (see
[what the wheels need](#what-the-wheels-need)).

To install TIGRE {{ latest_version }}, the latest release, pick your operating
system and Python version and run the command in your environment
(`python --version` tells you which Python you have):

```{include} ../_generated/wheels.md
```

Then [check that it works](#check-your-installation). If there is no wheel for
your Python version or system, install from source instead, or try the
[conda package](#conda-unofficial).

### What the wheels need

- **Linux on x86-64** with glibc 2.28 or newer: Ubuntu 18.10+, Debian 10+,
  RHEL/Rocky/Alma 8+, Fedora 29+ and most current distributions; or
  **Windows 10 or 11 on x86-64**; or
  **Linux on ARM64** (aarch64) with glibc 2.28 or newer, with an NVIDIA GPU:
  Grace Hopper (GH200) and Grace Blackwell (GB200, DGX Spark) systems. The
  ARM64 wheels have not been tested on such hardware yet. They do not run on
  NVIDIA Jetson boards, which need their own CUDA: install from source there.
- **An NVIDIA GPU of compute capability 5.0 or newer** (Maxwell, from 2014,
  to Blackwell). Look your GPU up on
  [NVIDIA's list](https://developer.nvidia.com/cuda-gpus). On a GPU newer
  than Blackwell the wheels stop with `no kernel image is available`: see
  [Troubleshooting](../user-guide/troubleshooting.md) and please tell us.
- **An NVIDIA driver for CUDA 12.8**: version 570 or newer on Linux, 572.61 or
  newer on Windows. Older drivers of the CUDA 12 series (from 525 on Linux)
  support all of CUDA 12 through NVIDIA's
  [minor-version compatibility](https://docs.nvidia.com/deploy/cuda-compatibility/)
  and should also work, but have not been tested with TIGRE.
  `nvidia-smi` prints your driver version.

## Install from source

Installing from source compiles TIGRE's CUDA code on your machine, which takes
a few minutes.

### Requirements

::::::{tab-set}

::::{tab-item} Windows
- Python 3.11–3.15
- An NVIDIA GPU, an AMD GPU with ROCm (see [AMD GPUs](#amd-gpus-rocm)), or an
  Intel GPU with oneAPI (see [Intel GPUs](#intel-gpus-sycl))
- The [CUDA toolkit](https://developer.nvidia.com/cuda-downloads),
  [ROCm](https://rocm.docs.amd.com/) for an AMD GPU, or the oneAPI DPC++/C++
  compiler for an Intel GPU
- [Visual Studio Build Tools](https://visualstudio.microsoft.com/downloads/)
  with the C++ workload and the Windows SDK

Tested on Windows 10 and 11.

:::{note}
Your Windows user name must not contain spaces.
:::
::::

::::{tab-item} Linux
- Python 3.11–3.15
- An NVIDIA GPU, an AMD GPU with ROCm (see [AMD GPUs](#amd-gpus-rocm)), or an
  Intel GPU with oneAPI (see [Intel GPUs](#intel-gpus-sycl))
- The [CUDA toolkit](https://developer.nvidia.com/cuda-downloads); follow
  [NVIDIA's Linux installation guide](https://docs.nvidia.com/cuda/cuda-installation-guide-linux/)
  carefully; or [ROCm](https://rocm.docs.amd.com/) for an AMD GPU, or the
  oneAPI DPC++/C++ compiler for an Intel GPU
- gcc, in a version your CUDA toolkit supports

Tested on Ubuntu 16.04 and newer.
::::
::::::

### Straight from GitHub

```sh
# latest master
pip install git+https://github.com/CERN/TIGRE.git

# a specific release
pip install git+https://github.com/CERN/TIGRE.git@vX.Y.Z
```

Replace `vX.Y.Z` with a release tag. The latest release is **v{{ release }}**.

### From a local clone

Use this if you want to change TIGRE's code, or run the demos and tests.

```sh
git clone https://github.com/CERN/TIGRE.git
cd TIGRE
pip install .
```

Use `pip install -e .` for an editable install while developing. See
[contributing.md](https://github.com/CERN/TIGRE/blob/master/contributing.md)
for the development setup.

### If TIGRE cannot find CUDA

The build looks for CUDA in this order: the `CUDA_HOME` environment variable,
then `CUDA_PATH`, then `nvcc` on your `PATH`, then the default install location
(`C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\vX.Y` on Windows,
`/usr/local/cuda` on Linux). If it fails, point it at your installation:

::::{tab-set}
:::{tab-item} Windows
```bat
set CUDA_PATH=C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.8
pip install .
```
:::
:::{tab-item} Linux
```sh
export CUDA_HOME=/usr/local/cuda
pip install .
```
:::
::::

### Choosing the GPU backend

TIGRE is built for one GPU backend. When you build from source, it uses the
backend of the GPU in your machine; with GPUs of more than one make, NVIDIA,
then AMD, then Intel, so a GPU card is used rather than the GPU built into the
CPU. If that backend's compiler is not installed, the build stops and says what
to install. When the build finds no GPU (for example in a container, or on the
login node of a cluster), it uses the first backend whose compiler it finds, in
this order:

| Backend | GPUs | Found from |
|---|---|---|
| `cuda` | NVIDIA | `CUDA_HOME` or `CUDA_PATH`, `nvcc` on the `PATH`, or the default CUDA install location |
| `hip` | AMD | `ROCM_PATH`, `ROCM_HOME`, `HIP_PATH` or `HIP_HOME`, `hipcc` on the `PATH`, or `/opt/rocm` |
| `sycl` | Intel | `TIGRE_SYCL_CXX`, or `icpx` (`icx` on Windows) on the `PATH` |
| `metal` | Apple Silicon | a Mac with Apple Silicon |

The build prints which backend it chose and why. To choose one yourself, for
example to build for another machine, set `TIGRE_BACKEND`, for example
`TIGRE_BACKEND=cuda pip install .` (`set TIGRE_BACKEND=cuda` first on Windows).

`cuda`, `hip` and `sycl` can be built (`sycl`: see [Intel GPUs](#intel-gpus-sycl)
below). `metal` is being added in [#876](https://github.com/CERN/TIGRE/issues/876);
if the build picks it, it stops and says so, and `TIGRE_BACKEND` chooses another.

### Building for specific GPUs

By default the build compiles for every NVIDIA GPU your CUDA toolkit supports
(except those of NVIDIA's Jetson boards, unless you build on one),
or for the AMD GPUs in your machine. To choose yourself:

- NVIDIA: set `TIGRE_CUDA_ARCH` to the compute capability without the dot,
  for example `TIGRE_CUDA_ARCH=89` for an RTX 40xx, a comma-separated list such
  as `75,89`, or `native` for the GPUs in this machine. The build is then
  several times faster, but the result runs only on those GPUs.
- AMD: set `HIP_ARCH` to the architecture `rocminfo` lists for your GPU, for
  example `HIP_ARCH=gfx1100`, or a comma-separated list such as
  `HIP_ARCH=gfx90a,gfx1100`. You need it when building on a machine without
  the GPU.
- Intel: nothing to set. The SYCL build makes generic code, which the SYCL
  runtime compiles for your GPU (or CPU) the first time TIGRE runs.

### AMD GPUs (ROCm)

The `hip` backend builds TIGRE for Python on AMD GPUs (for MATLAB, see
[MATLAB: AMD GPUs](matlab.md#amd-gpus-rocm)). There are no prebuilt AMD wheels
yet: build from source as below.
It compiles the same `.cu` sources with `hipcc` from
[ROCm](https://rocm.docs.amd.com/) and links the HIP runtime (`amdhip64`)
instead of `cudart`. You need ROCm 7.2 or newer. Supported AMD GPUs:

| GPUs | Architecture | How TIGRE reads the image and projections |
|---|---|---|
| Radeon RX 6000, 7000 and 9000 (and PRO), Ryzen AI, Instinct MI100 | gfx103x, gfx110x, gfx115x, gfx120x, gfx908 | Textures, interpolated in hardware |
| Instinct MI200 (MI210, MI250, MI250X) | gfx90a | Textures, interpolated in software: the GPU cannot interpolate 3D textures |
| Instinct MI300 and MI350 | gfx942, gfx950 | Plain GPU memory, interpolated in software: these GPUs have no texture hardware ([#1000](https://github.com/CERN/TIGRE/issues/1000)) |

Results are the same on all of them, to within float rounding. The proton CT
plugin builds for AMD GPUs too (`TIGRE_PLUGINS=pct`).

```sh
export TIGRE_BACKEND=hip
export ROCM_PATH=/opt/rocm
pip install .
```

- `ROCM_PATH` points to the ROCm install. When it is not set, the build uses
  `ROCM_HOME`, `HIP_PATH` or `HIP_HOME`, then the prefix of the `hipcc` on your
  `PATH`, then `/opt/rocm`.
- The build compiles for the AMD GPUs in your machine and prints which ones
  (for example `gfx1100`); set `HIP_ARCH` to choose others (see
  [Building for specific GPUs](#building-for-specific-gpus)).
- On Windows, also set `HIPCC` to the ROCm `clang++` (for example
  `%ROCM_PATH%\lib\llvm\bin\clang++.exe`).

Tested on Linux with gfx90a (Instinct MI250X) and gfx1100 (Radeon PRO W7800),
and on Windows with gfx1201 (RDNA4) and gfx1151 (Radeon 8060S).

AMD support was contributed by Jeff Daily (AMD), who ported TIGRE to HIP
([#747](https://github.com/CERN/TIGRE/pull/747)), and Conn O'Rourke, whose own
AMD port first ran TIGRE on Instinct MI300X: the texture-free path for MI300 and
MI350, the proton CT plugin on AMD, the `ROCM_HOME`/`HIP_HOME` and `rocminfo`
detection and the HPC advice below come from it.

:::{tip}
On HPC clusters ROCm is often installed only on the GPU nodes. Then build
TIGRE inside a job on a GPU node (for example an interactive one,
`salloc --gpus=1` or your cluster's equivalent), in the same Python environment
you will use. Installing the dependencies first on the login node, with
`pip install numpy scipy matplotlib tqdm Cython`, saves time on the GPU node.
Or build on any machine with ROCm and set `HIP_ARCH` to the cluster's GPUs.
:::

### Intel GPUs (SYCL)

The `sycl` backend builds TIGRE for Python with SYCL instead of CUDA, using the
Intel oneAPI DPC++/C++ compiler (MATLAB cannot use it yet:
[#885](https://github.com/CERN/TIGRE/issues/885)). This build needs no CUDA
toolkit and runs on Intel GPUs through Level Zero or OpenCL, or falls back to
SYCL CPU devices when no SYCL GPU is present (printing once that TIGRE is
running on the CPU).

Requirements:

- Python 3.11–3.14, NumPy, and Cython
- The oneAPI DPC++/C++ compiler (`icpx` on Linux, `icx` on Windows) on the
  `PATH`, or `TIGRE_SYCL_CXX` set to the compiler path
- A SYCL runtime for your device (Intel Graphics Compute Runtime / Level Zero
  for Intel GPUs, or the Intel OpenCL CPU runtime for Intel CPUs)

From a local clone:

```sh
TIGRE_BACKEND=sycl pip install --no-build-isolation --no-cache-dir .
```

On Windows, run `set TIGRE_BACKEND=sycl` and the `pip` command from an x64
Visual Studio developer prompt with `icx` and its libraries on `PATH` and
`LIB`.

Without `TIGRE_BACKEND`, the build picks `sycl` for an Intel GPU, or when it
finds no GPU and no CUDA or HIP compiler (see
[Choosing the GPU backend](#choosing-the-gpu-backend)). TIGRE lists Level Zero GPUs if
present, otherwise other GPUs, otherwise SYCL CPU devices. Set
`TIGRE_SYCL_ALL_DEVICES=1` to append CPU devices after the GPUs, and use
`ONEAPI_DEVICE_SELECTOR` to filter devices. PyTorch CUDA tensors and CuPy
arrays passed to `tigre.Ax` or `tigre.Atb` are transferred through host
memory.

All projectors, backprojectors, TV/PICCS regularisers and `CTnoise.add` are
available in the SYCL build. `CTnoise.add` uses a different random number
generator than the CUDA build, so its values differ for the same input; the
same seed still gives the same noise.

CPUs: Intel CPUs, through the Intel OpenCL CPU runtime. It also runs on AMD x86
CPUs: the CI runs the SYCL tests on an AMD EPYC.

Tested with oneAPI 2025.2 on Linux with an Intel Xeon processor (Intel OpenCL
CPU runtime), and on Windows 11 with an Intel Arc Pro B70 GPU (Level Zero) and
an Intel Core Ultra 7 265F CPU (Intel OpenCL CPU runtime).

## Reading HDF5 data

`DXChangeDataLoader` (DXchange files, used at synchrotrons) needs the `h5py`
package, which TIGRE does not install by default. No other part of TIGRE uses
it. Install it in the environment where you use TIGRE.

With conda, from conda-forge (this works on every Python that TIGRE supports):

```sh
conda install -c conda-forge h5py
```

With pip, add the `hdf5` extra when you install TIGRE:

```sh
# from GitHub
pip install "tigre[hdf5] @ git+https://github.com/CERN/TIGRE.git"

# from a local clone, in the TIGRE folder
pip install ".[hdf5]"
```

or, if TIGRE is already installed (from a wheel, for example), run
`pip install h5py`. These commands work as written in Windows cmd and in
Linux shells.

:::{note}
As of December 2026, pip has no prebuilt h5py for Python 3.15 (conda-forge
has). On Python 3.15, `pip install h5py` tries to compile h5py, which needs the
HDF5 library installed on your system. Install h5py with conda instead, or use
an environment with Python 3.14. With conda, this makes a new environment
called `tigre` with Python 3.14 and h5py:

```sh
conda create -n tigre -c conda-forge python=3.14 h5py
conda activate tigre
```

Then install TIGRE in it with pip, as above. Your other environments are not
changed.
:::

## Conda (unofficial)

CCPi Tomographic Imaging builds and maintains a conda package:

```sh
conda install -c ccpi tigre
```

It is not maintained by the TIGRE team, so please report problems with it to
the [TIGRE-conda repository](https://github.com/TomographicImaging/TIGRE-conda/issues).

## Check your installation

This lists your GPUs and runs a small reconstruction. Run it from a folder
outside TIGRE's source code: inside it, Python finds the uncompiled sources
instead of the installed package.

```python
import numpy as np
import tigre
import tigre.algorithms as algs
from tigre.utilities import gpu, sample_loader

print(gpu.getGpuNames())

geo = tigre.geometry_default(high_resolution=False)
angles = np.linspace(0, 2 * np.pi, 100, endpoint=False)
head = sample_loader.load_head_phantom(geo.nVoxel)
projections = tigre.Ax(head, geo, angles)
reconstruction = algs.fdk(projections, geo, angles)
print(reconstruction.shape)
```

It should print your GPUs' names and then `(64, 64, 64)`. If
that works, continue with the [demos](../demos/index.rst). If it fails, see
[](../user-guide/troubleshooting.md#installing).

## Advanced: disable pinned memory

TIGRE uses pinned (page-locked) host memory to overlap memory transfers with
computation. If you reconstruct datasets larger than your RAM and rely on swap,
compile without pinned memory. The operators will be slower.

Set the `TIGRE_NO_PINNED_MEMORY` environment variable when you install from
source:

::::{tab-set}
:::{tab-item} Windows
```bat
set TIGRE_NO_PINNED_MEMORY=1
pip install --no-cache-dir git+https://github.com/CERN/TIGRE.git
```
:::
:::{tab-item} Linux
```sh
TIGRE_NO_PINNED_MEMORY=1 pip install --no-cache-dir git+https://github.com/CERN/TIGRE.git
```
:::
::::

`--no-cache-dir` stops pip from reusing a wheel it built earlier with pinned
memory. The same works with `pip install .` from a clone. The prebuilt wheels
always use pinned memory.
