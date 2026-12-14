---
og:description: "How to install TIGRE, the GPU toolbox for 3D CT reconstruction, for Python or MATLAB on Linux and Windows."
myst:
  html_meta:
    description: "How to install TIGRE, the GPU toolbox for 3D CT reconstruction, for Python or MATLAB on Linux and Windows."
---

# Install

TIGRE runs on NVIDIA GPUs, on AMD GPUs with ROCm, and from Python also on
Intel GPUs with oneAPI (SYCL). It is available for Python and MATLAB; both
versions share the same GPU code and the same set of algorithms.

:::{important}
TIGRE is **not** on PyPI. `pip install tigre` installs an unrelated package
with the same name, and the old `pytigre` package on PyPI is an outdated
v0.1 release.
:::

## Choose your route

| You want to… | Use | Needs a GPU compiler (CUDA, ROCm or oneAPI)? |
|---|---|---|
| Use TIGRE from Python on Linux or Windows | [Prebuilt wheel](python.md#prebuilt-wheels) | No, only an NVIDIA driver (the wheels are for NVIDIA GPUs) |
| Use TIGRE from a Python version without a wheel | [Install from GitHub with pip](python.md#install-from-source) | Yes |
| Use the conda ecosystem | [CCPi conda package](python.md#conda-unofficial) (unofficial) | No |
| Use TIGRE from MATLAB | [Compile with `Compile.m`](matlab.md) | Yes |
| Change TIGRE's code | [Install from a clone](python.md#from-a-local-clone) | Yes |

## Requirements at a glance

- A GPU:
  - NVIDIA, from Python and MATLAB. The prebuilt wheels run on compute
    capability 5.0 (Maxwell) and newer, with a driver for CUDA 12.8 (version
    570 or newer on Linux, 572.61 or newer on Windows). When you compile TIGRE
    yourself, it is built for every GPU architecture your CUDA toolkit supports
    (except those of NVIDIA's Jetson boards, unless you build on one).
  - AMD, with ROCm, from Python and MATLAB; see
    [AMD GPUs](python.md#amd-gpus-rocm).
  - Intel, with oneAPI, from Python only for now; see
    [Intel GPUs](python.md#intel-gpus-sycl).
- Python 3.11 to 3.15, or MATLAB R2016b or newer.
- To compile: the CUDA toolkit (NVIDIA), ROCm (AMD) or the oneAPI DPC++/C++
  compiler (Intel), and a C++ compiler (MSVC on Windows, gcc on Linux).

```{toctree}
:maxdepth: 2

python
matlab
```
