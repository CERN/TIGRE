---
og:description: "How to install TIGRE, the GPU toolbox for 3D CT reconstruction, for Python or MATLAB on Linux and Windows."
myst:
  html_meta:
    description: "How to install TIGRE, the GPU toolbox for 3D CT reconstruction, for Python or MATLAB on Linux and Windows."
---

# Install

TIGRE runs on NVIDIA GPUs, and from Python also on AMD GPUs with ROCm. It is
available for Python and MATLAB; both versions share the same CUDA code and the
same set of algorithms.

:::{important}
TIGRE is **not** on PyPI. `pip install tigre` installs an unrelated package
with the same name, and the old `pytigre` package on PyPI is an outdated
v0.1 release.
:::

## Choose your route

| You want to… | Use | Needs CUDA toolkit and compiler? |
|---|---|---|
| Use TIGRE from Python on Linux or Windows | [Prebuilt wheel](python.md#prebuilt-wheels) | No, only an NVIDIA driver |
| Use TIGRE from a Python version without a wheel | [Install from GitHub with pip](python.md#install-from-source) | Yes |
| Use the conda ecosystem | [CCPi conda package](python.md#conda-unofficial) (unofficial) | No |
| Use TIGRE from MATLAB | [Compile with `Compile.m`](matlab.md) | Yes |
| Change TIGRE's code | [Install from a clone](python.md#from-a-local-clone) | Yes |

## Requirements at a glance

- An NVIDIA GPU. The prebuilt wheels run on compute capability 5.0
  (Maxwell) and newer, with a driver for CUDA 12.8 (version 570 or newer on
  Linux, 572.61 or newer on Windows).
  When you compile TIGRE yourself, it is built for every GPU architecture your
  CUDA toolkit supports. For Python, an AMD GPU with ROCm also works; see
  [AMD GPUs](python.md#amd-gpus-rocm).
- Python 3.11 to 3.15, or MATLAB R2016b or newer.
- To compile: the CUDA toolkit (or ROCm, for AMD GPUs) and a C++ compiler
  (MSVC on Windows, gcc on Linux).

```{toctree}
:maxdepth: 2

python
matlab
```
