---
og:description: "Install TIGRE for MATLAB on Windows or Linux: the requirements, compiling the CUDA code with Compile.m, and checking the installation."
myst:
  html_meta:
    description: "Install TIGRE for MATLAB on Windows or Linux: the requirements, compiling the CUDA code with Compile.m, and checking the installation."
---

# MATLAB

TIGRE for MATLAB is compiled on your machine with `Compile.m`.

## Requirements

::::::{tab-set}

::::{tab-item} Windows
- MATLAB R2016b or newer
- An NVIDIA GPU, or an AMD GPU with ROCm (see [AMD GPUs](#amd-gpus-rocm))
- The [CUDA toolkit](https://developer.nvidia.com/cuda-downloads), or
  [ROCm](https://rocm.docs.amd.com/) for an AMD GPU
- Visual Studio 2013, 2015, 2017, 2019 or 2022, **with the C++ workload**
  ([latest](https://visualstudio.microsoft.com/downloads/),
  [older versions](https://visualstudio.microsoft.com/vs/older-downloads/))

:::{note}
Your Windows user name must not contain spaces.
:::
::::

::::{tab-item} Linux
- MATLAB R2016b or newer
- An NVIDIA GPU, or an AMD GPU with ROCm (see [AMD GPUs](#amd-gpus-rocm))
- The [CUDA toolkit](https://developer.nvidia.com/cuda-downloads); follow
  [NVIDIA's Linux installation guide](https://docs.nvidia.com/cuda/cuda-installation-guide-linux/)
  carefully; or [ROCm](https://rocm.docs.amd.com/) for an AMD GPU
- gcc, in a version supported by both your MATLAB release and your CUDA toolkit
::::
::::::

## Install

1. Get TIGRE, with `git clone https://github.com/CERN/TIGRE.git` or by
   downloading the [zip file](https://github.com/CERN/TIGRE/archive/master.zip).

2. **Linux only:** make sure MATLAB can find CUDA. Add these lines to
   `~/.bashrc`, open a new terminal, and start MATLAB from it:

   ```sh
   export PATH=$PATH:/usr/local/cuda/bin
   export LD_LIBRARY_PATH=/usr/local/cuda/lib64
   ```

3. **Windows only:** check that MATLAB sees Visual Studio's C++ compiler.
   Run `mex -setup -v` in MATLAB. Near the end, the lines that look for
   Visual C++ should end in **Yes**, and Visual Studio should be selected as
   the C/C++ compiler. If not, open the Visual Studio Installer, choose
   **Modify**, and add the C++ workload.

4. In MATLAB, go to the `TIGRE/MATLAB` folder and run:

   ```matlab
   Compile
   ```

   On Windows, `Compile` picks the configuration file matching your Visual
   Studio version (`mex_CUDA_win64_MVS20XX.xml`). To force a specific one, run
   `Compile -mex_xml mex_CUDA_win64_MVS2019.xml`.

5. Add TIGRE to the MATLAB path. From the `TIGRE/MATLAB` folder, run:

   ```matlab
   InitTIGRE
   ```

   `InitTIGRE` adds folders relative to the current folder, so run it from
   `TIGRE/MATLAB` at the start of every MATLAB session that uses TIGRE.

6. Check the installation by running `Demos/d03_generateData.m`. If it runs
   without errors, TIGRE is installed.

## Choosing the GPU backend

TIGRE is compiled for one GPU backend. `Compile` uses the backend of the GPU
in your machine (with GPUs of more than one make, NVIDIA, then AMD, then
Intel), and stops if that backend's compiler is not installed. When it finds
no GPU, it uses the first backend whose compiler it finds, in this order: `cuda` (NVIDIA: `CUDA_PATH` or `CUDA_HOME`,
`nvcc` on the `PATH`, or the default CUDA install location), `hip` (AMD:
`ROCM_PATH`, `ROCM_HOME`, `HIP_PATH` or `HIP_HOME`, `hipcc` on the `PATH`, or `/opt/rocm`), `sycl`
(Intel: `icpx`, or `icx` on Windows, on the `PATH`) and `metal` (a Mac with
Apple Silicon). It prints which one it chose and why. To choose one yourself,
for example to compile for another machine:

```matlab
Compile -backend cuda
```

or set the `TIGRE_BACKEND` environment variable, as for the Python build.

`cuda` and `hip` can be compiled. The others are being added: `sycl` (Intel
GPUs, which Python can already use: see [Intel GPUs](python.md#intel-gpus-sycl))
in [#885](https://github.com/CERN/TIGRE/issues/885) and `metal` in
[#876](https://github.com/CERN/TIGRE/issues/876). If `Compile` picks one of
them, it stops and says so; run `Compile -backend cuda` to compile for NVIDIA
GPUs.

### AMD GPUs (ROCm)

```matlab
Compile -backend hip
```

This compiles the same CUDA sources for AMD GPUs with `hipcc` from
[ROCm](https://rocm.docs.amd.com/) and links them with MATLAB's own C++
compiler (the one `mex -setup C++` selects), so the `mex_CUDA_*.xml` files are
not used. The rules are the same as for the
[Python build](python.md#amd-gpus-rocm): ROCm 7.2 or newer, and the same
[supported AMD GPUs](python.md#amd-gpus-rocm) (Radeon RX 6000, 7000 and 9000,
Ryzen AI, Instinct MI100, MI200, MI300 and MI350). `Compile pCT -backend hip`
builds the proton CT plugin for AMD GPUs.

- `ROCM_PATH` points to the ROCm install; without it `Compile` uses
  `ROCM_HOME`, `HIP_PATH` or `HIP_HOME`, then the install of the `hipcc` on
  your `PATH`, then `/opt/rocm`. Set it from MATLAB with `setenv('ROCM_PATH','/opt/rocm')`.
- `Compile` builds for the AMD GPUs in your machine and prints which ones. To
  choose, for example to compile on a machine without the GPU, set `HIP_ARCH`:
  `setenv('HIP_ARCH','gfx1100')`, or a list such as `'gfx90a,gfx1100'`.
- On Windows, also set `HIPCC` to the ROCm `clang++`, as for Python.
- gpuArray inputs are copied to the host and back: MATLAB's gpuArray only
  works on NVIDIA GPUs. For the same reason the Varian loader's GPU steps need
  an NVIDIA GPU.

## Advanced: disable pinned memory

TIGRE uses pinned (page-locked) host memory to overlap memory transfers with
computation. If you reconstruct datasets larger than your RAM and rely on swap,
compile without pinned memory. The operators will be slower.

```matlab
Compile -no_pinned_mem
```

## Getting help

If installation fails, search the
[GitHub issues](https://github.com/CERN/TIGRE/issues?q=is%3Aissue) and
[Discussions](https://github.com/CERN/TIGRE/discussions), then ask there,
including your OS, GPU, CUDA version, compiler version and MATLAB release.
You can also email [tigre.toolbox@gmail.com](mailto:tigre.toolbox@gmail.com).
