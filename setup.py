import copy
import glob
import os
from os.path import join as pjoin
import platform
import re
import subprocess
import sys
import shutil
import re

from Cython.Distutils import build_ext
import numpy
from setuptools import setup, Extension


# Macros for compilation
define_macros=[("IS_FOR_PYTIGRE", None)]
# Pinned (page-locked) host memory is on by default. Disable it with the
# TIGRE_NO_PINNED_MEMORY environment variable (works with pip), or with the
# legacy "python setup.py ... --no_pinned_memory" flag.
no_pinned = os.environ.get("TIGRE_NO_PINNED_MEMORY", "").strip().lower() not in ("", "0", "false", "no", "off")
if "--no_pinned_memory" in sys.argv[2:]:
    no_pinned = True
    sys.argv.pop(sys.argv.index("--no_pinned_memory"))
 
if no_pinned:
    define_macros.append(("NO_PINNED_MEMORY",None))     

IS_WINDOWS = sys.platform == "win32"

# The SYCL backend (Common/SYCL, oneAPI DPC++) is built with TIGRE_BACKEND=sycl, or
# for an Intel GPU (see select_backend), with TIGRE_SYCL_CXX if it is set, otherwise
# icpx (icx on Windows). CUDA is not needed for this build.
SYCL_CXX = os.environ.get("TIGRE_SYCL_CXX", "icx" if IS_WINDOWS else "icpx")
# -fp-model=precise keeps IEEE inf/NaN handling, which the ray tracing relies on.
if IS_WINDOWS:
    # icx on Windows takes MSVC-style options.
    SYCL_COMPILE_FLAGS = ["-fsycl", "/fp:precise", "/std:c++17", "/EHsc"]
    SYCL_LINK_FLAGS = []
else:
    SYCL_COMPILE_FLAGS = ["-fsycl", "-fp-model=precise", "-std=c++17", "-O2"]
    SYCL_LINK_FLAGS = ["-fsycl"]


# GPU backend. TIGRE_BACKEND=cuda|hip|sycl|metal chooses it. When it is not set,
# the backend is that of the GPU in this machine (NVIDIA first, then AMD, then
# Intel, so a GPU card wins over the integrated GPU of the CPU), and the build stops
# if that backend's compiler is not installed. When no GPU is found (wheel builds,
# containers, login nodes), the first backend whose compiler is installed is used,
# in this order. CUDA, HIP and SYCL (Common/SYCL) are built in this version; Metal
# is being added (see BACKEND_PENDING).
BACKENDS = ("cuda", "hip", "sycl", "metal")
BACKEND_PENDING = {
    "metal": "Apple Silicon, https://github.com/CERN/TIGRE/issues/876",
}


def _detect_cuda():
    for var in ("CUDA_HOME", "CUDA_PATH"):
        if os.environ.get(var):
            return var + " is set"
    if shutil.which("nvcc"):
        return "nvcc is on the PATH"
    if IS_WINDOWS:
        if glob.glob("C:/Program Files/NVIDIA GPU Computing Toolkit/CUDA/v*.*/bin/nvcc.exe"):
            return "CUDA is installed in C:/Program Files/NVIDIA GPU Computing Toolkit"
    elif os.path.exists("/usr/local/cuda/bin/nvcc"):
        return "CUDA is installed in /usr/local/cuda"
    return None


# Environment variables that point to the ROCm install, in order of preference. ROCM_HOME and HIP_HOME are the
# names PyTorch and other packages use (taken from Conn O'Rourke's AMD port of TIGRE, as is rocminfo below).
ROCM_ENV_VARS = ("ROCM_PATH", "ROCM_HOME", "HIP_PATH", "HIP_HOME")


def _detect_hip():
    for var in ROCM_ENV_VARS:
        if os.environ.get(var):
            return var + " is set"
    if shutil.which("hipcc"):
        return "hipcc is on the PATH"
    if not IS_WINDOWS and os.path.exists("/opt/rocm/bin/hipcc"):
        return "ROCm is installed in /opt/rocm"
    return None


def _detect_sycl():
    if not shutil.which(SYCL_CXX):
        return None
    if os.environ.get("TIGRE_SYCL_CXX"):
        return "TIGRE_SYCL_CXX=" + SYCL_CXX + " is found"
    return SYCL_CXX + " (oneAPI DPC++) is on the PATH"


def _detect_metal():
    if sys.platform == "darwin" and platform.machine() == "arm64":
        return "this is a Mac with Apple Silicon"
    return None


def detect_gpu_backends():
    """Return the backends of the GPUs in this machine, in the order of BACKENDS, or [] if none is found."""
    vendors = {"10de": "cuda", "1002": "hip", "8086": "sycl"}  # PCI vendor IDs: NVIDIA, AMD, Intel
    found = set()
    if sys.platform.startswith("linux"):
        for dev in glob.glob("/sys/bus/pci/devices/*"):
            try:
                with open(pjoin(dev, "class")) as f:
                    pci_class = f.read().strip()
                with open(pjoin(dev, "vendor")) as f:
                    vendor = f.read().strip().lower().replace("0x", "")
            except OSError:
                continue
            # 0x03: display controllers (GPUs); 0x12: processing accelerators, as AMD Instinct MI300 shows up.
            # Intel's 0x12 devices are NPUs, not GPUs.
            if vendor in vendors and (pci_class.startswith("0x03") or (pci_class.startswith("0x12") and vendor == "1002")):
                found.add(vendors[vendor])
    elif IS_WINDOWS:
        try:
            out = subprocess.run(["powershell", "-NoProfile", "-Command", "(Get-CimInstance Win32_VideoController).PNPDeviceID"],
                                 capture_output=True, text=True, timeout=60).stdout.upper()
        except (OSError, subprocess.SubprocessError):
            out = ""
        for vendor in vendors:
            if "VEN_" + vendor.upper() in out:
                found.add(vendors[vendor])
    # WSL2 and some containers do not show the GPU as a PCI device; nvidia-smi comes with the NVIDIA driver.
    if "cuda" not in found and shutil.which("nvidia-smi"):
        try:
            out = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True, timeout=60).stdout
        except (OSError, subprocess.SubprocessError):
            out = ""
        if out.lstrip().startswith("GPU"):
            found.add("cuda")
    if _detect_metal():
        found.add("metal")
    return [b for b in BACKENDS if b in found]


def select_backend():
    """Return (backend, reason): from TIGRE_BACKEND, the GPU in this machine, or the first compiler found."""
    requested = os.environ.get("TIGRE_BACKEND", "").strip().lower()
    if requested:
        if requested not in BACKENDS:
            raise RuntimeError(
                "TIGRE_BACKEND=" + requested + " is not known. Use one of: " + ", ".join(BACKENDS) + "."
            )
        return requested, "set by TIGRE_BACKEND"
    detectors = {"cuda": _detect_cuda, "hip": _detect_hip, "sycl": _detect_sycl, "metal": _detect_metal}
    gpus = detect_gpu_backends()
    if gpus:
        backend = gpus[0]
        gpu = {"cuda": "an NVIDIA GPU", "hip": "an AMD GPU", "sycl": "an Intel GPU", "metal": "Apple Silicon"}[backend]
        reason = detectors[backend]()
        if not reason:
            install = {
                "cuda": "Install the CUDA toolkit and make sure nvcc is on the PATH, or set CUDA_HOME or CUDA_PATH "
                "to its folder.",
                "hip": "Install ROCm and set ROCM_PATH to its folder, or put hipcc on the PATH.",
                "sycl": "Install the oneAPI DPC++/C++ compiler and put " + SYCL_CXX + " on the PATH, or set "
                "TIGRE_SYCL_CXX to it.",
            }[backend]
            raise RuntimeError(
                "TIGRE: this machine has " + gpu + ", but its compiler was not found. " + install + " To build "
                "for another backend (for example for another machine), set TIGRE_BACKEND to one of: "
                + ", ".join(BACKENDS) + "."
            )
        return backend, gpu + " is in this machine and " + reason
    for backend in BACKENDS:
        reason = detectors[backend]()
        if reason:
            return backend, reason + "; no GPU was found in this machine"
    raise RuntimeError(
        "TIGRE could not find a GPU compiler. Install the CUDA toolkit (NVIDIA GPUs) and make "
        "sure nvcc is on the PATH, or set CUDA_HOME or CUDA_PATH to its folder; for AMD GPUs, "
        "install ROCm and set ROCM_PATH to its folder; for Intel GPUs, install the oneAPI DPC++/C++ "
        "compiler. To choose a backend yourself, set TIGRE_BACKEND to one of: " + ", ".join(BACKENDS) + "."
    )


BACKEND, BACKEND_REASON = select_backend()
if BACKEND in BACKEND_PENDING:
    raise RuntimeError(
        "TIGRE: the " + BACKEND + " backend (" + BACKEND_REASON + ") is not available in this "
        "version of TIGRE yet; it is being added for " + BACKEND_PENDING[BACKEND] + ". "
        "To build for NVIDIA GPUs instead, install the CUDA toolkit and set TIGRE_BACKEND=cuda."
    )
print("TIGRE: building the " + BACKEND + " backend (" + BACKEND_REASON + ").")
USE_SYCL = BACKEND == "sycl"

# HIP (AMD GPUs): ROCM_PATH locates the ROCm install (default /opt/rocm) and
# HIP_ARCH selects the target GPU architecture(s) for --offload-arch
# (comma-separated, default: the AMD GPUs in this machine). The .cu sources are compiled with hipcc and
# the GPU runtime is amdhip64; the CUDA path below is unchanged.
IS_HIP = BACKEND == "hip"
GPU_RUNTIME_LIB = "amdhip64" if IS_HIP else "cudart"
if IS_HIP:
    # The host .cpp TUs include the compat header and must select the hip path.
    # __HIP_PLATFORM_AMD__ lets the host compiler parse <hip/hip_runtime_api.h>
    # (hipcc sets it for the .cu sources automatically).
    define_macros.append(("USE_HIP", None))
    define_macros.append(("__HIP_PLATFORM_AMD__", None))


# Code from https://github.com/pytorch/pytorch/blob/master/torch/utils/cpp_extension.py

COMPUTE_CAPABILITY_ARGS = [
    "--ptxas-options=-v",
    "-c",
    "--default-stream=per-thread",
]


def get_cuda_version(cuda_home):
    """Locate the CUDA version"""
    version_file = os.path.join(cuda_home, "version.txt")
    try:
        if os.path.isfile(version_file):
            with open(version_file) as f:
                version_str = f.readline().replace("\n", "").replace("\r", "")
                return version_str.split(" ")[2][:4]
        else:
            version_str = subprocess.check_output(
                [os.path.join(cuda_home, "bin", "nvcc"), "--version"]
            )
            version_str = str(version_str).replace("\n", "").replace("\r", "")
            idx = version_str.find("release")
            return version_str[idx + len("release ") : idx + len("release ") + 4]
    except:
        raise RuntimeError("Cannot read cuda version file")


def get_cuda_cc(cuda_home):
    """List nvcc Compute Capabilities"""
    cc = subprocess.check_output(
        [os.path.join(cuda_home, "bin", "nvcc"), "--list-gpu-arch"]
    )
    return re.findall(r"\d+", str(cc))


def locate_cuda():
    """Locate the CUDA environment on the system

    Returns a dict with keys 'home', 'include' and 'lib64'
    and values giving the absolute path to each directory.

    Starts by looking for the CUDA_HOME or CUDA_PATH env variable. If not found, everything
    is based on finding 'nvcc' in the PATH.
    """
    # Guess #1
    cuda_home = os.environ.get("CUDA_HOME") or os.environ.get("CUDA_PATH")
    if cuda_home is None:
        # Guess #2
        try:
            which = "where" if IS_WINDOWS else "which"
            nvcc = subprocess.check_output([which, "nvcc"]).decode().rstrip("\r\n")
            cuda_home = os.path.dirname(os.path.dirname(nvcc))
        except subprocess.CalledProcessError:
            # Guess #3
            if IS_WINDOWS:
                cuda_homes = glob.glob("C:/Program Files/NVIDIA GPU Computing Toolkit/CUDA/v*.*")
                if len(cuda_homes) == 0:
                    cuda_home = ""
                else:
                    cuda_home = cuda_homes[0]
            else:
                cuda_home = "/usr/local/cuda"
            if not os.path.exists(cuda_home):
                cuda_home = None
    version = get_cuda_version(cuda_home)
    cudaconfig = {
        "home": cuda_home,
        "include": pjoin(cuda_home, "include"),
    }
    if IS_WINDOWS:
        cudaconfig["lib64"]= pjoin(cuda_home, pjoin("lib", "x64"))
    else:
        lib64_path = pjoin(cuda_home, "lib64")
        cudaconfig["lib64"] = lib64_path if os.path.exists(lib64_path) else pjoin(cuda_home, "lib")

    if not all([os.path.exists(v) for v in cudaconfig.values()]):
        raise EnvironmentError(
            "The CUDA  path could not be located in $PATH, $CUDA_HOME or $CUDA_PATH. "
            "Either add it to your path, or set $CUDA_HOME or $CUDA_PATH."
        )

    return cudaconfig, version


def _is_cuda_file(path):
    return os.path.splitext(path)[1] in [".cu", ".cuh"]


def detect_amd_gpus(rocm_home):
    """Return the architectures (gfx...) of the AMD GPUs in this machine, or [] if none are found."""
    # rocm_agent_enumerator lists every agent, gfx000 being the CPU; amdgpu-arch lists only GPUs; rocminfo, the
    # last resort, also lists generic targets such as gfx9-4-generic, which the pattern below leaves out.
    tools = [pjoin(rocm_home, "bin", "rocm_agent_enumerator"), pjoin(rocm_home, "llvm", "bin", "amdgpu-arch"),
             pjoin(rocm_home, "lib", "llvm", "bin", "amdgpu-arch"), "rocm_agent_enumerator", "amdgpu-arch",
             pjoin(rocm_home, "bin", "rocminfo"), "rocminfo"]
    for tool in tools:
        if IS_WINDOWS and not tool.endswith(".exe") and os.path.isabs(tool):
            tool += ".exe"
        if not (os.path.isfile(tool) or shutil.which(tool)):
            continue
        try:
            out = subprocess.run([tool], capture_output=True, text=True, timeout=60).stdout
        except (OSError, subprocess.SubprocessError):
            continue
        archs = sorted({a for a in re.findall(r"gfx[0-9a-f]+(?![-0-9a-z])", out) if a != "gfx000"})
        if archs:
            return archs
    return []


def locate_hipcc(rocm_home):
    """hipcc in the ROCm install, else the one on the PATH (some packages put it in /usr/bin)."""
    hipcc = pjoin(rocm_home, "bin", "hipcc")
    if os.path.isfile(hipcc):
        return hipcc
    return shutil.which("hipcc") or hipcc


def locate_rocm():
    """Locate the ROCm install and the target GPU architecture(s) for HIP."""
    rocm_home = next((os.environ[v] for v in ROCM_ENV_VARS if os.environ.get(v)), None)
    if not rocm_home and shutil.which("hipcc"):
        # The backend may have been chosen because hipcc is on the PATH.
        rocm_home = os.path.dirname(os.path.dirname(os.path.realpath(shutil.which("hipcc"))))
    rocm_home = rocm_home or "/opt/rocm"
    hip_arch = (os.environ.get("HIP_ARCH") or os.environ.get("HCC_AMDGPU_TARGET") or "").strip()
    if hip_arch:
        arch_source = "set in HIP_ARCH"
    else:
        found = detect_amd_gpus(rocm_home)
        if not found:
            raise EnvironmentError(
                "TIGRE could not find an AMD GPU in this machine to compile for. Set HIP_ARCH to your "
                "GPU's architecture (rocminfo lists it as gfx...), for example HIP_ARCH=gfx1100, or a "
                "comma-separated list such as HIP_ARCH=gfx90a,gfx1100."
            )
        hip_arch = ",".join(found)
        arch_source = "found in this machine; set HIP_ARCH to choose others"
    include = pjoin(rocm_home, "include")
    lib = pjoin(rocm_home, "lib")
    if not os.path.isdir(pjoin(include, "hip")):
        raise EnvironmentError(
            f"HIP headers not found in {include}; set ROCM_PATH to the ROCm install."
        )
    return {
        "home": rocm_home,
        "include": include,
        "lib64": lib,
        "hipcc": os.environ.get("HIPCC") or locate_hipcc(rocm_home),
        "arch": hip_arch,
        "arch_source": arch_source,
    }


if USE_SYCL:
    CUDA = {"home": None, "include": "", "lib64": ""}
elif IS_HIP:
    # Skip locate_cuda()/get_cuda_cc(): they shell out to nvcc, which is absent
    # on a ROCm-only host.
    CUDA = locate_rocm()
    cuda_version = 0.0
    HIP_OFFLOAD_ARGS = [f"--offload-arch={a}" for a in CUDA["arch"].split(",") if a]
    print("TIGRE: compiling for the AMD GPU architectures " + CUDA["arch"] + " (" + CUDA["arch_source"] + ")")
else:
    CUDA, CUDA_VERSION = locate_cuda()

    cuda_version = 11.0
    try:
        cuda_version = float(CUDA_VERSION)
    except ValueError:
        cuda_list = re.findall(r'\d+', CUDA_VERSION)
        cuda_version = float( str(cuda_list[0] + '.' + cuda_list[1]))

    # GPU architectures to compile for. Default: every one this nvcc supports (as for releases). For development and
    # testing, TIGRE_CUDA_ARCH limits them, which makes the build several times faster; the result then runs only on
    # those GPUs. Examples: TIGRE_CUDA_ARCH=89 (RTX 40xx), TIGRE_CUDA_ARCH=75,89, or TIGRE_CUDA_ARCH=native (the GPUs
    # in this machine; nvcc 11.6 or newer).
    _arch = os.environ.get("TIGRE_CUDA_ARCH", "").strip().lower()
    if _arch == "native":
        COMPUTE_CAPABILITY_ARGS.insert(0, "-arch=native")
    elif _arch:
        for item in re.findall(r"\d+", _arch):
            COMPUTE_CAPABILITY_ARGS.insert(0, f"-gencode=arch=compute_{item},code=sm_{item}")
    else:
        # The GPUs of NVIDIA's Jetson boards (compute capability 5.3, 6.2, 7.2, 8.7 and Thor's 10.1, 11.0 from CUDA 13)
        # are only in those boards: leave them out unless this is one, which shortens the build.
        on_jetson = os.path.exists("/etc/nv_tegra_release")
        for item in get_cuda_cc(CUDA["home"]):
            if not on_jetson and item in ("53", "62", "72", "87", "101", "110"):
                continue
            str_arg = f"-gencode=arch=compute_{item},code=sm_{item}"
            COMPUTE_CAPABILITY_ARGS.insert(0, str_arg)
    if _arch:
        print("TIGRE: compiling only for the GPU architectures in TIGRE_CUDA_ARCH=" + _arch)
    # nvcc 11.2 and newer compile the GPU architectures of each file in parallel, on every CPU core (same output).
    if cuda_version >= 11.2:
        COMPUTE_CAPABILITY_ARGS.append("--threads=0")


# Obtain the numpy include directory.  This logic works across numpy versions.
try:
    NUMPY_INCLUDE = numpy.get_include()
except AttributeError:
    NUMPY_INCLUDE = numpy.get_numpy_include()


COMMON_MSVC_FLAGS = ["/MD", "/wd4819", "/EHsc"]


COMMON_NVCC_FLAGS = [
    "-D__CUDA_NO_HALF_OPERATORS__",
    "-D__CUDA_NO_HALF_CONVERSIONS__",
    "-D__CUDA_NO_HALF2_OPERATORS__",
    "--expt-relaxed-constexpr",
]


def _join_cuda_home(*paths):
    return os.path.join(CUDA["home"], *paths)


class BuildExtension(build_ext):
    """
    A custom :mod:`Cython.Distutils` build extension .

    This :class:`Cython.Distutils.build_ext` subclass takes care of passing the
    minimum required compiler flags (e.g. ``-std=c++11``) as well as mixed
    C++/CUDA compilation (and support for CUDA files in general).

    When using :class:`BuildExtension`, it is allowed to supply a dictionary
    for ``extra_compile_args`` (rather than the usual list) that maps from
    languages (``cxx`` or ``nvcc``) to a list of additional compiler flags to
    supply to the compiler. This makes it possible to supply different flags to
    the C++ and CUDA compiler during mixed compilation.
    """

    @classmethod
    def with_options(cls, **options):
        """
        Returns an alternative constructor that extends any original keyword
        arguments to the original constructor with the given options.
        """

        def init_with_options(*args, **kwargs):
            kwargs = kwargs.copy()
            kwargs.update(options)
            return cls(*args, **kwargs)

        return init_with_options

    def __init__(self, *args, **kwargs):
        build_ext.__init__(self, *args, **kwargs)
        self.no_python_abi_suffix = kwargs.get("no_python_abi_suffix", False)

    def _use_sycl_msvc(self):
        """Compile with icx instead of cl.exe and link through icx -fsycl, which
        adds the SYCL device images and runtime library before calling link.exe."""
        compiler = self.compiler
        if not compiler.initialized:
            compiler.initialize()
        compiler.cc = SYCL_CXX
        # Link-time code generation is a cl.exe/link.exe feature that icx does not use.
        compiler.compile_options = [o for o in compiler.compile_options if o != "/GL"]

        def link(target_desc, objects, output_filename, output_dir=None, libraries=None,
                 library_dirs=None, runtime_library_dirs=None, export_symbols=None,
                 debug=False, extra_preargs=None, extra_postargs=None, build_temp=None,
                 target_lang=None):
            objects, output_dir = compiler._fix_object_args(objects, output_dir)
            libraries, library_dirs, _ = compiler._fix_lib_args(libraries, library_dirs, runtime_library_dirs)
            if output_dir is not None:
                output_filename = os.path.join(output_dir, output_filename)
            os.makedirs(os.path.dirname(os.path.abspath(output_filename)), exist_ok=True)
            link_opts = ["/LIBPATH:" + d for d in library_dirs]
            link_opts += [lib if lib.endswith(".lib") else lib + ".lib" for lib in libraries]
            link_opts += ["/EXPORT:" + sym for sym in (export_symbols or [])]
            cmd = [SYCL_CXX, "-fsycl", "/nologo", "/LD", "/MD"] + list(extra_preargs or [])
            cmd += objects + ["/Fe:" + output_filename] + list(extra_postargs or [])
            compiler.spawn(cmd + ["/link"] + link_opts)

        compiler.link = link

    def build_extensions(self):
        if USE_SYCL:
            # Compile and link everything with the DPC++ compiler.
            if self.compiler.compiler_type == "msvc":
                self._use_sycl_msvc()
                build_ext.build_extensions(self)
                return
            # compiler_so_cxx and linker_so_cxx are used for C++ sources by newer setuptools.
            for name in ("compiler_so", "compiler_so_cxx", "compiler_cxx", "linker_so", "linker_so_cxx"):
                command = getattr(self.compiler, name, None)
                if command:
                    self.compiler.set_executable(name, [SYCL_CXX] + list(command[1:]))
            build_ext.build_extensions(self)
            return
        # Register .cu and .cuh as valid source extensions.
        self.compiler.src_extensions += [".cu", ".cuh"]
        # Save the original _compile method for later.
        if self.compiler.compiler_type == "msvc":
            self.compiler._cpp_extensions += [".cu", ".cuh"]
            original_compile = self.compiler.compile
            original_spawn = self.compiler.spawn
            original_call = getattr(self.compiler, "call", None)
        else:
            original_compile = self.compiler._compile

        def unix_wrap_compile(obj, src, ext, cc_args, extra_postargs, pp_opts):
            # Copy before we make any modifications.
            cflags = copy.deepcopy(extra_postargs)
            try:
                original_compiler = self.compiler.compiler_so
                if _is_cuda_file(src) and IS_HIP:
                    hipcc = CUDA["hipcc"]
                    if not isinstance(hipcc, list):
                        hipcc = [hipcc]
                    self.compiler.set_executable("compiler_so", hipcc)
                    if isinstance(cflags, dict):
                        cflags = cflags["nvcc"]
                    cflags = (
                        ["-x", "hip", "-fPIC", "-D", "USE_HIP"]
                        + HIP_OFFLOAD_ARGS
                        + cflags
                    )
                    # rocRAND's device headers require C++14.
                    if not any(flag.startswith("-std=") for flag in cflags):
                        cflags.append("-std=c++14")
                elif _is_cuda_file(src):
                    nvcc = _join_cuda_home("bin", "nvcc")
                    if not isinstance(nvcc, list):
                        nvcc = [nvcc]
                    self.compiler.set_executable("compiler_so", nvcc)
                    if isinstance(cflags, dict):
                        cflags = cflags["nvcc"]
                    cflags = (
                        COMMON_NVCC_FLAGS
                        + ["--compiler-options", "'-fPIC'"]
                        + cflags
                        + COMPUTE_CAPABILITY_ARGS
                    )
                elif isinstance(cflags, dict):
                    cflags = cflags["cxx"]
                # NVCC does not allow multiple -std to be passed, so we avoid
                # overriding the option if the user explicitly passed it.
                if not any(flag.startswith("-std=") for flag in cflags):
                    cflags.append("-std=c++11")

                original_compile(obj, src, ext, cc_args, cflags, pp_opts)
            finally:
                # Put the original compiler back in place.
                self.compiler.set_executable("compiler_so", original_compiler)

        def win_wrap_compile(
            sources,
            output_dir=None,
            macros=None,
            include_dirs=None,
            debug=0,
            extra_preargs=None,
            extra_postargs=None,
            depends=None,
        ):

            cflags = copy.deepcopy(extra_postargs)
            extra_postargs = None

            def translate(cmd, cflags):
                # Using regex to match src, obj and include files
                src_regex = re.compile("/T(p|c)(.*)")
                src_list = [m.group(2) for m in (src_regex.match(elem) for elem in cmd) if m]

                obj_regex = re.compile("/Fo(.*)")
                obj_list = [m.group(1) for m in (obj_regex.match(elem) for elem in cmd) if m]

                include_regex = re.compile(r"((\-|\/)I.*)")
                include_list = [
                    m.group(1) for m in (include_regex.match(elem) for elem in cmd) if m
                ]

                if len(src_list) >= 1 and len(obj_list) >= 1:
                    src = src_list[0]
                    obj = obj_list[0]
                    if _is_cuda_file(src) and IS_HIP:
                        hipcc = CUDA["hipcc"]
                        rocm_home = CUDA["home"]
                        if isinstance(cflags, dict):
                            cflags = cflags["nvcc"]
                        elif not isinstance(cflags, list):
                            cflags = []

                        hip_flags = (
                            ["-x", "hip",
                             "--hip-path=" + rocm_home,
                             "-fms-runtime-lib=dll",
                             "-D", "USE_HIP"]
                            + HIP_OFFLOAD_ARGS
                        )
                        for macro in macros:
                            if len(macro) == 2:
                                if macro[1] is None:
                                    hip_flags += ["-D", macro[0]]
                                else:
                                    hip_flags += ["-D", "{}={}".format(macro[0], macro[1])]
                            elif len(macro) == 1:
                                hip_flags += ["-U", macro[0]]

                        # Filter out MSVC/Windows-SDK include paths (contain spaces
                        # and are handled by clang's own Windows target sysroot).
                        # Keep only project and ROCm include dirs.
                        hip_inc = [p for p in include_list
                                   if " " not in p]
                        # Language flag must precede the source file.
                        cmd = [hipcc] + hip_flags + ["-c", src, "-o", obj] + hip_inc
                    elif _is_cuda_file(src):
                        nvcc = _join_cuda_home("bin", "nvcc")
                        if isinstance(cflags, dict):
                            cflags = cflags["nvcc"]
                        elif not isinstance(cflags, list):
                            cflags = []

                        cflags = COMMON_NVCC_FLAGS + cflags + COMPUTE_CAPABILITY_ARGS
                        for flag in COMMON_MSVC_FLAGS:
                            cflags = ["-Xcompiler", flag] + cflags
                        for macro in macros:
                            if len(macro) == 2:
                                if macro[1] == None:
                                    cflags += ["--define-macro", macro[0]]
                                else:
                                    cflags += ["--define-macro", "{}={}".format(macro[0], macro[1])]
                            elif len(macro) == 1:
                                cflags += ["--undefine-macro", macro[0]]

                        cmd = [nvcc, "-c", src, "-o", obj] + include_list + cflags
                    elif isinstance(cflags, dict):
                        cflags = COMMON_MSVC_FLAGS  # + self.cflags['cxx']
                        cmd += cflags
                    elif isinstance(cflags, list):
                        cflags = COMMON_MSVC_FLAGS + cflags
                        cmd += cflags

                return cmd

            # setuptools >= 84 runs the compiler through Compiler.call (spawn is a
            # deprecated wrapper around it); older versions use Compiler.spawn.
            # Patch whichever one compile() uses, so .cu files still go to nvcc.
            try:
                if original_call is not None:
                    self.compiler.call = lambda cmd, **kwargs: original_call(translate(cmd, cflags), **kwargs)
                else:
                    self.compiler.spawn = lambda cmd: original_spawn(translate(cmd, cflags))
                return original_compile(
                    sources,
                    output_dir,
                    macros,
                    include_dirs,
                    debug,
                    extra_preargs,
                    extra_postargs,
                    depends,
                )
            finally:
                if original_call is not None:
                    self.compiler.call = original_call
                else:
                    self.compiler.spawn = original_spawn

        # Monkey-patch the _compile method.
        if self.compiler.compiler_type == "msvc":
            self.compiler.compile = win_wrap_compile
        else:
            self.compiler._compile = unix_wrap_compile

        # With build_ext -j the extensions are built in threads that share self.compiler. win_wrap_compile replaces
        # its call/spawn for a whole compile() and puts it back afterwards, so one thread can send another's .cu
        # files to cl.exe, and extensions that share a source write the same .obj at once. Build them one at a time.
        if IS_WINDOWS and self.parallel:
            print("TIGRE: building the extensions one at a time (build_ext -j is not supported on Windows).")
            self.parallel = None

        build_ext.build_extensions(self)

    def get_ext_filename(self, ext_name):
        # Get the original shared library name. For Python 3, this name will be
        # suffixed with "<SOABI>.so", where <SOABI> will be something like
        # cpython-37m-x86_64-linux-gnu. On Python 2, there is no such ABI name.
        # The final extension, .so, would be .lib/.dll on Windows of course.
        ext_filename = build_ext.get_ext_filename(self, ext_name)
        # If `no_python_abi_suffix` is `True`, we omit the Python 3 ABI
        # component. This makes building shared libraries with setuptools that
        # aren't Python modules nicer.
        if self.no_python_abi_suffix and sys.version_info >= (3, 0):
            # The parts will be e.g. ["my_extension", "cpython-37m-x86_64-linux-gnu", "so"].
            ext_filename_parts = ext_filename.split(".")
            # Omit the second to last element.
            without_abi = ext_filename_parts[:-2] + ext_filename_parts[-1:]
            ext_filename = ".".join(without_abi)
        return ext_filename


def include_headers(filename_list, sdist=False):
    """add hpp and h files to list if sdist is called"""
    if not sdist:
        return filename_list

    c_extensions = [".cu", ".c", ".C", ".cc", ".cpp", ".cxx", ".c++"]
    header_list = []
    for filename in filename_list:
        header = list(os.path.splitext(filename))
        if header[1] in c_extensions:
            header[1] = ".hpp"
            header_list.append("".join(header))

    filename_list += ["Common/CUDA/types_TIGRE.hpp", "Common/CUDA/errors.hpp", "Common/CUDA/tigre_release_on_error.hpp",
                      "Common/CUDA/launch_shapes.hpp", "Common/CUDA/page_locking.hpp",
                      "Common/CUDA/tv_gradient_descent.hpp", "Common/CUDA/cuda_to_hip.h"]
    return filename_list + header_list


Ax_ext = Extension(
    "tigre.utilities.cuda_interface._Ax",
    sources=include_headers(
        [
            "Common/CUDA/projection.cpp",
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/Siddon_projection.cu",
            "Common/CUDA/Siddon_projection_parallel.cu",
            "Common/CUDA/ray_interpolated_projection.cu",
            "Common/CUDA/ray_interpolated_projection_parallel.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_Ax.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)


Atb_ext = Extension(
    "tigre.utilities.cuda_interface._Atb",
    sources=include_headers(
        [
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/voxel_backprojection.cu",
            "Common/CUDA/voxel_backprojection2.cu",
            "Common/CUDA/voxel_backprojection_parallel.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_Atb.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)


tv_proximal_ext = Extension(
    "tigre.utilities.cuda_interface._tv_proximal",
    sources=include_headers(
        [
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/tv_proximal.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_tv_proximal.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)


minTV_ext = Extension(
    "tigre.utilities.cuda_interface._minTV",
    sources=include_headers(
        [
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/GD_TV.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_minTV.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)

minPICCS_ext = Extension(
    "tigre.utilities.cuda_interface._minPICCS",
    sources=include_headers(
        [
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/PICCS.cu",
            "Common/CUDA/GD_TV.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_minPICCS.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)

AwminTV_ext = Extension(
    "tigre.utilities.cuda_interface._AwminTV",
    sources=include_headers(
        [
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/GD_AwTV.cu",
            "Common/CUDA/GD_TV.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_AwminTV.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)


gpuUtils_ext = Extension(
    "tigre.utilities.cuda_interface._gpuUtils",
    sources=include_headers(
        [
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_gpuUtils.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)


RandomNumberGenerator_ext = Extension(
    "tigre.utilities.cuda_interface._RandomNumberGenerator",
    sources=include_headers(
        [
            "Common/CUDA/TIGRE_common.cpp",
            "Common/CUDA/RandomNumberGenerator.cu",
            "Common/CUDA/GpuIds.cpp",
            "Common/CUDA/gpuUtils.cu",
            "Python/tigre/utilities/cuda_interface/_randomNumberGenerator.pyx",
        ],
        sdist=sys.argv[1] == "sdist",
    ),
    define_macros=define_macros,
    library_dirs=[CUDA["lib64"]],
    libraries=[GPU_RUNTIME_LIB],
    language="c++",
    runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
    include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/"],
)


def _sycl_extension(ext):
    """Point an extension at the SYCL sources in Common/SYCL."""
    sources = []
    for source in ext.sources:
        name, extension = os.path.splitext(source)
        if source.startswith("Common/CUDA/") and (
            extension == ".cu" or source.endswith("GpuIds.cpp")
        ):
            source = "Common/SYCL/" + os.path.basename(name) + ".cpp"
        sources.append(source)
    # tigre_sycl.cpp reports through TIGRE_common (errors and warnings), so every
    # SYCL extension needs it, including _gpuUtils.
    if "Common/CUDA/TIGRE_common.cpp" not in sources:
        sources.insert(0, "Common/CUDA/TIGRE_common.cpp")
    ext.sources = sources + ["Common/SYCL/tigre_sycl.cpp"]
    ext.define_macros = define_macros + [("TIGRE_SYCL_BUILD", "1")]
    ext.library_dirs = []
    ext.libraries = []
    ext.runtime_library_dirs = []
    ext.include_dirs = [NUMPY_INCLUDE, "Common/SYCL/", "Common/CUDA/"]
    ext.extra_compile_args = SYCL_COMPILE_FLAGS
    ext.extra_link_args = SYCL_LINK_FLAGS
    return ext


ext_modules = [
    minPICCS_ext,
    Ax_ext,
    Atb_ext,
    tv_proximal_ext,
    minTV_ext,
    AwminTV_ext,
    gpuUtils_ext,
    RandomNumberGenerator_ext,
]
if USE_SYCL:
    ext_modules = [_sycl_extension(ext) for ext in ext_modules]


# Plugins: optional parts of TIGRE (Python/tigre/plugins), not built by default.
# TIGRE_PLUGINS=pct (a comma-separated list) or TIGRE_PLUGINS=all builds them,
# like Compile pCT / Compile all in MATLAB.
PLUGINS = ("pct",)


def selected_plugins():
    requested = [p.strip().lower() for p in os.environ.get("TIGRE_PLUGINS", "").split(",") if p.strip()]
    if "all" in requested:
        return list(PLUGINS)
    unknown = [p for p in requested if p not in PLUGINS]
    if unknown:
        raise RuntimeError(
            "TIGRE_PLUGINS: unknown plugin(s) " + ", ".join(unknown) + ". Known: " + ", ".join(PLUGINS) + ", or all."
        )
    return [p for p in PLUGINS if p in requested]


def pct_intercepts():
    """Intercept vector lengths for the proton CT plugin, as in MATLAB Compile('pCT', ...).

    Defaults (10, 220, 100) suit 0.25 mm pixels. TIGRE_PCT_PIXEL=0.5 scales the first two for
    another pixel size in mm; TIGRE_PCT_INTERCEPTS=10,220,100 sets all three.
    """
    sizes = [10, 220, 100]
    pixel = os.environ.get("TIGRE_PCT_PIXEL", "").strip()
    if pixel:
        try:
            scale = float(pixel) / 0.25
            if not scale > 0:
                raise ValueError
        except ValueError:
            raise RuntimeError("TIGRE_PCT_PIXEL must be a positive pixel size in mm, e.g. 0.5") from None
        # Rounded half up, like MATLAB's round (Python's round() rounds half to even).
        sizes[0] = max(1, int(10 / scale + 0.5))
        sizes[1] = max(1, int(220 / scale + 0.5))
    intercepts = os.environ.get("TIGRE_PCT_INTERCEPTS", "").strip()
    if intercepts:
        try:
            values = [int(v) for v in intercepts.split(",")]
        except ValueError:
            values = []
        if len(values) != 3 or min(values) < 1:
            raise RuntimeError("TIGRE_PCT_INTERCEPTS must be 3 positive integers, e.g. 10,220,100")
        sizes = values
    return sizes


plugin_exts = []
for plugin in selected_plugins():
    if plugin == "pct":
        if BACKEND not in ("cuda", "hip"):
            print("TIGRE: the proton CT plugin is not available for the " + BACKEND + " backend yet; not building it.")
            continue
        sizes = pct_intercepts()
        print("TIGRE: building the proton CT plugin (intercept vectors: %d in, %d in hull, %d out)." % tuple(sizes))
        plugin_exts.append(
            Extension(
                "tigre.plugins.pct._pct",
                sources=[
                    "Common/CUDA/TIGRE_common.cpp",
                    "Common/CUDA/plugins/pCT/improvedForwardProjections.cu",
                    "Common/CUDA/plugins/pCT/improvedForwardProjections_cone.cu",
                    "Python/tigre/plugins/pct/_pct.pyx",
                ],
                define_macros=define_macros
                + [("vecSizeIn", str(sizes[0])), ("vecSizeCS", str(sizes[1])), ("vecSizeOut", str(sizes[2]))],
                library_dirs=[CUDA["lib64"]],
                libraries=[GPU_RUNTIME_LIB],
                language="c++",
                runtime_library_dirs=[CUDA["lib64"]] if not IS_WINDOWS else None,
                include_dirs=[NUMPY_INCLUDE, CUDA["include"], "Common/CUDA/", "Common/CUDA/plugins/pCT/"],
            )
        )

# Dual-energy plugin data: the single copy is in Common/data (MATLAB reads it there); copy it into
# the package so it is installed. The copies are git-ignored. From an sdist, Common/data is there too.
DUAL_ENERGY_DATA = ("dual_energy_calibrations.json", "NIST_material_attenuation.json")
os.makedirs(pjoin("Python", "tigre", "plugins", "dual_energy", "data"), exist_ok=True)
for name in DUAL_ENERGY_DATA:
    shutil.copyfile(pjoin("Common", "data", name), pjoin("Python", "tigre", "plugins", "dual_energy", "data", name))

setup(
    # Packages and package data are listed in pyproject.toml.
    include_package_data=True,
    ext_modules=ext_modules + plugin_exts,
    cmdclass={"build_ext": BuildExtension},
    # since the package has c code, the egg cannot be zipped
    zip_safe=False,
)

