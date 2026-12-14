---
og:description: "TIGRE plugins: optional parts of TIGRE outside the core toolbox, how to build them in Python and MATLAB, and how to add a new one."
myst:
  html_meta:
    description: "TIGRE plugins: optional parts of TIGRE outside the core toolbox, how to build them in Python and MATLAB, and how to add a new one."
---

# Plugins

Plugins are optional parts of TIGRE that live outside the core toolbox. They
are for methods that only some users need, such as a different imaging
modality, so that core TIGRE stays small and quick to build. A plugin works in
both Python and MATLAB, with the same function names, like the rest of TIGRE.

| Plugin | What it does | Compiled | Page |
|---|---|---|---|
| `pct` (Python), `pCT` (MATLAB) | Optimised proton radiographies from single-proton data | Yes (NVIDIA and AMD GPUs) | [](proton-ct.md) |
| `dual_energy` (Python), `DualEnergy` (MATLAB) | Virtual monoenergetic images from dual-energy CBCT | No | [](dual-energy.md) |

## Building plugins

Plugins with compiled code are **not built by default**: building TIGRE as
usual gives core TIGRE only. Ask for the plugins you want when you build.
Plugins written only in Python or MATLAB need no build and are always there.

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
Set `TIGRE_PLUGINS` to a comma-separated list of plugins, or `all`, when
installing TIGRE from its source folder:

```bash
TIGRE_PLUGINS=pct pip install .
TIGRE_PLUGINS=all pip install .
```

In Windows cmd, set the variable first:

```bat
set TIGRE_PLUGINS=pct
pip install .
```

Plugins are imported from `tigre.plugins`, for example
`from tigre.plugins.pct import pCTCubicSpline`. Importing a plugin that was
not built raises an `ImportError` that says how to build it. The release
wheels do not include compiled plugins: build TIGRE from source to use them.
:::

:::{tab-item} MATLAB
:sync: matlab
From TIGRE's `MATLAB` folder:

```matlab
Compile          % core TIGRE only, as always
Compile pCT      % only the proton CT plugin (compile core TIGRE first)
Compile all      % core TIGRE and every plugin
```

`InitTIGRE` puts every plugin folder (`MATLAB/Plugins/<name>`) on the path,
with its demos and, once compiled, its MEX files.
:::
::::

A plugin can have its own build options; see its page.

## Where plugins live

| | Python | MATLAB | Shared CUDA code |
|---|---|---|---|
| Code | `Python/tigre/plugins/<name>/` | `MATLAB/Plugins/<Name>/` | `Common/CUDA/plugins/<Name>/` |
| Demos | `Python/demos/` | `MATLAB/Plugins/<Name>/Demos/` | |
| Tests | `Python/tests/test_<name>_plugin.py` | `MATLAB/Tests/test_<Name>_plugin.m` | |

Data a plugin's demos need stays in the source folder (for proton CT,
`MATLAB/Plugins/pCT/data/`) and is not installed.
Data the plugin itself needs at run time goes in `Common/data/`, read by
both languages; `setup.py` copies it into the Python package (as for the
dual-energy plugin's calibration tables).

## Adding a plugin

For contributors. A plugin is a set of functions that take and return data
in TIGRE's format: projections, images, `geo` and `angles`, as described in
[](geometry.md#python-and-matlab-order-the-axes-differently). Most plugins
are plain Python and MATLAB code. Those need no build and no registration:
put the files in the right folders and they are there. A plugin follows the
same rules as the rest of TIGRE (see
[`AGENTS.md`](https://github.com/CERN/TIGRE/blob/master/AGENTS.md) and
[`contributing.md`](https://github.com/CERN/TIGRE/blob/master/contributing.md)):
the same function names and arguments in Python and MATLAB, a line in
`changelog.md`, and few, small tests.

### Tutorial: a plugin in Python and MATLAB

This example adds a plugin called `my_plugin` (`MyPlugin` in MATLAB) with one
function, `smooth_projections`, which averages each projection over a small
box. Replace the names and the function with your own.

**1. Write the function in both languages.** Take projections in TIGRE's
order (`proj[angle, v, u]` in Python, `proj(v, u, angle)` in MATLAB) and
return them in the same order, as `float32` (`single`).

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
`Python/tigre/plugins/my_plugin/__init__.py`:

```python
"""My plugin: smoothing of projections."""

from .smooth_projections import smooth_projections

__all__ = ["smooth_projections"]
```

`Python/tigre/plugins/my_plugin/smooth_projections.py`:

```python
import numpy as np
from scipy.signal import convolve2d


def smooth_projections(proj, width=3):
    """Average each projection over a width-by-width box (width odd).

    Args:
        proj: projections, (angle, v, u).
        width (int): size of the box in detector pixels. Default 3.

    Returns:
        The smoothed projections, (angle, v, u), float32.
    """
    proj = np.asarray(proj, dtype=np.float32)
    kernel = np.full((width, width), 1 / width**2, dtype=np.float32)
    out = np.empty_like(proj)
    for i in range(proj.shape[0]):
        out[i] = convolve2d(proj[i], kernel, mode="same")
    return out
```
:::

:::{tab-item} MATLAB
:sync: matlab
`MATLAB/Plugins/MyPlugin/smooth_projections.m`:

```matlab
function proj = smooth_projections(proj, width)
%SMOOTH_PROJECTIONS Average each projection over a width-by-width box.
%   proj = smooth_projections(proj) uses a 3x3 box.
%   proj = smooth_projections(proj, width) uses a width-by-width box
%   (width odd). proj is proj(v, u, angle); the result is single.
if nargin < 2
    width = 3;
end
kernel = ones(width, 'single') / width^2;
proj = single(proj);
for i = 1:size(proj, 3)
    proj(:, :, i) = conv2(proj(:, :, i), kernel, 'same');
end
end
```

Helper functions that users should not call go in a `private/` subfolder.
:::
::::

**2. Try it.** Reinstall TIGRE (`pip install .`) or run `InitTIGRE` again, and
the plugin is there:

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
```python
import numpy as np
import tigre
import tigre.algorithms as algs
from tigre.utilities import sample_loader
from tigre.plugins.my_plugin import smooth_projections

geo = tigre.geometry_default(high_resolution=False)
angles = np.linspace(0, 2 * np.pi, 100)
head = sample_loader.load_head_phantom(geo.nVoxel)
proj = tigre.Ax(head, geo, angles)
img = algs.fdk(smooth_projections(proj), geo, angles)
```
:::

:::{tab-item} MATLAB
:sync: matlab
```matlab
geo = defaultGeometry('nVoxel', [128; 128; 128]);
angles = linspace(0, 2*pi, 100);
head = headPhantom(geo.nVoxel);
proj = Ax(head, geo, angles);
img = FDK(smooth_projections(proj), geo, angles);
```
:::
::::

**3. Add a demo** (optional): `Python/demos/<name>_demo.py` and
`MATLAB/Plugins/MyPlugin/Demos/<name>_demo.m`, doing the same thing in both
languages.

**4. Add one small test per language**, on tiny arrays so it runs in
milliseconds: `Python/tests/test_my_plugin_plugin.py` and
`MATLAB/Tests/test_MyPlugin_plugin.m`. For example, check that the output
has the input's shape and that a constant projection stays constant away
from its edges. Python tests run on every pull request.

**5. Document it.**
- A user-guide page, `docs/user-guide/<name>.md`: what the plugin does, a
  short Python and MATLAB example, and the paper to cite. Link it from the
  table at the top of this page and from `docs/user-guide/index.md` (the list
  and the `toctree`).
- The API reference: an `autofunction` line per function in
  `docs/api/python/plugins.md`, and the `.m` files in the `"plugins"` list in
  `docs/_ext/tigre_matlab_api.py`.
- The demos, if any, in `docs/_ext/tigre_demos.py`. A MATLAB demo in a plugin
  folder is given relative to `MATLAB/`, for example
  `Plugins/MyPlugin/Demos/<name>_demo.m`. Add a Python demo that needs data
  the website does not have to `NOT_RUN`.
- If you use a paper's method, its BibTeX entry in both `TIGRE.bib` files
  (`MATLAB/Utilities/TIGRE.bib`, `Python/tigre/utilities/TIGRE.bib`).
- A line under **Unreleased** in `changelog.md`.

**Data files.** If the plugin needs data at run time (tables, calibrations),
put it in `Common/data/`, read it from there in MATLAB, and copy it into the
Python package in `setup.py`, as the dual-energy plugin does. Data that only
the demos need stays next to the demos.

### Compiled plugins

A plugin with CUDA or C++ code needs these steps as well. It is then built
only when asked for (see [Building plugins](#building-plugins)).

1. **Code.** Shared CUDA code goes in `Common/CUDA/plugins/<Name>/` and
   includes `../../TIGRE_common.hpp` (not `mex.h`), so both languages can
   build it. If the C++ wrapper includes a header with device code, keep the
   `__device__` and `__global__` declarations under `#ifdef __CUDACC__`.
2. **MATLAB build.** In `MATLAB/Compile.m`, add the name to `all_plugins`
   and a `case` that calls a local `compile_<name>` function. Write the MEX
   files to `MATLAB/Plugins/<Name>/Mex_files/<arch>`, where `InitTIGRE` finds
   them.
3. **Python build.** In `setup.py`, add the name to `PLUGINS` and an
   `Extension` named `tigre.plugins.<name>._<name>` in the loop that builds
   `plugin_exts`. In the package's `__init__.py`, import the compiled module
   inside `try`/`except ImportError` and re-raise an `ImportError` that says
   how to build it. Add the generated `.cpp` to `.gitignore` (already covered
   for `Python/tigre/plugins/*/*.cpp`) and the `.pyx` to
   `[tool.setuptools.package-data]` in `pyproject.toml`.
4. **Tests.** The Python test must skip when the plugin is not built: import
   it in `try`/`except ImportError` and call
   `pytest.skip(..., allow_module_level=True)`. `pytest.importorskip` is not
   enough, because from pytest 9 it only skips a missing module, not the
   plugin's own `ImportError`. Mark tests that need a GPU with
   `pytest.mark.gpu`.
5. **Docs.** Add the compiled module to `autodoc_mock_imports` in
   `docs/conf.py`, and a Python demo that needs the compiled plugin to
   `NOT_RUN` in `docs/_ext/tigre_demos.py`.
