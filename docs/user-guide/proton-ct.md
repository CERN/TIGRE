---
og:description: "Reconstruct proton CT data with TIGRE: the proton CT plugin, its geometry and the algorithms it supports."
myst:
  html_meta:
    description: "Reconstruct proton CT data with TIGRE: the proton CT plugin, its geometry and the algorithms it supports."
---

# Proton CT

TIGRE includes a proton CT plugin, written in CUDA, for Python and MATLAB. It
turns proton CT measurements into optimised proton radiographies, following
the method of
[Collins-Fekete et al. (2016)](https://doi.org/10.1088/0031-9155/61/23/8232).
Protons scatter as they cross the object, so their paths are not straight
lines. The plugin estimates each proton's path with a cubic spline and
bins its water-equivalent path length (WEPL) along that path.

The radiographies can then be reconstructed with TIGRE's usual algorithms to
give a full proton CT image, or used on their own.

The plugin lives in `Python/tigre/plugins/pct` and `MATLAB/Plugins/pCT`, with
its CUDA code in `Common/CUDA/plugins/pCT`. Like other compiled
[plugins](plugins.md), it is not compiled with the rest of TIGRE. The method
and its validation are described in
[Kaser et al. (2023)](https://doi.org/10.1016/j.zemedi.2022.08.005); cite it
if you use the plugin. The function reference is in the API pages
([Python](../api/python/plugins.md), [MATLAB](../api/matlab/plugins.md)).

Use `geo.mode = 'parallel'` for a parallel beam, as in the demo and the
paper, or `'cone'` for a beam diverging from a source at `geo.DSO` upstream of
the centre (for example from scanning magnets). In cone mode a proton's path
is binned along lines from the source, so the radiography is in the plane of
the exit detector. Both modes are checked against an independent CPU
calculation on the demo data, without a convex hull.

## Building the plugin

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
Set `TIGRE_PLUGINS` when installing TIGRE from its source folder:

```bash
TIGRE_PLUGINS=pct pip install .
```

In Windows cmd: `set TIGRE_PLUGINS=pct`, then `pip install .`.
`TIGRE_PLUGINS=all` builds every plugin.
:::

:::{tab-item} MATLAB
:sync: matlab
Compile TIGRE first (`Compile`), then, from TIGRE's `MATLAB` folder:

```matlab
Compile pCT
```

`Compile all` compiles TIGRE and every plugin in one go.
:::
::::

Each proton's path is stored in fixed-length intercept vectors, whose lengths
are set when compiling. The defaults (10 before the hull, 220 inside it, 100
after it) suit 0.25 mm pixels. For another pixel size, give it in mm (if the
pixel lengths in x and y differ, give the smaller one), or set the three
lengths yourself:

| | Python (environment variable) | MATLAB |
|---|---|---|
| Pixel size | `TIGRE_PCT_PIXEL=0.5` | `Compile('pCT', '-pct_pixel', 0.5)` |
| Lengths | `TIGRE_PCT_INTERCEPTS=10,220,100` | `Compile('pCT', '-pct_intercepts', [10 220 100])` |

When the code runs, it reports how many protons it rejected because the
intercept vectors were too short. In Python, `tigre.plugins.pct.INTERCEPTS`
gives the lengths it was compiled with.

`CompilePCT`, used in earlier versions of MATLAB TIGRE, has been replaced by
`Compile pCT`.

## Input data

Load the measured or simulated data in any format you can read (`.mat` or
raw binary files work well). All lengths must be in millimetres.

| Parameter | Name in the demo | Unit |
|---|---|---|
| Water-equivalent path length | `Wepl` | mm |
| Entry position, x and y | `posIn` | mm |
| Exit position, x and y | `posOut` | mm |
| Entry direction, x and y | `dirIn` | mm, with the z component equal to 1 |
| Exit direction, x and y | `dirOut` | mm, with the z component equal to 1 |

Before computing the radiography, remove protons with large angular or
energy deviations from the data set (3-sigma cuts), or the result will not be
reliable.

## Computing a radiography

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
```python
from tigre.plugins.pct import pCTCubicSpline

proj = pCTCubicSpline(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo)
```
:::

:::{tab-item} MATLAB
:sync: matlab
```matlab
proj = pCTCubicSpline(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo);
```
:::
::::

- `Wepl` holds the WEPL of each of the N protons.
- `posIn`, `posOut`, `dirIn` and `dirOut` hold x and y for each proton: a
  vector of length 2N (the x values of all protons, then the y values), or in
  Python an array of shape `(2, N)` (row 0 x, row 1 y), in MATLAB an N-by-2
  matrix (`[x y]`).
- `eIn` is the initial beam energy, in MeV.
- Any numeric type works; they are converted to single precision.
- `proj` is indexed `[y, x]` in Python and `(y, x)` in MATLAB. Pixels that no
  proton crossed are NaN.

`geo` can be any object (Python) or struct (MATLAB) with these fields:

| Field | Meaning | Unit |
|---|---|---|
| `dDetector` | Pixel size of the radiography: (y, x) in Python, [x; y] in MATLAB, like other TIGRE detector fields | mm |
| `sDetector` | Size of the radiography, same order | mm |
| `DSO` | Distance from the source to the origin (positive) | mm |
| `DSID` | Distance from the source to the entry detector (positive) | mm |
| `DSD` | Distance from the source to the exit detector (positive) | mm |
| `mode` | `'parallel'` or `'cone'` | |
| `hull` | Convex hull parameters `[a, b, alpha, h]` | mm |

The origin is at the centre of the object. Set `h = 0` to compute without a
convex hull. Otherwise the hull is the elliptical cylinder

$$
\frac{(x\cos\alpha - z\sin\alpha)^2}{a^2} + \frac{(x\sin\alpha + z\cos\alpha)^2}{b^2} = 1,
\qquad -\frac{h}{2} \le y \le \frac{h}{2},
$$

that is, an ellipse rotated by $\alpha$ around the y axis.

## Testing

`Python/demos/pRad_demo.py` and `MATLAB/Plugins/pCT/Demos/pRad_demo.m`
compute one optimised radiography in parallel geometry from a simulated test
data set, `MATLAB/Plugins/pCT/data/pCT_data.mat` (the Python demo needs a
TIGRE source folder for it). Run one to check that the plugin works on your
system. `Python/tests/test_pct_plugin.py` and
`MATLAB/Tests/test_pCT_plugin.m` are quicker checks with 100 synthetic
protons.

## Notes

- If `Compile pCT` fails with missing symbols, check that the `libstdc++`
  shipped with MATLAB is compatible with your CUDA version and your system's
  `gcc`.
- The plugin is CUDA only (NVIDIA GPUs).
- It was first tested on Debian 10 with CUDA 11.2, an NVIDIA RTX 4000, and
  MATLAB R2020b and R2021b.
