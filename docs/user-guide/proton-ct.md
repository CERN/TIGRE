---
og:description: "Reconstruct proton CT data with TIGRE: the proton CT module, its geometry and the algorithms it supports."
myst:
  html_meta:
    description: "Reconstruct proton CT data with TIGRE: the proton CT module, its geometry and the algorithms it supports."
---

# Proton CT

TIGRE includes a proton CT plugin for MATLAB, written in CUDA, that turns proton CT
measurements into optimised proton radiographies, following the method of
[Collins-Fekete et al. (2016)](https://doi.org/10.1088/0031-9155/61/23/8232).
Protons scatter as they cross the object, so their paths are not straight
lines. The plugin estimates each proton's path with a cubic spline and
bins its water-equivalent path length (WEPL) along that path.

The radiographies can then be reconstructed with TIGRE's usual algorithms to
give a full proton CT image, or used on their own. A Python version is not
available yet.

The plugin lives in `MATLAB/Plugins/pCT` (its CUDA code in
`Common/CUDA/plugins/pCT`). It is not compiled with the rest of TIGRE.

## Building the plugin

Compile TIGRE first (`Compile`), then, from TIGRE's `MATLAB` folder:

```matlab
Compile pCT
```

`Compile all` compiles TIGRE and every plugin in one go.

Each proton's path is stored in fixed-length intercept vectors, whose lengths
are set when compiling. The defaults (10 before the hull, 220 inside it, 100
after it) suit 0.25 mm pixels. For another pixel size, give it in mm (if the
pixel lengths in x and y differ, give the smaller one):

```matlab
Compile('pCT', '-pct_pixel', 0.5)
```

or set the three lengths yourself with
`Compile('pCT', '-pct_intercepts', [10 220 100])`. When the code runs, it
reports how many protons it rejected because the intercept vectors were too
short.

`CompilePCT`, used in earlier versions, still works but is deprecated: it now
calls `Compile('pCT')` and no longer asks questions.

## Input data

Load the measured or simulated data in any format MATLAB reads (`.mat` or raw
binary files work well). All lengths must be in millimetres.

| Parameter | Name in the demo | Unit |
|---|---|---|
| Water-equivalent path length | `WEPL` | mm |
| Entry position, x and y | `posIn` | mm |
| Exit position, x and y | `posOut` | mm |
| Entry direction, x and y | `dirIn` | mm, with the z component equal to 1 |
| Exit direction, x and y | `dirOut` | mm, with the z component equal to 1 |

Before computing the radiography, remove protons with large angular or
energy deviations from the data set (3-sigma cuts), or the result will not be
reliable.

## Computing a radiography

```matlab
proj = pCTCubicSpline_mex(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo);
```

- `Wepl` is a vector of length N with the WEPL of each proton.
- `posIn`, `posOut`, `dirIn` and `dirOut` are vectors of length 2N: first the
  x values of all protons, then the y values.
- `eIn` is the initial beam energy, in MeV.
- All of them must be `single`.

`geo` uses these fields:

| Field | Meaning | Unit |
|---|---|---|
| `geo.dDetector` | Pixel size of the radiography | mm |
| `geo.sDetector` | Size of the radiography in x and y (two values) | mm |
| `geo.DSO` | Distance from the source to the origin (positive) | mm |
| `geo.DSID` | Distance from the source to the entry detector (positive) | mm |
| `geo.DSD` | Distance from the source to the exit detector (positive) | mm |
| `geo.mode` | `'parallel'` or `'cone'` | |
| `geo.hull` | Convex hull parameters `[a, b, alpha, h]` | mm |

The origin is at the centre of the object. Set `h = 0` to compute without a
convex hull. Otherwise the hull is the elliptical cylinder

$$
\frac{(x\cos\alpha - z\sin\alpha)^2}{a^2} + \frac{(x\sin\alpha + z\cos\alpha)^2}{b^2} = 1,
\qquad -\frac{h}{2} \le y \le \frac{h}{2},
$$

that is, an ellipse rotated by $\alpha$ around the y axis.

## Testing

`MATLAB/Plugins/pCT/Demos/pRad_demo.m` computes one optimised radiography in
parallel geometry from a simulated test data set (loaded with `pCTdata`, from
`MATLAB/Plugins/pCT/data`). Run it to check that the plugin works on your
system. `MATLAB/Tests/test_pCT_plugin.m` is a quicker check with 100 synthetic
protons.

## Notes

- If `Compile pCT` fails with missing symbols, check that the `libstdc++`
  shipped with MATLAB is compatible with your CUDA version and your system's
  `gcc`.
- The plugin was first tested on Debian 10 with CUDA 11.2, an NVIDIA RTX 4000,
  and MATLAB R2020b and R2021b.
