---
og:description: "How TIGRE describes a CT scanner: source and detector distances, detector and image sizes, offsets, rotations and angles."
myst:
  html_meta:
    description: "How TIGRE describes a CT scanner: source and detector distances, detector and image sizes, offsets, rotations and angles."
---

# Describing your scanner: the geometry

Every TIGRE operation takes three things: the data (an image or a set of
projections), a **geometry** that describes the scanner, and the
**angles** at which the projections were taken. This page explains the
geometry fields, the coordinate system they live in, and how to describe
less common scanners.

## Coordinate system

TIGRE uses a right-handed coordinate system centred on the **origin**, the
point the source and detector rotate around.

- At angle 0 the source sits on the positive x axis, at a distance `DSO`
  from the origin, and the detector sits on the other side, at a distance
  `DSD` from the source.
- The detector's `u` axis (its columns) is parallel to y, and its `v` axis
  (its rows) is parallel to z.
- A positive angle rotates the source and detector around the z axis.
- The image is centred on the origin unless you move it with `offOrigin`.

To see your own geometry, plot it:

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
```python
import numpy as np
import tigre

geo = tigre.geometry_default()
tigre.plot_geometry(geo, angle=-np.pi / 6)
```
:::

:::{tab-item} MATLAB
:sync: matlab
```matlab
geo = defaultGeometry();
plotgeometry(geo, -pi/6);
```
:::
::::

```{figure} images/geometry.jpg
:alt: Diagram of TIGRE's cone-beam geometry, labelling the source, detector and image with their distances, sizes and offsets
:width: 100%

TIGRE's geometry for one projection. In the figure, $\vec{V}_{orig}$ is
`offOrigin`, $\vec{V}_{det}$ is `offDetector`, CoR is `COR`, $(\phi, \theta, \psi)$
is `rotDetector`, and the turns $z_1$, $y_1$, $z_2$ are a view's three `angles`, in
that order (see [Angles](#angles)).
From [Biguri et al. (2025), TIGRE v3](https://doi.org/10.1088/2631-8695/adbb3a),
figure 1 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). MATLAB's
`showGeoCBCTDiagram` shows a similar diagram.
```

## The fields

All distances are in millimetres (any unit works, as long as every field
uses the same one) and all angles are in radians.

| Field | Size | Meaning |
|---|---|---|
| `DSD` | 1, or one per angle | Distance from the source to the detector. |
| `DSO` | 1, or one per angle | Distance from the source to the origin. |
| `nDetector` | 2 | Number of detector pixels. |
| `dDetector` | 2 | Size of one detector pixel. |
| `sDetector` | 2 | Total size of the detector, `nDetector * dDetector`. |
| `nVoxel` | 3 | Number of voxels in the image. |
| `dVoxel` | 3 | Size of one voxel. |
| `sVoxel` | 3 | Total size of the image, `nVoxel * dVoxel`. |
| `offOrigin` | 3, or 3 per angle | Shift of the image centre from the origin. Optional, default 0. |
| `offDetector` | 2, or 2 per angle | Shift of the detector centre. Optional, default 0. |
| `rotDetector` | 3, or 3 per angle | Detector rotation (roll, pitch, yaw). Optional, default 0. |
| `COR` | 1, or one per angle | Centre-of-rotation shift: moves source and detector together, sideways to the central ray (along y at angle 0). Optional, default 0. |
| `accuracy` | 1 | Sampling step of the `interpolated` projector, in voxels. Optional, default 0.5. |
| `mode` | text | `"cone"` (default) or `"parallel"`. |

TIGRE checks that `nVoxel * dVoxel` equals `sVoxel`, and that
`nDetector * dDetector` equals `sDetector`, and raises an error if they don't
match. Set all three of each group, as in the example below.

## Python and MATLAB order the axes differently

This is the most common source of confusion when moving code between the two
languages.

- **MATLAB** stores vectors in `(x, y, z)` order for the image and `(u, v)`
  for the detector.
- **Python** reverses them to match NumPy's index order: `(z, y, x)` for the
  image and `(v, u)` for the detector.

Here `z` is the rotation axis, `u` runs along a detector row and `v` along a
detector column (parallel to `z` when the detector is not rotated).

:::{table}
:class: tigre-axes

| | MATLAB | Python |
|---|---|---|
| Image vectors: `nVoxel`, `dVoxel`, `sVoxel`, `offOrigin` | `[x; y; z]` | `[z, y, x]` |
| Detector vectors: `nDetector`, `dDetector`, `sDetector`, `offDetector` | `[u; v]` | `[v, u]` |
| Image size | `[nx ny nz]` | `(nz, ny, nx)` |
| Voxel at `(x, y, z)` | `img(ix, iy, iz)` | `img[iz, iy, ix]` |
| Slice across the rotation axis | `img(:, :, iz)` | `img[iz]` |
| Projections size | `[nv nu nAngles]` | `(nAngles, nv, nu)` |
| Pixel `(u, v)` of projection `t` | `proj(iv, iu, it)` | `proj[it, iv, iu]` |
| One projection | `proj(:, :, it)` | `proj[it]` |
| Sinogram of detector row `v` | `proj(iv, :, :)` | `proj[:, iv, :]` |

:::

```{note}
In MATLAB, the detector vectors are in `(u, v)` order but projections are
indexed `proj(v, u, angle)`, with `v` first. So `size(proj)` is
`[geo.nDetector(2), geo.nDetector(1), numel(angles)]`, not `geo.nDetector`
followed by the number of angles. This only shows with a detector that is not
square.
```

`rotDetector` is the exception to the order: it is `(roll, pitch, yaw)` in
both languages. To move arrays from one language to the other, see
[](interoperability.md#matlab-and-python-together).

For example, moving the image 10 mm along the rotation axis is
`geo.offOrigin = [0; 0; 10]` in MATLAB and
`geo.offOrigin = np.array([10, 0, 0])` in Python.

## A complete example

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
```python
import numpy as np
import tigre

geo = tigre.geometry()
# Distances
geo.DSD = 1536                                  # source to detector (mm)
geo.DSO = 1000                                  # source to origin (mm)
# Detector, in (v, u) order
geo.nDetector = np.array([512, 512])            # pixels
geo.dDetector = np.array([0.8, 0.8])            # pixel size (mm)
geo.sDetector = geo.nDetector * geo.dDetector   # detector size (mm)
# Image, in (z, y, x) order
geo.nVoxel = np.array([256, 256, 256])          # voxels
geo.sVoxel = np.array([256, 256, 256])          # image size (mm)
geo.dVoxel = geo.sVoxel / geo.nVoxel            # voxel size (mm)
# Optional
geo.offOrigin = np.array([0, 0, 0])             # image offset (mm)
geo.offDetector = np.array([0, 0])              # detector offset (mm)
geo.accuracy = 0.5                              # interpolated projector step (voxels)
geo.mode = "cone"

angles = np.linspace(0, 2 * np.pi, 360, endpoint=False)
print(geo)
```
:::

:::{tab-item} MATLAB
:sync: matlab
```matlab
% Distances
geo.DSD = 1536;                             % source to detector (mm)
geo.DSO = 1000;                             % source to origin (mm)
% Detector, in (u, v) order
geo.nDetector = [512; 512];                 % pixels
geo.dDetector = [0.8; 0.8];                 % pixel size (mm)
geo.sDetector = geo.nDetector .* geo.dDetector;
% Image, in (x, y, z) order
geo.nVoxel = [256; 256; 256];               % voxels
geo.sVoxel = [256; 256; 256];               % image size (mm)
geo.dVoxel = geo.sVoxel ./ geo.nVoxel;      % voxel size (mm)
% Optional
geo.offOrigin = [0; 0; 0];                  % image offset (mm)
geo.offDetector = [0; 0];                   % detector offset (mm)
geo.accuracy = 0.5;                         % interpolated projector step (voxels)
geo.mode = 'cone';

angles = linspace(0, 2*pi, 360);
angles(end) = [];
```
:::
::::

If you are just experimenting, the default geometries save typing:
`tigre.geometry_default(high_resolution=False)` in Python (a 64³ image) or
`defaultGeometry('nVoxel', [64; 64; 64])` in MATLAB.

## Angles

`angles` is usually a vector of N rotation angles in radians, one per
projection. TIGRE does not need them to be equally spaced, sorted or to
cover a full circle.

You can also give an N×3 array (3×N in MATLAB). Each row is then a set of
ZYZ Euler angles, which describes source and detector trajectories that are
not a circle around z. See the arbitrary-axis demo
([Python](https://github.com/CERN/TIGRE/blob/master/Python/demos/d18_ArbitraryAxisOfRotation.py),
[MATLAB](https://github.com/CERN/TIGRE/blob/master/MATLAB/Demos/d18_ArbitraryAxisOfRotation.m)).
FDK does not support these geometries; use an iterative algorithm.

## Fields that change per projection

`DSD`, `DSO`, `offOrigin`, `offDetector`, `rotDetector` and `COR` can be
given once, or once per angle. A per-angle value lets you describe
geometries that are not a plain circular scan.

**Helical scans.** Move the image along the rotation axis at each angle with
`offOrigin`. In Python that is column 0, `geo.offOrigin[:, 0]`; in MATLAB it
is row 3, `geo.offOrigin(3, :)`. See demo 13
([Python](https://github.com/CERN/TIGRE/blob/master/Python/demos/d13_HelicalGeometry.py),
[MATLAB](https://github.com/CERN/TIGRE/blob/master/MATLAB/Demos/d13_HelicalGeometry.m)).

**Detector offsets.** A detector shifted sideways, for example to widen the
field of view with a half-fan scan, is described with `offDetector`. See
demo 14 ([Python](https://github.com/CERN/TIGRE/blob/master/Python/demos/d14_Offsets.py),
[MATLAB](https://github.com/CERN/TIGRE/blob/master/MATLAB/Demos/d14_Offsets.m)).

**Detector rotation.** Small misalignments of the detector are described with
`rotDetector`. The first value (roll) rotates the detector within its own
plane, which is usually the only one that needs correcting in practice. See
demo 17 ([Python](https://github.com/CERN/TIGRE/blob/master/Python/demos/d17_DetectorRotation.py),
[MATLAB](https://github.com/CERN/TIGRE/blob/master/MATLAB/Demos/d17_DetectorRotation.m)).

**Centre of rotation.** If the rotation axis does not project onto the centre
of the detector, set `COR`. TIGRE can estimate it from the data with
`tigre.computeCOR` (Python) or `computeCOR` (MATLAB).

**Tilted rotation axis.** If the centre of rotation is different at the top
and at the bottom of the image, the rotation axis is tilted within the
detector plane. Measure it at two heights and give both values to
`tiltedAxisGeo`: "top" is the `+z` end of the image, seen by the last
detector rows. It sets `COR`, `rotDetector` and `offOrigin` so that the
tilt is described exactly, and the image comes out aligned with the axis:

```python
# Python: computeCOR on a row near each end of the detector.
# Row 0 is the bottom (-z) end, the last row the top (+z) end.
bottom, top = 50, geo.nDetector[0] - 50
cor_bottom = tigre.computeCOR(proj, geo, angles, slc=bottom)
cor_top = tigre.computeCOR(proj, geo, angles, slc=top)
height = (top - bottom) * geo.dDetector[0] * geo.DSO / geo.DSD  # at the rotation axis
geo = tigre.tiltedAxisGeo(geo, cor_top, cor_bottom, height)
```

```matlab
% MATLAB
bottom = 50; top = geo.nDetector(2) - 50;
corBottom = computeCOR(proj, geo, angles, bottom);
corTop = computeCOR(proj, geo, angles, top);
height = (top - bottom) * geo.dDetector(2) * geo.DSO / geo.DSD;
geo = tiltedAxisGeo(geo, corTop, corBottom, height);
```

Iterative algorithms are exact with this geometry. FDK filters along the
detector rows, so it is approximate for a tilted axis: for large tilts, rotate
the projections by the tilt angle instead and set only `COR`.

**Image size for real data, and a quick low-resolution run.**
`computeImageGeo(geo)` (Python `tigre.computeImageGeo`) sets `nVoxel`,
`dVoxel` and `sVoxel` from the detector: voxels the size of a detector pixel
seen at the rotation axis (`dDetector * DSO / DSD`), and enough of them to
cover the field of view, including an offset (half-fan) detector.
`changeResolution(geo, factor, proj)` (Python `tigre.changeResolution`) gives
a coarser version: the same image size with `factor` times fewer voxels per
axis and, if the projections are given, the projections binned by the same
factor, with the detector changed to match. This is handy to tune an
algorithm's parameters on a small problem first:

```python
geo = tigre.computeImageGeo(geo)
geo_small, proj_small = tigre.changeResolution(geo, 4, proj)
```

```matlab
geo = computeImageGeo(geo);
[geoSmall, projSmall] = changeResolution(geo, 4, proj);
```

**Focal spot drift.** If the source's focal spot moves during the scan (for
example as the tube heats up), `spotDriftGeo(geo, drift, angles)` (Python
`tigre.spotDriftGeo`) describes it with the existing fields. `drift` is the
source's movement from its nominal place, in mm, one entry per projection, in
the frame that rotates with the scanner: along `v` and `u` (the same
directions as `offDetector`) and, optionally, along the central ray towards
the detector. The source and detector are moved back together, which shifts
`offDetector`, the per-angle `offOrigin`, and `DSO` and `DSD` for the third
component. Python takes `drift` with shape `(N, 2)` or `(N, 3)`, columns
`(v, u[, w])`; MATLAB takes `2xN` or `3xN`, rows `[u; v[; w]]`, the same
orders as `offDetector`.

```python
geo = tigre.spotDriftGeo(geo, drift, angles)
```

```matlab
geo = spotDriftGeo(geo, drift, angles);
```

**Fixed detectors and moving sources.** Helpers build per-angle geometries
for these cases: `staticDetectorGeo` (the source on an arc),
`staticDetLinearSourceGeo` (the source on a line) and
`ArbitrarySourceDetMoveGeo` (source and detector anywhere). In Python they are
`tigre.staticDetectorGeo` and so on. They return a geometry and its angles:
in Python as `geo.angles`, in MATLAB as a second output,
`[geo, angles] = staticDetLinearSourceGeo(geo, s_pos)`.

**Any source and detector positions.** A geometry described by the positions
of the source and the detector in each view can be converted to a TIGRE
geometry: see {ref}`geometries-from-other-software`.

## Other scanner types

**Parallel beam.** Set `geo.mode = "parallel"`. All rays are then parallel;
`DSD` and `DSO` only set where each ray starts and ends, so keep both ends
outside the image. In Python,
`tigre.geometry(mode="parallel", nVoxel=np.array([nz, ny, nx]))` builds a
parallel geometry with one-millimetre voxels and pixels. See demo 15.

**2D tomography.** TIGRE is a 3D code, so a 2D problem is a 3D problem one
voxel thick: set the image to 1 slice and the detector to 1 row, and make the
detector pixel height equal to the voxel height. In Python that means
`nVoxel = [1, ny, nx]` and `nDetector = [1, nu]`. See demo 16.

**Digital breast tomosynthesis.** A limited-angle cone-beam scan; see demo 19.

**Curved detectors.** TIGRE's projectors assume a flat detector. Resample
curved-detector data onto a flat detector first with `flatten_detector`
(in Python, `from tigre.utilities.curved_detector import flatten_detector`),
then reconstruct as usual with the geometry it returns (Python updates `geo`
in place). It handles cylindrical detectors centred on the source, with the
cylinder's axis parallel to the rotation axis: `DSD` is the radius of the arc,
the detector's width is given as the angle the arc covers, in radians
(`sDetector[1]` in Python, `sDetector(1)` in MATLAB, or the `arclength`
option), and the detector must be centred (`offDetector` zero). Each flat
pixel is interpolated from the curved pixels its ray crosses, so rows far from
the centre are rescaled with the fan angle too. The flat detector keeps the
curved one's rows; `oversample` sets how many flat columns there are per curved
one. The interpolation blurs the data slightly. See the curved-detector demo
(`d24` in Python, `d024` in MATLAB).

## Checking your geometry

Most reconstruction problems are geometry problems. Before tuning an
algorithm:

1. Plot the geometry and check that the image sits inside the cone of rays.
2. Reconstruct with FDK (or FBP for parallel beam). Blurred or doubled edges
   usually mean a wrong `COR`, a wrong `offDetector` or the wrong sign of the
   angles.
3. Forward-project your reconstruction with `Ax` and compare it with your
   measured projections. They should line up.

[](geometry-walkthrough.md) goes through these checks step by step, and
[](artefacts.md) shows what each common mistake looks like.

(geometries-from-other-software)=
## Geometries from other software

TIGRE describes a scan with the fields above, and that is how to set up a TIGRE
geometry. If a scanner or another program already describes the scan another
way, TIGRE can convert two such descriptions into its own:

- **Vectors.** One row of 12 numbers per view, in the layout of ASTRA's
  `cone_vec` geometry: the source position `s`, the detector centre `d`, the
  step `u` from one pixel to the next column, and the step `v` from one row to
  the next. They are in TIGRE's frame (the image centre at the origin, in the
  units of `geo`) and follow TIGRE's projection layout, so check the axes,
  units and row order before using vectors from ASTRA (see
  [](interoperability.md)). `from_vector_to_TIGRE` makes a TIGRE geometry from
  them and `from_TIGRE_to_vector` does the reverse (Python:
  `from tigre.utilities.vector_geometry import from_vector_to_TIGRE`; MATLAB:
  `[geo, angles] = from_vector_to_TIGRE(geo, vectors)`). Any rigid placement
  of source and detector relative to the image converts, including static
  source arrays that do not rotate about a common centre. Detectors whose `u`
  and `v` are not perpendicular, or whose pixel size changes between views,
  are refused.
- **RTK's geometry** (the Reconstruction Toolkit's `geometry.xml`):
  `rtk_geo_to_tigre_geo` and `tigre_geo_to_rtk_geo` (Python: in
  `tigre.utilities.rtk_geometry`; MATLAB: in `Utilities`). The RTK data
  loader uses them; see [](loading-data.md).

The three figures below show one view of one scan, described each way. Every
position and number in them is computed by these conversion functions
(`docs/tools/make_geometry_figures.py` draws them).

```{figure} images/geometry-tigre.png
:alt: One cone-beam view labelled with TIGRE's geo fields: DSO, DSD, the angle alpha, offDetector from the centred detector, and diagrams of the three angles and of the detector rotation
:width: 85%

TIGRE's fields. In this view only α, `DSO`, `DSD` and `offDetector` are not
zero; the two small diagrams show the three angles of a view and the
detector's rotation.
```

```{figure} images/geometry-vectors.png
:alt: The same view labelled as vectors: source s, detector centre d, and the pixel steps u and v, with the row of the vectors array printed and indexed below
:width: 85%

The same view as vectors: the row of `vectors` for view `i`, with each group of
three numbers and its slice.
```

```{figure} images/geometry-rtk.png
:alt: The same view labelled with RTK's parameters: RTK's axes, GantryAngle, SourceToIsocenterDistance, SourceToDetectorDistance and ProjectionOffset
:width: 85%

The same view in RTK's parameters, drawn in TIGRE's frame: RTK's x, y and z
are TIGRE's y, z and x. The position of the first pixel is stored with the
projections (their MetaImage Offset), not in `geometry.xml`.
```

Demo 27 converts this view each way and back, and builds a scan from vectors
in which the source goes up and down twice per turn
([Python](https://github.com/CERN/TIGRE/blob/master/Python/demos/d27_VectorGeometry.py),
[MATLAB](https://github.com/CERN/TIGRE/blob/master/MATLAB/Demos/d27_VectorGeometry.m)).

**Another geometry definition?** If your scanner or software describes its
geometry another way, please open an
[issue](https://github.com/CERN/TIGRE/issues) with the definition (a document
or a paper) and, if you can, one example scan, and we will add a conversion to
TIGRE.
