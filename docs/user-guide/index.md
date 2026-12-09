---
og:description: "The TIGRE user guide: how the toolbox works, how to set up the geometry, choose an algorithm and reconstruct your own data."
myst:
  html_meta:
    description: "The TIGRE user guide: how the toolbox works, how to set up the geometry, choose an algorithm and reconstruct your own data."
---

# User guide

This guide explains how TIGRE works and how to use it on your own data. It
assumes TIGRE is installed ([](../install/index.md)).

The documentation is split by what you need at the moment:

- **Learning TIGRE:** the first reconstruction below, then the
  [demos](../demos/index.rst), which walk through every feature step by step
  in Python and MATLAB.
- **Doing a specific task:** the how-to guides below, such as loading
  scanner data or fixing an error.
- **Understanding how it works:** the concept pages below, on the geometry,
  the projectors, the algorithms and GPU use.
- **Looking up a function:** the [API reference](../api/index.md).

## A first reconstruction

A TIGRE reconstruction needs three things: a **geometry** describing the
scanner, the **angles** of the projections, and the **projections**
themselves. This example simulates projections of a head phantom and
reconstructs them two ways.

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
```python
import numpy as np
import tigre
import tigre.algorithms as algs
from tigre.utilities import CTnoise, sample_loader

# 1. Geometry and angles
geo = tigre.geometry_default(high_resolution=False)
angles = np.linspace(0, 2 * np.pi, 100, endpoint=False)

# 2. Projections: here simulated from a phantom, with realistic noise
head = sample_loader.load_head_phantom(geo.nVoxel)
proj = tigre.Ax(head, geo, angles)
proj = CTnoise.add(proj, Poisson=1e5, Gaussian=np.array([0, 10]), attenuation=0.046)

# 3. Reconstruct
img_fdk = algs.fdk(proj, geo, angles)
img_sart = algs.ossart(proj, geo, angles, 20)

tigre.plotimg(np.concatenate([img_fdk, img_sart], axis=1), dim="z")
```
:::

:::{tab-item} MATLAB
:sync: matlab
```matlab
% 1. Geometry and angles
geo = defaultGeometry('nVoxel', [128; 128; 128]);
angles = linspace(0, 2*pi, 100);

% 2. Projections: here simulated from a phantom, with realistic noise
head = headPhantom(geo.nVoxel);
proj = Ax(head, geo, angles);
proj = addCTnoise(proj, 'Attenuation', 0.046);

% 3. Reconstruct
img_fdk = FDK(proj, geo, angles);
img_sart = OS_SART(proj, geo, angles, 20);

plotImg([img_fdk img_sart], 'Dim', 'Z');
```
:::
::::

With real data, step 2 is loading your scan instead ([](loading-data.md)).
[](real-data-tutorial.md) does this with a micro-CT scan you can download,
from loading to the final image.

## Concepts

[](geometry.md)
: The geometry fields, the coordinate system, and how to describe offsets,
  helical scans and other scanners. Start here.

[](projectors.md)
: The forward and backprojection operators everything else is built on.

[](algorithms.md)
: Which algorithm to use, and the options they share.

[](gpus.md)
: Choosing GPUs, how large problems are split, and memory use.

## How-to guides

[](artefacts.md)
: Pictures of the common mistakes (centre of rotation, angles, missing log,
  truncation, ...) and how to fix each one.

[](geometry-walkthrough.md)
: Step by step from a scanner's numbers to a checked geometry.

[](loading-data.md)
: Reading data from Nikon, Bruker, Varian and other scanners.

[](real-data-tutorial.md)
: A worked example on a micro-CT scan you can download: loading, checking the
  geometry, fixing the centre of rotation, reconstructing.

[](interoperability.md)
: Using TIGRE with PyTorch, CIL, ASTRA and other tools, and moving data
  between MATLAB and Python.

[](troubleshooting.md)
: Common errors and how to fix them.

[](performance-tuning.md)
: Source-level changes for a little more speed.

## Plugins

Optional parts of TIGRE, outside the core toolbox.

[](plugins.md)
: What plugins are, how to build them, and how to add one.

[](proton-ct.md)
: The proton CT plugin: optimised proton radiographies.

[](dual-energy.md)
: The dual-energy plugin: virtual monoenergetic images from two scans.

## Background

[](further-reading.md)
: Papers and the thesis behind TIGRE.

[](compatibility.md)
: Versions, deprecations and what stays backwards compatible.

```{toctree}
:hidden:
:caption: Concepts

geometry
projectors
algorithms
gpus
```

```{toctree}
:hidden:
:caption: How-to guides

artefacts
geometry-walkthrough
loading-data
real-data-tutorial
interoperability
troubleshooting
performance-tuning
```

```{toctree}
:hidden:
:caption: Plugins

plugins
proton-ct
dual-energy
```

```{toctree}
:hidden:
:caption: Background

further-reading
compatibility
```
