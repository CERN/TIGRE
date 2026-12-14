---
og:description: "Load scans from Nikon, Bruker, YXLON, Diondo and Varian scanners, RTK-format files, DXchange synchrotron data and DICOM into TIGRE."
myst:
  html_meta:
    description: "Load scans from Nikon, Bruker, YXLON, Diondo and Varian scanners, RTK-format files, DXchange synchrotron data and DICOM into TIGRE."
---

# Loading scanner data

TIGRE reconstructs from **line integrals**: each projection value is
$-\log(I / I_0)$, where $I$ is the measured intensity and $I_0$ the intensity
with nothing in the beam. The scanner loaders below read a dataset, convert
it to line integrals and build the matching geometry and angles, so you can
reconstruct straight away. [](real-data-tutorial.md) goes through a whole
Nikon scan, from download to the final image.

## Supported scanners

| Scanner | Python (`tigre.utilities.io`) | MATLAB |
|---|---|---|
| Nikon (XTek) micro-CT | `NikonDataLoader` | `NikonDataLoader` |
| Bruker SkyScan | `BrukerDataLoader` | `BrukerDataLoader` |
| YXLON | `YXLONDataLoader` | `YXLONDataLoader` |
| Diondo | `DiondoDataLoader` | `DiondoDataLoader` |
| Varian TrueBeam on-board CBCT | `VarianDataLoader` | `VarianDataLoader` |
| DXchange (HDF5, used at synchrotrons) | `DXChangeDataLoader` | `DXChangeDataLoader` |
| DICOM C-arm CBCT (tested on Philips Allura only) | `DicomDataLoader` | `dicomDataLoader` |
| RTK format (`.mha`/`.mhd` projections and `geometry.xml`; COBRA2026) | `RTKDataLoader` | `RTKDataLoader` |

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python
```python
import tigre.utilities.io as tigreio
import tigre.algorithms as algs

proj, geo, angles = tigreio.NikonDataLoader("path/to/Nikon/sample/")
img = algs.fdk(proj, geo, angles)
```
:::

:::{tab-item} MATLAB
:sync: matlab
```matlab
[proj, geo, angles] = NikonDataLoader('path/to/Nikon/sample/');
img = FDK(proj, geo, angles);
```
:::
::::

### Loading part of a dataset

Micro-CT datasets can have thousands of projections. The Nikon, Bruker,
YXLON, Diondo and RTK loaders can load a subset:

| Option | Effect |
|---|---|
| `sampling="equidistant"` with `num_angles=N` | N projections spread evenly over the scan (the default sampling). |
| `sampling="step"` with `sampling_step=k` | Every k-th projection. |
| `sampling="continuous"` with `num_angles=N` | The first N projections. |

In MATLAB these are name-value pairs, for example
`NikonDataLoader(folder, 'sampling', 'step', 'sampling_step', 10)`.

Bruker folders sometimes hold more than one dataset; choose one with
`dataset_number` (a number from 0, or `"all"` in Python).

### Varian on-board CBCT

`VarianDataLoader` reads TrueBeam `.xim` projections and calibration files.
By default it also applies an acceleration-deceleration correction (`acdc`),
detector point-scatter correction (`dps`) and kernel-based scatter
correction (`sc`); each can be switched off with the option of the same name.
It has been tested on clinical data from TrueBeam 2.7. Beam-hardening
correction (`bh` in both languages) is off by default: it is slow and
only worth it if the images show cupping. It needs the factory calibration in
`Calibrations/ASC/Factory/Calibration.xml`. The Python version is a new port
that has not been tested on real data yet: if it fails or the result looks
wrong, please [open an issue](https://github.com/CERN/TIGRE/issues).

### DXchange (HDF5)

`DXChangeDataLoader` reads DXchange HDF5 files, the format used at many
synchrotrons. In Python it needs the `h5py` package, which TIGRE does not
install by default: `conda install -c conda-forge h5py`, or install TIGRE with
the `hdf5` extra, or `pip install h5py`. As of December 2026 pip has no prebuilt
h5py for Python 3.15, so on Python 3.15 install it with conda or use Python
3.14 (see [Reading HDF5 data](../install/python.md#reading-hdf5-data)).

### DICOM C-arm CBCT

`DicomDataLoader` (Python) and `dicomDataLoader` (MATLAB) read every `.dcm`
file in a folder: either one multi-frame file (a standard scan) or one file
per projection. In Python it needs the `pydicom` package
(`pip install pydicom`), and it returns the DICOM headers as a fourth output.
The MATLAB version has been tested on Philips Allura C-arm data only and
warns for other scanners. The Python version is a new port that has not been
tested on real scanner data yet: if it fails or the result looks wrong, please
[open an issue](https://github.com/CERN/TIGRE/issues).

### RTK format

`RTKDataLoader` reads scans saved by [RTK](https://www.openrtk.org), the
Reconstruction Toolkit: the projections in an ITK MetaImage file (`.mha`, or
`.mhd` with a separate data file) and the geometry in RTK's XML
(`ThreeDCircularProjectionGeometry`, usually `geometry.xml`). RTK converts the
scans of many clinical CBCT systems (Elekta, Varian and others) to this
format, and the [COBRA2026](https://zenodo.org/records/21322350) dataset uses it. Give it the scan's folder
or its geometry file; a projections file with another name goes in
`projections`. It needs no ITK or other extra package.

- **Line integrals.** Integer projections are converted with $-\log(I / I_0)$.
  Give `I0` if you know it (COBRA lists one per scan); the default is the
  largest value in the file plus 1. Projections stored as floating-point
  numbers are taken to be line integrals already. The loader warns about
  saturated pixels (at the largest value their type can store), whose line
  integrals come out too small.
- **Geometry.** Every parameter RTK stores per projection is converted:
  gantry, out-of-plane and in-plane angles, source and detector offsets, and
  the distances. Detector offsets go to `offDetector`, one per projection;
  the in-plane angle to `rotDetector`; a source offset to `COR` when it is a
  constant shift, and to `offOrigin` otherwise. The projection matrix RTK
  stores with each projection is checked against the converted geometry.
  Parallel-beam scans, cylindrical detectors and rotated MetaImage axes are
  not supported and give an error.
  The conversion is also available on its own, both ways:
  `rtk_geo_to_tigre_geo` and `tigre_geo_to_rtk_geo` (Python, in
  `tigre.utilities.rtk_geometry`; MATLAB, in `Utilities`).
  {ref}`geometries-from-other-software` has a figure of RTK's
  parameters next to TIGRE's.
- **Varian scans.** If the folder also has Varian's own files, `Scan.xml` and
  the `Calibrations` folder (as TrueBeam writes them; COBRA2026's Varian cases
  have them), the projections are corrected as `VarianDataLoader` does: blank
  (air) scans, detector and kernel-based scatter, and rings. This is slower
  than a single `I0` (minutes for a full scan). It is skipped if you give `I0`,
  or with `vendor_corrections=False` (MATLAB: `'vendor_corrections', false`).
  The `.mha` file does not keep each projection's exposure reading, so one
  value is used for the whole scan.
- **Volume.** The file does not say which volume to reconstruct. The default
  covers the field of view, in cubic voxels the size of a detector pixel at the
  isocentre, at most 512 across; change `geo.nVoxel`, `geo.dVoxel` and
  `geo.sVoxel` for another grid.

To read other MetaImage files, such as a reference reconstruction, use
`read_metaimage` (Python, in `tigre.utilities.io`) or `readMetaImage` (MATLAB).

## Other scanners

If your scanner is not listed, or it does not save its geometry (some only
store the projections), load the data yourself and describe the geometry by
hand ([](geometry.md)). Then check the data before reconstructing:

1. **Convert to line integrals.** Plot the projections with `plotproj`
   (Python) or `plotProj` (MATLAB). Dense material should be bright and air
   dark. If it is the other way round, the data are still intensities:
   convert them with $-\log(I / I_0)$, using a flat-field image or the
   brightest air value as $I_0$.
2. **Check the orientation.** Python projections have shape
   `(angles, v, u)`, where `v` runs along the rotation axis. The object
   should rotate left to right as you step through the angles; if it moves
   up and down, swap the detector axes.
3. **Reconstruct with FDK first.** If the image looks wrong, check whether
   the angles need to go the other way, whether the geometry matches the
   scanner and, for micro-CT, whether halos around features show that the
   centre of rotation needs correcting (`COR`, or `computeCOR`).

If you write a loader for a scanner TIGRE does not support yet and can share
it, please [open a pull request](https://github.com/CERN/TIGRE/pulls).
