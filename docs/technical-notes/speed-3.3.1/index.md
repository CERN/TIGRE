---
og:description: "Measurements of the speed of TIGRE's projectors and backprojectors in version 3.3.1, on one and several GPUs."
myst:
  html_meta:
    description: "Measurements of the speed of TIGRE's projectors and backprojectors in version 3.3.1, on one and several GPUs."
---

# Projector speed in TIGRE 3.3.1

*Summary of the technical note "TIGRE 3.3.1 and ASTRA: a speed comparison of
the projection operators on one and several GPUs", Ander Biguri, November
2026, revised December 2026.*
**{download}`Download the full note (PDF) <tigre331_vs_astra.pdf>`**

## What was measured

The four projection operators of TIGRE 3.3.1 (the Siddon and interpolated
forward projectors, and the matched and FDK-weighted backprojectors) were
timed against the ASTRA Toolbox, the other open GPU toolbox most used from
Python: against ASTRA 2.5, its latest release, and, in the December revision,
against ASTRA's development code, whose 3D projectors were rewritten after
2.5:

- on a desktop GPU (RTX 4070, Windows) and on a server with four Quadro RTX
  6000 (Linux);
- for cone-beam, parallel-beam and fan-beam (2D) geometries, from 32³ to
  1536³;
- with data in host memory (NumPy) and already on the GPU (PyTorch).

Both toolboxes compute the same projections of the same image (they agree to
5×10⁻⁴), and every result is a ratio of times with a confidence interval,
measured with the two toolboxes alternating.

## Main results

**Against ASTRA 2.5** (the latest ASTRA release):

- **One GPU (RTX 4070):** TIGRE was faster in 129 of 205 comparisons and
  ASTRA in 64. Leaving out TIGRE's interpolated projector, which this release
  did not optimise, TIGRE was faster in 127 of 151 and ASTRA in 13.
- **3D:** the Siddon projector takes about half of ASTRA's time, and the
  backprojectors 0.54–0.67 of it.
- **2D (fan beam):** the backprojectors take about a fifth of ASTRA's time;
  the Siddon projector 1.0–1.3 times, because ASTRA's interpolating projector
  does less work per ray than exact path lengths.
- **Large problems:** forward projecting a 1536³ image with 1536 angles takes
  20.5 s on one GPU and 10.4 s on four, against 83.8 s and 24.2 s for ASTRA.
- **Several GPUs, problems that fit in one:** TIGRE gains less than ASTRA from
  extra GPUs, because each multi-GPU call copies the whole input to every
  GPU. On the server measured, one or two GPUs were the fastest choice for
  such problems. Reducing this is the next step.

**Against ASTRA's development code** (December 2026, not yet released), most
of TIGRE's lead in 3D is gone:

- **One GPU (RTX 4070):** TIGRE is faster in 73 of the 205 comparisons and
  ASTRA in 96 (36 ties).
- **3D:** TIGRE's Siddon projector takes 0.84–0.88 of ASTRA's time with NumPy
  arrays, but 1.15–1.28 times with GPU tensors; the backprojectors take
  0.83–1.35 times ASTRA's time, and the interpolated projector 5–9 times.
- **2D:** unchanged, since ASTRA's 2D code did not change.
- **Several GPUs:** ASTRA is faster for nearly every 3D operator from 256³ up;
  on four GPUs TIGRE takes 1.8–3.4 times ASTRA's time.
- **Large problems (1536³, 1536 angles):** ASTRA's forward projection takes
  19.0 s on one GPU (TIGRE 21.3 s) and 5.5 s on four (TIGRE 9.1 s), where
  ASTRA 2.5 took 83.8 s and 24.2 s.

The note explains the cases where ASTRA is faster.

## What changed in 3.3.1

Most of the work removed costs that do not grow with the problem: allocating
memory, waiting for the GPU, page-locking host memory and copying the
geometry from Python. Those costs decide the speed of small and 2D problems,
of iterative algorithms, which call the operators hundreds of times, and of
operators inside a neural network. The largest single gain was in the
backprojectors: reading the projections from a layered 2D texture instead of
a 3D one halves the cost of each texture read, with identical results. The
Siddon projector now takes several steps of its ray walk per pass (see
[](../siddon/index.md)). Results are bit-identical to 3.3.0, except where a
sum is now ordered differently (relative differences of 10⁻⁶ or less).

### Taken from ASTRA, and from TIGRE's past

Two backprojector changes follow the design of the
[ASTRA Toolbox](https://github.com/astra-toolbox/astra-toolbox)'s
backprojectors, and we credit them to ASTRA and its developers. The first is
also the design of the original TIGRE:

- **Layered 2D textures** (#912). TIGRE's original backprojectors read the
  projections from a layered 2D texture, from 2017 (TIGRE 1.2) until the
  multi-GPU rewrite of 2019 (TIGRE 1.5), which lost it. ASTRA's development
  code reads the projections in its 3D backprojectors from a layered 2D
  texture since its
  [pull request #632](https://github.com/astra-toolbox/astra-toolbox/pull/632)
  (W. J. Palenstijn, merged in November 2026, after ASTRA 2.5). We read that
  code while preparing 3.3.1 and made the same change in TIGRE, which brings
  back what TIGRE 1.2–1.4 did. ASTRA 2.5, the version measured in the note,
  does not have it yet.
- **The set-up of each projection computed on the host** (cone beam in 3.3.0,
  #901; parallel beam in 3.3.1, #912). ASTRA's backprojectors compute, once per
  projection, the coefficients that map a voxel's indices to its detector
  coordinates, and each thread steps them along its column of voxels. TIGRE's
  backprojectors now do the same.

The full list of changes, by pull request, is in the note and in the
[release notes](../../changelog.md).

## Run the comparison on your machine

The scripts are in
[`docs/technical-notes/speed-3.3.1`](https://github.com/CERN/TIGRE/tree/master/docs/technical-notes/speed-3.3.1).
You need TIGRE 3.3.1 or later, ASTRA (2.5 or later), PyTorch with CUDA and NumPy in one
environment. From outside TIGRE's source tree:

```bash
python tigre_vs_astra_suite.py --check
python tigre_vs_astra_suite.py --ops fp bp --gpus 1 --label my-gpu --out suite.json --csv suite.csv
```

It takes about an hour on one GPU; add `--gpus 1 2 4` to measure several.
The thresholds TIGRE uses to choose how to run come from two GPU models, so
**results from other GPUs and multi-GPU machines are very welcome**: please
open an [issue](https://github.com/CERN/TIGRE/issues/new) with your
`suite.json` and a line about the machine. The raw results of the note are
attached to the
[3.3.1 release](https://github.com/CERN/TIGRE/releases/tag/v3.3.1).
