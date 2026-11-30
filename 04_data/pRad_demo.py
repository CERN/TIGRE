"""
Proton radiography
==================

Compute an optimised proton radiography. See :doc:`/user-guide/proton-ct`.

Source: `Python/demos/pRad_demo.py <https://github.com/CERN/TIGRE/blob/master/Python/demos/pRad_demo.py>`__ and `MATLAB/Plugins/pCT/Demos/pRad_demo.m <https://github.com/CERN/TIGRE/blob/master/MATLAB/Plugins/pCT/Demos/pRad_demo.m>`__

.. dropdown:: MATLAB version of this demo
   :icon: code

   .. literalinclude:: /../MATLAB/Plugins/pCT/Demos/pRad_demo.m
      :language: matlab

This demo is not run when the website is built.
"""

# %%
# pCT geometry definition
# -----------------------

import pathlib
import types

import matplotlib.pyplot as plt
import numpy as np
import scipy.io

from tigre.plugins.pct import pCTCubicSpline

geo = types.SimpleNamespace()
geo.dDetector = np.array([0.25, 0.25])  # Pixel size of optimized pRad in mm, (y, x).
geo.DSID = 245  # Distance between source and upstream detector.
geo.DSO = 300  # Distance between source and origin (center of rotation).
geo.DSD = 355  # Distance between source and downstream detector.
geo.hull = np.array([0, 0, 0, 0])  # We won't use a convex hull here (all entries are set to 0).
geo.sDetector = np.array([20, 20])  # Defines the size (in mm) of the optimized pRad, (y, x).
geo.mode = "parallel"  # or "cone" in case of cone beam geometry

# %%
# pCT initial beam energy
# -----------------------

eIn = 100  # MeV

# %%
# Load pCT data set
# -----------------

# The data set corresponds to one radiographic image (pRad) of an aluminium stair profile as
# used in https://arxiv.org/abs/2106.12890, based on Monte Carlo simulations (GATE). It contains
# the protons' upstream and downstream positions and directions (x of every proton, then y) and
# the single proton WEPLs, all in mm.
repo = pathlib.Path(__file__).resolve().parents[2]
data = scipy.io.loadmat(repo / "MATLAB" / "Plugins" / "pCT" / "data" / "pCT_data.mat")

# %%
# Binning the data into an optimized pRad
# ---------------------------------------

proj = pCTCubicSpline(
    data["posIn"].ravel(),
    data["posOut"].ravel(),
    data["dirIn"].ravel(),
    data["dirOut"].ravel(),
    data["Wepl"].ravel(),
    eIn,
    geo,
)
# This is one test pRad. pRads at many rotation angles can be reconstructed with TIGRE's
# algorithms (see d04_SimpleReconstruction.py).

# %%
# Plot the result
# ---------------

plt.imshow(proj, cmap="gray", vmin=0, vmax=3)
plt.colorbar(label="WEPL (mm)")
plt.show()
