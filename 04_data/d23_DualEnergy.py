"""
Dual-energy CBCT
================

Material decomposition from two scans at different tube voltages. See :doc:`/user-guide/dual-energy`.

Source: `Python/demos/d23_DualEnergy.py <https://github.com/CERN/TIGRE/blob/master/Python/demos/d23_DualEnergy.py>`__ and `MATLAB/Plugins/DualEnergy/Demos/d23_DualEnergy.m <https://github.com/CERN/TIGRE/blob/master/MATLAB/Plugins/DualEnergy/Demos/d23_DualEnergy.m>`__

.. dropdown:: MATLAB version of this demo
   :icon: code

   .. literalinclude:: /../MATLAB/Plugins/DualEnergy/Demos/d23_DualEnergy.m
      :language: matlab

This demo is not run when the website is built.
"""

# %%
# Data loading (see d21\_ScannerDataLoader.py)
# --------------------------------------------

# We'll use VarianDataLoader as an example. Load two sets of scan data at different kV
# settings. geo should be the same for both scans, so it only needs to be loaded once.
# Beam hardening correction is not needed.
import tigre
import tigre.algorithms as algs
from tigre.plugins.dual_energy import DeDecompose, MakeVMproj
from tigre.utilities.io import VarianDataLoader

datafolder_low = "~/your_data_path/varian/low_kV/2020-01-01_123456/"
datafolder_high = "~/your_data_path/varian/high_kV/2020-01-01_123456/"
proj_h, geo, angles_h = VarianDataLoader(datafolder_high, bh=False)
proj_l, _, angles_l = VarianDataLoader(datafolder_low, bh=False)

# %%
# Material decomposition
# ----------------------

# DE-CBCT decomposes the two scans into equivalent thicknesses of two basis materials.
# Generally, either Al and PMMA or iodine and water are used. The calibration in TIGRE uses
# Al and PMMA; other materials are supported if the calibration file
# (Common/data/dual_energy_calibrations.json) is updated with their data (contact the
# developers or make a PR to add it).
#
# The decomposition defaults to scans at 80 and 140 kV. Other energies can be given with
# kVl and kVh.
Al_proj, PMMA_proj, angles = DeDecompose(
    proj_l, angles_l, proj_h, angles_h,
    # the following are the defaults
    scanner="VarianTrueBeam", material1="Al", material2="PMMA", kVl=80, kVh=140,
)

# %%
# Image construction
# ------------------

# Equivalent thickness projections can now be used to synthesize various DE-derived image
# types. The most common of these are virtual monoenergetic (VM) images.
energy = 60  # keV
VM_proj = MakeVMproj(Al_proj, PMMA_proj, energy, material1="Al", material2="PMMA")

VMimg = algs.fdk(VM_proj, geo, angles)
VMimg = algs.ossart(VM_proj, geo, angles, 100)

# %%
# Plot image
# ----------

tigre.plotimg(VMimg, dim="z")
