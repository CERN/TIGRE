"""Dual-energy CBCT plugin: material decomposition and virtual monoenergetic projections
(MATLAB/Plugins/DualEnergy in MATLAB).

Pure Python, always installed. Method: Keeler A. et al., Technical note: TIGRE-DE for the
creation of virtual monoenergetic images from dual-energy cone-beam CT, Med Phys 2024,
https://doi.org/10.1002/mp.17002.
"""

from .DeDecompose import DeDecompose
from .MakeVMproj import MakeVMproj

__all__ = ["DeDecompose", "MakeVMproj"]
