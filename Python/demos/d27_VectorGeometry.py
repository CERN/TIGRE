## DEMO 27: Three ways to describe a scan: TIGRE's geo, vectors and RTK
#
#
#
# The same cone-beam scan can be written down in different ways. TIGRE
# converts between three of them:
#
# 1. TIGRE's own geometry: geo.DSO, geo.DSD, the angles, and the offsets and
#    rotations of the detector and the image (geo.offDetector,
#    geo.rotDetector, geo.offOrigin, geo.COR).
# 2. Vectors: per view, 12 numbers giving positions instead of angles:
#      vectors[i, 0:3]   s, the position of the source
#      vectors[i, 3:6]   d, the centre of the detector
#      vectors[i, 6:9]   u, the step from one pixel to the next column
#      vectors[i, 9:12]  v, the step from one row to the next
#    in TIGRE's world frame: the image does not move, its centre is at the
#    origin, and everything is in the units of geo (mm). This is the layout
#    of ASTRA's "cone_vec" geometry, but the axes, units and data order are
#    TIGRE's. from_TIGRE_to_vector / from_vector_to_TIGRE, in
#    tigre.utilities.vector_geometry.
# 3. RTK's geometry (the Reconstruction Toolkit, openrtk.org): per view,
#    the gantry, out-of-plane and in-plane angles, the source and detector
#    offsets, and two distances, as in RTK's geometry.xml.
#    tigre_geo_to_rtk_geo / rtk_geo_to_tigre_geo.
#
# The user guide has a figure of each, for the view of part 1:
# https://cern.github.io/TIGRE/user-guide/geometry.html
#
# Does your scanner or software describe its geometry another way? Please
# tell us: open an issue at https://github.com/CERN/TIGRE/issues with the
# definition (a document or a paper) and, if you can, one example scan, and
# we will add a conversion to TIGRE.
#
# --------------------------------------------------------------------------
# --------------------------------------------------------------------------
# This file is part of the TIGRE Toolbox
#
# Copyright (c) 2015, University of Bath and
#                     CERN-European Organization for Nuclear Research
#                     All rights reserved.
#
# License:            Open Source under BSD.
#                     See the full license at
#                     https://github.com/CERN/TIGRE/blob/master/LICENSE
#
# Contact:            tigre.toolbox@gmail.com
# Codes:              https://github.com/CERN/TIGRE/
# --------------------------------------------------------------------------
#%% Initialize
import numpy as np
import tigre
import tigre.algorithms as algs
from tigre.utilities import sample_loader
from tigre.utilities.rtk_geometry import rtk_geo_to_tigre_geo, tigre_geo_to_rtk_geo
from tigre.utilities.vector_geometry import from_TIGRE_to_vector, from_vector_to_TIGRE

np.set_printoptions(precision=4, suppress=True)

#%% 1. One view, three descriptions
# The view in the user guide's figures: a small schematic scanner, with the
# source at 36.87 degrees and the detector shifted by 10 mm along u and 6 mm
# along v.
geo = tigre.geometry_default(high_resolution=False)
geo.DSO = 60.0
geo.DSD = 100.0
geo.nDetector = np.array([4, 5])
geo.dDetector = np.array([12.0, 12.0])
geo.sDetector = geo.nDetector * geo.dDetector
geo.offDetector = np.array([6.0, 10.0])  # (v, u)
angles = np.array([np.arctan2(3.0, 4.0)])

print("TIGRE:   DSO =", geo.DSO, " DSD =", geo.DSD, " angles =", angles, " offDetector =", geo.offDetector)

vectors = from_TIGRE_to_vector(geo, angles)
print("Vectors: s =", vectors[0, 0:3], " d =", vectors[0, 3:6], " u =", vectors[0, 6:9], " v =", vectors[0, 9:12])

rtk, detector_origin = tigre_geo_to_rtk_geo(geo, angles)
print("RTK:    ", {name: round(float(value[0]), 4) + 0.0 for name, value in rtk.items()})
print("         first pixel (the projections' MetaImage Offset):", np.round(detector_origin, 4))

#%% 2. And back: each description gives the same scan
geo_v = from_vector_to_TIGRE(geo, vectors)
geo_r, angles_r = rtk_geo_to_tigre_geo(rtk, geo.nDetector, geo.dDetector, detector_origin)
print("From vectors, largest difference:",
      np.abs(from_TIGRE_to_vector(geo_v, geo_v.angles) - vectors).max(), "mm")
print("From RTK, largest difference:    ",
      np.abs(from_TIGRE_to_vector(geo_r, angles_r) - vectors).max(), "mm")

#%% 3. A scan given as vectors: a saddle trajectory
# The source goes round at distance DSO from the axis, at height
# 150*cos(2*alpha), going up and down twice per turn. In every view the
# central ray goes through the centre of the image, and the detector faces
# the source at distance DSD, with its rows horizontal.
geo = tigre.geometry_default(high_resolution=False)
n_views = 360
alpha = np.linspace(0, 2 * np.pi, n_views, endpoint=False)
height = 150.0  # mm

source = np.stack([geo.DSO * np.cos(alpha), geo.DSO * np.sin(alpha), height * np.cos(2 * alpha)], axis=1)
ray = -source / np.linalg.norm(source, axis=1, keepdims=True)  # unit vectors, source -> image centre
centre = source + geo.DSD * ray
u = np.cross(ray, [0.0, 0.0, 1.0])
u /= np.linalg.norm(u, axis=1, keepdims=True)
v = np.cross(u, ray)
vectors = np.hstack([source, centre, geo.dDetector[1] * u, geo.dDetector[0] * v])

# TIGRE's geometry of the same scan: per-view DSO, DSD, offDetector,
# rotDetector and three Euler angles. Use geo_saddle.angles as the angles.
geo_saddle = from_vector_to_TIGRE(geo, vectors)
# In RTK, the tilt of the source is an out-of-plane angle
rtk, _ = tigre_geo_to_rtk_geo(geo_saddle, geo_saddle.angles)
print("Saddle, RTK's OutOfPlaneAngle from %.2f to %.2f degrees"
      % (rtk["OutOfPlaneAngle"].min(), rtk["OutOfPlaneAngle"].max()))

# See the trajectory: the whole scan faintly, view 45 in full.
# animate=True steps through the views.
tigre.plot_geometry(geo_saddle, view=45)

#%% Simulate and reconstruct
head = sample_loader.load_head_phantom(geo.nVoxel)
projections = tigre.Ax(head, geo_saddle, geo_saddle.angles)
tigre.plotproj(projections, geo_saddle.angles[:, 0])

# FDK needs a circular scan, so use an iterative algorithm.
img = algs.cgls(projections, geo_saddle, geo_saddle.angles, 20)
tigre.plotimg(np.concatenate([head, img], axis=2), dim="x")
