#   This file is part of the TIGRE Toolbox

#   Copyright (c) 2015, University of Bath and
#                       CERN-European Organization for Nuclear Research
#                       All rights reserved.

#   License:            Open Source under BSD.
#                       See the full license at
#                       https://github.com/CERN/TIGRE/license.txt

#   Contact:            tigre.toolbox@gmail.com
#   Codes:              https://github.com/CERN/TIGRE/
# --------------------------------------------------------------------------
#   Coded by:          Stefanie Kaser, Benjamin Kirchmayer (CUDA code)

# Cython binding for the proton CT plugin (Common/CUDA/plugins/pCT). The
# checks and argument handling are in pCTCubicSpline.py.

cimport numpy as np
import numpy as np

np.import_array()

cdef extern from "improvedForwardProjections.hpp":
    void ParticleProjections(float* outProjection, float* posIn, float* posOut, float* dirIn, float* dirOut,
                             float* p_wepl, int numOfEntries, int detectSizeX, int detectSizeY, float* pixelSize,
                             float detectDistIn, float detectDistOut, float ein, float* ch_param) except +
    void ParticleProjectionsCone(float* outProjection, float* posIn, float* posOut, float* dirIn, float* dirOut,
                                 float* p_wepl, int numOfEntries, int detectSizeX, int detectSizeY, float* pixelSize,
                                 float detectDistIn, float detectDistOut, float sourcePos, float ein,
                                 float* ch_param) except +

# Intercept vector lengths this module was compiled with (TIGRE_PCT_PIXEL /
# TIGRE_PCT_INTERCEPTS at build time).
cdef extern from *:
    int VEC_SIZE_IN "vecSizeIn"
    int VEC_SIZE_CS "vecSizeCS"
    int VEC_SIZE_OUT "vecSizeOut"

INTERCEPTS = (VEC_SIZE_IN, VEC_SIZE_CS, VEC_SIZE_OUT)


def _particle_projections(np.ndarray[np.float32_t, ndim=1, mode="c"] pos_in not None,
                          np.ndarray[np.float32_t, ndim=1, mode="c"] pos_out not None,
                          np.ndarray[np.float32_t, ndim=1, mode="c"] dir_in not None,
                          np.ndarray[np.float32_t, ndim=1, mode="c"] dir_out not None,
                          np.ndarray[np.float32_t, ndim=1, mode="c"] wepl not None,
                          int size_x, int size_y,
                          np.ndarray[np.float32_t, ndim=1, mode="c"] pix not None,
                          float dist_in, float dist_out, float source_pos, float e_in,
                          np.ndarray[np.float32_t, ndim=1, mode="c"] hull not None,
                          bint cone):
    """Return the radiography as a flat float32 array, pixel (iy, ix) at iy + ix*size_y.

    The CUDA code changes its direction inputs on the GPU only, so the arrays
    passed here are not modified.
    """
    cdef int n = <int> wepl.shape[0]
    cdef np.ndarray[np.float32_t, ndim=1, mode="c"] out = np.zeros(size_x * size_y, dtype=np.float32)
    if cone:
        ParticleProjectionsCone(&out[0], &pos_in[0], &pos_out[0], &dir_in[0], &dir_out[0], &wepl[0], n,
                                size_x, size_y, &pix[0], dist_in, dist_out, source_pos, e_in, &hull[0])
    else:
        ParticleProjections(&out[0], &pos_in[0], &pos_out[0], &dir_in[0], &dir_out[0], &wepl[0], n,
                            size_x, size_y, &pix[0], dist_in, dist_out, e_in, &hull[0])
    return out
