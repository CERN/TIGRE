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
#   Coded by:          MATLAB (original code): Ander Biguri
#                      PYTHON : Sam Loescher, Reuben Lindroos

cimport numpy as np 
import numpy as np
from tigre.utilities.cuda_interface._gpuUtils cimport GpuIds as c_GpuIds, convert_to_c_gpuids, free_c_gpuids

np.import_array()

from libc.stdlib cimport malloc, free 
include "_tigre_warnings.pxi"

cdef extern from "numpy/arrayobject.h":
    void PyArray_ENABLEFLAGS(np.ndarray arr, int flags)
    void PyArray_CLEARFLAGS(np.ndarray arr, int flags)

cdef extern from "PICCS.hpp":
    cdef void piccs_tv(float* img, float* prior, float* dst, float alpha, float ratio, long* image_size, int maxiter, c_GpuIds gpuids) except +


def cuda_raise_errors(error_code):
    if error_code:
        # Imported here, not at module level: importing tigre from a compiled
        # module at load time is circular when the module is imported first.
        from tigre.utilities.errors import TigreCudaCallError
        raise TigreCudaCallError('minimizeTV:PICCS_TV:', error_code)


def minPICCS(np.ndarray[np.float32_t, ndim=3] src,np.ndarray[np.float32_t, ndim=3] prior,float alpha = 15.0,int maxiter = 100, float ratio = 0.95, gpuids=None):
    # The CUDA code needs at least one iteration: with 0 it returned memory that
    # was never written, and a negative count ran practically forever.
    if maxiter < 0:
        raise ValueError(f"The number of iterations should be 0 or more, got {maxiter}")
    if maxiter == 0:
        return src.copy()
    # piccs_tv copies as many floats from prior as src holds, so a smaller
    # prior would be read out of bounds instead of reported.
    if (prior.shape[0] != src.shape[0] or prior.shape[1] != src.shape[1]
            or prior.shape[2] != src.shape[2]):
        raise ValueError("prior has shape %s but src has shape %s" % (np.shape(prior), np.shape(src)))
    cdef c_GpuIds* c_gpuids = convert_to_c_gpuids(gpuids)
    if not c_gpuids:
        raise MemoryError()

    cdef np.npy_intp size_img[3]
    size_img[0]= <np.npy_intp> src.shape[0]
    size_img[1]= <np.npy_intp> src.shape[1]
    size_img[2]= <np.npy_intp> src.shape[2]

    cdef float* c_imgout = <float*> malloc(<unsigned long>size_img[0] *size_img[1] *size_img[2]* sizeof(float))

    cdef long imgsize[3]
    imgsize[0] = <long> size_img[2]
    imgsize[1] = <long> size_img[1]
    imgsize[2] = <long> size_img[0]
    
    src = np.ascontiguousarray(src)
    prior = np.ascontiguousarray(prior)

    cdef float* c_src = <float*> src.data
    cdef float* c_prior = <float*> prior.data
    cdef np.npy_intp c_maxiter = <np.npy_intp> maxiter
    try:
        cuda_raise_errors(piccs_tv(c_src, c_prior, c_imgout, alpha, ratio, imgsize, c_maxiter, c_gpuids[0]))
    except BaseException:
        free(c_imgout)
        free_c_gpuids(c_gpuids)
        raise
    finally:
        _raise_tigre_warnings()
    free_c_gpuids(c_gpuids)
    imgout = np.PyArray_SimpleNewFromData(3, size_img, np.NPY_FLOAT32, c_imgout)
    PyArray_ENABLEFLAGS(imgout, np.NPY_ARRAY_OWNDATA)
    
    return imgout
