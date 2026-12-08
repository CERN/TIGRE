/*-------------------------------------------------------------------------
 * CUDA function for optimized proton CT radiographies
 * The full method is described in Kaser et al.: Integration of proton imaging into the TIGRE toolbox (submitted to ZMP)
 * and based on the method of Collins-Fekete (https://doi.org/10.1088/0031-9155/61/23/8232)
 */
 
/*--------------------------------------------------------------------------
 This file is part of the TIGRE Toolbox
 
 Copyright (c) 2015, University of Bath and 
                     CERN-European Organization for Nuclear Research
                     All rights reserved.

 License:            Open Source under BSD. 
                     See the full license at
                     https://github.com/CERN/TIGRE/blob/master/LICENSE

 Contact:            tigre.toolbox@gmail.com
 Codes:              https://github.com/CERN/TIGRE/
 Coded by:           Stefanie Kaser, Benjamin Kirchmayer 
--------------------------------------------------------------------------*/

#include "../../cuda_to_hip.h"  // CUDA or HIP (AMD); the HIP port follows Conn O'Rourke's AMD port of TIGRE
#include <iostream>
#ifndef improvedForwardProjections_H
#define improvedForwardProjections_H
// Lengths of the per-proton intercept vectors. Compile('pCT', ...) in MATLAB and
// setup.py (TIGRE_PCT_PIXEL, TIGRE_PCT_INTERCEPTS) pass them as -DvecSizeIn=...
// etc.; the defaults suit 0.25 mm pixels.
#ifndef vecSizeCS
#define vecSizeCS 220
#endif
#ifndef vecSizeOut
#define vecSizeOut 100
#endif
#ifndef vecSizeIn
#define vecSizeIn 10
#endif
#define maxthreads 256
//#include <thrust/host_vector.h>
//#include <thrust/device_vector.h>

// Host entry points, called from the MATLAB MEX gateway and the Python (Cython)
// wrapper; the C++ compiler sees only these.
void ParticleProjections(float* outProjection, float* posIn, float* posOut, float* dirIn, float* dirOut, float* p_wepl, \
        int numOfEntries, int detectSizeX, int detectSizeY, float* pixelSize, float detectDistIn, float detectDistOut, float ein, float* ch_param);

void ParticleProjectionsCone(float* outProjection, float* posIn, float* posOut, float* dirIn, float* dirOut, float* p_wepl, \
        int numOfEntries, int detectSizeX, int detectSizeY, float* pixelSize, float detectDistIn, float detectDistOut, float sourcePos, \
        float ein, float* ch_param);

// Device code, only for nvcc / hipcc.
#if defined(__CUDACC__) || defined(__HIPCC__)
#define pi 3.14159265359
#define eps 1e-8

__host__ __device__ int pixelBoundaries(float lo, float hi, float pix, float dim, float* top);

__host__ __device__ int calcIntercepts(float* InterceptsVec ,float*  a, float* b, \
                      float*  c, float* d, float* pos1, float* pixelSize, float* dims, bool* protFlag, int maxIntercep);

__host__ __device__ int SolvePolynomial(float*x, float a, float b, float c);

__host__ __device__ int splineRoots(float* roots, float A, float B, float C, float D);

__host__ __device__ int MinMax(float* solutions, float a, float b, float c);

__host__ __device__ void SimpleSort(float* arr, int size_arr);

__global__ void ParticleKernel(float* dhist1, float* dhist2, float* devicePosIn, float* devicePosOut, float* devicedirIn, \
                               float* devicedirOut ,float* p_wepl,int* numOfEntries, int* detectSizeX, int *detectSizeY, \
                               float* pixelSize, float *detectDistIn, float *detectDistOut, float *ein, float *hull, float *reject);

__device__ int hullEntryExit(float* HullIntercept, float* position, float* direction, int in_or_out, float *hullparams, float detOff);

__host__ __device__ int calcInterceptsLinear(float* LinInterceptsVec, float* start, float* stop, float* direction, float* pix, \
        float* dims, int maxIntercep, bool* protFlag);



__host__ __device__ int calcInterceptsCone(float* InterceptsVec ,float*  a, float* b, \
                      float*  c, float* d, float* pos1, float* pixelSize, float* dims, bool* protFlag, int maxIntercep, \
                      float sourcePos, float din, float dout);

__host__ __device__ int SolvePolynomialCone(float*x, float a, float b, float c);

__host__ __device__ void SimpleSortCone(float* arr, int size_arr);

__device__ int MinMaxCone(float* solutions, float a, float b, float c);

__global__ void ParticleKernelCone(float* dhist1, float* dhist2, float* devicePosIn, float* devicePosOut, float* devicedirIn, \
                               float* devicedirOut ,float* p_wepl,int* numOfEntries, int* detectSizeX, int *detectSizeY, \
                               float* pixelSize, float *detectDistIn, float *detectDistOut, float *ein, float *hull, float *reject, \
                               float* sourceDist);

__device__ int hullEntryExitCone(float* HullIntercept, float* position, float* direction, int in_or_out, float *hullparams, float detOff);

__host__ __device__ int calcInterceptsLinearCone(float* LinInterceptsVec, float* start, float* stop, float* direction, float* pix, \
        float* dims, int maxIntercep, bool* protFlag, float sourcePos);
#endif  // __CUDACC__

#endif
