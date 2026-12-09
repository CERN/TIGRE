/*-------------------------------------------------------------------------
 *
 * cuda_to_hip.h: CUDA -> HIP/ROCm compatibility shim for the Python/CUDA
 * backend of TIGRE.
 *
 * When USE_HIP is defined (TIGRE_BACKEND=hip in setup.py) this header
 * maps the small set of CUDA runtime / cuRAND symbols the GPU sources use onto
 * their hip* equivalents and provides texture fetches (tex3D_TIGRE and
 * tex2DLayered_TIGRE) that use hardware linear filtering where available and a
 * software lerp where it is not. On NVIDIA the header is a thin passthrough to
 * the CUDA runtime, so the CUDA build is unchanged.
 *
 * fp32 element-read (cudaReadModeElementType) hardware linear filtering of 3D
 * and layered 2D textures is not available on every AMD GPU. The HIP runtime
 * refuses a cudaFilterModeLinear texture on such an array on gfx90a (Instinct
 * MI200) and on no other architecture that has textures, so the choice is made
 * at compile time: TIGRE_HIP_HW_LINEAR is 0 in the device code compiled for
 * gfx90a and 1 otherwise, and tigre_hw_linear_supported() (gpuUtils.cu) gives
 * the host the same answer from the device's gcnArchName. The backprojection
 * kernels and the interpolated forward projector create their textures Linear
 * when it is true, else Point, and tex3D_TIGRE (3D arrays) and
 * tex2DLayered_TIGRE (layered 2D arrays, bilinear within a layer) either
 * forward to the hardware fetch or point-sample the 8 (3D) or 4 (within the
 * layer) neighbours and interpolate in software (border addressing returns 0
 * outside the array, matching cudaAddressModeBorder), with CUDA's unnormalized
 * -0.5 texel-centre convention. gfx942/gfx950 (MI300/MI350) have no texture
 * hardware at all; setup.py refuses to build for them (see issue #1000).
 *
 * CODE by       Jeff Daily <jeff.daily@amd.com>
 * ---------------------------------------------------------------------------
 * ---------------------------------------------------------------------------
 * Copyright (c) 2026, Advanced Micro Devices, Inc.
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 * this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 * this list of conditions and the following disclaimer in the documentation
 * and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its contributors
 * may be used to endorse or promote products derived from this software without
 * specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 * ---------------------------------------------------------------------------
 *
 * Contact: tigre.toolbox@gmail.com
 * Codes  : https://github.com/CERN/TIGRE
 * ---------------------------------------------------------------------------
 */
#ifndef CUDA_TO_HIP_H
#define CUDA_TO_HIP_H

#if defined(USE_HIP)

/* Host string/alloc functions must resolve to the C library, not the HIP
 * __device__ overloads, when a .cu is compiled as HIP host+device. */
#include <cstring>
#include <cstdlib>

#if defined(__HIP_DEVICE_COMPILE__) || defined(__HIPCC__)
#include <hip/hip_runtime.h>
#else
#include <hip/hip_runtime_api.h>
#endif

/* ---- runtime types / enums ---- */
#define cudaArray                       hipArray
#define cudaArray_t                     hipArray_t
#define cudaExtent                      hipExtent
#define cudaPitchedPtr                  hipPitchedPtr
#define cudaPos                         hipPos
#define cudaMemcpy3DParms               hipMemcpy3DParms
#define cudaChannelFormatDesc           hipChannelFormatDesc
#define cudaResourceDesc                hipResourceDesc
#define cudaTextureDesc                 hipTextureDesc
#define cudaTextureObject_t             hipTextureObject_t
#define cudaStream_t                    hipStream_t
#define cudaEvent_t                     hipEvent_t
#define cudaError_t                     hipError_t
#define cudaDeviceProp                  hipDeviceProp_t
#define cudaMemcpyKind                  hipMemcpyKind

#define cudaResourceTypeArray           hipResourceTypeArray
#define cudaReadModeElementType         hipReadModeElementType
#define cudaFilterModePoint             hipFilterModePoint
#define cudaArrayLayered                hipArrayLayered
#define cudaFilterModeLinear            hipFilterModeLinear
#define cudaAddressModeBorder           hipAddressModeBorder
#define cudaAddressModeClamp            hipAddressModeClamp
#define cudaAddressModeWrap             hipAddressModeWrap
#define cudaChannelFormatKindFloat      hipChannelFormatKindFloat

#define cudaMemcpyHostToDevice          hipMemcpyHostToDevice
#define cudaMemcpyDeviceToHost          hipMemcpyDeviceToHost
#define cudaMemcpyDeviceToDevice        hipMemcpyDeviceToDevice
#define cudaMemcpyHostToHost            hipMemcpyHostToHost
#define cudaMemcpyDefault               hipMemcpyDefault

#define cudaSuccess                     hipSuccess
#define cudaErrorMemoryAllocation       hipErrorOutOfMemory
#define cudaErrorHostMemoryAlreadyRegistered hipErrorHostMemoryAlreadyRegistered

#define cudaHostRegisterPortable        hipHostRegisterPortable
#define cudaDevAttrHostRegisterSupported hipDeviceAttributeHostRegisterSupported

/* ---- runtime API ---- */
#define cudaSetDevice                   hipSetDevice
#define cudaGetDevice                   hipGetDevice
#define cudaGetDeviceCount              hipGetDeviceCount
#define cudaGetDeviceProperties         hipGetDeviceProperties
#define cudaDeviceGetAttribute          hipDeviceGetAttribute
#define cudaDeviceSynchronize           hipDeviceSynchronize
#define cudaDeviceReset                 hipDeviceReset
#define cudaGetLastError                hipGetLastError
#define cudaPeekAtLastError             hipPeekAtLastError
#define cudaGetErrorString              hipGetErrorString
#define cudaMemGetInfo                  hipMemGetInfo

#define cudaMalloc                      hipMalloc
#define cudaFree                        hipFree
#define cudaMallocHost                  hipHostMalloc
#define cudaFreeHost                    hipHostFree
#define cudaHostRegister                hipHostRegister
#define cudaHostUnregister              hipHostUnregister
#define cudaMemset                      hipMemset
#define cudaMemsetAsync                 hipMemsetAsync
#define cudaMemcpy                      hipMemcpy
#define cudaMemcpyAsync                 hipMemcpyAsync
#define cudaMemcpyToSymbol              hipMemcpyToSymbol
#define cudaMemcpyToSymbolAsync         hipMemcpyToSymbolAsync
#define cudaMemcpyPeerAsync             hipMemcpyPeerAsync

/* hipMalloc3DArray requires the flags argument that cudaMalloc3DArray
 * defaults to 0. */
static inline hipError_t cudaMalloc3DArray(hipArray_t* array, const hipChannelFormatDesc* desc,
                                           hipExtent extent, unsigned int flags = 0)
{
    return hipMalloc3DArray(array, desc, extent, flags);
}
#define cudaFreeArray                   hipFreeArray
#define cudaMemcpy3D                    hipMemcpy3D
#define cudaMemcpy3DAsync               hipMemcpy3DAsync
#define cudaCreateChannelDesc           hipCreateChannelDesc
#define cudaCreateTextureObject         hipCreateTextureObject
#define cudaDestroyTextureObject        hipDestroyTextureObject
#define cudaArrayGetInfo                hipArrayGetInfo

#define make_cudaExtent                 make_hipExtent
#define make_cudaPitchedPtr             make_hipPitchedPtr
#define make_cudaPos                    make_hipPos

#define cudaStreamCreate                hipStreamCreate
#define cudaStreamDestroy               hipStreamDestroy
#define cudaStreamSynchronize           hipStreamSynchronize
#define cudaStreamCreateWithFlags       hipStreamCreateWithFlags
#define cudaStreamNonBlocking           hipStreamNonBlocking
#define cudaStreamWaitEvent             hipStreamWaitEvent

#define cudaEventCreate                 hipEventCreate
#define cudaEventCreateWithFlags        hipEventCreateWithFlags
#define cudaEventDisableTiming          hipEventDisableTiming
#define cudaEventDestroy                hipEventDestroy
#define cudaEventRecord                 hipEventRecord
#define cudaEventSynchronize            hipEventSynchronize
#define cudaEventElapsedTime            hipEventElapsedTime

/* HIP provides the round-to-nearest single-precision intrinsics but not the
 * round-toward-negative-infinity (_rd) variants. The reconstruction is
 * iterative and graded by nRMSE/adjointness tolerances, not bit-exact output,
 * so the 1-ULP rounding-mode difference is immaterial here. */
#define __fsqrt_rd                      __fsqrt_rn
#define __frcp_rd                       __frcp_rn

/* ---- cuRAND -> hipRAND ---- */
#if defined(__HIP_DEVICE_COMPILE__) || defined(__HIPCC__)
#include <hiprand/hiprand_kernel.h>
#endif
#define curandState                     hiprandState
#define curandState_t                   hiprandState_t
#define curand_init                     hiprand_init
#define curand_uniform                  hiprand_uniform
#define curand_normal                   hiprand_normal
#define curand_poisson                  hiprand_poisson

/*
 * Whether the current device does hardware linear filtering of the textures
 * TIGRE uses (false on gfx90a). Defined in gpuUtils.cu.
 */
bool tigre_hw_linear_supported();

/* Device-code counterpart, fixed per architecture at compile time. */
#if defined(__gfx90a__)
#define TIGRE_HIP_HW_LINEAR 0
#else
#define TIGRE_HIP_HW_LINEAR 1
#endif

#else /* CUDA */

#include <cuda_runtime_api.h>
#include <cuda.h>

/* On CUDA hardware linear filtering is always used. */
static inline bool tigre_hw_linear_supported() { return true; }

#endif /* USE_HIP */

/*
 * tex3D_TIGRE: replacement for the interpolated tex3D<float> reads.
 *
 * CUDA: forward to the hardware trilinear filter (the texture is created
 * cudaFilterModeLinear). HIP: the same where TIGRE_HIP_HW_LINEAR is 1; on
 * gfx90a the texture is cudaFilterModePoint and we trilinearly interpolate in
 * software.
 * CUDA's unnormalized texture
 * coordinate c samples between texels floor(c-0.5) and floor(c-0.5)+1 with
 * weight frac(c-0.5); a point sample of texel i is read at coordinate i+0.5.
 * Out-of-array neighbours read 0 through cudaAddressModeBorder, matching the
 * hardware filter's border behaviour.
 */
#if defined(__CUDACC__) || defined(__HIPCC__)
__device__ __forceinline__ float tex3D_TIGRE(cudaTextureObject_t tex, float x, float y, float z)
{
#if defined(USE_HIP)
#if TIGRE_HIP_HW_LINEAR
    return tex3D<float>(tex, x, y, z);
#else

    const float xb = x - 0.5f, yb = y - 0.5f, zb = z - 0.5f;
    const float fx = floorf(xb), fy = floorf(yb), fz = floorf(zb);
    const float dx = xb - fx,   dy = yb - fy,   dz = zb - fz;

    const float c000 = tex3D<float>(tex, fx + 0.5f,        fy + 0.5f,        fz + 0.5f);
    const float c100 = tex3D<float>(tex, fx + 1.5f,        fy + 0.5f,        fz + 0.5f);
    const float c010 = tex3D<float>(tex, fx + 0.5f,        fy + 1.5f,        fz + 0.5f);
    const float c110 = tex3D<float>(tex, fx + 1.5f,        fy + 1.5f,        fz + 0.5f);
    const float c001 = tex3D<float>(tex, fx + 0.5f,        fy + 0.5f,        fz + 1.5f);
    const float c101 = tex3D<float>(tex, fx + 1.5f,        fy + 0.5f,        fz + 1.5f);
    const float c011 = tex3D<float>(tex, fx + 0.5f,        fy + 1.5f,        fz + 1.5f);
    const float c111 = tex3D<float>(tex, fx + 1.5f,        fy + 1.5f,        fz + 1.5f);

    const float c00 = c000 * (1.0f - dx) + c100 * dx;
    const float c10 = c010 * (1.0f - dx) + c110 * dx;
    const float c01 = c001 * (1.0f - dx) + c101 * dx;
    const float c11 = c011 * (1.0f - dx) + c111 * dx;

    const float c0 = c00 * (1.0f - dy) + c10 * dy;
    const float c1 = c01 * (1.0f - dy) + c11 * dy;

    return c0 * (1.0f - dz) + c1 * dz;
#endif
#else
    return tex3D<float>(tex, x, y, z);
#endif
}

/*
 * tex2DLayered_TIGRE: replacement for the interpolated tex2DLayered<float>
 * reads, the same as tex3D_TIGRE but bilinear within one layer of a layered
 * 2D texture.
 */
__device__ __forceinline__ float tex2DLayered_TIGRE(cudaTextureObject_t tex, float x, float y, int layer)
{
#if defined(USE_HIP)
#if TIGRE_HIP_HW_LINEAR
    return tex2DLayered<float>(tex, x, y, layer);
#else

    const float xb = x - 0.5f, yb = y - 0.5f;
    const float fx = floorf(xb), fy = floorf(yb);
    const float dx = xb - fx,   dy = yb - fy;

    const float c00 = tex2DLayered<float>(tex, fx + 0.5f, fy + 0.5f, layer);
    const float c10 = tex2DLayered<float>(tex, fx + 1.5f, fy + 0.5f, layer);
    const float c01 = tex2DLayered<float>(tex, fx + 0.5f, fy + 1.5f, layer);
    const float c11 = tex2DLayered<float>(tex, fx + 1.5f, fy + 1.5f, layer);

    const float c0 = c00 * (1.0f - dx) + c10 * dx;
    const float c1 = c01 * (1.0f - dx) + c11 * dx;

    return c0 * (1.0f - dy) + c1 * dy;
#endif
#else
    return tex2DLayered<float>(tex, x, y, layer);
#endif
}
#endif

#endif /* CUDA_TO_HIP_H */
