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
 * hardware at all (comgr ImageSupport=0; the HIP headers define
 * __HIP_NO_IMAGE_SUPPORT when compiling for them). There, the texture API that
 * TIGRE uses (cudaMalloc3DArray, cudaMemcpy3D/Async, cudaCreateTextureObject,
 * cudaDestroyTextureObject, cudaFreeArray, cudaArrayGetInfo) is emulated with
 * plain device memory by the tigre_hip:: wrappers below, and the device fetches
 * read that memory: point reads with border 0, and the same software
 * interpolation as on gfx90a. The decision is made at run time per device on
 * the host (hipDeviceAttributeImageSupport, the flag the HIP runtime itself
 * checks) and at compile time per architecture in device code, so kernels and
 * host code need no changes (issue #1000). The approach, plain device memory
 * read with software point and trilinear sampling in place of textures, comes
 * from Conn O'Rourke's AMD port of TIGRE (TIGRE_AMD, 2026), which first ran
 * TIGRE on Instinct MI300X.
 *
 * TIGRE_PINNED_SUPPORTED: whether the runtime can report if host memory can be
 * page-locked (cudaDevAttrHostRegisterSupported), and
 * TIGRE_POINTER_ATTRIBUTES_SUPPORTED: whether it reports a pointer's memory
 * type (cudaPointerGetAttributes). Both are set here per backend; a future
 * backend defines them before including this header.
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
#define cudaPointerAttributes           hipPointerAttribute_t
#define cudaPointerGetAttributes        hipPointerGetAttributes
#define cudaMemoryTypeHost              hipMemoryTypeHost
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

/*
 * Textures on GPUs without texture hardware (gfx942/gfx950, Instinct MI300 and
 * MI350; see the comment at the top). The device code reads a
 * TigreLinearTexture; the host code keeps using cudaArray/cudaTextureObject_t
 * handles, which on those GPUs are these wrappers' own objects:
 *  - a "linear array" (tigre_hip::LinearArray) holds plain device memory of the
 *    array's size, x fastest, then y, then z (or the layer);
 *  - a "linear texture" handle points to a TigreLinearTexture in device
 *    memory, which says where the data is and how big it is.
 * On GPUs with texture hardware every wrapper calls the HIP function it stands
 * for.
 */
struct TigreLinearTexture {
    const float* data;
    int width, height, depth;  // depth = number of layers for a layered array
};
#endif /* USE_HIP */

#if defined(USE_HIP)
#include <mutex>
#include <unordered_map>
namespace tigre_hip {

struct LinearArray {
    float* data;
    hipExtent extent;
    unsigned int flags;
    hipChannelFormatDesc desc;
};

inline std::mutex& registryMutex() { static std::mutex m; return m; }
inline std::unordered_map<const void*, LinearArray*>& linearArrays() {
    static std::unordered_map<const void*, LinearArray*> m; return m;
}
inline std::unordered_map<const void*, bool>& linearTextures() {
    static std::unordered_map<const void*, bool> m; return m;
}

// Whether the current device has texture hardware; asked once per device.
inline bool deviceHasTextures() {
    static int cached[64] = {0};  // 0 = not asked yet, 1 = yes, 2 = no
    int dev = 0;
    if (hipGetDevice(&dev) != hipSuccess || dev < 0 || dev >= 64) { (void)hipGetLastError(); return true; }
    if (cached[dev] == 0) {
        int support = 1;
        if (hipDeviceGetAttribute(&support, hipDeviceAttributeImageSupport, dev) != hipSuccess) { (void)hipGetLastError(); support = 1; }
        cached[dev] = support ? 1 : 2;
    }
    return cached[dev] == 1;
}

inline LinearArray* findArray(const void* array) {
    std::lock_guard<std::mutex> lock(registryMutex());
    std::unordered_map<const void*, LinearArray*>::iterator it = linearArrays().find(array);
    return it == linearArrays().end() ? NULL : it->second;
}

inline size_t elements(const hipExtent& e) {
    return e.width * (e.height ? e.height : 1) * (e.depth ? e.depth : 1);
}

inline hipError_t malloc3DArray(hipArray_t* array, const hipChannelFormatDesc* desc, hipExtent extent, unsigned int flags) {
    if (deviceHasTextures()) return hipMalloc3DArray(array, desc, extent, flags);
    float* data = NULL;
    hipError_t err = hipMalloc((void**)&data, elements(extent) * sizeof(float));
    if (err != hipSuccess) return err;
    LinearArray* la = new LinearArray;
    la->data = data; la->extent = extent; la->flags = flags; la->desc = *desc;
    *array = reinterpret_cast<hipArray_t>(la);
    std::lock_guard<std::mutex> lock(registryMutex());
    linearArrays()[la] = la;
    return hipSuccess;
}

inline hipError_t freeArray(hipArray_t array) {
    LinearArray* la = findArray(array);
    if (!la) return hipFreeArray(array);
    {
        std::lock_guard<std::mutex> lock(registryMutex());
        linearArrays().erase(la);
    }
    hipError_t err = hipFree(la->data);
    delete la;
    return err;
}

inline hipError_t arrayGetInfo(hipChannelFormatDesc* desc, hipExtent* extent, unsigned int* flags, hipArray_t array) {
    LinearArray* la = findArray(array);
    if (!la) return hipArrayGetInfo(desc, extent, flags, array);
    if (desc) *desc = la->desc;
    if (extent) *extent = la->extent;
    if (flags) *flags = la->flags;
    return hipSuccess;
}

// A copy into a linear array becomes a copy into its plain memory, with the
// same position and extent. With no array in the copy, x positions and the
// width are in bytes, not elements (as in cudaMemcpy3D).
inline hipMemcpy3DParms toLinear(const hipMemcpy3DParms* p, const LinearArray* la) {
    hipMemcpy3DParms q = *p;
    q.dstArray = NULL;
    q.dstPtr = make_hipPitchedPtr(la->data, la->extent.width * sizeof(float), la->extent.width,
                                  la->extent.height ? la->extent.height : 1);
    q.extent.width *= sizeof(float);
    q.dstPos.x *= sizeof(float);
    if (!q.srcArray) q.srcPos.x *= sizeof(float);
    return q;
}

inline hipError_t memcpy3D(const hipMemcpy3DParms* p) {
    LinearArray* la = p->dstArray ? findArray(p->dstArray) : NULL;
    if (!la) return hipMemcpy3D(p);
    hipMemcpy3DParms q = toLinear(p, la);
    return hipMemcpy3D(&q);
}

inline hipError_t memcpy3DAsync(const hipMemcpy3DParms* p, hipStream_t stream = 0) {
    LinearArray* la = p->dstArray ? findArray(p->dstArray) : NULL;
    if (!la) return hipMemcpy3DAsync(p, stream);
    hipMemcpy3DParms q = toLinear(p, la);
    return hipMemcpy3DAsync(&q, stream);
}

// The filter mode is not stored: the device code reads these textures the way
// it reads gfx90a's (point reads where TIGRE asks for them, software
// interpolation in tex3D_TIGRE / tex2DLayered_TIGRE).
inline hipError_t createTextureObject(hipTextureObject_t* tex, const hipResourceDesc* res,
                                      const hipTextureDesc* desc, const hipResourceViewDesc* view) {
    LinearArray* la = (res && res->resType == hipResourceTypeArray) ? findArray(res->res.array.array) : NULL;
    if (!la) return hipCreateTextureObject(tex, res, desc, view);
    TigreLinearTexture host;
    host.data = la->data;
    host.width = (int)la->extent.width;
    host.height = (int)(la->extent.height ? la->extent.height : 1);
    host.depth = (int)(la->extent.depth ? la->extent.depth : 1);
    TigreLinearTexture* device = NULL;
    hipError_t err = hipMalloc((void**)&device, sizeof(TigreLinearTexture));
    if (err != hipSuccess) return err;
    err = hipMemcpy(device, &host, sizeof(TigreLinearTexture), hipMemcpyHostToDevice);
    if (err != hipSuccess) { (void)hipFree(device); return err; }
    *tex = reinterpret_cast<hipTextureObject_t>(device);
    std::lock_guard<std::mutex> lock(registryMutex());
    linearTextures()[device] = true;
    return hipSuccess;
}

inline hipError_t destroyTextureObject(hipTextureObject_t tex) {
    bool linear;
    {
        std::lock_guard<std::mutex> lock(registryMutex());
        linear = linearTextures().erase(reinterpret_cast<const void*>(tex)) > 0;
    }
    if (!linear) return hipDestroyTextureObject(tex);
    return hipFree(reinterpret_cast<void*>(tex));
}

}  // namespace tigre_hip

/* cudaMalloc3DArray defaults the flags argument to 0; hipMalloc3DArray does not. */
static inline hipError_t cudaMalloc3DArray(hipArray_t* array, const hipChannelFormatDesc* desc,
                                           hipExtent extent, unsigned int flags = 0)
{
    return tigre_hip::malloc3DArray(array, desc, extent, flags);
}
#define cudaFreeArray                   tigre_hip::freeArray
#define cudaMemcpy3D                    tigre_hip::memcpy3D
#define cudaMemcpy3DAsync               tigre_hip::memcpy3DAsync
#define cudaCreateTextureObject         tigre_hip::createTextureObject
#define cudaDestroyTextureObject        tigre_hip::destroyTextureObject
#define cudaArrayGetInfo                tigre_hip::arrayGetInfo
#endif /* USE_HIP */

#if defined(USE_HIP)
#define cudaCreateChannelDesc           hipCreateChannelDesc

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

/* Device-code counterparts, fixed per architecture at compile time:
 * TIGRE_HIP_NO_TEXTURES where the GPU has no texture hardware (the HIP headers
 * define __HIP_NO_IMAGE_SUPPORT there), TIGRE_HIP_HW_LINEAR where the texture
 * hardware interpolates the textures TIGRE uses. */
#if defined(__HIP_NO_IMAGE_SUPPORT) && __HIP_NO_IMAGE_SUPPORT
#define TIGRE_HIP_NO_TEXTURES 1
#else
#define TIGRE_HIP_NO_TEXTURES 0
#endif
#if defined(__gfx90a__) || TIGRE_HIP_NO_TEXTURES
#define TIGRE_HIP_HW_LINEAR 0
#else
#define TIGRE_HIP_HW_LINEAR 1
#endif

#ifndef TIGRE_PINNED_SUPPORTED
#define TIGRE_PINNED_SUPPORTED 1
#endif
#ifndef TIGRE_POINTER_ATTRIBUTES_SUPPORTED
#define TIGRE_POINTER_ATTRIBUTES_SUPPORTED 1
#endif

#else /* CUDA */

#include <cuda_runtime_api.h>
#include <cuda.h>

/* On CUDA hardware linear filtering is always used. */
static inline bool tigre_hw_linear_supported() { return true; }

#ifndef TIGRE_PINNED_SUPPORTED
#if CUDART_VERSION >= 9020
#define TIGRE_PINNED_SUPPORTED 1
#else
#define TIGRE_PINNED_SUPPORTED 0
#endif
#endif
#ifndef TIGRE_POINTER_ATTRIBUTES_SUPPORTED
#if CUDART_VERSION >= 10000
#define TIGRE_POINTER_ATTRIBUTES_SUPPORTED 1
#else
#define TIGRE_POINTER_ATTRIBUTES_SUPPORTED 0
#endif
#endif

#endif /* USE_HIP */

#if defined(__CUDACC__) || defined(__HIPCC__)
/*
 * Point reads. tex3D_point_TIGRE(tex, x, y, z) reads texel
 * (floor(x), floor(y), floor(z)) of a point-filtered 3D texture, as
 * tex3D<float> does; tex2DLayered_point_TIGRE the same within one layer. On
 * GPUs without texture hardware they read the plain memory behind a
 * TigreLinearTexture, 0 outside the array (cudaAddressModeBorder).
 */
#if defined(USE_HIP) && TIGRE_HIP_NO_TEXTURES
__device__ __forceinline__ float tigre_linear_fetch(cudaTextureObject_t tex, int x, int y, int z)
{
    const TigreLinearTexture* t = reinterpret_cast<const TigreLinearTexture*>(tex);
    if ((unsigned)x >= (unsigned)t->width || (unsigned)y >= (unsigned)t->height || (unsigned)z >= (unsigned)t->depth)
        return 0.0f;
    return t->data[((size_t)z * (size_t)t->height + (size_t)y) * (size_t)t->width + (size_t)x];
}
#endif

__device__ __forceinline__ float tex3D_point_TIGRE(cudaTextureObject_t tex, float x, float y, float z)
{
#if defined(USE_HIP) && TIGRE_HIP_NO_TEXTURES
    return tigre_linear_fetch(tex, (int)floorf(x), (int)floorf(y), (int)floorf(z));
#else
    return tex3D<float>(tex, x, y, z);
#endif
}

__device__ __forceinline__ float tex2DLayered_point_TIGRE(cudaTextureObject_t tex, float x, float y, int layer)
{
#if defined(USE_HIP) && TIGRE_HIP_NO_TEXTURES
    return tigre_linear_fetch(tex, (int)floorf(x), (int)floorf(y), layer);
#else
    return tex2DLayered<float>(tex, x, y, layer);
#endif
}

/*
 * tex3D_TIGRE: replacement for the interpolated tex3D<float> reads.
 *
 * CUDA: forward to the hardware trilinear filter (the texture is created
 * cudaFilterModeLinear). HIP: the same where TIGRE_HIP_HW_LINEAR is 1; on
 * gfx90a the texture is cudaFilterModePoint, and on GPUs without texture
 * hardware it is plain memory, and we trilinearly interpolate in software.
 * CUDA's unnormalized texture
 * coordinate c samples between texels floor(c-0.5) and floor(c-0.5)+1 with
 * weight frac(c-0.5); a point sample of texel i is read at coordinate i+0.5.
 * Out-of-array neighbours read 0 through cudaAddressModeBorder, matching the
 * hardware filter's border behaviour.
 */
__device__ __forceinline__ float tex3D_TIGRE(cudaTextureObject_t tex, float x, float y, float z)
{
#if defined(USE_HIP) && !TIGRE_HIP_HW_LINEAR
    const float xb = x - 0.5f, yb = y - 0.5f, zb = z - 0.5f;
    const float fx = floorf(xb), fy = floorf(yb), fz = floorf(zb);
    const float dx = xb - fx,   dy = yb - fy,   dz = zb - fz;

    const float c000 = tex3D_point_TIGRE(tex, fx + 0.5f,        fy + 0.5f,        fz + 0.5f);
    const float c100 = tex3D_point_TIGRE(tex, fx + 1.5f,        fy + 0.5f,        fz + 0.5f);
    const float c010 = tex3D_point_TIGRE(tex, fx + 0.5f,        fy + 1.5f,        fz + 0.5f);
    const float c110 = tex3D_point_TIGRE(tex, fx + 1.5f,        fy + 1.5f,        fz + 0.5f);
    const float c001 = tex3D_point_TIGRE(tex, fx + 0.5f,        fy + 0.5f,        fz + 1.5f);
    const float c101 = tex3D_point_TIGRE(tex, fx + 1.5f,        fy + 0.5f,        fz + 1.5f);
    const float c011 = tex3D_point_TIGRE(tex, fx + 0.5f,        fy + 1.5f,        fz + 1.5f);
    const float c111 = tex3D_point_TIGRE(tex, fx + 1.5f,        fy + 1.5f,        fz + 1.5f);

    const float c00 = c000 * (1.0f - dx) + c100 * dx;
    const float c10 = c010 * (1.0f - dx) + c110 * dx;
    const float c01 = c001 * (1.0f - dx) + c101 * dx;
    const float c11 = c011 * (1.0f - dx) + c111 * dx;

    const float c0 = c00 * (1.0f - dy) + c10 * dy;
    const float c1 = c01 * (1.0f - dy) + c11 * dy;

    return c0 * (1.0f - dz) + c1 * dz;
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
#if defined(USE_HIP) && !TIGRE_HIP_HW_LINEAR
    const float xb = x - 0.5f, yb = y - 0.5f;
    const float fx = floorf(xb), fy = floorf(yb);
    const float dx = xb - fx,   dy = yb - fy;

    const float c00 = tex2DLayered_point_TIGRE(tex, fx + 0.5f, fy + 0.5f, layer);
    const float c10 = tex2DLayered_point_TIGRE(tex, fx + 1.5f, fy + 0.5f, layer);
    const float c01 = tex2DLayered_point_TIGRE(tex, fx + 0.5f, fy + 1.5f, layer);
    const float c11 = tex2DLayered_point_TIGRE(tex, fx + 1.5f, fy + 1.5f, layer);

    const float c0 = c00 * (1.0f - dx) + c10 * dx;
    const float c1 = c01 * (1.0f - dx) + c11 * dx;

    return c0 * (1.0f - dy) + c1 * dy;
#else
    return tex2DLayered<float>(tex, x, y, layer);
#endif
}
#endif

#endif /* CUDA_TO_HIP_H */
