/*-------------------------------------------------------------------------
 *
 * Page-locking (pinning) the caller's host arrays for the copies to and from
 * the GPUs: when it is worth it (worthPageLocking, the one rule all the
 * projectors and backprojectors follow) and how (hostRegister, which leaves
 * already page-locked arrays alone and falls back to pageable memory when
 * the system will not lock that much).
 *
 *-------------------------------------------------------------------------*/
#ifndef TIGRE_PAGE_LOCKING_HPP
#define TIGRE_PAGE_LOCKING_HPP

#include "cuda_to_hip.h"
#include <stddef.h>
#include <cstdio>
#include <stdlib.h>
#include <string.h>
#include "TIGRE_common.hpp"
#include "GpuIds.hpp"

namespace tigre {

// Register the caller's host array as pinned memory, if it is not already.
// Returns true only if this call registered it, i.e. if the caller of
// hostRegister must unregister it. An array that is already page-locked is
// used as it is and left alone: registered by someone else (cudaHostRegister
// then says "already registered"), or allocated page-locked, e.g. a pinned
// PyTorch tensor (cudaHostAlloc; cudaHostRegister then says "invalid
// argument", so ask CUDA what the pointer is first).
// Any other failure (typically: the system won't lock that much memory, e.g. a volume larger than Windows lets a
// process page-lock) falls back to pageable memory with a warning: page-locking only makes the copies faster and
// asynchronous, so the operation still completes, as images larger than the GPU must.
inline bool hostRegister(void* ptr, size_t bytes) {
#if TIGRE_POINTER_ATTRIBUTES_SUPPORTED
    cudaPointerAttributes attributes;
    if (cudaPointerGetAttributes(&attributes, ptr) == cudaSuccess && attributes.type == cudaMemoryTypeHost)
        return false;  // already page-locked
    cudaGetLastError();  // CUDA 10 reports plain (pageable) memory as an error here
#endif
    cudaError_t err = cudaHostRegister(ptr, bytes, cudaHostRegisterPortable);
    if (err == cudaErrorHostMemoryAlreadyRegistered) {
        cudaGetLastError();  // not an error for us
        return false;
    }
    if (err != cudaSuccess) {
        cudaGetLastError();  // clear it: the caller's error check must not see it
        char msg[256];
        std::snprintf(msg, sizeof(msg), "Could not page-lock %.1f GiB of host memory (%s): using pageable memory, "
                      "slower but correct.", bytes / 1073741824.0, cudaGetErrorString(err));
        mexWarnMsgIdAndTxt("TIGRE:hostRegister", msg);
        return false;
    }
    return true;
}

// Whether to page-lock (tigre::hostRegister) the caller's image, projections or backprojection result. One rule for
// all the projectors and backprojectors: only when the image is split or more than two GPUs are used.
// Page-locking makes copies faster (24 vs 5-10 GiB/s on an RTX 4070) and asynchronous, so several GPUs can copy at
// once, but the whole array must be locked first (~16 GiB/s, slower on freshly allocated memory) and unlocked at the
// end. With one GPU and one piece every array crosses once, and the copies are either hidden behind the kernels (the
// projections, streamed in chunks; the forward projections) or a single copy that locking does not make cheaper
// overall (the image before the first kernel, the result after the last one): locking only adds time. With a split
// image the data crosses again for every piece; with several GPUs every GPU copies (the image or the projections to
// each of them, the result back from each), and pageable copies run one GPU after another. That wins from about
// three GPUs: on four Quadro RTX 6000 (512^3, 1024^3, NumPy arrays) not locking was 4-15% slower with four GPUs, but
// 5-21% faster with two, where locking took longer than the copies it sped up.
// GPU arrays are never page-locked. The forward projectors' output is never page-locked: its copies already overlap
// the kernels. The TV functions keep their own, empirical, thresholds.
inline bool worthPageLocking(int isHostRegisterSupported, bool gpuData, unsigned long splits, int deviceCount) {
    return isHostRegisterSupported && !gpuData && (splits > 1 || deviceCount > 2);
}

}  // namespace tigre

// Copies that TIGRE 3.3.0 made asynchronous by page-locking, and that 3.3.1 (#917) left on pageable memory, where
// worthPageLocking now says it costs more than it saves (an image that is not split, one or two GPUs). From pageable
// memory, cudaMemcpy3DAsync and cudaMemcpyAsync return only once the driver has staged the data, so the copies run
// one GPU after the other and the host waits for each. They now go through small page-locked buffers instead
// (copyToGpus, copyFromGpus):
// - the image on two GPUs: to them in a forward projection, back from them in the FDK-weighted backprojection
//   (one GPU: a single copy, nothing to overlap it with);
// - the projections of a backprojection on one or two GPUs.
// With three or more GPUs, or a split image, the arrays are page-locked as before, and their copies are already
// asynchronous. Measured on two Quadro RTX 6000 (NumPy arrays, 256^3-1024^3, cone and parallel beam): the forward
// projection took 0.77-0.96 of the time.
#ifdef NO_PINNED_MEMORY
inline bool stageImage(bool, unsigned long, int) { return false; }
inline bool stageProjections(bool, unsigned long, int) { return false; }
#else
inline bool stageImage(bool gpuData, unsigned long splits, int deviceCount) {
    return !gpuData && splits == 1 && deviceCount == 2;
}
inline bool stageProjections(bool gpuData, unsigned long splits, int deviceCount) {
    return !gpuData && splits == 1 && deviceCount <= 2;
}
#endif

// The page-locked buffers of copyToGpus and copyFromGpus. They belong to one call of a projector or backprojector:
// allocated on first use in the call (at least `count` buffers of at least `bytes` each; NULL if the memory cannot be
// page-locked) and freed by freeStagingBuffers() before the call returns, also when it fails. They are never kept
// between calls: anything between two calls may reset the GPU (MATLAB's reset(gpuDevice), TIGRE's own error
// handling), which frees page-locked memory, and copying into it then crashes MATLAB. Calls must not run
// concurrently (MATLAB, and Python with the GIL held, do not).
struct StagingBuffers {
    float** buf;
    int count;
    size_t bytes;
};
inline StagingBuffers& stagingState() {
    static StagingBuffers state = {NULL, 0, 0};
    return state;
}

inline void freeStagingBuffers() {
    StagingBuffers& s = stagingState();
    for (int b = 0; b < s.count; b++)
        if (s.buf[b] && cudaFreeHost(s.buf[b]) != cudaSuccess)
            cudaGetLastError();  // already freed by a GPU reset after an error: not the caller's error
    free(s.buf);
    s.buf = NULL; s.count = 0; s.bytes = 0;
}

inline float** stagingBuffers(int count, size_t bytes) {
    StagingBuffers& s = stagingState();
    if (count <= s.count && bytes <= s.bytes) return s.buf;
    const int newCount = count > s.count ? count : s.count;
    const size_t newBytes = bytes > s.bytes ? bytes : s.bytes;
    freeStagingBuffers();
    s.buf = (float**)calloc(newCount, sizeof(float*));
    if (!s.buf) return NULL;
    s.count = newCount;
    s.bytes = newBytes;
    for (int b = 0; b < s.count; b++) {
        if (cudaMallocHost((void**)&s.buf[b], s.bytes) != cudaSuccess) {
            cudaGetLastError();  // not an error for the caller: it copies directly, as before
            s.buf[b] = NULL;
            freeStagingBuffers();
            return NULL;
        }
    }
    return s.buf;
}

// Copy the same host array (extent.depth slices of extent.width*extent.height floats) to the cudaArray d_cuArrTex[dev]
// of every GPU, on stream[dev*streamsPerGpu+streamOffset], so that the copies run at the same time: the array goes, a
// chunk at a time, through two page-locked buffers, and every GPU copies each chunk from the same buffer. Returns when
// the copies are done.
inline void copyToGpus(const GpuIds& gpuids, const float* data, cudaExtent extent, cudaArray** d_cuArrTex,
                       cudaStream_t* stream, int streamsPerGpu, int streamOffset) {
    const int n = gpuids.GetLength();
    const size_t slice = extent.width * extent.height * sizeof(float);
    const size_t chunk = slice > ((size_t)16 << 20) ? slice : ((size_t)16 << 20);
    // Less than two chunks: nothing to overlap, and page-locking the buffers would cost more than the copy saves.
    float** buf = slice * extent.depth >= 2 * chunk ? stagingBuffers(2, chunk) : NULL;
    const size_t per = buf ? chunk / slice : extent.depth;  // slices per chunk (no buffers: all at once, as before)
    for (size_t z0 = 0, i = 0; z0 < extent.depth; z0 += per, i++) {
        const size_t k = (extent.depth - z0 < per) ? extent.depth - z0 : per;
        const float* from = data + z0 * extent.width * extent.height;
        if (buf) {
            // Fill buffer i%2 while the GPUs copy chunk i-1 from the other one. This buffer held chunk i-2, which the
            // GPUs had finished copying before chunk i-1 was sent (the wait below).
            memcpy(buf[i % 2], from, k * slice);
            from = buf[i % 2];
            for (int dev = 0; dev < n; dev++) {  // wait for chunk i-1: then only chunk i is in flight
                cudaSetDevice(gpuids[dev]);
                cudaStreamSynchronize(stream[dev * streamsPerGpu + streamOffset]);
            }
        }
        for (int dev = 0; dev < n; dev++) {
            cudaSetDevice(gpuids[dev]);
            cudaMemcpy3DParms copyParams = {0};
            copyParams.srcPtr   = make_cudaPitchedPtr((void*)from, extent.width * sizeof(float), extent.width, extent.height);
            copyParams.dstArray = d_cuArrTex[dev];
            copyParams.dstPos   = make_cudaPos(0, 0, z0);
            copyParams.extent   = make_cudaExtent(extent.width, extent.height, k);
            copyParams.kind     = cudaMemcpyHostToDevice;
            cudaMemcpy3DAsync(&copyParams, stream[dev * streamsPerGpu + streamOffset]);
        }
    }
    for (int dev = 0; dev < n; dev++) {
        cudaSetDevice(gpuids[dev]);
        cudaStreamSynchronize(stream[dev * streamsPerGpu + streamOffset]);
    }
}

// Copy bytes[dev] bytes from the GPU memory src[dev] of every GPU to the host memory dst[dev], on
// stream[dev*streamsPerGpu+streamOffset], so that the copies run at the same time: each GPU copies a chunk at a time
// into one of its two page-locked buffers while the host empties the other into dst. Returns when the copies are done.
inline void copyFromGpus(const GpuIds& gpuids, float** src, float** dst, const size_t* bytes,
                         cudaStream_t* stream, int streamsPerGpu, int streamOffset) {
    const int n = gpuids.GetLength();
    const size_t chunk = (size_t)16 << 20;
    size_t most = 0;
    for (int dev = 0; dev < n; dev++) if (bytes[dev] > most) most = bytes[dev];
    // Less than two chunks: nothing to overlap, and page-locking the buffers would cost more than the copy saves.
    float** buf = most >= 2 * chunk ? stagingBuffers(2 * n, chunk) : NULL;
    for (int dev = 0; dev < n; dev++) {  // no buffers: copy directly, as before; else start each GPU's first chunk
        if (bytes[dev] == 0) continue;
        cudaSetDevice(gpuids[dev]);
        const size_t len = buf ? (bytes[dev] < chunk ? bytes[dev] : chunk) : bytes[dev];
        cudaMemcpyAsync(buf ? buf[2 * dev] : dst[dev], src[dev], len, cudaMemcpyDeviceToHost,
                        stream[dev * streamsPerGpu + streamOffset]);
    }
    for (size_t c = 0; buf && c * chunk < most; c++) {
        for (int dev = 0; dev < n; dev++) {
            if (c * chunk >= bytes[dev]) continue;
            cudaSetDevice(gpuids[dev]);
            cudaStreamSynchronize(stream[dev * streamsPerGpu + streamOffset]);  // chunk c is in buf[2*dev+c%2]
            const size_t next = (c + 1) * chunk;
            if (next < bytes[dev])  // the GPU copies chunk c+1 into its other buffer while the host empties this one
                cudaMemcpyAsync(buf[2 * dev + (c + 1) % 2], (char*)src[dev] + next,
                                (bytes[dev] - next < chunk) ? bytes[dev] - next : chunk, cudaMemcpyDeviceToHost,
                                stream[dev * streamsPerGpu + streamOffset]);
            const size_t len = (bytes[dev] - c * chunk < chunk) ? bytes[dev] - c * chunk : chunk;
            memcpy((char*)dst[dev] + c * chunk, buf[2 * dev + c % 2], len);
        }
    }
    for (int dev = 0; dev < n; dev++) {
        cudaSetDevice(gpuids[dev]);
        cudaStreamSynchronize(stream[dev * streamsPerGpu + streamOffset]);
    }
}

#endif  // TIGRE_PAGE_LOCKING_HPP
