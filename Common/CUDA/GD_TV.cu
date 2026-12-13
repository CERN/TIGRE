/*-------------------------------------------------------------------------
 *
 * CUDA functions for Steepest descend in POCS-type algorithms.
 *
 * This file will iteratively minimize by steepest descend the total variation
 * of the input image, with the parameters given, using GPUs.
 *
 * CODE by       Ander Biguri
 *
 * ---------------------------------------------------------------------------
 * ---------------------------------------------------------------------------
 * Copyright (c) 2015, University of Bath and CERN- European Organization for
 * Nuclear Research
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







#define MAXTHREADS 1024
#define MAX_BUFFER 60

#include "cuda_to_hip.h"
#include "GD_TV.hpp"
#include "tv_gradient_descent.hpp"
#include "gpuUtils.hpp"
#include "tigre_release_on_error.hpp"
#include "page_locking.hpp"
#include <cstring>



#define cudaCheckErrors(msg) \
do { \
        cudaError_t __err = cudaGetLastError(); \
        if (__err != cudaSuccess) { \
                TIGRE_MATLAB_ONLY(cudaDeviceReset());\
                tigreCudaError("GD_TV:GPU", msg, cudaGetErrorString(__err));\
        } \
} while (0)
    
// CUDA kernels
//https://stackoverflow.com/questions/21332040/simple-cuda-kernel-optimization/21340927#21340927
    __global__ void divideArrayScalar(float* vec,float scalar,const size_t n){
        unsigned long long i = (blockIdx.x * blockDim.x) + threadIdx.x;
        for(; i<n; i+=gridDim.x*blockDim.x) {
            vec[i]/=scalar;
        }
    }
    __global__ void multiplyArrayScalar(float* vec,float scalar,const size_t n)
    {
        unsigned long long i = (blockIdx.x * blockDim.x) + threadIdx.x;
        for(; i<n; i+=gridDim.x*blockDim.x) {
            vec[i]*=scalar;
        }
    }
    __global__ void substractArrays(float* vec,float* vec2,const size_t n)
    {
        unsigned long long i = (blockIdx.x * blockDim.x) + threadIdx.x;
        for(; i<n; i+=gridDim.x*blockDim.x) {
            vec[i]-=vec2[i];
        }
    }
    
    // Backward differences at voxel (z,y,x) of the buffer; 0 outside the image. In x and y the image is
    // [0,cols) and [0,rows); in z it is the slots [zlo,zhi) of the buffer (see TVPiece in
    // tv_gradient_descent.hpp). Before, z was not limited to [zlo,zhi): the zero-filled halo slots beyond the
    // image's first and last slice were read as voxels of value 0, so a constant image was not left unchanged.
    __device__ __inline__
            void gradient(const float* u, float* grad,
            long z, long y, long x,
            long zlo, long zhi, long rows, long cols){
        if (z < zlo || z >= zhi || y >= rows || x >= cols)
            return;
        unsigned long size2d = rows*cols;
        size_t idx = (size_t)z * size2d + y * cols + x;
        
        float uidx = u[idx];
        
        if ( z - 1 >= zlo) {
            grad[0] = (uidx-u[(size_t)(z-1)*size2d + y*cols + x]) ;
        }
        
        if ( y - 1 >= 0){
            grad[1] = (uidx-u[(size_t)z*size2d + (y-1)*cols + x]) ;
        }
        
        if ( x - 1 >= 0) {
            grad[2] = (uidx-u[(size_t)z*size2d + y*cols + (x-1)]);
        }
    }
    
    __global__ void gradientTV(const float* f, float* dftv,
            long depth, long zlo, long zhi, long rows, long cols){
        unsigned long x = threadIdx.x + blockIdx.x * blockDim.x;
        unsigned long y = threadIdx.y + blockIdx.y * blockDim.y;
        unsigned long z = threadIdx.z + blockIdx.z * blockDim.z;
        size_t idx = (size_t)z * (rows * cols) + y * cols + x;
        if ( x >= cols || y >= rows || z >= depth )
            return;
        
        
        float df[3] ={0.f,0.f,0.f};
        float dfi[3]={0.f,0.f,0.f}; // dfi== \partial f_{i+1,j,k}
        float dfj[3]={0.f,0.f,0.f};
        float dfk[3]={0.f,0.f,0.f};
        gradient(f,df  ,z  ,y  ,x  , zlo,zhi,rows,cols);
        gradient(f,dfi ,z  ,y  ,x+1, zlo,zhi,rows,cols);
        gradient(f,dfj ,z  ,y+1,x  , zlo,zhi,rows,cols);
        gradient(f,dfk ,z+1,y  ,x  , zlo,zhi,rows,cols);
        float eps=0.00000001; //% avoid division by zero
        
        dftv[idx]=(df[0]+df[1]+df[2])/(sqrt(df[0] *df[0] +df[1] *df[1] +df[2] *df[2])+eps)
        -dfi[2]/(sqrt(dfi[0]*dfi[0]+dfi[1]*dfi[1]+dfi[2]*dfi[2]) +eps)     // I wish I coudl precompute this, but if I do then Id need to recompute the gradient.
        -dfj[1]/(sqrt(dfj[0]*dfj[0]+dfj[1]*dfj[1]+dfj[2]*dfj[2]) +eps)
        -dfk[0]/(sqrt(dfk[0]*dfk[0]+dfk[1]*dfk[1]+dfk[2]*dfk[2]) +eps);
        return;
        
    }
    
    template<typename T>
    __device__ void warpReduce(volatile T *sdata, size_t tid) {
        sdata[tid] += sdata[tid + 32];
        sdata[tid] += sdata[tid + 16];
        sdata[tid] += sdata[tid + 8];
        sdata[tid] += sdata[tid + 4];
        sdata[tid] += sdata[tid + 2];
        sdata[tid] += sdata[tid + 1];
    }
    
    __global__ void  reduceNorm2(float *g_idata, float *g_odata, size_t n){
        extern __shared__ volatile float sdata[];
        //http://stackoverflow.com/a/35133396/1485872
        size_t tid = threadIdx.x;
        size_t i = (size_t)blockIdx.x*blockDim.x + tid;
        size_t gridSize = blockDim.x*gridDim.x;
        float mySum = 0;
        float value=0;
        while (i < n) {
            value=g_idata[i]; //avoid reading twice
            mySum += value*value;
            i += gridSize;
        }
        sdata[tid] = mySum;
        __syncthreads();
        
        if (tid < 512)
            sdata[tid] += sdata[tid + 512];
        __syncthreads();
        if (tid < 256)
            sdata[tid] += sdata[tid + 256];
        __syncthreads();
        
        if (tid < 128)
            sdata[tid] += sdata[tid + 128];
        __syncthreads();
        
        if (tid <  64)
            sdata[tid] += sdata[tid + 64];
        __syncthreads();
        
        
#if (CUDART_VERSION >= 9000)
        if ( tid < 32 )
        {
            mySum = sdata[tid] + sdata[tid + 32];
            for (int offset = warpSize/2; offset > 0; offset /= 2) {
                mySum += __shfl_down_sync(0xFFFFFFFF, mySum, offset,32);
            }
        }
#else
        if (tid < 32) {
            warpReduce(sdata, tid);
            mySum = sdata[0];
        }
#endif
        if (tid == 0) g_odata[blockIdx.x] = mySum;
    }
    
    // Adds the per-block partial sums of reduceNorm2 in double (#856): each GPU returns its part of the norm
    // in double and the host adds the parts in double, so the total barely depends on how the image is split.
    __global__ void  reduceSum(float *g_idata, double *g_odata, size_t n){
        extern __shared__ volatile double sdata_d[];
        volatile double* sdata = sdata_d;
        //http://stackoverflow.com/a/35133396/1485872
        size_t tid = threadIdx.x;
        size_t i = (size_t)blockIdx.x*blockDim.x + tid;
        size_t gridSize = blockDim.x*gridDim.x;
        double mySum = 0;
        // float value=0;
        while (i < n) {
            mySum += g_idata[i];
            i += gridSize;
        }
        sdata[tid] = mySum;
        __syncthreads();
        
        if (tid < 512)
            sdata[tid] += sdata[tid + 512];
        __syncthreads();
        if (tid < 256)
            sdata[tid] += sdata[tid + 256];
        __syncthreads();
        
        if (tid < 128)
            sdata[tid] += sdata[tid + 128];
        __syncthreads();
        
        if (tid <  64)
            sdata[tid] += sdata[tid + 64];
        __syncthreads();
        
        
#if (CUDART_VERSION >= 9000)
        if ( tid < 32 )
        {
            mySum = sdata[tid] + sdata[tid + 32];
            for (int offset = warpSize/2; offset > 0; offset /= 2) {
                mySum += __shfl_down_sync(0xFFFFFFFF, mySum, offset,32);
            }
        }
#else
        if (tid < 32) {
            warpReduce(sdata, tid);
            mySum = sdata[0];
        }
#endif
        if (tid == 0) g_odata[blockIdx.x] = mySum;
    }
    
    
    
    
// main function
    // See tv_gradient_descent.hpp. (This was minTV's own function; minTV and PICCS now share it.)
    void tv_gradient_descent(const float* img, const float* const* extra, int nExtra,
                             TVStepDirection step, const void* params,
                             float* dst, float alpha, const long* image_size, int maxIter, const GpuIds& gpuids,
                             const char* what){
        
        
       
        
        // Prepare for MultiGPU
        int deviceCount = gpuids.GetLength();
        cudaCheckErrors("Device query fail");
        if (deviceCount == 0) {
            mexErrMsgIdAndTxt("GD_TV:GPU","There are no available device(s) that support CUDA\n");
        }
        // No iterations (maxIter <= 0): the result is the input. The loop below also
        // does the first copy of img to the GPU, so 0 returned memory that was never
        // written, and a negative value, compared as unsigned there, ran almost forever.
        if (maxIter <= 0) {
            memcpy(dst, img, (size_t)image_size[0]*image_size[1]*image_size[2]*sizeof(float));
            return;
        }
        //
        // CODE assumes
        // 1.-All available devices are usable by this code
        // 2.-All available devices are equal, they are the same machine (warning thrown)
        // Check the available devices, and if they are the same
        if (!gpuids.AreEqualDevices()) {
            mexWarnMsgIdAndTxt("minimizeTV:GD_TV:GPUselect","Detected one (or more) different GPUs.\n This code is not smart enough to separate the memory GPU wise if they have different computational times or memory limits.\n First GPU parameters used. If the code errors you might need to change the way GPU selection is performed.");
        }
        
        // onError releases what the call holds if it is left by an error (see
        // tigre_release_on_error.hpp). Without it, an error such as out of memory
        // left the caller's arrays registered with cudaHostRegister; a later array
        // at the same address then used the old memory pages, and calls returned
        // zeros without any error.
        tigre::ReleaseOnError onError;
        std::vector<int> devIds;
        for (int d = 0; d < deviceCount; d++){ devIds.push_back(gpuids[d]); onError.addDevice(gpuids[d]); }

        int dev;
        
        // We don't know if the devices are being used. lets check that. and only use the amount of memory we need.

        size_t mem_GPU_global;
        checkFreeMemory(gpuids, &mem_GPU_global);

        
        
        // %5 of free memory should be enough, we have almost no variables in these kernels
        size_t total_pixels              = (size_t)image_size[0]*image_size[1]  * image_size[2] ;
        size_t mem_slice_image           = sizeof(float)* (size_t)image_size[0]*image_size[1]  ;
        size_t mem_size_image            = sizeof(float)* total_pixels;
        // Image-sized buffers on each GPU: image, step direction, its copy for the norm, and the extra inputs.
        const unsigned int nImages = 3 + (unsigned int)nExtra;
        size_t mem_auxiliary             = sizeof(float)* (total_pixels + MAXTHREADS - 1) / MAXTHREADS;
        
        // Decide how are we handling the distribution of computation
        size_t mem_img_each_GPU;
        
        unsigned int buffer_length=2;
        //Does everything fit in the GPU?
        unsigned int slices_per_split;
        
        // if it is a thin problem (no need to split), just use one GPU
        if (image_size[2]<4){deviceCount=1;}

        unsigned int splits=1; // if the number does not fit in an uint, you have more serious trouble than this.
        if(mem_GPU_global> nImages*mem_size_image+nImages*(deviceCount-1)*mem_slice_image*buffer_length+mem_auxiliary){
            // We only need to split if we have extra GPUs
            slices_per_split=(image_size[2]+deviceCount-1)/deviceCount;
            // No empty pieces (see tvPiecesWithoutEmpty); this may use fewer GPUs or smaller pieces.
            tvPiecesWithoutEmpty((unsigned long)image_size[2], &deviceCount, &splits, &slices_per_split);
            mem_img_each_GPU=mem_slice_image*((slices_per_split+buffer_length*2));
        }else{
            // The smallest working set: on each GPU, 3 images of one slice plus the
            // minimum overlap (2 slices on each side), and the auxiliary memory. If
            // not even that fits, say so now: the sizes below are unsigned and would
            // wrap around past zero.
            const size_t mem_min=nImages*mem_slice_image*(1+2*2)+mem_auxiliary;
            if (mem_GPU_global<=mem_min)
                tigreNotEnoughGpuMemory("GD_TV:GPUmemory",what,mem_min,mem_GPU_global);
            // As mem_auxiliary is not expected to be a large value (for a 2000^3 image is around 28Mbytes), lets for now assume we need it all
            size_t mem_free=mem_GPU_global-mem_auxiliary;
            
            splits=(unsigned int)(ceil(((float)(nImages*mem_size_image)/(float)(deviceCount))/mem_free));
            // Now, there is an overhead here, as each splits should have 2 slices more, to account for overlap of images.
            // lets make sure these 2 slices fit, if they do not, add 1 to splits.
            slices_per_split=(image_size[2]+deviceCount*splits-1)/(deviceCount*splits);
            mem_img_each_GPU=(mem_slice_image*(slices_per_split+buffer_length*2));
            
            // if the new stuff does not fit in the GPU, it means we are in the edge case where adding that extra slice will overflow memory
            // One more split usually does it; with very little memory it may take more
            // (one slice per piece always fits, checked above).
            while (mem_GPU_global< nImages*mem_img_each_GPU+mem_auxiliary && slices_per_split>1){
                splits++;
                //recompute for later
                slices_per_split=(image_size[2]+deviceCount*splits-1)/(deviceCount*splits); // amount of slices that fit on a GPU. Later we add 2 to these, as we need them for overlap
                mem_img_each_GPU=(mem_slice_image*(slices_per_split+buffer_length*2));
            }
            // No empty pieces (see tvPiecesWithoutEmpty); this may use fewer GPUs or smaller pieces.
            tvPiecesWithoutEmpty((unsigned long)image_size[2], &deviceCount, &splits, &slices_per_split);
            mem_img_each_GPU=(mem_slice_image*(slices_per_split+buffer_length*2));


            // How many EXTRA buffer slices should be able to fit in here??!?!
            // Only do it if there are splits needed. 
            if(splits>1){
                mem_free=mem_GPU_global-(nImages*mem_img_each_GPU+mem_auxiliary);
                unsigned int extra_buff=(mem_free/mem_slice_image); 
                buffer_length=(extra_buff/2)/nImages; // we need double whatever this results in, rounded down.
                buffer_length=max(buffer_length,2);// minimum 2
                buffer_length=min(MAX_BUFFER,buffer_length);

                mem_img_each_GPU=mem_slice_image*(slices_per_split+buffer_length*2);
                
            }else{
                buffer_length=2;
            }

            // Assert
            if (mem_GPU_global< nImages*mem_img_each_GPU+mem_auxiliary){
                mexErrMsgIdAndTxt("GD_TV:GPU","Assertion Failed. Logic behind splitting flawed! Please tell: ander.biguri@gmail.com\n");
            }
        }
        
        
         // Assert
       
        if ((slices_per_split+buffer_length*2)*(size_t)image_size[0]*image_size[1]* sizeof(float)!= mem_img_each_GPU){
            mexErrMsgIdAndTxt("GD_TV:GPU","Assertion Failed. Memory needed calculation broken! Please tell: ander.biguri@gmail.com\n");
        }
        
        
        
        
        
        
        float** d_image=    (float**)calloc(deviceCount,sizeof(float*));
        float** d_dimgTV=   (float**)calloc(deviceCount,sizeof(float*));
        float** d_norm2aux= (float**)calloc(deviceCount,sizeof(float*));
        float** d_norm2=    (float**)calloc(deviceCount,sizeof(float*));
        // The extra input volumes on each GPU (d_extra[dev*nExtra+k]), split and haloed like the image.
        float** d_extra=    (float**)calloc(deviceCount*nExtra+1,sizeof(float*));
        onError.add([d_image, d_dimgTV, d_norm2aux, d_norm2, d_extra, nExtra, deviceCount, devIds]{
            for (int d = 0; d < deviceCount; d++){
                cudaSetDevice(devIds[d]);
                cudaFree(d_image[d]); cudaFree(d_dimgTV[d]); cudaFree(d_norm2aux[d]); cudaFree(d_norm2[d]);
                for (int k = 0; k < nExtra; k++) cudaFree(d_extra[d*nExtra+k]);
            }
            free(d_image); free(d_dimgTV); free(d_norm2aux); free(d_norm2); free(d_extra);
        });
         
        // allocate memory in each GPU
        for (dev = 0; dev < deviceCount; dev++){
            cudaSetDevice(gpuids[dev]);
            
            tigre::checkMalloc(cudaMalloc((void**)&d_image[dev], mem_img_each_GPU), "GD_TV:GPU", what, mem_img_each_GPU);
            cudaMemset(         d_image[dev],0  , mem_img_each_GPU); cudaDeviceSynchronize(); // built with --default-stream=per-thread: the memset is not ordered with our streams
            tigre::checkMalloc(cudaMalloc((void**)&d_dimgTV[dev], mem_img_each_GPU), "GD_TV:GPU", what, mem_img_each_GPU);
            cudaMemset(         d_dimgTV[dev],0 , mem_img_each_GPU); cudaDeviceSynchronize(); // built with --default-stream=per-thread: the memset is not ordered with our streams
            tigre::checkMalloc(cudaMalloc((void**)&d_norm2[dev], slices_per_split*mem_slice_image), "GD_TV:GPU", what, slices_per_split*mem_slice_image);
            cudaMemset(         d_norm2[dev],0  , slices_per_split*mem_slice_image); cudaDeviceSynchronize(); // built with --default-stream=per-thread: the memset is not ordered with our streams
            tigre::checkMalloc(cudaMalloc((void**)&d_norm2aux[dev], mem_auxiliary), "GD_TV:GPU", what, mem_auxiliary);
            cudaMemset(         d_norm2aux[dev],0 , mem_auxiliary); cudaDeviceSynchronize(); // built with --default-stream=per-thread: the memset is not ordered with our streams
            for (int k = 0; k < nExtra; k++){
                tigre::checkMalloc(cudaMalloc((void**)&d_extra[dev*nExtra+k], mem_img_each_GPU), "GD_TV:GPU", what, mem_img_each_GPU);
                cudaMemset(         d_extra[dev*nExtra+k],0, mem_img_each_GPU); cudaDeviceSynchronize(); // built with --default-stream=per-thread: the memset is not ordered with our streams
            }
            cudaCheckErrors("Malloc  error");
            
            
        }
       unsigned long long buffer_pixels=buffer_length*(size_t)image_size[0]*image_size[1];
        // Halo exchange e=2*dev copies the last slices of dev to dev+1, e=2*dev+1 the first slices of dev+1 to dev.
        // Neighbours with peer access (peer_access[dev]) copy directly; the others go through their own part of
        // the pinned buffer, so all of them can run at once.
        int nExchanges=2*(deviceCount-1);
        bool* peer_access=(bool*)malloc((deviceCount-1)*sizeof(bool));
        float* buffer=NULL;
        cudaEvent_t* exchange_event=(cudaEvent_t*)calloc(nExchanges>0? nExchanges : 1,sizeof(cudaEvent_t));
        if(splits>1){
            mexWarnMsgIdAndTxt("minimizeTV:GD_TV:Image_split","Your image does not fit on the available GPUs. The TV minimization will be significantly slowed due to the image size.\nApproximated mathematics turned on for computational speed.");
        }else if(deviceCount>1){
            cudaMallocHost((void**)&buffer,nExchanges*buffer_pixels*sizeof(float));
            onError.add([buffer]{ cudaFreeHost(buffer); });
            for (dev = 0; dev < deviceCount-1; dev++){
                peer_access[dev]=UsePeerHaloExchange(gpuids[dev],gpuids[dev+1]);
                cudaSetDevice(gpuids[dev]);
                cudaEventCreateWithFlags(&exchange_event[2*dev],cudaEventDisableTiming);
                cudaSetDevice(gpuids[dev+1]);
                cudaEventCreateWithFlags(&exchange_event[2*dev+1],cudaEventDisableTiming);
            }
        }
        
        
        
        // Lets try to make the host memory pinned:
        // We laredy queried the GPU and assuemd they are the same, thus should have the same attributes.
        onError.add([exchange_event, nExchanges, peer_access]{
            for (int e = 0; e < nExchanges; e++) if (exchange_event[e]) cudaEventDestroy(exchange_event[e]);
            free(exchange_event); free(peer_access);
        });
        int isHostRegisterSupported = 0;
#if CUDART_VERSION >= 9020
        cudaDeviceGetAttribute(&isHostRegisterSupported,cudaDevAttrHostRegisterSupported,gpuids[0]);
#endif
        // splits>2 is completely empirical observation
        // Only what this call registers is unregistered, on error or at the end.
        bool img_registered=false, dst_registered=false;
        if (isHostRegisterSupported & splits>2){
            img_registered=tigre::hostRegister((void*)img ,(size_t)image_size[2]*image_size[1]*image_size[0]*sizeof(float));
            dst_registered=tigre::hostRegister(dst ,(size_t)image_size[2]*image_size[1]*image_size[0]*sizeof(float));
        }
        if (img_registered) onError.add([img]{ cudaHostUnregister((void*)img); });
        if (dst_registered) onError.add([dst]{ cudaHostUnregister(dst); });
        cudaCheckErrors("Error pinning memory");

        
        
                // Create streams
        int nStream_device=2;
        int nStreams=deviceCount*nStream_device;
        cudaStream_t* stream=(cudaStream_t*)calloc(nStreams,sizeof(cudaStream_t));
        onError.add([stream, nStreams]{ for (int s = 0; s < nStreams; s++) if (stream[s]) cudaStreamDestroy(stream[s]); free(stream); });
        
        for (dev = 0; dev < deviceCount; dev++){
            cudaSetDevice(gpuids[dev]);
            for (int i = 0; i < nStream_device; ++i){
                cudaStreamCreate(&stream[i+dev*nStream_device]);
            }
        }
        cudaCheckErrors("Stream creation fail");

        
        // For the reduction

        double totalsum_prev;
        double totalsum;
        double sum_curr_spl;
        double * sumnorm2;
        cudaMallocHost((void**)&sumnorm2,deviceCount*sizeof(double));
        onError.add([sumnorm2]{ cudaFreeHost(sumnorm2); });
        
        unsigned int curr_slices;
        unsigned long long curr_pixels;
        size_t linear_idx_start;
        unsigned long long* offset_device=(unsigned long long*)malloc(deviceCount*sizeof(unsigned long long));
        unsigned long long* offset_host  =(unsigned long long*)malloc(deviceCount*sizeof(unsigned long long));
        unsigned long long* bytes_device =(unsigned long long*)malloc(deviceCount*sizeof(unsigned long long));
        // Halo slices below and above each piece: buffer_length, or fewer where the piece is closer than that to the
        // image's first or last slice, as in tv_proximal.cu. A piece's interior always starts at buffer_pixels on the
        // device; the halo_lo[dev] slices below it and halo_hi[dev] above it hold the image. Before, every piece but
        // the first and the last took buffer_length slices on each side, and next to a piece thinner than that the
        // copies read past the start or the end of the caller's arrays (#899).
        unsigned int* halo_lo=(unsigned int*)malloc(deviceCount*sizeof(unsigned int));
        unsigned int* halo_hi=(unsigned int*)malloc(deviceCount*sizeof(unsigned int));
        onError.add([offset_device, offset_host, bytes_device, halo_lo, halo_hi]{ free(offset_device); free(offset_host); free(bytes_device); free(halo_lo); free(halo_hi); });
        const size_t slice_pixels=(size_t)image_size[0]*image_size[1];
        for(unsigned int i=0;i<maxIter;i+=(buffer_length-1)){
            if(splits>1){
                totalsum_prev=0;
            }
            for(unsigned int sp=0;sp<splits;sp++){
                
                // For each iteration we need to compute all the image. The ordering of these loops
                // need to be like this due to the bounding layers between splits. If more than 1 split is needed
                // for each GPU then there is no other way that taking the entire memory out of GPU and putting it back.
                // If the memory can be shared between GPUs fully without extra splits, then there is an easy way of synchronizing the memory
                
                // Copy image to memory
                for (dev = 0; dev < deviceCount; dev++){
                    curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                    curr_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                    linear_idx_start=(size_t)image_size[0]*image_size[1]*slices_per_split*(sp*deviceCount+dev);
                    
                    // lets compute where we start copyes and how much. This avoids 3 calls to Memcpy
                    size_t start_slice=(size_t)slices_per_split*(sp*deviceCount+dev);
                    halo_lo[dev]=(unsigned int)min((size_t)buffer_length, start_slice);
                    halo_hi[dev]=(unsigned int)min((size_t)buffer_length, (size_t)image_size[2]-start_slice-curr_slices);
                    offset_device[dev]=(buffer_length-halo_lo[dev])*slice_pixels;
                    offset_host[dev]=linear_idx_start-halo_lo[dev]*slice_pixels;
                    bytes_device[dev]=curr_pixels+(halo_lo[dev]+halo_hi[dev])*slice_pixels;
                }

                if(i==0){
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        
                        cudaMemcpyAsync(d_image[dev]+offset_device[dev], img+offset_host[dev]  , bytes_device[dev]*sizeof(float), cudaMemcpyHostToDevice,stream[dev*nStream_device+1]);
                        for (int k = 0; k < nExtra; k++)
                            cudaMemcpyAsync(d_extra[dev*nExtra+k]+offset_device[dev], extra[k]+offset_host[dev], bytes_device[dev]*sizeof(float), cudaMemcpyHostToDevice,stream[dev*nStream_device+1]);
                        
                        
                    }
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        cudaDeviceSynchronize();
                    }
                }
                // if we need to split and its not the first iteration, then we need to copy from Host memory the previosu result.
                if (splits>1 & i>0){
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        cudaMemcpyAsync(d_image[dev]+offset_device[dev], dst+offset_host[dev]  , bytes_device[dev]*sizeof(float), cudaMemcpyHostToDevice,stream[dev*nStream_device+1]);
                        for (int k = 0; k < nExtra; k++)  // each piece has its own part of the extra inputs
                            cudaMemcpyAsync(d_extra[dev*nExtra+k]+offset_device[dev], extra[k]+offset_host[dev], bytes_device[dev]*sizeof(float), cudaMemcpyHostToDevice,stream[dev*nStream_device+1]);
                        
                        
                    }
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        cudaDeviceSynchronize();
                    }
                }
                cudaCheckErrors("Memcpy failure on multi split");
                
                for(unsigned int ib=0;  (ib<(buffer_length-1)) && ((i+ib)<maxIter);  ib++){
                    
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        // Compute the gradient of the TV norm
                        
                        // The step direction for this piece (the caller's functional). The image's slices in the buffer
                        // are [zlo,zhi): the halo slots that would lie before the image's first slice or after its last
                        // are outside it (see halo_lo, halo_hi).
                        TVPiece pc;
                        pc.image=d_image[dev];
                        pc.extra=d_extra+dev*nExtra;
                        pc.direction=d_dimgTV[dev];
                        pc.depth=(long)(curr_slices+buffer_length*2-1);
                        pc.zlo=(long)(buffer_length-halo_lo[dev]);
                        pc.zhi=(long)(buffer_length+curr_slices+halo_hi[dev]);
                        if (pc.zhi>pc.depth) pc.zhi=pc.depth;
                        pc.rows=image_size[1];
                        pc.cols=image_size[0];
                        pc.interior_offset=buffer_pixels;
                        pc.interior_pixels=(size_t)curr_slices*image_size[0]*image_size[1];
                        pc.stream=stream[dev*nStream_device];
                        step(pc, params);
                        
                    }
                    
                    
                    
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        // no need to copy the 2 aux slices here
                        cudaStreamSynchronize(stream[dev*nStream_device]);
                        cudaMemcpyAsync(d_norm2[dev], d_dimgTV[dev]+buffer_pixels, (size_t)image_size[0]*image_size[1]*curr_slices*sizeof(float), cudaMemcpyDeviceToDevice,stream[dev*nStream_device+1]);
                    }
                    
                    
                    // Compute the L2 norm of the gradient. For that, reduction is used.
                    //REDUCE
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                        
                        size_t dimblockRed = MAXTHREADS;
                        size_t dimgridRed = (total_pixels + MAXTHREADS - 1) / MAXTHREADS;
                        
                        cudaStreamSynchronize(stream[dev*nStream_device+1]);
                        reduceNorm2 <<<dimgridRed, dimblockRed, MAXTHREADS*sizeof(float),stream[dev*nStream_device]>>>(d_norm2[dev], d_norm2aux[dev], total_pixels);
                        
                    }
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                        size_t dimblockRed = MAXTHREADS;
                        size_t dimgridRed = (total_pixels + MAXTHREADS - 1) / MAXTHREADS;

                        if (dimgridRed > 1) {
                            // d_norm2 is free here (reduceNorm2 has read it) and holds more than 1024 floats: room for the double
                            reduceSum <<<1, dimblockRed, MAXTHREADS*sizeof(double),stream[dev*nStream_device] >>>(d_norm2aux[dev], (double*)d_norm2[dev], dimgridRed);
                            cudaStreamSynchronize(stream[dev*nStream_device]);
                            cudaMemcpyAsync(&sumnorm2[dev], d_norm2[dev], sizeof(double), cudaMemcpyDeviceToHost,stream[dev*nStream_device+1]);
                        }
                        else {
                            cudaStreamSynchronize(stream[dev*nStream_device]);
                            float onesum;
                            cudaMemcpy(&onesum, d_norm2aux[dev], sizeof(float), cudaMemcpyDeviceToHost);
                            sumnorm2[dev]=onesum;
                        }
                    }
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        cudaDeviceSynchronize();
                     }
                    cudaCheckErrors("Reduction error");
                    
                    
                    // Accumulate the norm accross devices
                    sum_curr_spl=0;
                    // this is CPU code
                    for (dev = 0; dev < deviceCount; dev++){
                        sum_curr_spl+=sumnorm2[dev];
                    }
                    sum_curr_spl+=0.0000001f; // avoid division by zero
                    
                    // If we have more than one splits, lets use the result from prior calls
                    if(i>0 && splits>1){
                        // this is already stored:
                        //totalsum=totalsum_prev; 
                    }else{
                        totalsum=sum_curr_spl;
                    }
                    
                    
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                        //NORMALIZE
                        //in a Tesla, maximum blocks =15 SM * 4 blocks/SM
                        divideArrayScalar  <<<60,MAXTHREADS,0,stream[dev*nStream_device]>>>(d_dimgTV[dev]+buffer_pixels,(float)sqrt(totalsum),total_pixels);
                        //MULTIPLY HYPERPARAMETER
                        multiplyArrayScalar<<<60,MAXTHREADS,0,stream[dev*nStream_device]>>>(d_dimgTV[dev]+buffer_pixels,alpha,   total_pixels);
                    }
                     for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        cudaDeviceSynchronize();
                     }
                    cudaCheckErrors("Scalar operations error");
                    
                    //SUBSTRACT GRADIENT
                    //////////////////////////////////////////////
                    for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                        
                        substractArrays<<<60,MAXTHREADS,0,stream[dev*nStream_device]>>>(d_image[dev]+buffer_pixels,d_dimgTV[dev]+buffer_pixels, total_pixels);
                    }
                }

                // Synchronize mathematics, make sure bounding pixels are correct
                 for (dev = 0; dev < deviceCount; dev++){
                        cudaSetDevice(gpuids[dev]);
                        cudaDeviceSynchronize();
                     }
                
                if(splits==1){
                    // Each device moves its last slices on stream 1 and its first slices on stream 0. Queue all downloads,
                    // then the uploads, each waiting for its own download; the synchronization below waits for all of them.
                    for(dev=0; dev<deviceCount-1;dev++){
                        if (peer_access[dev]) continue;
                        int to_next=2*dev, to_prev=2*dev+1;
                        cudaSetDevice(gpuids[dev]);
                        cudaMemcpyAsync(buffer+to_next*buffer_pixels, d_image[dev]+(size_t)slices_per_split*(size_t)image_size[0]*image_size[1], buffer_pixels*sizeof(float), cudaMemcpyDeviceToHost,stream[dev*nStream_device+1]);
                        cudaEventRecord(exchange_event[to_next],stream[dev*nStream_device+1]);
                        cudaSetDevice(gpuids[dev+1]);
                        cudaMemcpyAsync(buffer+to_prev*buffer_pixels, d_image[dev+1]+buffer_pixels, buffer_pixels*sizeof(float), cudaMemcpyDeviceToHost,stream[(dev+1)*nStream_device]);
                        cudaEventRecord(exchange_event[to_prev],stream[(dev+1)*nStream_device]);
                    }
                    for(dev=0; dev<deviceCount-1;dev++){
                        int to_next=2*dev, to_prev=2*dev+1;
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                        if (peer_access[dev]){
                            cudaSetDevice(gpuids[dev]);
                            cudaMemcpyPeerAsync(d_image[dev+1], gpuids[dev+1], d_image[dev]+(size_t)slices_per_split*(size_t)image_size[0]*image_size[1], gpuids[dev], buffer_pixels*sizeof(float), stream[dev*nStream_device+1]);
                            cudaSetDevice(gpuids[dev+1]);
                            cudaMemcpyPeerAsync(d_image[dev]+total_pixels+buffer_pixels, gpuids[dev], d_image[dev+1]+buffer_pixels, gpuids[dev+1], buffer_pixels*sizeof(float), stream[(dev+1)*nStream_device]);
                            continue;
                        }
                        cudaSetDevice(gpuids[dev+1]);
                        cudaStreamWaitEvent(stream[(dev+1)*nStream_device],exchange_event[to_next],0);
                        cudaMemcpyAsync(d_image[dev+1],buffer+to_next*buffer_pixels, buffer_pixels*sizeof(float), cudaMemcpyHostToDevice,stream[(dev+1)*nStream_device]);
                        cudaSetDevice(gpuids[dev]);
                        cudaStreamWaitEvent(stream[dev*nStream_device+1],exchange_event[to_prev],0);
                        cudaMemcpyAsync(d_image[dev]+total_pixels+buffer_pixels,buffer+to_prev*buffer_pixels, buffer_pixels*sizeof(float), cudaMemcpyHostToDevice,stream[dev*nStream_device+1]);
                    }
                }else{
                    
                    // We need to take it out :(
                    for(dev=0; dev<deviceCount;dev++){
                        cudaSetDevice(gpuids[dev]);
                        
                        curr_slices=((sp*deviceCount+dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*(sp*deviceCount+dev);
                        linear_idx_start=(size_t)image_size[0]*image_size[1]*slices_per_split*(sp*deviceCount+dev);
                        total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                        cudaMemcpyAsync(&dst[linear_idx_start], d_image[dev]+buffer_pixels,total_pixels*sizeof(float), cudaMemcpyDeviceToHost,stream[dev*nStream_device+1]);
                    }
                }
                
                for (dev = 0; dev < deviceCount; dev++){
                    cudaSetDevice(gpuids[dev]);
                    cudaDeviceSynchronize();
                }
                cudaCheckErrors("Memory gather error");

                totalsum_prev+=sum_curr_spl;
            }
            totalsum=totalsum_prev;
        }
        // If there has not been splits, we still have data in memory
        if(splits==1){
            for(dev=0; dev<deviceCount;dev++){
                cudaSetDevice(gpuids[dev]);
                
                curr_slices=((dev+1)*slices_per_split<image_size[2])?  slices_per_split:  image_size[2]-slices_per_split*dev;
                total_pixels=curr_slices*(size_t)image_size[0]*image_size[1];
                cudaMemcpy(dst+slices_per_split*(size_t)image_size[0]*image_size[1]*dev, d_image[dev]+buffer_pixels,total_pixels*sizeof(float), cudaMemcpyDeviceToHost);
            }
        }
        cudaCheckErrors("Copy result back");
        onError.dismiss();  // from here on the function releases everything itself
        
        for(dev=0; dev<deviceCount;dev++){
            cudaSetDevice(gpuids[dev]);
            cudaFree(d_image[dev]);
            cudaFree(d_norm2aux[dev]);
            cudaFree(d_dimgTV[dev]);
            cudaFree(d_norm2[dev]);
            for (int k = 0; k < nExtra; k++) cudaFree(d_extra[dev*nExtra+k]);
        }
        free(d_image); free(d_dimgTV); free(d_norm2aux); free(d_norm2); free(d_extra);
        if (splits==1 && deviceCount>1){
            cudaFreeHost(buffer);
            for (int e = 0; e < nExchanges; e++){
                cudaEventDestroy(exchange_event[e]);
            }
        }
        free(exchange_event);
        free(peer_access);
        free(offset_device); free(offset_host); free(bytes_device); free(halo_lo); free(halo_hi);
        cudaFreeHost(sumnorm2);  // these were freed only on error: a pinned allocation was lost on every call
        
        if (img_registered) cudaHostUnregister((void*)img);
        if (dst_registered) cudaHostUnregister(dst);
        for (int i = 0; i < nStreams; ++i)
           cudaStreamDestroy(stream[i]) ;
        free(stream);
        
        for (dev = 0; dev < deviceCount; dev++){
            cudaSetDevice(gpuids[dev]);
            cudaDeviceSynchronize();
        }
        cudaCheckErrors("Memory free");
        // Do NOT cudaDeviceReset() here: it destroys the PRIMARY CUDA
        // CONTEXT of the whole host process, not just this function's
        // resources - every allocation, module and stream the caller holds
        // through CuPy, PyTorch (see the d25 bindings) or any other CUDA
        // library dies with it. TIGRE's own subsequent kernels survive only
        // because the runtime silently re-creates the context, so the
        // symptom appears in the NEXT library to touch the GPU (e.g.
        // cudaErrorInvalidValue / CUDA_ERROR_INVALID_HANDLE inside CuPy
        // deallocations) rather than in TIGRE itself. All buffers are
        // already freed explicitly above.
        // cudaDeviceReset();
    }
        
// minTV: the step direction is the gradient of the TV norm.
static void tvStepDirection(const TVPiece& pc, const void*){
    dim3 block(10, 10, 10);
    dim3 grid((pc.cols+block.x-1)/block.x, (pc.rows+block.y-1)/block.y, (pc.depth+block.z-1)/block.z);
    gradientTV<<<grid, block, 0, pc.stream>>>(pc.image, pc.direction, pc.depth, pc.zlo, pc.zhi, pc.rows, pc.cols);
}

void pocs_tv(float* img,float* dst,float alpha,const long* image_size, int maxIter, const GpuIds& gpuids){
    tv_gradient_descent(img, NULL, 0, tvStepDirection, NULL, dst, alpha, image_size, maxIter, gpuids, "Total variation minimization (minTV)");
}

void checkFreeMemory(const GpuIds& gpuids,size_t *mem_GPU_global){
        size_t memfree;
        size_t memtotal;
        int deviceCount = gpuids.GetLength();
        for (int dev = 0; dev < deviceCount; dev++){
            cudaSetDevice(gpuids[dev]);
            cudaMemGetInfo(&memfree,&memtotal);
            if(dev==0) *mem_GPU_global=memfree;
            if(memfree<memtotal/2){
                mexWarnMsgIdAndTxt("GD_TV:GPU","One (or more) of your GPUs is being heavily used by another program (less than half of its memory is free). TIGRE will try to run anyway, but it may need to split the problem into smaller pieces (slower) or run out of GPU memory.\n");
            }
            cudaCheckErrors("Check mem error");
            
            *mem_GPU_global=(memfree<*mem_GPU_global)?memfree:*mem_GPU_global;
        }
        *mem_GPU_global=(size_t)((double)*mem_GPU_global*0.95);
        
        //*mem_GPU_global= insert your known number here, in bytes.
}
