/*-------------------------------------------------------------------------
 *
 * SYCL function for backrpojection  for parallel beam
 *
 *
 * CODE by  Ander Biguri
 *          Optimized and modified by RB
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


#define  PI_2 1.57079632679489661923
#include <algorithm>
#include <vector>
#include <sycl/sycl.hpp>
#include "voxel_backprojection.hpp"
#include "voxel_backprojection_parallel.hpp"
#include "TIGRE_common.hpp"
#include "tigre_sycl.hpp"
#include "tigre_release_on_error_sycl.hpp"
#include "page_locking_sycl.hpp"
#include <math.h>

#define MAXTREADS 1024
    /*GEOMETRY DEFINITION
     *
     *                Detector plane, behind
     *            |-----------------------------|
     *            |                             |
     *            |                             |
     *            |                             |
     *            |                             |
     *            |      +--------+             |
     *            |     /        /|             |
     *   A Z      |    /        / |*D           |
     *   |        |   +--------+  |             |
     *   |        |   |        |  |             |
     *   |        |   |     *O |  +             |
     *   *--->y   |   |        | /              |
     *  /         |   |        |/               |
     * V X        |   +--------+                |
     *            |-----------------------------|
     *
     *           *S
     *
     *
     *
     *
     *
     **/

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// RB, 10/31/2016: Add constant memory arrays to store parameters for all projections to be analyzed during a single kernel call
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// The optimal values of two constants obtained by RB on NVIDIA Quadro K2200 (4 GB RAM, 640 CUDA cores) for 512^3 volume and 512^3 projections (512 proj, each 512 x 512) were:
// PROJ_PER_KERNEL = 32 or 16 (very similar times)
// VOXELS_PER_THREAD = 8
// Speedup of the entire FDK backprojection (not only kernel run, also memcpy etc.) was nearly 4x relative to the original (single projection, single voxel per thread) code.
// (e.g. 16.2 s vs. ~62 s).

const int PROJ_PER_KERNEL = 32;  // Number of 2D projections to be analyzed by a single thread. This can be tweaked to see what works best. 32 was the optimal value in the paper by Zinsser and Keck.
const int VOXELS_PER_THREAD = 8;  // Number of voxels to be computed by s single thread. Can be tweaked to see what works best. 4 was the optimal value in the paper by Zinsser and Keck.

// We have PROJ_PER_KERNEL projections and we need 6 parameters for each projection:
//   deltaX, deltaY, deltaZ, xyzOrigin, offOrig, offDetec
// So we need to keep PROJ_PER_KERNEL*6 values in our deltas array FOR EACH CALL to our main kernel
// (they will be updated in the main loop before each kernel call).


// We also need a corresponding array on the host side to be filled before each kernel call, then copied to the device (array in constant memory above)
// Point3D projParamsArrayHostParallel[6*PROJ_PER_KERNEL];   // Host means it is host memory

// Now we also need to store sinAlpha and cosAlpha for each projection (two floats per projection)

// float projSinCosArrayHostParallel[3*PROJ_PER_KERNEL];

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// END RB, 10/31/2016: Add constant memory arrays to store parameters for all projections to be analyzed during a single kernel call
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////



//______________________________________________________________________________
//
//      Function:       kernelPixelBackprojectionFDK
//
//      Description:    Main FDK backprojection kernel
//______________________________________________________________________________

static inline void kernelPixelBackprojection_parallel(const Geometry& geo, float* image,const int currProjSetNumber, const int totalNoOfProjections,const float* tex,
        const Point3D* projParamsArrayDevParallel, const float* projSinCosArrayDevParallel, sycl::id<3> id)
{
    
    // Old kernel call signature:
    // kernelPixelBackprojectionFDK<<<grid,block>>>(geo,dimage,i,deltaX,deltaY,deltaZ,xyzOrigin,offOrig,offDetec,sinalpha,cosalpha);
    // We just read in most of the params from the constant memory instead of getting them from the param list.
    // This is because we now have MANY params, since single kernel processes more than one projection!
    /* __global__ void kernelPixelBackprojectionFDK(const Geometry geo,
     * float* image,
     * const int indAlpha,
     * const Point3D deltaX ,
     * const Point3D deltaY,
     * const Point3D deltaZ,
     * const Point3D xyzOrigin,
     * const Point3D xyzOffset,
     * const Point3D uv0Offset,
     * const float sinalpha,
     * const float cosalpha){
     */
    unsigned long long indY = id[1];
    unsigned long long indX = id[2];
    // unsigned long startIndZ = blockIdx.z * blockDim.z + threadIdx.z;  // This is only STARTING z index of the column of voxels that the thread will handle
    unsigned long long startIndZ = id[0] * VOXELS_PER_THREAD;  // This is only STARTING z index of the column of voxels that the thread will handle
    //Make sure we don't go out of bounds
    if (indX>=geo.nVoxelX || indY>=geo.nVoxelY || startIndZ>=geo.nVoxelZ)
        return;
    
    // We'll keep a local auxiliary array of values of a column of voxels that this thread will update
    float voxelColumn[VOXELS_PER_THREAD];
    
    // First we need to copy the curent 3D volume values from the column to our auxiliary array so that we can then
    // work on them (update them by computing values from multiple projections) locally - avoiding main memory reads/writes
    
    unsigned long colIdx;
    
    for(colIdx=0; colIdx<VOXELS_PER_THREAD; colIdx++)
    {
        unsigned long long indZ = startIndZ + colIdx;
        // If we are out of bounds, break the loop. The voxelColumn array will be updated partially, but it is OK, because we won't
        // be trying to copy the out of bounds values back to the 3D volume anyway (bounds checks will be done in the final loop where the updated values go back to the main volume)
        if(indZ>=geo.nVoxelZ)
            break;   // break the loop.
        
        unsigned long long idx =indZ*(unsigned long long)geo.nVoxelX*(unsigned long long)geo.nVoxelY+indY*(unsigned long long)geo.nVoxelX + indX;
        voxelColumn[colIdx] = image[idx];   // Read the current volume value that we'll update by computing values from MULTIPLE projections (not just one)
        // We'll be updating the local (register) variable, avoiding reads/writes from the slow main memory.
    }  // END copy 3D volume voxels to local array
    
    // Now iterate through projections
    for(unsigned long projNumber=0; projNumber<PROJ_PER_KERNEL; projNumber++)
    {
        // Get the current parameters from parameter arrays in constant memory.
        unsigned long indAlpha = currProjSetNumber*PROJ_PER_KERNEL+projNumber;  // This is the ABSOLUTE projection number in the projection array
        
        // Our currImageVal will be updated by hovewer many projections we had left in the "remainder" - that's OK.
        if(indAlpha>=totalNoOfProjections)
            break;
        
        Point3D deltaX = projParamsArrayDevParallel[6*projNumber];  // 6*projNumber because we have 6 Point3D values per projection
        Point3D deltaY = projParamsArrayDevParallel[6*projNumber+1];
        Point3D deltaZ = projParamsArrayDevParallel[6*projNumber+2];
        Point3D xyzOrigin = projParamsArrayDevParallel[6*projNumber+3];
        Point3D S = projParamsArrayDevParallel[6*projNumber+5];
        
        float DSD = projSinCosArrayDevParallel[3*projNumber];     // 2*projNumber because we have 2 float (sin or cos angle) values per projection
        float DSO = projSinCosArrayDevParallel[3*projNumber+1];
        
        // Geometric trasnformations:
        //Source, scaled XYZ coordinates
        
        // Now iterate through Z in our voxel column FOR A GIVEN PROJECTION
        for(colIdx=0; colIdx<VOXELS_PER_THREAD; colIdx++)
        {
            unsigned long long indZ = startIndZ + colIdx;
            
            // If we are out of bounds, break the loop. The voxelColumn array will be updated partially, but it is OK, because we won't
            // be trying to copy the out of bounds values anyway (bounds checks will be done in the final loop where the values go to the main volume)
            if(indZ>=geo.nVoxelZ)
                break;   // break the loop.
            
            // "XYZ" in the scaled coordinate system of the current point. The image is rotated with the projection angles.
            Point3D P;
            S.x=DSO;
            P.x=(xyzOrigin.x+indX*deltaX.x+indY*deltaY.x+indZ*deltaZ.x);
            P.y=(xyzOrigin.y+indX*deltaX.y+indY*deltaY.y+indZ*deltaZ.y);  // COR is in the voxel grid (computeDeltasCubeParallel)
            P.z=(xyzOrigin.z+indX*deltaX.z+indY*deltaY.z+indZ*deltaZ.z);
            S.y=P.y;S.z=P.z;
            
            // This is the vector defining the line from the source to the Voxel
            float vectX,vectY,vectZ;
            vectX=(P.x -S.x);
            vectY=(P.y -S.y);
            vectZ=(P.z -S.z);
            
            // Get the coordinates in the detector UV where the mid point of the voxel is projected.
            float t=(DSO-DSD /*-DOD*/ - S.x)/vectX;
            float y,z;
            y=vectY*t+S.y;
            z=vectZ*t+S.z;
            float u,v;
            u=y+geo.nDetecU/2.0f-0.5f;
            v=z+geo.nDetecV/2.0f-0.5f;
            
            
            
            // Get Value in the computed (U,V) and multiply by the corresponding weight.
            // indAlpha is the ABSOLUTE number of projection in the projection array (NOT the current number of projection set!)
#if IS_FOR_MATLAB_TIGRE
            voxelColumn[colIdx]+=tigreFetchLinear3D(tex, geo.nDetecV, geo.nDetecU, totalNoOfProjections, v+0.5f, u+0.5f ,indAlpha+0.5f);
#else
            voxelColumn[colIdx]+=tigreFetchLinear3D(tex, geo.nDetecU, geo.nDetecV, totalNoOfProjections, u+0.5f, v+0.5f ,indAlpha+0.5f);
#endif
            
        }  // END iterating through column of voxels
        
    }  // END iterating through multiple projections
    
    // And finally copy the updated local voxelColumn array back to our 3D volume (main memory)
    for(colIdx=0; colIdx<VOXELS_PER_THREAD; colIdx++)
    {
        unsigned long long indZ = startIndZ + colIdx;
        // If we are out of bounds, break the loop. The voxelColumn array will be updated partially, but it is OK, because we won't
        // be trying to copy the out of bounds values back to the 3D volume anyway (bounds checks will be done in the final loop where the values go to the main volume)
        if(indZ>=geo.nVoxelZ)
            break;   // break the loop.
        
        unsigned long long idx =indZ*(unsigned long long)geo.nVoxelX*(unsigned long long)geo.nVoxelY+indY*(unsigned long long)geo.nVoxelX + indX;
        image[idx] = voxelColumn[colIdx];   // Read the current volume value that we'll update by computing values from MULTIPLE projections (not just one)
        // We'll be updating the local (register) variable, avoiding reads/writes from the slow main memory.
        // According to references (Papenhausen), doing = is better than +=, since += requires main memory read followed by a write.
        // We did all the reads into the local array at the BEGINNING of this kernel. According to Papenhausen, this type of read-write split is
        // better for avoiding memory congestion.
    }  // END copy updated voxels from local array to our 3D volume
    
}  // END kernelPixelBackprojectionFDK


int voxel_backprojection_parallel(float  *  projections, Geometry geo, float* result,float const * const alphas, int nalpha, const GpuIds& gpuids, bool gpuData, bool matched)
{
    // GPU arrays (#857): the pointers would be CUDA device memory, which a SYCL device
    // cannot read. tigre.Ax and tigre.Atb pass such arrays through the host instead.
    if (gpuData) {
        mexErrMsgIdAndTxt("Atb:Voxel_backprojection_parallel:GPUdata","GPU arrays (PyTorch CUDA tensors, CuPy arrays) are not supported by the SYCL build: pass host (NumPy) arrays.\n");
    }
    // Prepare for MultiGPU
    int deviceCount = gpuids.GetLength();
    if (deviceCount == 0) {
        mexErrMsgIdAndTxt("Atb:Voxel_backprojection_parallel:GPUselect","There are no available SYCL device(s)\n");
    }
    if (!gpuids.AreEqualDevices()) {
        mexWarnMsgIdAndTxt("Atb:Voxel_backprojection_parallel:GPUselect","Detected one (or more) different GPUs.\n This code is not smart enough to separate the memory GPU wise if they have different computational times or memory limits.\n First GPU parameters used. If the code errors you might need to change the way GPU selection is performed.");
    }
    int dev;
    // If an error raises (Python build) before the end of this function, onError
    // releases what it holds; see tigre_release_on_error_sycl.hpp.
    tigre::ReleaseOnError onError;
    try {
        // Same image/projection split rule as the CUDA code
        unsigned int split_image;
        unsigned int split_projections;
        bool one_upload=false;
        splitCTbackprojection(gpuids,geo,nalpha,&split_image,&split_projections,&one_upload);

        size_t num_pixels_proj = (size_t)geo.nDetecU*(size_t)geo.nDetecV;
        size_t mem_GPU_global;
        checkFreeMemory(gpuids, &mem_GPU_global);
        std::vector<int> devs(deviceCount);
        for (dev = 0; dev < deviceCount; dev++) devs[dev] = gpuids[dev];

        // Allocate the image slab and the projection/parameter buffers on every device. If that
        // fails although the estimate above fits, split the projections or the image in more
        // pieces and try again, down to one slice and one projection, as the CUDA code does.
        size_t max_alloc=tigreSyclMaxAlloc(gpuids[0]);
        for (dev = 1; dev < deviceCount; dev++)
            max_alloc=std::min(max_alloc, tigreSyclMaxAlloc(gpuids[dev]));
        Geometry* geoArray;
        unsigned int proj_split_size, params_size;
        size_t num_voxels_img;
        std::vector<float*> dimage(deviceCount), dprojection(deviceCount), dSinCos(deviceCount);
        std::vector<Point3D*> dParams(deviceCount);
        std::vector<std::vector<Point3D> > projParamsArrayHost;
        std::vector<std::vector<float> > projSinCosArrayHost;
        while (true) {
            geoArray = (Geometry*)malloc((size_t)split_image*deviceCount*sizeof(Geometry));
            createGeoArray(split_image*deviceCount,geo,geoArray,nalpha);
            num_voxels_img = (size_t)geoArray[0].nVoxelX*(size_t)geoArray[0].nVoxelY*(size_t)geoArray[0].nVoxelZ;
            // The projections of a split are all copied to the device at once: make the
            // splits small enough to fit next to the image slab and within max_alloc.
            size_t mem_slab=num_voxels_img*sizeof(float);
            if (mem_slab > max_alloc) {
                const unsigned int piece = geoArray[0].nVoxelZ;
                freeGeoArray(split_image*deviceCount, geoArray);
                if (piece<=1 || (unsigned long long)split_image*deviceCount>=(unsigned long long)geo.nVoxelZ)
                    tigreNotEnoughGpuMemory("Atb:voxel_backprojection_parallel:GPUmemory","Backprojection (parallel beam)",((size_t)geo.nVoxelX*geo.nVoxelY+num_pixels_proj)*sizeof(float),tigreSyclFreeMemory(gpuids[0]));
                while ((unsigned long long)split_image*deviceCount<(unsigned long long)geo.nVoxelZ &&
                       (geo.nVoxelZ+split_image*deviceCount-1)/(split_image*deviceCount)>=piece)
                    split_image++;
                continue;
            }
            size_t mem_avail=(mem_GPU_global>mem_slab) ? (mem_GPU_global-mem_slab)/2 : 0;
            size_t max_split=std::max((size_t)PROJ_PER_KERNEL, (mem_avail/(num_pixels_proj*sizeof(float)))/PROJ_PER_KERNEL*PROJ_PER_KERNEL);
            size_t max_angles_alloc=max_alloc/(num_pixels_proj*sizeof(float));
            if (max_angles_alloc==0)
                tigreNotEnoughGpuMemory("Atb:voxel_backprojection_parallel:GPUmemory","Backprojection (parallel beam)",num_pixels_proj*sizeof(float),tigreSyclFreeMemory(gpuids[0]));
            if (max_split>max_angles_alloc) max_split=max_angles_alloc;
            unsigned int split_projections_try=std::max(split_projections, (unsigned int)((nalpha+max_split-1)/max_split));
            proj_split_size=(nalpha+split_projections_try-1)/split_projections_try;
            params_size=((proj_split_size+PROJ_PER_KERNEL-1)/PROJ_PER_KERNEL)*PROJ_PER_KERNEL;
            const size_t bytes[4] = {
                num_voxels_img*sizeof(float),
                (size_t)proj_split_size*num_pixels_proj*sizeof(float),
                (size_t)6*params_size*sizeof(Point3D),
                (size_t)3*params_size*sizeof(float)
            };
            const bool within_max_alloc =
                bytes[0] <= max_alloc && bytes[1] <= max_alloc &&
                bytes[2] <= max_alloc && bytes[3] <= max_alloc;
            std::vector<void*> ptrs((size_t)deviceCount*4);
            if (within_max_alloc && tigre::tryMallocBuffers(devs.data(), deviceCount, 4, bytes, ptrs.data())) {
                split_projections=split_projections_try;
                for (dev = 0; dev < deviceCount; dev++) {
                    dimage[dev] = (float*)ptrs[(size_t)dev*4+0];
                    dprojection[dev] = (float*)ptrs[(size_t)dev*4+1];
                    dParams[dev] = (Point3D*)ptrs[(size_t)dev*4+2];
                    dSinCos[dev] = (float*)ptrs[(size_t)dev*4+3];
                }
                projParamsArrayHost.assign(deviceCount, std::vector<Point3D>((size_t)6*params_size));
                projSinCosArrayHost.assign(deviceCount, std::vector<float>((size_t)3*params_size));
                break;
            }
            const unsigned int piece = geoArray[0].nVoxelZ;
            freeGeoArray(split_image*deviceCount, geoArray);
            if (proj_split_size>1) {
                split_projections=split_projections_try+1;
                continue;
            }
            if (piece<=1 || (unsigned long long)split_image*deviceCount>=(unsigned long long)geo.nVoxelZ)
                tigreNotEnoughGpuMemory("Atb:voxel_backprojection_parallel:GPUmemory","Backprojection (parallel beam)",((size_t)geo.nVoxelX*geo.nVoxelY+num_pixels_proj)*sizeof(float),tigreSyclFreeMemory(gpuids[0]));
            while ((unsigned long long)split_image*deviceCount<(unsigned long long)geo.nVoxelZ &&
                   (geo.nVoxelZ+split_image*deviceCount-1)/(split_image*deviceCount)>=piece)
                split_image++;
        }
        tigreSyclLogAtbSplits(split_image, split_projections);
        onError.add([geoArray, split_image, deviceCount]{ freeGeoArray(split_image*deviceCount, geoArray); });
        for (dev = 0; dev < deviceCount; dev++) {
            sycl::queue* q = &tigreSyclQueue(gpuids[dev]);
            onError.addQueue(q);
            float* image_d = dimage[dev];
            float* projection_d = dprojection[dev];
            Point3D* params_d = dParams[dev];
            float* sincos_d = dSinCos[dev];
            onError.add([image_d, projection_d, params_d, sincos_d, q]{
                sycl::free(image_d, *q); sycl::free(projection_d, *q);
                sycl::free(params_d, *q); sycl::free(sincos_d, *q);
            });
        }

        // Page-lock the projections and the result only when it is worth it (image split, or more than 2 devices)
        bool result_registered = false, projections_registered = false;
        if (tigre::worthPageLocking(tigre::hostRegisterSupported(devs.data(), deviceCount), gpuData, split_image, deviceCount)) {
            const size_t result_bytes = (size_t)geo.nVoxelX*(size_t)geo.nVoxelY*(size_t)geo.nVoxelZ*sizeof(float);
            const size_t proj_bytes = num_pixels_proj*(size_t)nalpha*sizeof(float);
            result_registered = tigre::hostRegister(result, result_bytes, devs.data(), deviceCount);
            if (result_registered) onError.add([result, devs]{ tigre::hostUnregister(result, devs.data(), (int)devs.size()); });
            projections_registered = tigre::hostRegister(projections, proj_bytes, devs.data(), deviceCount);
            if (projections_registered) onError.add([projections, devs]{ tigre::hostUnregister(projections, devs.data(), (int)devs.size()); });
        }

        for(unsigned int img_slice=0;img_slice<split_image;img_slice++){
            // Initialize the memory if its the first time.
            for (dev = 0; dev < deviceCount; dev++)
                tigreSyclQueue(gpuids[dev]).memset(dimage[dev],0,num_voxels_img*sizeof(float));

            for(unsigned int proj=0;proj<split_projections;proj++){
                unsigned int proj_start=proj*proj_split_size;
                if (proj_start>=(unsigned int)nalpha)
                    break;
                unsigned int nangles_split=std::min(proj_split_size,(unsigned int)nalpha-proj_start);
                unsigned int noOfKernelCalls = (nangles_split+PROJ_PER_KERNEL-1)/PROJ_PER_KERNEL;
                for (dev = 0; dev < deviceCount; dev++){
                    Geometry& geoSlab=geoArray[img_slice*deviceCount+dev];
                    if(geoSlab.nVoxelZ==0)
                        break;
                    sycl::queue& q = tigreSyclQueue(gpuids[dev]);
                    q.memcpy(dprojection[dev], &projections[(size_t)proj_start*num_pixels_proj], (size_t)nangles_split*num_pixels_proj*sizeof(float));
                    Point3D* projParamsArray=projParamsArrayHost[dev].data();
                    float* projSinCosArray=projSinCosArrayHost[dev].data();
                    for(unsigned int j=0; j<nangles_split; j++){
                        unsigned int currProjNumber_global=proj_start+j;
                        geoSlab.alpha=-alphas[currProjNumber_global*3];
                        geoSlab.theta=-alphas[currProjNumber_global*3+1];
                        geoSlab.psi  =-alphas[currProjNumber_global*3+2];
                        Point3D deltaX,deltaY,deltaZ,xyzOrigin, offOrig, source;
                        projSinCosArray[3*j]=geo.DSD[currProjNumber_global];  // 3*j because we have 3 float (sin or cos angle) values per projection
                        projSinCosArray[3*j+1]=geo.DSO[currProjNumber_global];
                        projSinCosArray[3*j+2]=geo.COR[currProjNumber_global];
                        computeDeltasCubeParallel(geoSlab,currProjNumber_global,&xyzOrigin,&deltaX,&deltaY,&deltaZ,&source);
                        offOrig.x=geo.offOrigX[currProjNumber_global];
                        offOrig.y=geo.offOrigY[currProjNumber_global];
                        offOrig.z=geoSlab.offOrigZ[currProjNumber_global];
                        projParamsArray[6*j]=deltaX;   // 6*j because we have 6 Point3D values per projection
                        projParamsArray[6*j+1]=deltaY;
                        projParamsArray[6*j+2]=deltaZ;
                        projParamsArray[6*j+3]=xyzOrigin;
                        projParamsArray[6*j+4]=offOrig;
                        projParamsArray[6*j+5]=source;
                    }
                    q.memcpy(dParams[dev], projParamsArray, 6*params_size*sizeof(Point3D));
                    q.memcpy(dSinCos[dev], projSinCosArray, 3*params_size*sizeof(float));

                    const Geometry geoKernel=geoSlab;
                    float* image=dimage[dev];
                    const float* tex=dprojection[dev];
                    const int totalNoOfProjections=nangles_split;
                    sycl::range<3> range((geoKernel.nVoxelZ+VOXELS_PER_THREAD-1)/VOXELS_PER_THREAD, geoKernel.nVoxelY, geoKernel.nVoxelX);
                    for (unsigned int i=0; i<noOfKernelCalls; i++){
                        const Point3D* params=dParams[dev]+6*PROJ_PER_KERNEL*i;
                        const float* sincos=dSinCos[dev]+3*PROJ_PER_KERNEL*i;
                        q.parallel_for(range, [=](sycl::id<3> id){
                            kernelPixelBackprojection_parallel(geoKernel, image, i, totalNoOfProjections, tex, params, sincos, id);
                        });
                    }
                }
                // The host parameter arrays are reused by the next split
                for (dev = 0; dev < deviceCount; dev++)
                    tigreSyclQueue(gpuids[dev]).wait_and_throw();
            }
            // "matched": scale the slabs by the voxel volume over the detector pixel area before they are copied out,
            // as voxel_backprojection2 does (and the CUDA code, which computes the factor in double)
            const float matchedScale=(float)((double)geo.dVoxelX*geo.dVoxelY*geo.dVoxelZ/((double)geo.dDetecU*geo.dDetecV));
            // Copy the slabs back
            for (dev = 0; dev < deviceCount; dev++){
                Geometry& geoSlab=geoArray[img_slice*deviceCount+dev];
                size_t num_bytes_img_curr=(size_t)geoSlab.nVoxelX*(size_t)geoSlab.nVoxelY*(size_t)geoSlab.nVoxelZ*sizeof(float);
                size_t img_linear_idx_start=(size_t)geo.nVoxelX*(size_t)geo.nVoxelY*(size_t)geoArray[0].nVoxelZ*(size_t)(img_slice*deviceCount+dev);
                if (num_bytes_img_curr) {
                    if (matched) {
                        float* image=dimage[dev];
                        const float constant=matchedScale;
                        tigreSyclQueue(gpuids[dev]).parallel_for(sycl::range<1>(num_bytes_img_curr/sizeof(float)), [=](sycl::id<1> idx){
                            image[idx]*=constant;
                        });
                    }
                    tigreSyclQueue(gpuids[dev]).memcpy(&result[img_linear_idx_start], dimage[dev], num_bytes_img_curr);
                }
            }
            for (dev = 0; dev < deviceCount; dev++)
                tigreSyclQueue(gpuids[dev]).wait_and_throw();
        }
        onError.dismiss();  // from here on the function releases everything itself
        for (dev = 0; dev < deviceCount; dev++){
            sycl::queue& q = tigreSyclQueue(gpuids[dev]);
            sycl::free(dimage[dev], q);
            sycl::free(dprojection[dev], q);
            sycl::free(dParams[dev], q);
            sycl::free(dSinCos[dev], q);
        }
        freeGeoArray(split_image*deviceCount,geoArray);
        if (result_registered) tigre::hostUnregister(result, devs.data(), deviceCount);
        if (projections_registered) tigre::hostUnregister(projections, devs.data(), deviceCount);
    } catch (const sycl::exception& e) {
        mexErrMsgIdAndTxt("Atb:Voxel_backprojection_parallel:SYCL", e.what());
    }
    return 0;
}

void computeDeltasCubeParallel(Geometry geo, int i, Point3D* xyzorigin, Point3D* deltaX, Point3D* deltaY, Point3D* deltaZ,Point3D *S)
{
    
    Point3Ddouble P, Px,Py,Pz;
    // Get coords of Img(0,0,0)
    P.x=-(geo.sVoxelX/2-geo.dVoxelX/2)+geo.offOrigX[i];
    P.y=-(geo.sVoxelY/2-geo.dVoxelY/2)+geo.offOrigY[i];
    P.z=-(geo.sVoxelZ/2-geo.dVoxelZ/2)+geo.offOrigZ[i];
    // COR moves the whole scan by COR*(-sin(alpha), cos(alpha), 0), as in the projectors, so the image moves the
    // other way. Here geo.alpha is -alpha.
    P.x-=geo.COR[i]*sin(geo.alpha);
    P.y-=geo.COR[i]*cos(geo.alpha);
    
    // Get coors from next voxel in each direction
    Px.x=P.x+geo.dVoxelX;       Py.x=P.x;                Pz.x=P.x;
    Px.y=P.y;                   Py.y=P.y+geo.dVoxelY;    Pz.y=P.y;
    Px.z=P.z;                   Py.z=P.z;                Pz.z=P.z+geo.dVoxelZ;
    
    
    
   // Rotate image around X axis (this is equivalent of rotating the source and detector) RZ RY RZ
    eulerZYZT(geo,&P);
    eulerZYZT(geo,&Px);
    eulerZYZT(geo,&Py);
    eulerZYZT(geo,&Pz);
    
    //detector offset
    P.z =P.z-geo.offDetecV[i];            P.y =P.y-geo.offDetecU[i];
    Px.z =Px.z-geo.offDetecV[i];          Px.y =Px.y-geo.offDetecU[i];
    Py.z =Py.z-geo.offDetecV[i];          Py.y =Py.y-geo.offDetecU[i];
    Pz.z =Pz.z-geo.offDetecV[i];          Pz.y =Pz.y-geo.offDetecU[i];
    
    //Detector Roll pitch Yaw
    //
    //
    // first, we need to offset everything so (0,0,0) is the center of the detector
    // Only X is required for that
    P.x=P.x+(geo.DSD[i]-geo.DSO[i]);
    Px.x=Px.x+(geo.DSD[i]-geo.DSO[i]);
    Py.x=Py.x+(geo.DSD[i]-geo.DSO[i]);
    Pz.x=Pz.x+(geo.DSD[i]-geo.DSO[i]);

    rollPitchYawT(geo,i,&P);
    rollPitchYawT(geo,i,&Px);
    rollPitchYawT(geo,i,&Py);
    rollPitchYawT(geo,i,&Pz);

    P.x=P.x-(geo.DSD[i]-geo.DSO[i]);
    Px.x=Px.x-(geo.DSD[i]-geo.DSO[i]);
    Py.x=Py.x-(geo.DSD[i]-geo.DSO[i]);
    Pz.x=Pz.x-(geo.DSD[i]-geo.DSO[i]);
    
    
    Point3Ddouble source;
    source.x=0;
    source.y=-geo.offDetecU[i];
    source.z=-geo.offDetecV[i];
    
    rollPitchYawT(geo,i,&source);
    source.x=source.x-(geo.DSD[i]-geo.DSO[i]);
            
    P.z =P.z /geo.dDetecV;                          P.y =P.y/geo.dDetecU;
    Px.z=Px.z/geo.dDetecV;                          Px.y=Px.y/geo.dDetecU;
    Py.z=Py.z/geo.dDetecV;                          Py.y=Py.y/geo.dDetecU;
    Pz.z=Pz.z/geo.dDetecV;                          Pz.y=Pz.y/geo.dDetecU;
    
    source.z=source.z/geo.dDetecV;                  source.y=source.y/geo.dDetecU;
    
    // get deltas of the changes in voxels
    deltaX->x=Px.x-P.x;   deltaX->y=Px.y-P.y;    deltaX->z=Px.z-P.z;
    deltaY->x=Py.x-P.x;   deltaY->y=Py.y-P.y;    deltaY->z=Py.z-P.z;
    deltaZ->x=Pz.x-P.x;   deltaZ->y=Pz.y-P.y;    deltaZ->z=Pz.z-P.z;
    
    
    // cast the results from the double precision calculations back to float
    *xyzorigin=P.to_float();
    *S=source.to_float();

    
}  // END computeDeltasCube
