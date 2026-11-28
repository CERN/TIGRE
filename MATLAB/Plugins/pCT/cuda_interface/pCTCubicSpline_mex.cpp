/*--------------------------------------------------------------------------
--------------------------------------------------------------------------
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

#include "mex.h"
#include "CUDA/plugins/pCT/improvedForwardProjections.hpp"
#include <cstdio>
#include <cstring>

// proj = pCTCubicSpline_mex(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo)
// posIn, posOut, dirIn, dirOut: 2*N single (x values of all protons, then y);
// Wepl: N single; eIn: single scalar; geo: struct with dDetector, sDetector,
// DSID, DSO, DSD, hull, mode ('parallel' or 'cone').

static const char* ERR_ID = "TIGRE:pCTCubicSpline:InvalidInput";

static double geoValue(const mxArray* geo, const char* name, int index, mwSize numel) {
    mxArray* field = mxGetField(geo, 0, name);
    if (field == NULL) {
        char msg[128];
        snprintf(msg, sizeof(msg), "geo.%s is missing.", name);
        mexErrMsgIdAndTxt(ERR_ID, msg);
    }
    if (!mxIsDouble(field) || mxIsComplex(field) || mxGetNumberOfElements(field) != numel) {
        char msg[128];
        snprintf(msg, sizeof(msg), "geo.%s must be a real double array with %d element(s).", name, (int)numel);
        mexErrMsgIdAndTxt(ERR_ID, msg);
    }
    return mxGetPr(field)[index];
}

static float* singleInput(const mxArray* in, const char* name, mwSize numel) {
    if (!mxIsSingle(in) || mxIsComplex(in)) {
        char msg[128];
        snprintf(msg, sizeof(msg), "%s must be real single (use single(%s)).", name, name);
        mexErrMsgIdAndTxt(ERR_ID, msg);
    }
    if (mxGetNumberOfElements(in) != numel) {
        char msg[160];
        snprintf(msg, sizeof(msg), "%s must have %llu elements (2 per proton for positions and directions, 1 for Wepl).",
                 name, (unsigned long long)numel);
        mexErrMsgIdAndTxt(ERR_ID, msg);
    }
    return (float*)mxGetData(in);
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]){

    if (nrhs != 7) {
        mexErrMsgIdAndTxt(ERR_ID, "Usage: proj = pCTCubicSpline_mex(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo)");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt(ERR_ID, "pCTCubicSpline_mex has one output.");
    }

    //Number of protons, taken from Wepl
    if (!mxIsSingle(prhs[4])) {
        mexErrMsgIdAndTxt(ERR_ID, "Wepl must be real single (use single(Wepl)).");
    }
    mwSize numOfProtons = mxGetNumberOfElements(prhs[4]);
    if (numOfProtons == 0 || numOfProtons > 1073741823) {
        mexErrMsgIdAndTxt(ERR_ID, "Wepl must have between 1 and 2^30-1 elements (one per proton).");
    }

    float* posIn  = singleInput(prhs[0], "posIn",  2*numOfProtons);
    float* posOut = singleInput(prhs[1], "posOut", 2*numOfProtons);
    float* dirIn  = singleInput(prhs[2], "dirIn",  2*numOfProtons);
    float* dirOut = singleInput(prhs[3], "dirOut", 2*numOfProtons);
    float* Wepl   = singleInput(prhs[4], "Wepl",   numOfProtons);
    float* initEnergy = singleInput(prhs[5], "eIn", 1);

    const mxArray* geo = prhs[6];
    if (!mxIsStruct(geo)) {
        mexErrMsgIdAndTxt(ERR_ID, "geo must be a struct.");
    }
    float pix[2], det[2], hull[4];
    for (int i = 0; i < 2; i++) {
        pix[i] = (float)geoValue(geo, "dDetector", i, 2);
        det[i] = (float)geoValue(geo, "sDetector", i, 2);
    }
    for (int i = 0; i < 4; i++) {
        hull[i] = (float)geoValue(geo, "hull", i, 4);
    }
    float dsd  = (float)geoValue(geo, "DSD",  0, 1);
    float dsid = (float)geoValue(geo, "DSID", 0, 1);
    float dso  = (float)geoValue(geo, "DSO",  0, 1);

    mxArray* modeField = mxGetField(geo, 0, "mode");
    if (modeField == NULL || !mxIsChar(modeField)) {
        mexErrMsgIdAndTxt(ERR_ID, "geo.mode must be 'parallel' or 'cone'.");
    }
    char* mode = mxArrayToString(modeField);
    bool coneBeam;
    if (strcmp(mode, "parallel") == 0) {
        coneBeam = false;
    } else if (strcmp(mode, "cone") == 0) {
        coneBeam = true;
    } else {
        mxFree(mode);
        mexErrMsgIdAndTxt(ERR_ID, "geo.mode must be 'parallel' or 'cone'.");
    }
    mxFree(mode);

    int sizeX = int(det[0]/pix[0]);
    int sizeY = int(det[1]/pix[1]);
    if (pix[0] <= 0 || pix[1] <= 0 || sizeX < 1 || sizeY < 1) {
        mexErrMsgIdAndTxt(ERR_ID, "geo.sDetector and geo.dDetector must be positive, with sDetector >= dDetector.");
    }

    if (hull[3] == 0){mexPrintf("Info: Calculation of optimized proton radiographies will be performed without object hull!\n");}

    if (hull[2] > 6.28318530717958648){mexPrintf("Info: Hull rotation angle exceeds 2 Pi. Please check the input! Continuing with calculation...\n");}

    mwSize outSize[2];
    outSize[0] = sizeY;
    outSize[1] = sizeX;
    plhs[0] = mxCreateNumericArray(2, outSize, mxSINGLE_CLASS, mxREAL);
    float *outProjections = (float*)mxGetData(plhs[0]);

    if(coneBeam == false){
        mexPrintf("Info: Parallel geometry selected...\n");
        ParticleProjections(outProjections, posIn, posOut, dirIn, dirOut, Wepl, (int)numOfProtons, sizeX, sizeY, pix, dsid-dso, dsd-dso, *initEnergy, hull);
    }
    else{
        mexPrintf("Info: Cone beam geometry selected...\n");
        ParticleProjectionsCone(outProjections, posIn, posOut, dirIn, dirOut, Wepl, (int)numOfProtons, sizeX, sizeY, pix, dsid-dso, dsd-dso, -1*dso, *initEnergy, hull);
    }

}
