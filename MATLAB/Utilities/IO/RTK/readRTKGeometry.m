function [geo, angles] = readRTKGeometry(filepath) %#ok<STOUT,INUSD>
%READRTKGEOMETRY Read an RTK geometry file (ThreeDCircularProjectionGeometry XML).
%
%   Not written yet: see https://github.com/CERN/TIGRE/issues/1026.
%
%   See also RTKDataLoader, loadRTKProjections

error('TIGRE:RTKDataLoader:notImplemented', ...
    ['Converting RTK geometry files to TIGRE is not written yet: ' ...
     'see https://github.com/CERN/TIGRE/issues/1026. ' ...
     'loadRTKProjections already loads the projections.']);
end
