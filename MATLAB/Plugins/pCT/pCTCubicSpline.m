function proj = pCTCubicSpline(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo)
%PCTCUBICSPLINE Optimised proton radiography from single-proton data.
%
%   proj = pCTCubicSpline(posIn, posOut, dirIn, dirOut, Wepl, eIn, geo)
%
%   Estimates each proton's path through the object with a cubic spline and
%   bins its water-equivalent path length (WEPL) along it (Collins-Fekete et
%   al., Phys. Med. Biol. 61 (2016) 8232). Same function and arguments as
%   Python tigre.plugins.pct.pCTCubicSpline.
%
%   posIn, posOut  entry and exit positions in mm: N-by-2 ([x y]) or a
%                  vector of length 2N (x of every proton, then y)
%   dirIn, dirOut  entry and exit directions (x and y, z component 1), same
%                  layout
%   Wepl           WEPL of each proton in mm, N values
%   eIn            initial beam energy in MeV
%   geo            dDetector (pixel size) and sDetector (size of the
%                  radiography), both [x; y]; DSO, DSID (source to entry
%                  detector), DSD (source to exit detector); hull =
%                  [a; b; alpha; h] (h = 0: no hull); mode, 'parallel' or
%                  'cone'. Lengths in mm.
%
%   proj is single, indexed proj(y, x). Pixels no proton crossed are NaN.
%   Inputs of any numeric type are converted to single (the MEX function,
%   pCTCubicSpline_mex, needs single).
%
%   Needs the plugin compiled: Compile pCT
%--------------------------------------------------------------------------
% This file is part of the TIGRE Toolbox
%
% Copyright (c) 2015, University of Bath and
%                     CERN-European Organization for Nuclear Research
%                     All rights reserved.
%
% License:            Open Source under BSD.
%                     See the full license at
%                     https://github.com/CERN/TIGRE/blob/master/LICENSE
%
% Contact:            tigre.toolbox@gmail.com
% Codes:              https://github.com/CERN/TIGRE/
% Coded by:           Stefanie Kaser, Benjamin Kirchmayer
%--------------------------------------------------------------------------
if exist('pCTCubicSpline_mex','file')~=3
    error('TIGRE:pCTCubicSpline:notCompiled', ...
        'The proton CT plugin is not compiled. Run Compile pCT from TIGRE''s MATLAB folder, then InitTIGRE.');
end
n=numel(Wepl);
posIn=protons('posIn',posIn,n);
posOut=protons('posOut',posOut,n);
dirIn=protons('dirIn',dirIn,n);
dirOut=protons('dirOut',dirOut,n);
fields={'dDetector','sDetector','hull','DSD','DSID','DSO'};
for i=1:numel(fields)
    if isfield(geo,fields{i})
        geo.(fields{i})=double(geo.(fields{i}));
    end
end
proj=pCTCubicSpline_mex(posIn, posOut, dirIn, dirOut, single(Wepl(:)), single(eIn), geo);
end

function x=protons(name,x,n)
% N-by-2 ([x y]) or a 2N vector, as a single column: all x, then all y.
if ~isvector(x) && ~(ismatrix(x) && size(x,1)==n && size(x,2)==2)
    error('TIGRE:pCTCubicSpline:InvalidInput', ...
        '%s must be N-by-2 ([x y]) or a vector of length 2N, with N = %d protons (the length of Wepl).',name,n);
end
x=single(x(:));
end
