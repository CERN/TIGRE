function [geo,angles]=staticDetLinearSourceGeo(geo,s_pos,s_rot,rot)
%STATICDETLINEARSOURCEGEO Geometry for a fixed detector and a source that moves along a line.
%
%   [GEO, ANGLES] = STATICDETLINEARSOURCEGEO(GEO, S_POS) describes a scan
%   where the detector of GEO stays where it is at angle 0, including
%   geo.offDetector and geo.rotDetector, and the source moves along a line.
%   S_POS (1xN) are the source positions along the line, in mm; at 0 the
%   source, the origin and the detector centre are aligned on the x axis.
%   GEO gets per-view DSO, DSD, offDetector, rotDetector, offOrigin (zero)
%   and COR (zero). ANGLES is 3 x N; pass it to Ax, Atb and the algorithms.
%
%   STATICDETLINEARSOURCEGEO(GEO, S_POS, S_ROT, ROT) also sets S_ROT, the
%   angle between the source's line and the detector, and ROT, a rotation
%   of source and detector around the origin, both in degrees, seen from
%   above (x-y plane), anticlockwise. Each is a scalar or 1xN. Default 0.
%
%   See also STATICDETECTORGEO, ARBITRARYSOURCEDETMOVEGEO, FROM_VECTOR_TO_TIGRE.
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
%--------------------------------------------------------------------------
if nargin<3
    s_rot=0;
end
if nargin<4
    rot=0;
end
s_pos=double(s_pos(:).');
n=numel(s_pos);
assert(n>0,'TIGRE:staticDetLinearSourceGeo:InvalidInput','s_pos should have at least one position');
assert(any(numel(s_rot)==[1 n]) && any(numel(rot)==[1 n]),'TIGRE:staticDetLinearSourceGeo:InvalidInput',...
    's_rot and rot should be scalars or have one value per source position');
s_rot=double(s_rot(:).')*pi/180.*ones(1,n);
rot=double(rot(:).')*pi/180.*ones(1,n);

% The scan at angle 0, relative to the image centre, with the source moved along its line.
vectors=repmat(from_TIGRE_to_vector(geo,[0;0;0]),n,1);
vectors(:,1)=vectors(:,1)+(s_pos.*sin(s_rot)).';
vectors(:,2)=vectors(:,2)+(s_pos.*cos(s_rot)).';
% Rotate everything about the z axis through the origin; the image centre is at offOrigin.
centre=zeros(1,3);
if isfield(geo,'offOrigin')
    centre=double(geo.offOrigin(:).');
end
for i=1:n
    R=[cos(rot(i)) -sin(rot(i)) 0; sin(rot(i)) cos(rot(i)) 0; 0 0 1];
    vectors(i,1:3)=(vectors(i,1:3)+centre)*R.'-centre;
    vectors(i,4:6)=(vectors(i,4:6)+centre)*R.'-centre;
    vectors(i,7:9)=vectors(i,7:9)*R.';
    vectors(i,10:12)=vectors(i,10:12)*R.';
end
[geo,angles]=from_vector_to_TIGRE(geo,vectors);
end
