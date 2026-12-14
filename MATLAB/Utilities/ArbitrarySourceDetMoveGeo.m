function [geo,angles]=ArbitrarySourceDetMoveGeo(geo,s_pos,d_pos,d_rot)
%ARBITRARYSOURCEDETMOVEGEO Geometry for a source and detector that move freely around a fixed object.
%
%   [GEO, ANGLES] = ARBITRARYSOURCEDETMOVEGEO(GEO, S_POS) describes a scan
%   with the source at S_POS (3xN, [x; y; z] in mm, one column per view;
%   the source of GEO sits at [DSO; 0; 0]) and the detector of GEO fixed at
%   [DSO-DSD; 0; 0]. GEO gives the image and the detector's pixels;
%   geo.offOrigin places the image as usual. GEO gets per-view DSO, DSD,
%   offDetector, rotDetector, offOrigin (zero) and COR (zero). ANGLES is
%   3 x N; pass it to Ax, Atb and the algorithms.
%
%   ARBITRARYSOURCEDETMOVEGEO(GEO, S_POS, D_POS) also moves the detector
%   centre to D_POS (3xN, mm). The detector faces the origin, with its rows
%   as horizontal as possible. [] keeps the default.
%
%   ARBITRARYSOURCEDETMOVEGEO(GEO, S_POS, D_POS, D_ROT) also rotates the
%   detector by D_ROT (3xN, degrees), added to geo.rotDetector, in the same
%   order.
%
%   See also STATICDETECTORGEO, STATICDETLINEARSOURCEGEO, FROM_VECTOR_TO_TIGRE.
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
assert(size(s_pos,1)==3 && size(s_pos,2)>0,'TIGRE:ArbitrarySourceDetMoveGeo:InvalidInput','s_pos should be 3xN');
n=size(s_pos,2);
assert(numel(geo.DSO)==1 && numel(geo.DSD)==1,'TIGRE:ArbitrarySourceDetMoveGeo:InvalidInput','geo.DSO and geo.DSD should be scalars');
if nargin<3 || isempty(d_pos)
    d_pos=repmat([geo.DSO-geo.DSD; 0; 0],1,n);
end
if nargin<4 || isempty(d_rot)
    d_rot=zeros(3,n);
end
assert(isequal(size(d_pos),[3 n]) && isequal(size(d_rot),[3 n]),'TIGRE:ArbitrarySourceDetMoveGeo:InvalidInput',...
    's_pos, d_pos and d_rot should all be 3xN');
assert(all(any(d_pos~=0,1)),'TIGRE:ArbitrarySourceDetMoveGeo:InvalidInput','The detector centre must not be at the origin');
offOrigin=zeros(3,1);
if isfield(geo,'offOrigin')
    offOrigin=double(geo.offOrigin(:));
end
offDetector=zeros(2,1);
if isfield(geo,'offDetector')
    offDetector=double(geo.offDetector(:));
end
rotDetector=zeros(3,1);
if isfield(geo,'rotDetector')
    rotDetector=double(geo.rotDetector(:));
end
assert(numel(offOrigin)==3 && numel(offDetector)==2 && numel(rotDetector)==3,'TIGRE:ArbitrarySourceDetMoveGeo:InvalidInput',...
    'geo.offOrigin, geo.offDetector and geo.rotDetector should be given once, not per view');
dDetector=double(geo.dDetector(:)); % (u;v)

vectors=zeros(n,12);
for i=1:n
    % Detector facing the origin: its normal (x) points at the origin, its v axis (z) is as
    % close to world z as possible (world x if the detector is straight above or below).
    normal=-double(d_pos(:,i))/norm(double(d_pos(:,i)));
    up=[0;0;1];
    if abs(normal(3))>1-1e-6
        up=[1;0;0];
    end
    up=up-(up.'*normal)*normal;
    up=up/norm(up);
    facing=[normal cross(up,normal) up]; % columns: detector x, u, v
    r=rotDetector+double(d_rot(:,i))*pi/180; % added to rotDetector, about the detector's (x, y, z)
    frame=facing*rz(r(3))*ry(r(2))*rx(r(1));
    centre=double(d_pos(:,i))+facing*[0; offDetector(1); offDetector(2)];
    vectors(i,:)=[double(s_pos(:,i)).'-offOrigin.' centre.'-offOrigin.' dDetector(1)*frame(:,2).' dDetector(2)*frame(:,3).'];
end
[geo,angles]=from_vector_to_TIGRE(geo,vectors);
end

function R=rz(a)
R=[cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
end

function R=ry(a)
R=[cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)];
end

function R=rx(a)
R=[1 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)];
end
