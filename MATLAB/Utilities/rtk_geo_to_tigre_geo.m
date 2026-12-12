function [geo, angles] = rtk_geo_to_tigre_geo(rtk, nDetector, dDetector, detectorOrigin)
%RTK_GEO_TO_TIGRE_GEO Convert RTK's geometry of a circular cone-beam scan to TIGRE's geometry and angles.
%
%   [GEO, ANGLES] = rtk_geo_to_tigre_geo(RTK, NDETECTOR, DDETECTOR) converts
%   the geometry of RTK, the Reconstruction Toolkit (https://www.openrtk.org).
%   RTK is a struct of RTK's parameters, named as in its geometry.xml, one
%   value per projection or one value for all:
%       GantryAngle, OutOfPlaneAngle, InPlaneAngle (degrees),
%       SourceOffsetX, SourceOffsetY, ProjectionOffsetX, ProjectionOffsetY,
%       SourceToIsocenterDistance, SourceToDetectorDistance (mm).
%   Missing parameters take RTK's default, 0, except the two distances,
%   which are needed. RTK's definitions are in its documentation,
%   https://docs.openrtk.org/en/latest/documentation/docs/Geometry.html.
%   NDETECTOR is the number of detector pixels [nu; nv] and DDETECTOR the
%   pixel size [du; dv], as in TIGRE's geo.
%
%   rtk_geo_to_tigre_geo(RTK, NDETECTOR, DDETECTOR, DETECTORORIGIN) gives
%   where the first pixel is in RTK's detector coordinates, [u; v] in mm:
%   the Offset (or Origin) of the projections' MetaImage file. Default: the
%   detector centred, -(n - 1) / 2 * d along each axis.
%
%   The axes map as TIGRE (x, y, z) = RTK (z, x, y), so TIGRE's rotation
%   axis is RTK's y axis and TIGRE's angles are RTK's gantry angles. RTK's
%   detector offsets become geo.offDetector, its in-plane angle
%   geo.rotDetector, and its source offset geo.COR when it is a constant
%   shift along u with no in-plane or out-of-plane angles, and geo.offOrigin
%   otherwise. geo.DSD and geo.DSO are one number when all projections share
%   them. The volume covers the field of view, in cubic voxels the size of a
%   detector pixel at the isocentre, but at most 512 voxels across: change
%   geo.nVoxel, geo.dVoxel and geo.sVoxel for another grid.
%
%   ANGLES are in radians, 1 x N, unwrapped so they do not jump by 2*pi;
%   3 x N if the scan has out-of-plane angles.
%
%   See also TIGRE_GEO_TO_RTK_GEO, RTKDataLoader

names = {'GantryAngle', 'OutOfPlaneAngle', 'InPlaneAngle', 'SourceOffsetX', 'SourceOffsetY', ...
         'ProjectionOffsetX', 'ProjectionOffsetY', 'SourceToIsocenterDistance', 'SourceToDetectorDistance'};
for name = {'SourceToIsocenterDistance', 'SourceToDetectorDistance'}
    if ~isfield(rtk, name{1})
        error('TIGRE:rtk_geo_to_tigre_geo:InvalidInput', 'RTK''s %s is needed', name{1});
    end
end
n = 1;
for k = 1:numel(names)
    if isfield(rtk, names{k})
        n = max(n, numel(rtk.(names{k})));
    end
end
for k = 1:numel(names)
    if isfield(rtk, names{k})
        v = rtk.(names{k});
        p.(names{k}) = double(v(:)');
    else
        p.(names{k}) = 0;
    end
    p.(names{k}) = p.(names{k}) .* ones(1, n);
end
if any(p.SourceToDetectorDistance == 0)
    error('TIGRE:rtk_geo_to_tigre_geo:parallel', ...
        'parallel-beam RTK geometries (SourceToDetectorDistance = 0) are not supported yet');
end

nu = nDetector(1); nv = nDetector(2);
du = dDetector(1); dv = dDetector(2);
if nargin < 4 || isempty(detectorOrigin)
    detectorOrigin = [-(nu - 1) / 2 * du; -(nv - 1) / 2 * dv];
end
% where the detector's centre is in RTK's detector coordinates
centreU = detectorOrigin(1) + (nu - 1) / 2 * du;
centreV = detectorOrigin(2) + (nv - 1) / 2 * dv;

gantry = deg2rad(p.GantryAngle);
outOfPlane = deg2rad(p.OutOfPlaneAngle);
inPlane = deg2rad(p.InPlaneAngle);
sox = p.SourceOffsetX; soy = p.SourceOffsetY;
pox = p.ProjectionOffsetX; poy = p.ProjectionOffsetY;

% RTK's in-plane angle turns source and detector about the line through the isocentre; in
% TIGRE it turns the detector about its centre (rotDetector), so the offsets are turned with it.
c = cos(inPlane); s = sin(inPlane);
offU = centreU + pox - sox;
offV = centreV + poy - soy;
srcU = c .* sox - s .* soy;
srcV = s .* sox + c .* soy;
% TIGRE's source is on that line, so RTK's source offset becomes a shift of the volume. A
% constant offset along u with no rotations is a centre-of-rotation shift, which TIGRE's
% projectors and backprojectors only agree on without detector rotation or out-of-plane angles.
cor = 0;
if ~any(inPlane) && ~any(outOfPlane) && all(srcU == srcU(1))
    cor = srcU(1);
    srcU = zeros(size(srcU));
end
% The rest of the source offset in TIGRE's world: Rz(gantry) Ry(outOfPlane) (0, srcU, srcV)
x = sin(outOfPlane) .* srcV;
shift = [cos(gantry) .* x - sin(gantry) .* srcU; sin(gantry) .* x + cos(gantry) .* srcU; cos(outOfPlane) .* srcV];

geo.mode = 'cone';
% one value when all projections share it, as in the other loaders
geo.DSO = p.SourceToIsocenterDistance;
if all(geo.DSO == geo.DSO(1))
    geo.DSO = geo.DSO(1);
end
geo.DSD = p.SourceToDetectorDistance;
if all(geo.DSD == geo.DSD(1))
    geo.DSD = geo.DSD(1);
end
geo.nDetector = [nu; nv];
geo.dDetector = [du; dv];
geo.sDetector = geo.nDetector .* geo.dDetector;
geo.offDetector = [c .* offU - s .* offV; s .* offU + c .* offV];
geo.offOrigin = -shift;
geo.rotDetector = [inPlane; zeros(1, n); zeros(1, n)];
geo.COR = cor;
geo.accuracy = 0.5;

% Default volume: the field of view, in cubic voxels the size of a pixel at the isocentre,
% but at most 512 across
magnification = mean(geo.DSD ./ geo.DSO);
radius = (max(abs(geo.offDetector(1, :))) + nu * du / 2) / magnification;
height = nv * dv / magnification;
voxel = max(min(du, dv) / magnification, 2 * radius / 512);
nxy = ceil(2 * radius / voxel);
geo.nVoxel = [nxy; nxy; ceil(height / voxel)];
geo.dVoxel = [voxel; voxel; voxel];
geo.sVoxel = geo.nVoxel .* geo.dVoxel;

angles = unwrap(gantry);
if any(outOfPlane ~= 0)
    angles = [angles; outOfPlane; zeros(1, n)];
end
end
