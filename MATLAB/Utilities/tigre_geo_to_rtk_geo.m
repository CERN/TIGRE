function [rtk, detectorOrigin] = tigre_geo_to_rtk_geo(geo, angles)
%TIGRE_GEO_TO_RTK_GEO Convert TIGRE's cone-beam geometry and angles to RTK's parameters.
%
%   [RTK, DETECTORORIGIN] = tigre_geo_to_rtk_geo(GEO, ANGLES) converts
%   TIGRE's geometry to that of RTK, the Reconstruction Toolkit
%   (https://www.openrtk.org). Every flat-detector cone-beam geometry TIGRE
%   describes has an RTK equivalent: each projection's source and detector
%   are placed as TIGRE's projectors place them (angles, geo.offOrigin,
%   geo.offDetector, geo.rotDetector and geo.COR), and RTK's nine parameters
%   are found from those positions. ANGLES are in radians, 1 x N, or 3 x N
%   for TIGRE's ZYZ angles.
%
%   RTK is a struct of RTK's parameters, 1 x N each, named as in its
%   geometry.xml:
%       GantryAngle (degrees, between 0 and 360), OutOfPlaneAngle,
%       InPlaneAngle (degrees), SourceOffsetX, SourceOffsetY,
%       ProjectionOffsetX, ProjectionOffsetY, SourceToIsocenterDistance,
%       SourceToDetectorDistance (mm).
%   RTK's definitions are in its documentation,
%   https://docs.openrtk.org/en/latest/documentation/docs/Geometry.html.
%   DETECTORORIGIN is where the first pixel is in RTK's detector
%   coordinates, [u; v] in mm, for the projections' MetaImage file (its
%   Offset): the detector centred.
%
%   See also RTK_GEO_TO_TIGRE_GEO

if isfield(geo, 'mode') && ~strcmpi(geo.mode, 'cone')
    error('TIGRE:tigre_geo_to_rtk_geo:mode', 'only cone-beam geometries are supported');
end
if size(angles, 1) == 1
    angles = [angles; zeros(2, size(angles, 2))];
end
n = size(angles, 2);
offOrigin = geo.offOrigin .* ones(3, n);
offDetector = geo.offDetector .* ones(2, n);
rotDetector = [0; 0; 0] .* ones(3, n);
if isfield(geo, 'rotDetector')
    rotDetector = geo.rotDetector .* ones(3, n);
end
cor = zeros(1, n);
if isfield(geo, 'COR')
    cor = geo.COR(:)' .* ones(1, n);
end
dso = geo.DSO(:)' .* ones(1, n);
dsd = geo.DSD(:)' .* ones(1, n);

toRtk = [0 1 0; 0 0 1; 1 0 0]; % RTK (x, y, z) = TIGRE (y, z, x)
names = {'GantryAngle', 'OutOfPlaneAngle', 'InPlaneAngle', 'SourceOffsetX', 'SourceOffsetY', ...
         'ProjectionOffsetX', 'ProjectionOffsetY', 'SourceToIsocenterDistance', 'SourceToDetectorDistance'};
for k = 1:numel(names)
    rtk.(names{k}) = zeros(1, n);
end
for ii = 1:n
    % Source, detector centre and detector axes, placed as TIGRE's projectors place them
    % (computeDeltas_Siddon in Common/CUDA/Siddon_projection.cu)
    a = angles(:, ii);
    euler = rz(a(1)) * ry(a(2)) * rz(a(3));
    detector = euler * rz(rotDetector(3, ii)) * ry(rotDetector(2, ii)) * rx(rotDetector(1, ii));
    shift = offOrigin(:, ii) - cor(ii) * [-sin(a(1)); cos(a(1)); 0];
    source = euler * [dso(ii); 0; 0] - shift;
    centre = euler * [dso(ii) - dsd(ii); offDetector(1, ii); offDetector(2, ii)] - shift;

    % RTK's rotation takes the detector's u and v axes to x and y, and its normal (towards the
    % source) to z: its rows are those three directions, in RTK's axes
    uAxis = toRtk * detector(:, 2);
    vAxis = toRtk * detector(:, 3);
    rotation = [uAxis'; vAxis'; cross(uAxis, vAxis)'];
    % rotation = Rz(-in plane) Rx(-out of plane) Ry(-gantry)
    outOfPlane = -asin(max(-1, min(1, rotation(3, 2))));
    gantry = -atan2(-rotation(3, 1), rotation(3, 3));
    inPlane = -atan2(-rotation(1, 2), rotation(2, 2));

    % In the rotated frame the source is at (SourceOffsetX, SourceOffsetY, SID), the detector
    % plane at z = SID - SDD, and the detector's centre at (ProjectionOffsetX, ProjectionOffsetY)
    s = rotation * toRtk * source;
    d = rotation * toRtk * centre;
    rtk.GantryAngle(ii) = mod(rad2deg(gantry), 360);
    rtk.OutOfPlaneAngle(ii) = rad2deg(outOfPlane);
    rtk.InPlaneAngle(ii) = rad2deg(inPlane);
    rtk.SourceOffsetX(ii) = s(1);
    rtk.SourceOffsetY(ii) = s(2);
    rtk.ProjectionOffsetX(ii) = d(1);
    rtk.ProjectionOffsetY(ii) = d(2);
    rtk.SourceToIsocenterDistance(ii) = s(3);
    rtk.SourceToDetectorDistance(ii) = s(3) - d(3);
end
detectorOrigin = [-(geo.nDetector(1) - 1) / 2 * geo.dDetector(1); -(geo.nDetector(2) - 1) / 2 * geo.dDetector(2)];
end


function r = rx(a)
r = [1 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)];
end
function r = ry(a)
r = [cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)];
end
function r = rz(a)
r = [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
end
