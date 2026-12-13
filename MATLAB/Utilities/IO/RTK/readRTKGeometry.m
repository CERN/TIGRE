function [geo, angles] = readRTKGeometry(filepath, projections)
%READRTKGEOMETRY Read an RTK geometry file (ThreeDCircularProjectionGeometry XML) into TIGRE's geometry.
%
%   [GEO, ANGLES] = readRTKGeometry(FILEPATH, PROJECTIONS) converts the RTK
%   geometry file FILEPATH. PROJECTIONS is the projections file (.mha or
%   .mhd): only its header is read, for the detector size, pixel size and
%   position.
%
%   Converts every parameter RTK stores for each projection: gantry,
%   out-of-plane and in-plane angles, source and detector offsets, and the
%   two distances. RTK's definitions are in its documentation,
%   https://docs.openrtk.org/en/latest/documentation/docs/Geometry.html.
%   The projection matrix that RTK stores with each projection is checked
%   against the converted parameters.
%
%   The axes map as TIGRE (x, y, z) = RTK (z, x, y), so TIGRE's rotation
%   axis is RTK's y axis and TIGRE's angles are RTK's gantry angles. The
%   projections are used as stored: no flips are needed. The conversion is
%   rtk_geo_to_tigre_geo.
%
%   The file does not say which volume to reconstruct: the default covers
%   the field of view, in cubic voxels the size of a detector pixel at the
%   isocentre, but at most 512 voxels across. Change geo.nVoxel, geo.dVoxel
%   and geo.sVoxel for another grid.
%
%   ANGLES are in radians, 1 x N, unwrapped so they do not jump by 2*pi;
%   3 x N if the scan has out-of-plane angles.
%
%   See also RTKDataLoader, loadRTKProjections, RTK_GEO_TO_TIGRE_GEO

p = readParameters(filepath);

% The detector: size, pixel size, and where its first pixel is in RTK's detector coordinates
[~, header] = readMetaImage(projections, 'HeaderOnly', true);
dims = sscanf(header.DimSize, '%d')';
spacing = ones(size(dims));
if isfield(header, 'ElementSpacing')
    spacing = sscanf(header.ElementSpacing, '%f')';
end
origin = zeros(size(dims));
for name = {'Offset', 'Origin', 'Position'}
    if isfield(header, name{1})
        origin = sscanf(header.(name{1}), '%f')';
        break
    end
end
for name = {'TransformMatrix', 'Rotation', 'Orientation'}
    if isfield(header, name{1})
        d = reshape(sscanf(header.(name{1}), '%f'), numel(dims), numel(dims));
        if any(any(abs(d(1:2, 1:2) - eye(2)) > 1e-6))
            error('TIGRE:RTKDataLoader:direction', '%s: rotated or flipped detector axes are not supported', projections);
        end
        break
    end
end
[geo, angles] = rtk_geo_to_tigre_geo(p, dims(1:2)', spacing(1:2)', origin(1:2)');
end


function p = readParameters(filepath)
% RTK's parameters for each projection, as 1 x N arrays, checked against the stored matrices.
% RTK stores a parameter once, at the top of the file, when all projections share it, and leaves
% it out when it has its default value.
names = {'GantryAngle', 'OutOfPlaneAngle', 'InPlaneAngle', 'SourceOffsetX', 'SourceOffsetY', ...
         'ProjectionOffsetX', 'ProjectionOffsetY', 'SourceToIsocenterDistance', 'SourceToDetectorDistance'};
defaults = [0 0 0 0 0 0 0 NaN 0];

root = xmlread(filepath).getDocumentElement();
if ~strcmp(char(root.getNodeName()), 'RTKThreeDCircularGeometry')
    error('TIGRE:RTKDataLoader:xml', '%s: not an RTK geometry file', filepath);
end
[shared, projections] = elements(root);
if isfield(shared, 'RadiusCylindricalDetector') && str2double(shared.RadiusCylindricalDetector) ~= 0
    error('TIGRE:RTKDataLoader:cylindrical', '%s: cylindrical detectors are not supported', filepath);
end
if isempty(projections)
    error('TIGRE:RTKDataLoader:xml', '%s: no projections', filepath);
end

n = numel(projections);
perProjection = cell(1, n);
for ii = 1:n
    perProjection{ii} = elements(projections{ii});
end
for k = 1:numel(names)
    values = zeros(1, n);
    for ii = 1:n
        if isfield(perProjection{ii}, names{k})
            values(ii) = str2double(perProjection{ii}.(names{k}));
        elseif isfield(shared, names{k})
            values(ii) = str2double(shared.(names{k}));
        elseif isnan(defaults(k))
            error('TIGRE:RTKDataLoader:xml', '%s: no %s', filepath, names{k});
        else
            values(ii) = defaults(k);
        end
    end
    p.(names{k}) = values;
end

for ii = 1:n
    if ~isfield(perProjection{ii}, 'Matrix')
        continue
    end
    stored = reshape(sscanf(perProjection{ii}.Matrix, '%f'), 4, 3)';
    q = structfun(@(v) v(ii), p, 'UniformOutput', false);
    if any(any(abs(stored - rtkMatrix(q)) > 1e-6 * abs(stored) + 1e-6 * max(abs(stored(:)))))
        error('TIGRE:RTKDataLoader:matrix', '%s: projection %d: the stored matrix does not match the parameters', filepath, ii);
    end
end
end


function [fields, projections] = elements(node)
% The text of the child elements of node, and the Projection children.
fields = struct();
projections = {};
children = node.getChildNodes();
for k = 0:children.getLength() - 1
    child = children.item(k);
    if child.getNodeType() ~= child.ELEMENT_NODE
        continue
    end
    name = char(child.getNodeName());
    if strcmp(name, 'Projection')
        projections{end+1} = child; %#ok<AGROW>
    else
        fields.(name) = char(child.getTextContent());
    end
end
end


function M = rtkMatrix(p)
% RTK's 3x4 projection matrix for one projection (cone beam), as RTK's documentation defines it.
rotation = rot('z', -deg2rad(p.InPlaneAngle)) * rot('x', -deg2rad(p.OutOfPlaneAngle)) * rot('y', -deg2rad(p.GantryAngle));
offsets = [1 0 p.SourceOffsetX - p.ProjectionOffsetX; 0 1 p.SourceOffsetY - p.ProjectionOffsetY; 0 0 1];
perspective = [-p.SourceToDetectorDistance 0 0 0; 0 -p.SourceToDetectorDistance 0 0; 0 0 1 -p.SourceToIsocenterDistance];
source = eye(4);
source(1, 4) = -p.SourceOffsetX;
source(2, 4) = -p.SourceOffsetY;
M = offsets * perspective * source * rotation;
end


function r = rot(axis, a)
r = eye(4);
switch axis
    case 'x', i = 2; j = 3;
    case 'y', i = 3; j = 1;
    case 'z', i = 1; j = 2;
end
r(i, i) = cos(a); r(i, j) = -sin(a); r(j, i) = sin(a); r(j, j) = cos(a);
end
