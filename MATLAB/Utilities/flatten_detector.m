function [flattened_proj,geo]=flatten_detector(proj,geo,varargin)
%FLATTEN_DETECTOR resamples projections from a curved (cylindrical) detector
% onto a flat one.
%
% [proj,geo]=FLATTEN_DETECTOR(proj,geo) returns the projections on a flat
% detector and the geometry that describes it. TIGRE's projectors assume a
% flat detector: flatten curved-detector data with this, then reconstruct
% as usual with the geo returned.
%
% proj is [nRows nColumns nAngles], as measured on the curved detector.
% The curved detector is a cylinder centred on the source, with its axis
% parallel to the rotation axis and radius geo.DSD, and centred on the
% central ray (geo.offDetector must be zero). geo.dDetector(2) is the row
% pitch in mm. A ray that hits the curved detector at fan angle g and
% height h hits a flat detector at the same distance at u=DSD*tan(g) and
% v=h/cos(g); each flat pixel takes the bilinear interpolation of the
% curved pixels around that ray.
%
% The flat detector keeps the curved one's rows (number and pitch). Its
% columns cover the width of the curved detector projected on the plane,
% with the pitch of the central curved pixel divided by 'oversample'.
%
% Options:
% 'oversample': flat-detector columns per curved-detector column. Default 1.
% 'arclength':  angle covered by the detector arc (all columns, edge to
%               edge), in radians. Default geo.sDetector(1), which assumes
%               sDetector was given as an angle.
%--------------------------------------------------------------------------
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
[oversample,arclength]=parse_inputs(geo,varargin{:});

if ~(arclength>0 && arclength<pi)
    error('TIGRE:flatten_detector:InvalidInput', ...
        'The detector arc must be an angle in radians, between 0 and pi; got %g. Give it with ''arclength'', or as geo.sDetector(1).', arclength);
end
if isfield(geo,'offDetector') && any(geo.offDetector(:)~=0)
    error('TIGRE:flatten_detector:InvalidInput','The curved detector must be centred (geo.offDetector = 0).');
end
if any(geo.DSD(:)~=geo.DSD(1))
    error('TIGRE:flatten_detector:InvalidInput','geo.DSD, the radius of the detector arc, must be the same for all angles.');
end

[num_rows,num_columns,num_angles]=size(proj);
DSD=double(geo.DSD(1));
pixel_angle=arclength/num_columns;
row_pitch=double(geo.dDetector(2));

% Flat columns: centred, pitch of the central curved pixel / oversample,
% all inside the width the curved detector covers on the plane.
column_pitch=2*DSD*tan(pixel_angle/2)/oversample;
num_flat_columns=floor(2*DSD*tan(arclength/2)/column_pitch);
u_flat=((0:num_flat_columns-1)+0.5-num_flat_columns/2)*column_pitch;
v_flat=((0:num_rows-1).'+0.5-num_rows/2)*row_pitch;

% Where each flat pixel's ray hits the curved detector, in curved pixel
% indices (pixel centres at 1, 2, ...).
fan_angle=atan2(u_flat,DSD);
column=min(max(fan_angle/pixel_angle+num_columns/2+0.5,1),num_columns);
row=min(max(v_flat*cos(fan_angle)/row_pitch+num_rows/2+0.5,1),num_rows);

column0=min(floor(column),max(num_columns-1,1));
column1=min(column0+1,num_columns);
column_weight=single(column-column0);
row0=min(floor(row),max(num_rows-1,1));
row1=min(row0+1,num_rows);
row_weight=single(row-row0);
% linear indices into a [num_rows num_flat_columns] image
index0=row0+(0:num_flat_columns-1)*num_rows;
index1=row1+(0:num_flat_columns-1)*num_rows;

flattened_proj=zeros(num_rows,num_flat_columns,num_angles,'single');
for ii=1:num_angles
    % Along u on each curved row, then along v on each flat column.
    p=single(proj(:,:,ii));
    p=p(:,column0).*(1-column_weight)+p(:,column1).*column_weight;
    flattened_proj(:,:,ii)=p(index0).*(1-row_weight)+p(index1).*row_weight;
end

% Update geometry
geo.nDetector=[num_flat_columns; num_rows];
geo.dDetector=[column_pitch; row_pitch];
geo.sDetector=geo.nDetector.*geo.dDetector;
end

function [oversample,arclength]=parse_inputs(geo,varargin)
p=inputParser;
addParameter(p,'oversample',1,@(x)(isnumeric(x)&&isscalar(x)&&x>0));
addParameter(p,'arclength',geo.sDetector(1),@(x)(isnumeric(x)&&isscalar(x)));
parse(p,varargin{:});
oversample=double(p.Results.oversample);
arclength=double(p.Results.arclength);
end
