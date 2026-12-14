function [geo,angles]=ArbitrarySourceDetectorFixedObject(geo,source,detector_centre,line_direction,column_direction,varargin)
%ARBITRARYSOURCEDETECTORFIXEDOBJECT Geometry from per-view source and detector positions in a scanner's own frame.
%
%   [GEO, ANGLES] = ARBITRARYSOURCEDETECTORFIXEDOBJECT(GEO, SOURCE,
%   DETECTOR_CENTRE, LINE_DIRECTION, COLUMN_DIRECTION) takes, for each
%   view, the source position, the detector centre position (both 3xN,
%   mm), the direction along a detector row, from one pixel to the next
%   along U, and the direction along a detector column, along V (both 3xN,
%   any length). GEO gives the image and the detector's pixels (nDetector,
%   dDetector) and gets per-view DSO, DSD, offDetector, rotDetector,
%   offOrigin (zero) and COR (zero). ANGLES is 3 x N; pass it to Ax, Atb
%   and the algorithms.
%
%   Options (name-value pairs):
%     'origin_mm'              3x1 point subtracted from the positions, so
%                              the image is centred there. Default [0;0;0].
%     'use_center_correction'  If true (default), also subtract the point
%                              closest, in the least-squares sense, to all
%                              the source-detector lines, so the image is
%                              centred on the trajectory.
%
%   See also FROM_VECTOR_TO_TIGRE, ARBITRARYSOURCEDETMOVEGEO.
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
[origin,centre_correction]=parse_inputs(varargin{:});
n=size(source,2);
assert(size(source,1)==3 && n>0 && isequal(size(detector_centre),[3 n]) && isequal(size(line_direction),[3 n]) ...
    && isequal(size(column_direction),[3 n]),'TIGRE:ArbitrarySourceDetectorFixedObject:InvalidInput',...
    'source, detector_centre, line_direction and column_direction should all be 3xN');
source=double(source)-origin;
detector_centre=double(detector_centre)-origin;
if centre_correction
    % Point c and distances t, s with source = c + t*d and detector = c - s*d for every view,
    % d the unit vector from detector to source, solved in the least-squares sense.
    A=zeros(6*n,5);
    b=zeros(6*n,1);
    for i=1:n
        d=source(:,i)-detector_centre(:,i);
        d=d/norm(d);
        rows=6*(i-1)+(1:6);
        A(rows,:)=[eye(3) d zeros(3,1); eye(3) zeros(3,1) -d];
        b(rows)=[source(:,i); detector_centre(:,i)];
    end
    x=A\b;
    source=source-x(1:3);
    detector_centre=detector_centre-x(1:3);
end
dDetector=double(geo.dDetector(:)); % (u;v)
u=dDetector(1)*double(line_direction)./sqrt(sum(double(line_direction).^2,1));
v=dDetector(2)*double(column_direction)./sqrt(sum(double(column_direction).^2,1));
[geo,angles]=from_vector_to_TIGRE(geo,[source; detector_centre; u; v].');
end

function [origin,centre_correction]=parse_inputs(varargin)
origin=zeros(3,1);
centre_correction=true;
if mod(numel(varargin),2)
    error('TIGRE:ArbitrarySourceDetectorFixedObject:InvalidInput','Options should be name-value pairs');
end
for k=1:2:numel(varargin)
    switch lower(varargin{k})
        case 'origin_mm'
            origin=double(varargin{k+1}(:));
            if numel(origin)~=3
                error('TIGRE:ArbitrarySourceDetectorFixedObject:InvalidInput','origin_mm should have 3 values');
            end
        case 'use_center_correction'
            centre_correction=logical(varargin{k+1});
        otherwise
            error('TIGRE:ArbitrarySourceDetectorFixedObject:InvalidInput','Unknown option ''%s''',varargin{k});
    end
end
end
