function [res]=FDK(proj,geo,angles,varargin)
%FDK solves Cone Beam CT image reconstruction using the Feldkamp, Davis
% and Kress algorithm (filtered backprojection) 
%
%   FDK(PROJ,GEO,ANGLES) solves the reconstruction problem
%   using the projection data PROJ taken over ANGLES angles, corresponding
%   to the geometry described in GEO.
%
%   FDK(PROJ,GEO,ANGLES,OPT,VAL,...) uses options and values for solving. The
%   possible options in OPT are:
%
%   'parker': adds parker weights for limited angle scans. Default TRUE
%
%   'wang': adds detector offset weights. Default TRUE
%
%   'truncation': truncation correction, for objects wider than the
%              detector: before the ramp filter, each detector row is
%              continued past both edges instead of padded with zeros, which
%              would give a bright ring at the edge of the field of view.
%              'reflect' (the default): Ohnesorge et al. 2000
%              (doi:10.1118/1.598855), as in their
%              paper: on edges that are truncated (above about 5 mm of
%              water), the row reflected through its edge value (2*edge
%              minus the values inside), with a cos^0.75 taper, over at most
%              'truncationwidth'. 'cylinder': the projection
%              of a cylinder of attenuation 'truncationmu' matching the row's
%              value and slope at the edge (Hsieh et al. 2004,
%              doi:10.1118/1.1776673). 'edge': the
%              edge value, fading to zero; it continues heavily truncated
%              rows too far, which darkens the image. 'none' turns it off
%              (plain FDK).
%              When the object fits on the detector, the rows end near zero
%              and so does the extension.
%
%   'truncationwidth': how far the rows are continued at most, as a
%              fraction of the detector width. Default 0.35. (Ohnesorge et al.
%              used about 1/15, which leaves heavily truncated scans, such as
%              small-field CBCT, too bright.)
%
%   'truncationmu': attenuation of the 'cylinder' model, in the inverse of
%              the geometry's length unit. Default 0.02 (water, per mm, at
%              about 70 keV). Too large a value corrects too little (the ring
%              partly comes back); too small a value corrects a little too
%              much. Change it for objects that are not mostly water, or
%              geometries not in mm.
%
%   'filter': selection of filter. Default 'ram-lak' (ramp)
%              options are: 
%                  'ram-lak' (ramp)
%                  'shepp-logan'
%                  'cosine'
%                  'hamming'  
%                  'hann'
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
%                     and
%                     https://www.mathworks.com/matlabcentral/fileexchange/view_license?file_info_id=35548
%
% Contact:            tigre.toolbox@gmail.com
% Codes:              https://github.com/CERN/TIGRE/
% Coded by:           Kyungsang Kim, modified by Ander Biguri, Brandon Nelson 
%--------------------------------------------------------------------------
[filter,parker,dowang,gpuids,truncation]=parse_inputs(angles,varargin);

geo=checkGeo(geo,angles);
geo.filter=filter;

if dowang && ~any(axisOffset(geo))
    dowang=false; % the detector is centred on the rotation axis
end
if dowang && (max(angles(1,:))-min(angles(1,:)) < 2*pi-1.5*max(abs(diff(angles(1,:)))))
    % Wang's displaced-detector weights assume a FULL circle: they ramp one
    % side of the detector down and rely on the opposing (beta+pi) views to
    % bring the coverage back to uniform. On a short scan those views do not
    % exist and the ramp survives in the image as one-sided shading. Same
    % short-scan test as the Parker default in parse_inputs.
    warning('FDK: short scan, Wang detector-offset weights not applied (they assume a full 360-degree circle)');
    dowang=false;
end
if dowang
    % Wang weights, each projection with its own detector offset, and zeros on the short side of the
    % detector so that the filtered projections reach the whole field of view
    [proj, geo] = wangWeights(proj, geo);
end

offset=geo.offDetector; % 2xN after checkGeo

%% Weight
proj=permute(proj,[2 1 3]);
for ii=1:size(angles,2)
    
    us = ((-geo.nDetector(1)/2+0.5):1:(geo.nDetector(1)/2-0.5))*geo.dDetector(1) + offset(1,ii);
    vs = ((-geo.nDetector(2)/2+0.5):1:(geo.nDetector(2)/2-0.5))*geo.dDetector(2) + offset(2,ii);
    [uu,vv] = meshgrid(us,vs); % detector
    
    % Create weight according to each detector element
    w = (geo.DSD(ii))./sqrt((geo.DSD(ii))^2+uu.^2 + vv.^2);
    
    % Multiply the weights with projection data
    proj(:,:,ii) = proj(:,:,ii).*w';
end
%% Fourier transform based filtering
proj = filtering(proj,geo,angles,parker,truncation);

% RMFIELD Remove fields from a structure array.
geo=rmfield(geo,'filter');
%% backproject
%%%
% [proj, w] = preweighting(proj,geo);
% imshow(w,[])
%%%
res=Atb((proj),geo,angles, 'gpuids', gpuids); % Weighting is inside


end

function off = axisOffset(geo)
% Per projection: how far the detector centre is from where the ray through the rotation axis meets the
% detector, along u (mm). offDetector moves the detector; COR moves source and detector together, which
% moves that ray by COR*DSD/DSO.
off = geo.offDetector(1,:) + geo.DSD./geo.DSO.*geo.COR;
end


function [zproj, zgeo] = wangWeights(proj, geo)
% Wang's weights for a detector displaced to one side of the rotation axis, each projection with its own
% offset, COR, DSD and DSO. Pads the short side of the detector with zeros, so that the filtered
% projections reach the whole field of view. A pixel at distance t from the axis ray (at the isocentre,
% positive on the long side) gets twice 0 / 0.5*(1+sin(pi/2*atan(t/DSO)/atan(T/DSO))) / 1 for
% t < -T / |t| <= T / t > T, where T is how far the detector reaches on its short side: the least of all
% projections, so that the weights of a ray and of the same ray seen from the other side add up to 2 also
% when the offset changes.
% Same as _wang_weights in Python's single_pass_algorithms.py.
% Ref: Wang, Ge. X-ray micro-CT with a displaced detector array. Medical Physics, 2002, 29(7):1634-1636.
off = axisOffset(geo);
if mean(off) > 0
    side = 1;  % the side the detector is moved to
else
    side = -1;
end
du = geo.dDetector(1);
pad = fix(max(0, max(2*side*off))/du); % columns that make the longest projection symmetric
nu = geo.nDetector(1);
reach = geo.sDetector(1)/2 - side*off; % how far each projection reaches on the short side, mm
bigT = min(abs(reach.*geo.DSO./geo.DSD)); % the same ramp for all projections, at the isocentre

zgeo = geo;
zgeo.nDetector(1) = nu + pad;
zgeo.sDetector(1) = zgeo.nDetector(1)*du;
zgeo.offDetector(1,:) = geo.offDetector(1,:) - side*pad*du/2;
zproj = zeros(size(proj,1), nu+pad, size(proj,3), 'like', proj);
if side > 0
    cols = pad+1:nu+pad;
else
    cols = 1:nu;
end

uz = ((0:nu+pad-1) - (nu+pad)/2 + 0.5)*du;
for ii = 1:size(proj,3)
    dso = geo.DSO(ii);
    dsd = geo.DSD(ii);
    t = side*(uz + (zgeo.offDetector(1,ii) + dsd/dso*geo.COR(ii)))*dso/dsd;
    w = ones(1, nu+pad);
    ramp = abs(t) <= bigT;
    w(ramp) = 0.5*(sin((pi/2)*atan(t(ramp)/dso)/atan(bigT/dso)) + 1);
    w(t < -bigT) = 0;
    zproj(:,cols,ii) = proj(:,:,ii).*(2*w(cols));
end
end


function [filter, parker, wang, gpuids, truncation]=parse_inputs(angles,argin)

opts =  {'filter','parker','wang','gpuids','truncation','truncationwidth','truncationmu'};
defaults=ones(length(opts),1);

% Check inputs
nVarargs = length(argin);
if mod(nVarargs,2)
    error('TIGRE:FDK:InvalidInput','Invalid number of inputs')
end

% check if option has been passed as input
for ii=1:2:nVarargs
    ind=find(ismember(opts,lower(argin{ii})));
    if ~isempty(ind)
        defaults(ind)=0;
    end
end

for ii=1:length(opts)
    opt=opts{ii};
    default=defaults(ii);
    % if one option is not default, then extract value from input
    if default==0
        ind=double.empty(0,1);jj=1;
        while isempty(ind)
            ind=find(isequal(opt,lower(argin{jj})));
            jj=jj+1;
        end

        if isempty(ind)
            error('CBCT:FDK:InvalidInput',['Optional parameter "' argin{jj} '" does not exist' ]); 
        end
        val=argin{jj};
    end
    
    switch opt
        case 'parker'
            if default
                if size(angles,1)==1 || (all(angles(2,:)==0) && all(angles(3,:)==0))
                    parker=max(angles(1,:))-min(angles(1,:))<(2*pi-1.5*max(abs(diff(angles(1,:)))));
                else
                    parker=false;
                end
            else
                parker=val;
            end
        case 'wang'
            if default
                wang=true;
            else
                wang=val;
            end
        case 'filter'
            if default
                filter='ram-lak';
            else
                if  ~ischar( val)
                    error('TIGRE:FDK:InvalidInput','Invalid filter')

                end
                filter=val;
            end
        case 'gpuids'
            if default
                gpuids = GpuIds();
            else
                gpuids = val;
            end
        case 'truncation'
            if default
                truncation.method = 'reflect';
            else
                if ~ischar(val) || ~any(strcmpi(val, {'none','reflect','cylinder','edge'}))
                    error('TIGRE:FDK:InvalidInput','truncation must be ''none'', ''reflect'', ''cylinder'' or ''edge''')
                end
                truncation.method = lower(val);
            end
        case 'truncationwidth'
            if default
                truncation.width = 0.35;
            else
                if ~isscalar(val) || val < 0
                    error('TIGRE:FDK:InvalidInput','truncationwidth must be 0 or more (a fraction of the detector width)')
                end
                truncation.width = val;
            end
        case 'truncationmu'
            if default
                truncation.mu = 0.02;
            else
                truncation.mu = val;
            end
       
        otherwise
            error('TIGRE:FDK:InvalidInput',['Invalid input name:', num2str(opt),'\n No such option in FDK()']);
    end
end
end
