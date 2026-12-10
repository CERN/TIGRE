function [res,errorL2]=FBP(proj,geo,angles,varargin)
%FBP solves parallel-beam CT image reconstruction using filtered
% backprojection (FBP). For cone-beam data, use FDK.
%
%   FBP(PROJ,GEO,ANGLES) solves the reconstruction problem
%   using the projection data PROJ taken over ANGLES angles, corresponding
%   to the geometry described in GEO. GEO.mode must be 'parallel'.
%
%   FBP(PROJ,GEO,ANGLES,OPT,VAL,...) uses options and values for solving. The
%   possible options in OPT are:
%
%   'filter': selection of filter. Default 'ram-lak' (ramp)
%              options are:
%                  'ram-lak' (ramp)
%                  'shepp-logan'
%                  'cosine'
%                  'hamming'
%                  'hann'
%
%   'parker': adds Parker weights for short scans. Default false
%
%   'truncation', 'truncationwidth', 'truncationmu': truncation
%              correction, as in FDK. Default 'reflect'; 'none' turns it off.
%
% OUTPUTS:
%
%    [img]                       will output the reconstructed image
%    [img,errorL2]               will also output the L2 norm of the
%                                residual, norm(proj - Ax(img))
%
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
% Coded by:           Kyungsang Kim, modified by Ander Biguri 
%--------------------------------------------------------------------------

% Assertion exploiting lazy evaluation
if isfield(geo,'mode') && ~strcmpi(geo.mode,'parallel')
     assert(false,'Only use FBP for parallel beam CT')
end
geo=checkGeo(geo,angles);

[filter,parker,truncation]=parse_inputs(proj,geo,angles,varargin);
geo.filter=filter;

%Input is data,geosize,angles



if size(geo.offDetector,2)==1
    offset=repmat(geo.offDetector,[1 size(angles,2)]);
else
    offset=geo.offDetector;
end


%% Weight
%proj=data
proj=permute(proj,[2 1 3]);

%% filter
proj_filt = filtering(proj,geo,angles,parker,truncation);
%RMFIELD Remove fields from a structure array.
geo=rmfield(geo,'filter');
%% backproject

res=Atb((proj_filt),geo,angles)*geo.DSO(1)/geo.DSD(1); 


if nargout>1
     % proj was permuted to [u v angle] above; Ax returns [v u angle].
     residual=permute(proj,[2 1 3])-Ax(res,geo,angles);
     errorL2=norm(residual(:));
end

end

function [filter, parker, truncation]=parse_inputs(proj,geo,alpha,argin)
opts=     {'filter','parker','truncation','truncationwidth','truncationmu'};
defaults=ones(length(opts),1);
% Check inputs
nVarargs = length(argin);
if mod(nVarargs,2)
    error('TIGRE:FBP:InvalidInput','Invalid number of inputs')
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
    % if one option isnot default, then extranc value from input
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
        % % % % % % % Verbose
        case 'parker'
            if default
                parker=0;
            else
                parker=val;
            end
        case 'truncation'
            if default
                truncation.method='reflect';
            else
                if ~ischar(val) || ~any(strcmpi(val, {'none','reflect','cylinder','edge'}))
                    error('TIGRE:FBP:InvalidInput','truncation must be ''none'', ''reflect'', ''cylinder'' or ''edge''')
                end
                truncation.method=lower(val);
            end
        case 'truncationwidth'
            if default
                truncation.width=[]; % filtering.m: 1/15 for 'reflect', 0.5 for the others
            else
                if ~isscalar(val) || val < 0
                    error('TIGRE:FBP:InvalidInput','truncationwidth must be 0 or more (a fraction of the detector width)')
                end
                truncation.width=val;
            end
        case 'truncationmu'
            if default
                truncation.mu=0.02;
            else
                truncation.mu=val;
            end
           
        case 'filter'
            if default
                filter='ram-lak';
            else
                if  ~ischar( val)
                    error('CBCT:FDK:InvalidInput','Invalid filter')
                end
                filter=val;
            end
       
        otherwise
            error('CBCT:FDK:InvalidInput',['Invalid input name:', num2str(opt),'\n No such option in FAK()']);
    end
end

end