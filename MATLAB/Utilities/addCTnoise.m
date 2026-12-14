function proj=addCTnoise(proj, varargin)
%ADDCTNOISE adds realistic noise to CT projections
%   addCTnoise(PROJ):  adds Poisson and Gaussian noise to the input data.
%
%   addCTnoise(PROJ,OPTS,VAL,..): adds noise with OPT options.
%                                 Possible options are :
%   'Poisson' : changes the average photon count for Poisson noise. Default
%               value is 60000 (or max(proj)/5 if larger)
%   'Gaussian': changes the mean and standard deviation of the electronic
%               Gaussian noise. Default value is [0 0.5]
%   'Seed'    : seed of the random numbers: the same seed gives the same
%               noise. Default: a new seed every call, drawn from MATLAB's
%               random stream (so rng(...) makes a script reproducible).
%               Before TIGRE 3.3 the CUDA implementation always used the
%               same seed, so every call added exactly the same noise.
%   'Attenuation': linear attenuation coefficient, in 1/mm, of an image
%               value of 1. A ray gets Poisson*exp(-Attenuation*PROJ)
%               photons, so it sets how many photons the object absorbs,
%               and with it the noise:
%               - If you know the units of the image: 1 for 1/mm (as
%                 reconstructions of real scans), 0.1 for 1/cm, 0.018 for a
%                 density in g/cm^3 (water at 80 keV).
%               - If you know a material in it: its attenuation in 1/mm
%                 divided by its image value. In TIGRE's head phantom soft
%                 tissue is 0.4, so 0.0184/0.4 = 0.046.
%               - If you know neither: A/max(PROJ(:)), with A the attenuation
%                 of the thickest ray: about 4 for medical images, 2 for
%                 industrial ones. Compute it once for a whole dataset, not
%                 for each image, or small and large objects get the same
%                 relative noise.
%               If not given, it is 1/max(PROJ(:)), as before TIGRE 3.4: the
%               most attenuated ray always keeps 37% of the photons, whatever
%               the object. This is deprecated and gives a warning. In TIGRE 4
%               the default will be 1, with an error if the most attenuated
%               ray would then get less than one photon.
%
%   Rays that get less than one photon are set to one photon.
%
% The computation of the noise projection follows
% Adaptive-weighted total variation minimization for sparse data toward low-dose x-ray computed tomography image reconstruction
% doi: 10.1088/0031-9155/57/23/7923
% and references in that work.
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
%
% Contact:            tigre.toolbox@gmail.com
% Codes:              https://github.com/CERN/TIGRE/
% Coded by:           Ander Biguri
%--------------------------------------------------------------------------
%% parse inputs


opts=     {'Poisson','Gaussian', 'Implementation', 'Seed', 'Attenuation'};
defaults= [   1  ,  1  ,  1 , 1 , 1];

% Check inputs
nVarargs = length(varargin);
if mod(nVarargs,2)
    error('CBCT:addnoise:InvalidInput','Invalid number of inputs')
end

% check if option has been passed as input
for ii=1:2:nVarargs
    ind=find(ismember(opts,varargin{ii}));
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
            ind=find(isequal(opt,varargin{jj}));
            jj=jj+1;
        end
        val=varargin{jj};
    end
    
    switch opt
        case 'Poisson'
            if default
                I0=60000;
                if defaults(5) && any(proj(:)>I0)  % only without 'Attenuation'
                    I0=max(proj(:))/5;
                end
            else
                if ~isscalar(val);error('CBCT:addnoise:WrongInput','Input to Poisson should be scalar');end
                I0=val;
            end
            
            
        case 'Gaussian'
            if default
                m=0;
                sigma=0.5;
            else
                if (size(val,2)~=2);error('CBCT:addnoise:WrongInput','Input to Gaussian should be 1x2');end
                m=val(1);
                sigma=val(2);
            end
        
        case 'Implementation'
            if default
                implementation='cuda';
            else
                implementation=val;
            end

        case 'Seed'
            if default
                seed=randi([0, 2^31-1]);
            else
                if ~isscalar(val) || val<0 || val~=floor(val);error('CBCT:addnoise:WrongInput','Seed should be a non-negative integer');end
                seed=val;
            end

        case 'Attenuation'
            if default
                warning('TIGRE:deprecated',['addCTnoise without ''Attenuation'' scales the attenuation to the maximum of the projections, ' ...
                    'so the noise is not physical. Pass the attenuation, in 1/mm, of an image value of 1: 1 if your image is in 1/mm, ' ...
                    '0.046 for TIGRE''s head phantom, or 4/max(proj(:)) if you don''t know its units. In TIGRE 4 the default will be 1.']);
                attenuation=1/max(proj(:));
            else
                if ~isscalar(val) || ~(val>0);error('CBCT:addnoise:WrongInput','Attenuation should be a positive scalar');end
                attenuation=val;
            end
            
        otherwise
            error('CBCT:addnoise:InvalidInput',['Invalid input name:', num2str(opt),'\n No such option in addCTnoise()']);
    end
end

%% Add the noise
%//Lambert-Beer
Im=I0*exp(-attenuation*proj);

% Photon noise + electronic noise
if strcmp(implementation, 'matlab')
    previousRng=rng(seed);  % MATLAB's own generators: same seed, same noise; restore the caller's stream after
    if areTheseToolboxesInstalled({'MATLAB','Image Processing Toolbox'})
        %disp('Using Image Processing Toolbox');
        % imnoise takes the mean photon count of a double image times 1e-12
        Im=imnoise(double(Im)*1e-12,'poisson')*1e12;
        Im=single(Im+randn(size(Im)).*sigma + m);
    elseif areTheseToolboxesInstalled({'MATLAB','Statistics Toolbox'}) || areTheseToolboxesInstalled({'MATLAB','Statistics and Machine Learning Toolbox'})
        %disp('Using Statistics Toolbox');
        Im=poissrnd(Im)+randn(size(Im)).*sigma + m;
    else
        warning(['You don''t have Image Processing Toolbox nor Statistic Toolbox.',...
            java.lang.System.getProperty('line.separator').char,...
            'CUDA version is used.']);
        %disp('Using CUDA ..');
        Im=AddNoise(Im, m, sigma, seed);
    end
    rng(previousRng);
else % if implementation == 'cuda'
    %disp('Using CUDA');
    Im=AddNoise(Im, m, sigma, seed);
end
Im=max(Im,1);
proj=single(log(I0./Im)/attenuation);
end