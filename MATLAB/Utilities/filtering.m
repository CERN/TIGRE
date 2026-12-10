function [ proj ] = filtering(proj,geo,angles,parker)
%FILTERING Summary of this function goes here
%   Detailed explanation goes here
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

if parker
	proj = permute(ParkerWeight(permute(proj,[2 1 3]),geo,angles,parker),[2 1 3]);
end 
% weight of each projection: its share of the angle range
w = angularWeights(angles,parker);

filt_len = max(64,2^nextpow2(2*geo.nDetector(1)));
[ramp_kernel] = ramp_flat(filt_len);

d = 1; % cut off (0~1)
[filt] = Filter(geo.filter, ramp_kernel, filt_len, d);
filt = repmat(filt',[1 geo.nDetector(2)]);

for ii=1:size(angles,2)
    
    fproj = (zeros(filt_len,geo.nDetector(2),'single'));
    
    fproj(round(filt_len/2-geo.nDetector(1)/2+1):round(filt_len/2+geo.nDetector(1)/2),:) = proj(:,:,ii);
    
    fproj = fft(fproj);   
    
    fproj = fproj.*filt;
    
    fproj = (real(ifft(fproj)));
    
    proj(:,:,ii) = fproj(round(end/2-geo.nDetector(1)/2+1):round(end/2+geo.nDetector(1)/2),:)/2/geo.dDetector(1)*w(ii)/2*(geo.DSD(ii)/geo.DSO(ii));
    
end

proj=permute(proj,[2 1 3]);
end

function [h, nn] = ramp_flat(n)
nn = (-(n/2):(n/2-1))';
h = zeros(size(nn),'single');
h(n/2+1) = 1 / 4;
odd = mod(nn,2) == 1;
h(odd) = -1 ./ (pi * nn(odd)).^2;
end


function [filt] = Filter(filter, kernel, order, d)

f_kernel = abs(fft(kernel))*2;
filt = f_kernel(1:order/2+1)';
w = 2*pi*(0:size(filt,2)-1)/order;   % frequency axis up to Nyquist 

switch lower(filter)
    case 'ram-lak'
        % Do nothing
    case 'shepp-logan'
        % be careful not to divide by 0:
        filt(2:end) = filt(2:end) .* (sin(w(2:end)/(2*d))./(w(2:end)/(2*d)));
    case 'cosine'
        filt(2:end) = filt(2:end) .* cos(w(2:end)/(2*d));
    case 'hamming'  
        filt(2:end) = filt(2:end) .* (.54 + .46 * cos(w(2:end)/d));
    case 'hann'
        filt(2:end) = filt(2:end) .*(1+cos(w(2:end)./d)) / 2;
    otherwise
        disp(filter);
        error('Invalid filter selected.');
end

filt(w>pi*d) = 0;                      % Crop the frequency response
filt = [filt , filt(end-1:-1:2)];    % Symmetry of the filter
return

end

function w = angularWeights(angles,parker)
% Weight of each projection in FDK's backprojection: its share of the angle range.
% Each projection gets half the angle between its two neighbours, so scans whose angles are not equally
% spaced (a gantry that speeds up and slows down, repeated angles) are weighted right. At the ends of a
% short scan a projection gets the angle to its one neighbour; on a full circle the steps wrap around
% 2*pi. With Parker weights, which make the redundant rays add up to one, the weight is twice the step;
% without, the steps are scaled to add up to 2*pi. For equally spaced angles these are 2*step and
% 2*pi/nangles. Same as angular_weights in Python's filtering.py.
a = angles(1,:);
n = numel(a);
if n < 2
    w = 2*pi*(1+(parker~=0))*ones(1,n);
    return
end
[s,order] = sort(a);
gaps = diff(s);
if 2*pi-(s(end)-s(1)) <= 1.5*max(gaps)
    % full circle (the same test as FDK's short-scan test): steps around 2*pi
    [s,order] = sort(mod(a,2*pi));
    gaps = diff([s, s(1)+2*pi]);
    step = (gaps+gaps([end 1:end-1]))/2;
else
    step = ([gaps(1) gaps]+[gaps gaps(end)])/2;
end
w = zeros(1,n);
w(order) = step;
if parker
    w = 2*w;
else
    w = w*(2*pi/sum(w));
end
end
