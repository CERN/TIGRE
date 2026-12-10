function [ proj ] = filtering(proj,geo,angles,parker,truncation)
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
% truncation correction: struct with method ('none', 'reflect', 'cylinder' or 'edge'), width (the most it
% continues each row past each edge, as a fraction of the detector width; empty: 1/15 for 'reflect', as
% Ohnesorge et al., 0.5 for the others) and mu (attenuation of the 'cylinder' model). See rowExtension.
% Without it, zero padding, as plain FDK.
if nargin<5 || isempty(truncation)
    truncation = struct('method','none','width',0,'mu',0.02);
end
nu = geo.nDetector(1);
if strcmpi(truncation.method,'none')
    ext = 0;
else
    if ~isfield(truncation,'width') || isempty(truncation.width)
        if strcmpi(truncation.method,'reflect')
            truncation.width = 1/15;
        else
            truncation.width = 0.5;
        end
    end
    ext = round(truncation.width*nu);
end

filt_len = max(64,2^nextpow2(2*nu));
while min(round(filt_len/2-nu/2+1)-1, filt_len-round(filt_len/2+nu/2)) < ext
    filt_len = 2*filt_len; % room for the extension on both sides (the default, 0.5, always fits)
end
first = round(filt_len/2-nu/2+1);
last = round(filt_len/2+nu/2);
k = (1:ext)';
if strcmpi(truncation.method,'reflect')
    fall = ones(ext,1); % tapered by the reflection's own length, in rowExtension
elseif strcmpi(truncation.method,'cylinder')
    fall = ones(ext,1); % the cylinder falls to zero by itself; brought to zero over the last fifth of ext if not
    tail = k > 0.8*ext;
    fall(tail) = 0.5*(1+cos(pi*(k(tail)-0.8*ext)/(0.2*ext+1)));
else
    fall = 0.5*(1+cos(pi*k/(ext+1))); % from almost 1 to almost 0
end
[ramp_kernel] = ramp_flat(filt_len);

d = 1; % cut off (0~1)
[filt] = Filter(geo.filter, ramp_kernel, filt_len, d);
filt = repmat(filt',[1 geo.nDetector(2)]);

for ii=1:size(angles,2)
    
    fproj = (zeros(filt_len,geo.nDetector(2),'single'));
    
    fproj(first:last,:) = proj(:,:,ii);
    if ext > 0
        % continue each row past the detector's edges instead of leaving zeros there
        du = geo.dDetector(1)*geo.DSO(ii)/geo.DSD(ii); % pixel size at the isocentre
        n = min(nu, max(ext+1, 8));
        fproj(last+1:last+ext,:) = rowExtension(fproj(last:-1:last-n+1,:), truncation, ext, fall, du, nu);
        fproj(first-ext:first-1,:) = flipud(rowExtension(fproj(first:first+n-1,:), truncation, ext, fall, du, nu));
    end
    
    fproj = fft(fproj);   
    
    fproj = fproj.*filt;
    
    fproj = (real(ifft(fproj)));
    
    proj(:,:,ii) = fproj(round(end/2-geo.nDetector(1)/2+1):round(end/2+geo.nDetector(1)/2),:)/2/geo.dDetector(1)*w(ii)/2*(geo.DSD(ii)/geo.DSO(ii));
    
end

proj=permute(proj,[2 1 3]);
end

function e = rowExtension(inner, truncation, ext, fall, du, nu)
% Truncation correction for one edge of a projection: the ext values outside the edge (the first one next
% to it), for every row. inner holds the measured samples going inwards from the edge (inner(1,:) at it).
% Same as _row_extension in Python's filtering.py.
%   'edge': the edge value times a half cosine falling to zero over ext pixels.
%   'reflect': Ohnesorge et al., Med. Phys. 27(1):39-46, 2000, doi:10.1118/1.598855 (TIGRE.bib:
%       Ohnesorge2000truncation), Eqs. (1)-(5): only edges whose last nu/100
%       samples average more than 0.1 (about 5 mm of water); there, k pixels outside goes 2*edge - (the value
%       k pixels inside), up to the first pixel inside that is more than twice the edge value, times a
%       cos^0.75 taper from 1 on the first pixel outside to 0 on the last one filled.
%   'cylinder': the projection of a cylinder of attenuation truncation.mu whose projection has the value
%       and slope of a line fitted to the last 8 samples (the local fit of Hsieh et al., Med. Phys.
%       31(9):2385-2391, 2004, doi:10.1118/1.1776673, TIGRE.bib: Hsieh2004truncation, without their
%       correction across views), down to zero where the cylinder ends.
switch lower(truncation.method)
    case 'edge'
        e = fall.*inner(1,:);
    case 'reflect'
        e = zeros(ext, size(inner,2), 'like', inner);
        n = min(ext, size(inner,1)-1);
        s = inner(1,:);
        q = inner(2:n+1,:);
        len = sum(cumsum(q > 2*s, 1) == 0, 1); % before the first sample above twice the edge value
        kk = (1:n)';
        % Ohnesorge's Eq. (5): 1 on the first pixel outside, 0 on the last one the reflection fills
        taper = max(cos(pi/2*(kk-1)./max(len-1,1)), 0).^0.75 .* (kk <= len & len >= 2);
        % Eq. (1): the edge counts as truncated only if its last nu/100 samples are above 0.1
        nth = min(max(1, round(nu/100)), size(inner,1));
        gate = mean(inner(1:nth,:),1) > 0.1;
        e(1:n,:) = (2*s - q).*taper.*gate;
    case 'cylinder'
        mu = truncation.mu;
        m = min(8, size(inner,1));
        y = double(flipud(inner(1:m,:))); % outwards, the edge sample last
        x = ((0:m-1)' - (m-1)/2);
        % value and slope (outwards) of a line fitted to the samples, at their middle
        p0 = mean(y,1);
        if m > 1
            slope = sum(y.*x,1)/sum(x.^2)/du;
        else
            slope = zeros(1, size(y,2));
        end
        q = max(p0,0)/(2*mu); % half the chord through the cylinder there
        d = -slope.*q/(2*mu); % how far that point is beyond the cylinder's centre, outwards
        u = du*((1:ext)' + x(end)); % distance outwards from the middle of the fitted samples
        e = 2*mu*sqrt(max(q.^2 + d.^2 - (u + d).^2, 0)).*fall;
    otherwise
        error('TIGRE:filtering:InvalidInput','truncation must be ''none'', ''reflect'', ''cylinder'' or ''edge''')
end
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
