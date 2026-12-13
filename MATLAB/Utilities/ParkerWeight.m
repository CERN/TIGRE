function data=ParkerWeight(data,geo,angles,q)


%Wesarg, Stefan, Matthias Ebert, and Thomas Bortfeld. 
% "Parker weights revisited." Medical physics 29.3 (2002): 372-378.

% @article{wesarg2002parker,
%   title={Parker weights revisited},
%   author={Wesarg, Stefan and Ebert, Matthias and Bortfeld, Thomas},
%   journal={Medical physics},
%   volume={29},
%   number={3},
%   pages={372--378},
%   year={2002},
%   publisher={American Association of Physicists in Medicine}
% }
angles = angles(1,:); % the rotation angle, also for 3xN angles
n = numel(angles);
us = -geo.sDetector(1)/2+geo.dDetector(1)/2:geo.dDetector(1):geo.sDetector(1)/2-geo.dDetector(1)/2;
dsd = geo.DSD.*ones(1,n);
dso = geo.DSO.*ones(1,n);
off = geo.offDetector(1,:).*ones(1,n);
if isfield(geo,'COR')
    cor = geo.COR.*ones(1,n);
else
    cor = zeros(1,n);
end
shifted = any(off~=0) || any(cor~=0) || any(dsd~=dsd(1));
if ~shifted
    alphas = repmat(atan(us/mean(geo.DSD)), n, 1);
else
    % fan angle of each column of each projection, from the ray through the rotation axis: offDetector
    % moves the detector, COR moves the source and the detector (that ray then meets the detector at
    % -COR*DSD/DSO from the point closest to the source)
    alphas = atan((us + off')./dsd') + atan(cor'./dso');
end
% if angles are incremental, flip alpha in the left-right direction. The direction is that of the whole
% scan: a real gantry can step back by a few thousandths of a degree where it stops
if angles(end)>=angles(1)
   alphas=-alphas;
end
% half the fan angle
if ~shifted
    delta = abs(alphas(1,end)-alphas(1,1))/2;
else
    delta = max(abs(alphas(:)));
end
totangles=abs(angles(end)-angles(1));
if totangles>=2*pi
   warning('Computing Parker weights for scanning angle equal or bigger than 2*pi. Consider disabling Parker weights.') 
end
if totangles<pi+2*delta
    warning('TIGRE:ParkerWeight:shortScan', ['The scan covers %.1f degrees, less than 180 degrees plus ' ...
        'the fan angle (%.1f degrees): rays near the edges of the fan have no opposite ray. ' ...
        'Parker weights are still applied; expect errors near the edge of the field of view.'], ...
        rad2deg(totangles), rad2deg(pi+2*delta));
end
epsilon=max(totangles-(pi+2*delta),0);



for ii=1:size(data,3)
    beta=abs(angles(ii)-angles(1)); % make sure beta always starts from 0 to totangles
    alpha=alphas(ii,:);
     w=0.5*(S(beta./b(alpha,delta,epsilon,q)-0.5)+S((beta-2*delta+2*alpha-epsilon)./b(alpha,delta,epsilon,q)+0.5)...
         -S((beta-pi+2*alpha)./b(-alpha,delta,epsilon,q)-0.5) ...
          -S((beta-pi-2*delta-epsilon)./b(-alpha,delta,epsilon,q)+0.5)...
          );
     data(:,:,ii)=data(:,:,ii).*repmat(w,[size(data,1),1]);
end

end

function w=S(beta)
w=zeros(size(beta));
w(beta<=-0.5)=0;
w(abs(beta)<0.5)=0.5*(1+sin(pi*beta(abs(beta)<0.5)));
w(beta>=0.5)=1;
end
function res=B(alpha,delta,epsilon)
    res=2*delta-2*alpha+epsilon;
end
function res=b(alpha,delta,epsilon,q)
    res=q*B(alpha,delta,epsilon);
end
