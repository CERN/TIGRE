function proj_out = proj_interp(proj_in, angles_in, target_angle, model, tolerance)
%PROJ_INTERP Low-kV projection at target_angle, from the projections proj_in
% taken at angles_in (radians), for DeDecompose.
%
%   model 'nearest': the projection with the closest angle.
%         'linear':  linear interpolation between the closest projection on
%                    each side of target_angle (the nearest one if there is
%                    none within two angular steps on the other side).
%         'skip':    like 'nearest', but returns [] if the closest angle is
%                    more than tolerance (radians) away.
%   Angles are compared modulo 2*pi, so 0 and 2*pi are the same angle.
%
%   Coded by: Andrew Keeler
%   Contact: akeeler@luc.edu
%   Date: February 28, 2024

% signed angle differences, wrapped to (-pi, pi]
delta = mod(angles_in(:) - target_angle + pi, 2*pi) - pi;
[dmin, idx] = min(abs(delta));

switch model
    case 'nearest'
        proj_out = proj_in(:,:,idx);
    case 'skip'
        if dmin > tolerance
            proj_out = [];
        else
            proj_out = proj_in(:,:,idx);
        end
    case 'linear'
        proj_out = proj_in(:,:,idx);
        if dmin == 0
            return
        end
        other = find(sign(delta) == -sign(delta(idx)));
        if isempty(other)
            return
        end
        [dother, j] = min(abs(delta(other)));
        a = sort(mod(angles_in(:), 2*pi));
        step = median(diff(a));
        if numel(a) > 1 && dmin + dother <= 2*step
            w = dmin/(dmin + dother);   % weight of the projection on the other side
            proj_out = (1 - w)*proj_in(:,:,idx) + w*proj_in(:,:,other(j));
        end
    otherwise
        error('TIGRE:DeDecompose:InvalidInput', 'Unknown interpolation model: %s', model);
end
end
