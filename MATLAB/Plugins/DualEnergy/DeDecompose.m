function [material1_proj, material2_proj, angles_out] = DeDecompose(proj_l, angles_l, proj_h, angles_h, varargin)
%DEDECOMPOSE Maps CBCT projections taken at two kVp settings to equivalent
%thicknesses of material1 and material2 using precalibrated transfer functions.
%
%   [m1, m2, angles] = DeDecompose(proj_l, angles_l, proj_h, angles_h, ...)
%
%   proj_l and angles_l are the projections and angles (radians) of the
%   low-kV scan; proj_h and angles_h those of the high-kV scan. Both scans
%   must have the same detector size. For each high-kV projection, the
%   low-kV projection at the same angle is found (see 'interpolation'), and
%   every pixel pair (L, H) is mapped to two thicknesses with third-degree
%   transfer functions whose coefficients come from the scanner's
%   calibration (Common/data/dual_energy_calibrations.json). Other
%   scanners, kV pairs or basis materials need calibration data added there.
%
%   m1 and m2 are the thicknesses of material1 and material2, projection by
%   projection, at the angles in angles (the high-kV angles, minus any
%   skipped with 'skip').
%
%   Optional arguments (name-value pairs, names not case sensitive):
%       'scanner'        calibration to use. Default 'VarianTrueBeam' (with
%                        a warning: results are only quantitative with your
%                        own scanner's calibration).
%       'kVl', 'kVh'     kV of the low- and high-kV scans. Default 80, 140.
%       'material1'      default 'Al'
%       'material2'      default 'PMMA'
%       'interpolation'  how to get the low-kV projection at a high-kV angle:
%           'nearest'  the low-kV projection with the closest angle (default)
%           'linear'   linear interpolation between the two low-kV
%                      projections either side of the angle
%           'skip'     like 'nearest', but high-kV projections with no
%                      low-kV projection within 'tolerance' are skipped
%       'tolerance'      for 'skip', the largest angle difference in
%                        radians. Default: half the low-kV angular step.
%
%   Method: Keeler A. et al., Technical note: TIGRE-DE for the creation of
%   virtual monoenergetic images from dual-energy cone-beam CT, Med Phys
%   2024, https://doi.org/10.1002/mp.17002 (citeme('TIGRE-DE')).
%
%   Coded by: Andrew Keeler
%   Contact: akeeler@luc.edu
%   Date: February 28, 2024

opts = parse_inputs(varargin);

calibration_data = jsondecode(fileread(data_file('dual_energy_calibrations.json')));
if ~isfield(calibration_data, opts.scanner)
    error('TIGRE:DeDecompose:InvalidInput', 'Scanner %s has no calibration data. Scanners with calibration data: %s', ...
        opts.scanner, strjoin(fieldnames(calibration_data)', ', '));
end
scanner_data = calibration_data.(opts.scanner);
calibration_pair = sprintf('V_%d_%d', round(opts.kVl), round(opts.kVh));
if ~isfield(scanner_data, calibration_pair)
    error('TIGRE:DeDecompose:InvalidInput', 'No calibration for %d and %d kV for scanner %s. Calibrated kV pairs: %s', ...
        round(opts.kVl), round(opts.kVh), opts.scanner, strrep(strjoin(fieldnames(scanner_data)', ', '), 'V_', ''));
end
pair_data = scanner_data.(calibration_pair);
for material = {opts.material1, opts.material2}
    if ~isfield(pair_data, material{1})
        error('TIGRE:DeDecompose:InvalidInput', '%s is not (yet) a supported material for scanner %s at %d and %d kV. Supported materials: %s', ...
            material{1}, opts.scanner, round(opts.kVl), round(opts.kVh), strjoin(fieldnames(pair_data)', ', '));
    end
end
c = pair_data.(opts.material1);
d = pair_data.(opts.material2);

if size(proj_h,1) ~= size(proj_l,1) || size(proj_h,2) ~= size(proj_l,2)
    error('TIGRE:DeDecompose:SizeMismatch', 'High- and low-kV projections must have the same size (got %dx%d and %dx%d).', ...
        size(proj_h,1), size(proj_h,2), size(proj_l,1), size(proj_l,2));
end
if numel(angles_h) ~= size(proj_h,3) || numel(angles_l) ~= size(proj_l,3)
    error('TIGRE:DeDecompose:SizeMismatch', 'There must be one angle per projection in each scan.');
end
tolerance = opts.tolerance;
if isempty(tolerance)
    tolerance = angular_step(angles_l)/2;
end

material1_proj = zeros(size(proj_h), 'like', proj_h);
material2_proj = zeros(size(proj_h), 'like', proj_h);
angles_out = zeros(1, numel(angles_h), 'like', angles_h);
kept = 0;
for k = 1:size(proj_h,3)
    L = proj_interp(proj_l, angles_l, angles_h(k), opts.interpolation, tolerance);
    if isempty(L)
        fprintf('No low-kV projection within %g rad of high-kV projection %d. Skipping.\n', tolerance, k);
        continue;
    end
    H = proj_h(:,:,k);
    kept = kept + 1;
    % map each pixel pair (L, H) to equivalent thicknesses
    material1_proj(:,:,kept) = c(1)*L + c(2)*H + c(3)*L.^2 + c(4)*L.*H + c(5)*H.^2 + c(6)*L.^3 + c(7)*H.*L.^2 + c(8)*L.*H.^2 + c(9)*H.^3;
    material2_proj(:,:,kept) = d(1)*L + d(2)*H + d(3)*L.^2 + d(4)*L.*H + d(5)*H.^2 + d(6)*L.^3 + d(7)*H.*L.^2 + d(8)*L.*H.^2 + d(9)*H.^3;
    angles_out(kept) = angles_h(k);
end
material1_proj = material1_proj(:,:,1:kept);
material2_proj = material2_proj(:,:,1:kept);
angles_out = angles_out(1:kept);
end

function file = data_file(name)
% Common/data, found from this file's location (works from any current folder)
file = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'Common', 'data', name);
if ~exist(file, 'file')
    error('TIGRE:DeDecompose:MissingData', 'Calibration data not found: %s', file);
end
end

function step = angular_step(angles)
a = sort(mod(angles(:), 2*pi));
if numel(a) < 2
    step = 2*pi;
else
    step = median(diff(a));
end
end

function opts = parse_inputs(argin)
if mod(numel(argin), 2)
    error('TIGRE:DeDecompose:InvalidInput', 'Optional arguments must be name-value pairs.');
end
opts = struct('scanner', '', 'kVl', 80, 'kVh', 140, 'interpolation', 'nearest', ...
              'tolerance', [], 'material1', '', 'material2', '');
names = fieldnames(opts);
for ii = 1:2:numel(argin)
    if ~ischar(argin{ii}) && ~isstring(argin{ii})
        error('TIGRE:DeDecompose:InvalidInput', 'Option names must be text.');
    end
    match = strcmpi(names, argin{ii});
    if ~any(match)
        error('TIGRE:DeDecompose:InvalidInput', 'Invalid option "%s". Options: %s', char(argin{ii}), strjoin(names', ', '));
    end
    opts.(names{match}) = argin{ii+1};
end
for name = {'scanner', 'interpolation', 'material1', 'material2'}
    if ~ischar(opts.(name{1})) && ~isstring(opts.(name{1}))
        error('TIGRE:DeDecompose:InvalidInput', '%s must be text.', name{1});
    end
    opts.(name{1}) = char(opts.(name{1}));
end
for name = {'kVl', 'kVh'}
    if ~isnumeric(opts.(name{1})) || ~isscalar(opts.(name{1}))
        error('TIGRE:DeDecompose:InvalidInput', '%s must be a number.', name{1});
    end
end
if ~isempty(opts.tolerance) && (~isnumeric(opts.tolerance) || ~isscalar(opts.tolerance) || opts.tolerance < 0)
    error('TIGRE:DeDecompose:InvalidInput', 'tolerance must be a non-negative number (radians).');
end
opts.interpolation = lower(opts.interpolation);
if ~any(strcmp(opts.interpolation, {'nearest', 'linear', 'skip'}))
    error('TIGRE:DeDecompose:InvalidInput', 'interpolation must be ''nearest'', ''linear'' or ''skip''.');
end
if isempty(opts.scanner)
    warning(['You have not given a scanner for DE calibration. Dual Energy Calibration is strictly dependant on scanner calibration, ' ...
             'so do not use the results here for quantitative analysis. Assuming VarianTrueBeam']);
    opts.scanner = 'VarianTrueBeam';
end
if isempty(opts.material1)
    warning('Assuming Al for material1');
    opts.material1 = 'Al';
end
if isempty(opts.material2)
    warning('Assuming PMMA for material2');
    opts.material2 = 'PMMA';
end
end
