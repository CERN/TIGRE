function [proj, indices] = loadRTKProjections(filepath, varargin)
%LOADRTKPROJECTIONS Load the projections of a scan in RTK's format, as line integrals.
%
%   [PROJ, INDICES] = loadRTKProjections(FILEPATH) loads the projections in
%   FILEPATH (.mha or .mhd) and converts them to line integrals. PROJ is
%   single, of size [nv nu N] (TIGRE's proj(v, u, angle)), in the order the
%   projections are stored in the file. INDICES says which projections of
%   the file were loaded.
%
%   loadRTKProjections(FILEPATH, OPT, VAL, ...) uses options and values:
%       'I0': the intensity of the unattenuated beam, used to convert the
%             projections to line integrals, -log(I/I0). Default: the
%             largest value in the projections plus 1. Projections stored
%             as floating-point numbers are taken to be line integrals
%             already and are not converted, unless 'I0' is given.
%       'sampling', 'num_angles', 'sampling_step': which projections to
%             load, as in RTKDataLoader.
%
%   See also RTKDataLoader, readMetaImage

[I0, sampling, num_angles, sampling_step] = parse_inputs(varargin);

[data, ~] = readMetaImage(filepath);
if ndims(data) > 3
    error('TIGRE:RTKDataLoader:dims', '%s: expected a stack of 2D projections', filepath);
end
indices = sampling_indices(size(data, 3), sampling, num_angles, sampling_step);
nv = size(data, 2);
nu = size(data, 1);

if isempty(I0) && isfloat(data)
    fprintf('%s: stored as floating-point numbers, taken to be line integrals already.\n', filepath);
    proj = single(permute(data(:, :, indices), [2 1 3]));
    return
end

if isinteger(data)
    saturated = 0;
    for ii = indices
        saturated = saturated + nnz(data(:, :, ii) == intmax(class(data)));
    end
    if saturated
        warning('TIGRE:RTKDataLoader:saturated', ...
            ['%d pixels (%.1f %%) are at the largest value their type can store (%d): the detector ' ...
             'or the file was saturated there, so their line integrals are too small.'], ...
            saturated, 100 * saturated / (nu * nv * numel(indices)), intmax(class(data)));
    end
end
if isempty(I0)
    I0 = 0;
    for ii = indices
        I0 = max(I0, double(max(max(data(:, :, ii)))));
    end
    I0 = I0 + 1;
end

proj = zeros(nv, nu, numel(indices), 'single');
nonpositive = 0;
above = 0;
for jj = 1:numel(indices) % one projection at a time, to keep memory low
    p = single(data(:, :, indices(jj)))';
    nonpositive = nonpositive + nnz(p <= 0);
    above = above + nnz(p > I0);
    proj(:, :, jj) = -log(max(p, 1) / single(I0));
end
if nonpositive
    warning('TIGRE:RTKDataLoader:zeros', '%d pixels are zero or negative: they are set to 1 before taking the log.', nonpositive);
end
if above
    warning('TIGRE:RTKDataLoader:aboveI0', '%d pixels are brighter than I0 = %g: their line integrals are negative.', above, I0);
end
end


function indices = sampling_indices(n, sampling, num_angles, sampling_step)
% Which of the n projections to load, as in the other TIGRE data loaders.
if isempty(num_angles)
    num_angles = n;
end
switch lower(sampling)
    case 'equidistant'
        indices = 1:max(1, round(n / num_angles)):n;
    case 'continuous'
        indices = 1:min(num_angles, n);
    case 'step'
        indices = 1:sampling_step:n;
    otherwise
        error('TIGRE:RTKDataLoader:sampling', 'sampling type not understood, must be equidistant, step or continuous');
end
end


function [I0, sampling, num_angles, sampling_step] = parse_inputs(argin)
I0 = [];
sampling = 'equidistant';
num_angles = [];
sampling_step = 1;
if mod(numel(argin), 2)
    error('TIGRE:RTKDataLoader:InvalidInput', 'Invalid number of inputs');
end
for ii = 1:2:numel(argin)
    switch lower(argin{ii})
        case 'i0'
            I0 = argin{ii+1};
        case 'sampling'
            sampling = argin{ii+1};
        case 'num_angles'
            num_angles = argin{ii+1};
        case 'sampling_step'
            sampling_step = argin{ii+1};
        otherwise
            error('TIGRE:RTKDataLoader:InvalidInput', 'Optional parameter "%s" does not exist', argin{ii});
    end
end
end
