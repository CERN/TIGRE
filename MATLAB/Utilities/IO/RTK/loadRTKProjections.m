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
%       'convert': default true, convert the projections to line integrals.
%             false: return them as stored in the file (for example raw
%             detector counts), in their stored type.
%
%   See also RTKDataLoader, readMetaImage

[~, header] = readMetaImage(filepath, 'HeaderOnly', true);
dims = sscanf(header.DimSize, '%d')';
if numel(dims) > 3
    error('TIGRE:RTKDataLoader:dims', '%s: expected a stack of 2D projections', filepath);
end
dims(end+1:3) = 1;
[I0, convert, indices] = parse_inputs(dims(3), varargin);

[data, ~] = readMetaImage(filepath);
nv = size(data, 2);
nu = size(data, 1);

if ~convert
    proj = permute(data(:, :, indices), [2 1 3]);
    return
end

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


function [I0, convert, indices] = parse_inputs(n, argin)
% n: number of projections in the file. indices: which of them to load, as in the other TIGRE data loaders.
opts = {'i0','convert','sampling','num_angles','sampling_step'};
defaults = ones(length(opts),1);
% Check inputs
nVarargs = length(argin);
if mod(nVarargs,2)
    error('TIGRE:RTKDataLoader:InvalidInput','Invalid number of inputs')
end

% check if option has been passed as input
for ii=1:2:nVarargs
    ind = find(ismember(opts,lower(argin{ii})));
    if ~isempty(ind)
        defaults(ind) = 0;
    else
        error('TIGRE:RTKDataLoader:InvalidInput',['Optional parameter "' argin{ii} '" does not exist' ]);
    end
end

for ii=1:length(opts)
    opt = opts{ii};
    default = defaults(ii);
    % if one option is not default, then extract value from input
    if default==0
        jj = find(strcmpi(opt,argin(1:2:end)),1);
        val = argin{2*jj};
    end
    switch opt
        case 'i0'
            if default
                I0 = [];
            else
                I0 = val;
            end
        case 'convert'
            if default
                convert = true;
            else
                convert = val;
            end
        case 'sampling'
            if default
                sampling = 'equidistant';
            else
                if ~any(strcmpi(val,{'equidistant','step','continuous'}))
                    error('TIGRE:RTKDataLoader:InvalidInput','sampling type not understood, must be equidistant, step or continuous');
                end
                sampling = val;
            end
        case 'num_angles'
            if default
                num_angles = n;
            else
                num_angles = val;
            end
        case 'sampling_step'
            if default
                sampling_step = 1;
            else
                sampling_step = val;
            end
    end
end

if strcmpi(sampling,'equidistant')
    % exactly num_angles projections, spread evenly over the scan
    indices = round(linspace(1,n,min(num_angles,n)));
elseif strcmpi(sampling,'continuous')
    indices = 1:min(num_angles,n);
else
    indices = 1:sampling_step:n;
end
end
