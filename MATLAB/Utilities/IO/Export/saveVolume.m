function saveVolume(img, geo, filename, varargin)
%SAVEVOLUME saves a reconstructed volume, with its voxel size and position, to a file.
%   saveVolume(IMG, GEO, FILENAME) saves the volume IMG, of size GEO.nVoxel
%   and indexed IMG(x,y,z), to FILENAME. The format is chosen from the
%   extension of FILENAME:
%   - .nrrd: NRRD, header and data in one file.
%   - .nhdr: NRRD with the data in a separate file next to it, with the
%     same name and extension .raw (.raw.gz if compressed).
%   NRRD files open in 3D Slicer, StradView, ParaView, ITK/SimpleITK and
%   Python's pynrrd. More formats are planned: see
%   https://github.com/CERN/TIGRE/issues/979
%
%   Values are saved in the class of IMG (single for TIGRE reconstructions),
%   without conversion; logical arrays are saved as uint8. The file stores
%   the voxel size GEO.dVoxel and the position of the volume, centred on
%   GEO.offOrigin, in millimetres. If GEO.offOrigin changes with the angle,
%   the first one is used, with a warning. With GEO = [], the voxel size is 1
%   and the first voxel is at the origin. Existing files are overwritten.
%
%   The file's x, y and z axes are TIGRE's x, y and z axes (z is the rotation
%   axis), written as the left-posterior-superior space that medical software
%   expects. TIGRE has no patient orientation, so a viewer may show the volume
%   mirrored compared with the scanner's own reconstruction.
%
%   saveVolume(IMG, GEO, FILENAME, OPT, VAL, ...) uses options:
%   'Compress': true compresses the data with gzip. Smaller files, but much
%               slower to write and read. Default false.
%
%   Example:
%       img = FDK(proj, geo, angles);
%       saveVolume(img, geo, 'reconstruction.nrrd');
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

compress = false;
if mod(numel(varargin), 2)
    error('TIGRE:saveVolume:InvalidInput', 'Options must be given as name-value pairs');
end
for ii = 1:2:numel(varargin)
    switch lower(varargin{ii})
        case 'compress'
            compress = logical(varargin{ii+1});
        otherwise
            error('TIGRE:saveVolume:InvalidInput', 'Unknown option ''%s''', varargin{ii});
    end
end

% Type of the values, written as they are.
if islogical(img)
    img = uint8(img);
end
types = {'int8', 'int8'; 'uint8', 'uint8'; 'int16', 'int16'; 'uint16', 'uint16'; ...
         'int32', 'int32'; 'uint32', 'uint32'; 'single', 'float'; 'double', 'double'};
row = find(strcmp(types(:, 1), class(img)), 1);
if isempty(row) || ~isreal(img)
    error('TIGRE:saveVolume:InvalidInput', 'Cannot save arrays of class %s; use one of %s', ...
          class(img), strjoin(types(:, 1)', ', '));
end
precision = types{row, 1};
nrrdtype = types{row, 2};

if ndims(img) > 3
    error('TIGRE:saveVolume:InvalidInput', 'IMG must be 3D, indexed (x,y,z)');
end
sz = [size(img, 1), size(img, 2), size(img, 3)];

% Voxel size and centre of the first voxel, in (x, y, z).
if isempty(geo)
    spacing = [1 1 1];
    origin = [0 0 0];
else
    if ~isequal(sz, double(geo.nVoxel(:)'))
        error('TIGRE:saveVolume:InvalidInput', 'IMG has size [%s] but geo.nVoxel is [%s]', ...
              num2str(sz), num2str(geo.nVoxel(:)'));
    end
    spacing = double(geo.dVoxel(:)');
    if isfield(geo, 'offOrigin')
        offorigin = double(geo.offOrigin);
        if isvector(offorigin)
            offorigin = offorigin(:);
        end
        if any(any(abs(offorigin - offorigin(:, 1)) > 1e-8 * max(1, max(abs(offorigin(:))))))
            warning('TIGRE:saveVolume:offOrigin', 'geo.offOrigin changes with the angle; the file uses the first one.');
        end
        centre = offorigin(:, 1)';
    else
        centre = [0 0 0];
    end
    origin = centre - sz .* spacing / 2 + spacing / 2;
end

[folder, name, ext] = fileparts(filename);
switch lower(ext)
    case '.nrrd'
        detached = false;
    case '.nhdr'
        detached = true;
    otherwise
        error('TIGRE:saveVolume:InvalidInput', ['Unsupported file extension ''%s''. Supported: .nrrd, .nhdr. ', ...
              'Other formats are planned, see https://github.com/CERN/TIGRE/issues/979'], ext);
end

% NRRD header, the same as Python's save_volume writes.
f = @(x) sprintf('%.10g', x);
lines = {'NRRD0004', ...
         '# Complete NRRD file format specification at:', ...
         '# http://teem.sourceforge.net/nrrd/format.html', ...
         '# Written by TIGRE (https://github.com/CERN/TIGRE)', ...
         ['type: ' nrrdtype], ...
         'dimension: 3', ...
         'space: left-posterior-superior', ...
         sprintf('sizes: %d %d %d', sz), ...
         sprintf('space directions: (%s,0,0) (0,%s,0) (0,0,%s)', f(spacing(1)), f(spacing(2)), f(spacing(3))), ...
         'kinds: domain domain domain'};
if ~any(strcmp(precision, {'int8', 'uint8'}))
    lines{end+1} = 'endian: little';
end
if compress
    lines{end+1} = 'encoding: gzip';
else
    lines{end+1} = 'encoding: raw';
end
lines{end+1} = sprintf('space origin: (%s,%s,%s)', f(origin(1)), f(origin(2)), f(origin(3)));
lines{end+1} = 'space units: "mm" "mm" "mm"';
if detached
    if compress
        datafile = fullfile(folder, [name '.raw.gz']);
    else
        datafile = fullfile(folder, [name '.raw']);
    end
    [~, dname, dext] = fileparts(datafile);
    lines{end+1} = ['data file: ' dname dext];
end
header = [strjoin(lines, char(10)) char(10) char(10)];

fid = fopen(filename, 'w', 'ieee-le');
if fid < 0
    error('TIGRE:saveVolume:FileError', 'Cannot open %s for writing', filename);
end
fwrite(fid, uint8(header), 'uint8');
if ~detached
    writeData(fid, img, precision, compress);
end
fclose(fid);
if detached
    fid = fopen(datafile, 'w', 'ieee-le');
    if fid < 0
        error('TIGRE:saveVolume:FileError', 'Cannot open %s for writing', datafile);
    end
    writeData(fid, img, precision, compress);
    fclose(fid);
end
end

function writeData(fid, img, precision, compress)
% Write IMG x-fastest, little-endian, a slab of z-slices at a time.
if compress
    % gzip the data in a temporary file, then copy it into the open file.
    tmp = [tempname '.raw'];
    tfid = fopen(tmp, 'w', 'ieee-le');
    writeSlabs(tfid, img, precision);
    fclose(tfid);
    gzfile = gzip(tmp, tempdir);
    delete(tmp);
    gfid = fopen(gzfile{1}, 'r');
    while ~feof(gfid)
        fwrite(fid, fread(gfid, 64 * 2^20, '*uint8'), 'uint8');
    end
    fclose(gfid);
    delete(gzfile{1});
else
    writeSlabs(fid, img, precision);
end
end

function writeSlabs(fid, img, precision)
sliceBytes = max(1, size(img, 1) * size(img, 2) * numel(typecast(zeros(1, 1, precision), 'uint8')));
step = max(1, floor(64 * 2^20 / sliceBytes));
for k = 1:step:size(img, 3)
    fwrite(fid, img(:, :, k:min(k + step - 1, size(img, 3))), precision);
end
end
