function [data, header] = readMetaImage(filename, varargin)
%READMETAIMAGE Read an ITK MetaImage file (.mha, or .mhd with a separate data file).
%
%   [DATA, HEADER] = readMetaImage(FILENAME) reads the image in FILENAME.
%   Reads .mha files (header and data in one file) and .mhd files (header
%   only, data in the file named by ElementDataFile), compressed (zlib) or
%   not, in either byte order. Data stored in a list of files, images with
%   more than one value per pixel and ASCII data are not supported.
%
%   DATA is the image in the type it is stored in, with its dimensions in
%   the order of DimSize: a stack of projections with DimSize = nu nv n has
%   size [nu nv n]. HEADER is a struct with the header fields as text, for
%   example HEADER.ElementSpacing.
%
%   [~, HEADER] = readMetaImage(FILENAME, 'HeaderOnly', true) reads the
%   header only, and returns [] for DATA.
%
%   Written for TIGRE from ITK's MetaIO documentation,
%   https://docs.itk.org/en/latest/learn/metaio.html. The documentation
%   does not describe compressed data: ITK writes it as one zlib stream, which is how this
%   reads it (checked against files written by ITK), with Java's
%   java.util.zip, which MATLAB includes.
%
%   See also RTKDataLoader, loadRTKProjections

headerOnly = false;
for ii = 1:2:numel(varargin)
    if strcmpi(varargin{ii}, 'HeaderOnly')
        headerOnly = varargin{ii+1};
    else
        error('TIGRE:readMetaImage:InvalidInput', 'Optional parameter "%s" does not exist', varargin{ii});
    end
end
[header, dataStart] = readHeader(filename);
if headerOnly
    data = [];
    return
end

required = {'NDims', 'DimSize', 'ElementType', 'ElementDataFile'};
for ii = 1:numel(required)
    if ~isfield(header, required{ii})
        error('TIGRE:readMetaImage:header', '%s: MetaImage header has no %s', filename, required{ii});
    end
end
[type, nbytes] = elementType(header.ElementType, filename);
if isfield(header, 'ElementNumberOfChannels') && str2double(header.ElementNumberOfChannels) ~= 1
    error('TIGRE:readMetaImage:channels', '%s: images with more than one value per pixel are not supported', filename);
end
if isfield(header, 'BinaryData') && ~isTrue(header.BinaryData)
    error('TIGRE:readMetaImage:ascii', '%s: ASCII MetaImage data is not supported', filename);
end

dims = sscanf(header.DimSize, '%d')';
if numel(dims) ~= str2double(header.NDims)
    error('TIGRE:readMetaImage:header', '%s: DimSize does not have NDims values', filename);
end
count = prod(dims);
bigEndian = (isfield(header, 'BinaryDataByteOrderMSB') && isTrue(header.BinaryDataByteOrderMSB)) || ...
            (isfield(header, 'ElementByteOrderMSB') && isTrue(header.ElementByteOrderMSB));
compressed = isfield(header, 'CompressedData') && isTrue(header.CompressedData);

dataFile = header.ElementDataFile;
if strcmp(dataFile, 'LOCAL')
    dataPath = filename;
    offset = dataStart;
elseif strncmp(dataFile, 'LIST', 4) || any(dataFile == '%')
    error('TIGRE:readMetaImage:list', '%s: data split over several files is not supported', filename);
else
    dataPath = fullfile(fileparts(filename), dataFile);
    offset = 0;
    if isfield(header, 'HeaderSize')
        offset = str2double(header.HeaderSize);
    end
    if offset == -1 % the data is at the end of the file
        info = dir(dataPath);
        offset = info.bytes - count * nbytes;
    end
end

if compressed
    bytes = readCompressed(dataPath, offset, count * nbytes);
    data = typecast(bytes, type);
    [~, ~, nativeEndian] = computer;
    if bigEndian ~= (nativeEndian == 'B')
        data = swapbytes(data);
    end
else
    if bigEndian
        machine = 'ieee-be';
    else
        machine = 'ieee-le';
    end
    fid = fopen(dataPath, 'r', machine);
    if fid < 0
        error('TIGRE:readMetaImage:file', 'Could not open %s', dataPath);
    end
    closer = onCleanup(@() fclose(fid));
    fseek(fid, offset, 'bof');
    data = fread(fid, count, [type '=>' type]);
    if numel(data) ~= count
        error('TIGRE:readMetaImage:size', '%s: file is shorter than the header says', dataPath);
    end
end
if numel(dims) > 1
    data = reshape(data, dims);
end
end


function [header, dataStart] = readHeader(filename)
% Header fields up to ElementDataFile, and where the data starts in the file.
fid = fopen(filename, 'r');
if fid < 0
    error('TIGRE:readMetaImage:file', 'Could not open %s', filename);
end
closer = onCleanup(@() fclose(fid));
header = struct();
while true
    line = fgetl(fid);
    if ~ischar(line)
        error('TIGRE:readMetaImage:header', '%s: not a MetaImage file (no ElementDataFile line)', filename);
    end
    k = find(line == '=', 1);
    if isempty(k)
        continue
    end
    key = strtrim(line(1:k-1));
    header.(matlab.lang.makeValidName(key)) = strtrim(line(k+1:end));
    if strcmp(key, 'ElementDataFile')
        dataStart = ftell(fid);
        return
    end
end
end


function bytes = readCompressed(dataPath, offset, nbytes)
% Decompress zlib data with Java, a chunk at a time, into a preallocated array.
chunkSize = 16 * 2^20;
fid = fopen(dataPath, 'r');
if fid < 0
    error('TIGRE:readMetaImage:file', 'Could not open %s', dataPath);
end
closer = onCleanup(@() fclose(fid));
fseek(fid, offset, 'bof');

buffer = java.io.ByteArrayOutputStream();
inflater = java.util.zip.InflaterOutputStream(buffer);
bytes = zeros(nbytes, 1, 'uint8');
pos = 0;
while true
    chunk = fread(fid, chunkSize, '*uint8');
    if isempty(chunk)
        break
    end
    inflater.write(typecast(chunk, 'int8'));
    [bytes, pos] = drain(buffer, bytes, pos, dataPath);
end
inflater.finish();
[bytes, pos] = drain(buffer, bytes, pos, dataPath);
inflater.close();
if pos ~= nbytes
    error('TIGRE:readMetaImage:size', '%s: compressed data is shorter than the header says', dataPath);
end
end


function [bytes, pos] = drain(buffer, bytes, pos, dataPath)
% Move what Java has decompressed so far into the MATLAB array.
n = buffer.size();
if n == 0
    return
end
if pos + n > numel(bytes)
    error('TIGRE:readMetaImage:size', '%s: compressed data is longer than the header says', dataPath);
end
bytes(pos+1:pos+n) = typecast(buffer.toByteArray(), 'uint8');
pos = pos + n;
buffer.reset();
end


function [type, nbytes] = elementType(elementType, filename)
switch elementType
    case 'MET_CHAR',       type = 'int8';   nbytes = 1;
    case 'MET_UCHAR',      type = 'uint8';  nbytes = 1;
    case 'MET_SHORT',      type = 'int16';  nbytes = 2;
    case 'MET_USHORT',     type = 'uint16'; nbytes = 2;
    case {'MET_INT', 'MET_LONG'},   type = 'int32';  nbytes = 4;
    case {'MET_UINT', 'MET_ULONG'}, type = 'uint32'; nbytes = 4;
    case 'MET_LONG_LONG',  type = 'int64';  nbytes = 8;
    case 'MET_ULONG_LONG', type = 'uint64'; nbytes = 8;
    case 'MET_FLOAT',      type = 'single'; nbytes = 4;
    case 'MET_DOUBLE',     type = 'double'; nbytes = 8;
    otherwise
        error('TIGRE:readMetaImage:type', '%s: unsupported ElementType %s', filename, elementType);
end
end


function tf = isTrue(value)
tf = strcmpi(strtrim(value), 'true');
end
