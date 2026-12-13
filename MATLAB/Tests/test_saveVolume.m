function test_saveVolume()
% saveVolume writes NRRD files with the right values, voxel size and origin. CPU only.
% Same geometry as Python/tests/test_save_volume.py.
img = single(reshape(0:119, [6 5 4]) / 7);  % (x, y, z)
geo.nVoxel = [6; 5; 4];
geo.dVoxel = [1; 2; 3];
geo.offOrigin = [-5; 0; 10];  % image centre
names = {'vol.nrrd', 'vol.nhdr'};
compress = [false, true];
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
for t = 1:2
    file = fullfile(folder, names{t});
    saveVolume(img, geo, file, 'Compress', compress(t));
    [back, spacing, origin] = readNrrd(file);
    assert(isequal(back, img), 'values should be saved unchanged (%s)', names{t});
    assert(max(abs(spacing - [1 2 3])) < 1e-12, 'voxel size should be geo.dVoxel (%s)', names{t});
    % first voxel centre = centre - size/2 + voxel/2
    assert(max(abs(origin - [-5-3+0.5, 0-5+1, 10-6+1.5])) < 1e-12, 'origin is wrong (%s)', names{t});
end
end

function [img, spacing, origin] = readNrrd(file)
fid = fopen(file, 'r');
raw = fread(fid, inf, '*uint8')';
fclose(fid);
split = strfind(char(raw), [char(10) char(10)]);
header = strsplit(char(raw(1:split(1)-1)), char(10));
data = raw(split(1)+2:end);
fields = containers.Map();
for k = 2:numel(header)
    if ~startsWith(header{k}, '#')
        kv = strsplit(header{k}, ': ');
        fields(kv{1}) = kv{2};
    end
end
if isKey(fields, 'data file')
    fid = fopen(fullfile(fileparts(file), fields('data file')), 'r');
    data = fread(fid, inf, '*uint8')';
    fclose(fid);
end
if strcmp(fields('encoding'), 'gzip')
    tmp = [tempname '.gz'];
    fid = fopen(tmp, 'w');
    fwrite(fid, data, 'uint8');
    fclose(fid);
    out = gunzip(tmp, tempdir);
    fid = fopen(out{1}, 'r');
    data = fread(fid, inf, '*uint8')';
    fclose(fid);
    delete(tmp, out{1});
end
sz = sscanf(fields('sizes'), '%d')';
img = reshape(typecast(data, 'single'), sz);
d = sscanf(fields('space directions'), '(%f,%f,%f) ')';
spacing = [d(1), d(5), d(9)];
origin = sscanf(fields('space origin'), '(%f,%f,%f)')';
end
