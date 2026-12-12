function [proj, geo, angles] = RTKDataLoader(filepath, varargin)
%RTKDataLoader(filepath) Loads scans in RTK's format into TIGRE standard
%
%   RTK, the Reconstruction Toolkit (https://www.openrtk.org), stores a scan
%   as its projections in an ITK MetaImage file (.mha or .mhd) and its
%   geometry in an XML file (ThreeDCircularProjectionGeometry, usually
%   geometry.xml). RTK writes this format for every scanner it reads
%   (Elekta, Varian, medPhoton and others), and the COBRA2026 dataset uses it.
%
%   FILEPATH is the folder of the scan, or its geometry .xml file. In a
%   folder, the geometry is geometry.xml (or the only .xml file) and the
%   projections are projections.mha or projections.mhd.
%
%   RTKDataLoader(filepath, OPT, VAL, ...) uses options and values.
%      The possible options in OPT are:
%           'projections': the projections file, if it is not
%                  projections.mha / projections.mhd in the folder. A path
%                  relative to the folder, or a full path.
%           'I0': the intensity of the unattenuated beam, used to convert
%                  the projections to line integrals, -log(I/I0). Default:
%                  the largest value in the projections plus 1. Projections
%                  stored as floating-point numbers are taken to be line
%                  integrals already and are not converted, unless 'I0' is
%                  given.
%           'sampling': type of sampling. default 'equidistant' Can be:
%                  'equidistant': equidistantly sample the entire set
%                       of angles. 'num_angles' should be set for partial
%                       loading of the data.
%                  'step': sample the entire set of projections every
%                         'sampling_step' angles.
%                  'continuous': Load the first 'num_angles' amount of
%                             angles only.
%           'num_angles': Number of total angles to load. Default all of
%                    them. Useful for 'equidistant' and 'continuous' loading
%           'sampling_step': step to load when loading projections.
%                   Default=1. Useful for 'step' loading.
%
%   See also loadRTKProjections, readRTKGeometry, readMetaImage

[projections, opts] = parse_inputs(varargin);
[geometryFile, projectionFile] = findFiles(filepath, projections);
[geo, angles] = readRTKGeometry(geometryFile, projectionFile);
[proj, indices] = loadRTKProjections(projectionFile, opts{:});
if max(indices) > size(angles, 2)
    error('TIGRE:RTKDataLoader:files', '%s and %s have different numbers of projections', geometryFile, projectionFile);
end
% keep the geometry of the projections that were loaded
if numel(geo.DSD) > 1, geo.DSD = geo.DSD(indices); end
if numel(geo.DSO) > 1, geo.DSO = geo.DSO(indices); end
geo.offOrigin = geo.offOrigin(:, indices);
geo.offDetector = geo.offDetector(:, indices);
geo.rotDetector = geo.rotDetector(:, indices);
angles = angles(:, indices);
end


function [geometryFile, projectionFile] = findFiles(filepath, projections)
[folder, ~, ext] = fileparts(filepath);
if strcmpi(ext, '.xml')
    geometryFile = filepath;
else
    folder = filepath;
    if exist(fullfile(folder, 'geometry.xml'), 'file')
        geometryFile = fullfile(folder, 'geometry.xml');
    else
        xmlFiles = dir(fullfile(folder, '*.xml'));
        if numel(xmlFiles) ~= 1
            error('TIGRE:RTKDataLoader:files', 'No geometry.xml in %s, and not exactly one other .xml file', folder);
        end
        geometryFile = fullfile(folder, xmlFiles(1).name);
    end
end

if ~isempty(projections)
    if exist(projections, 'file') && ~exist(fullfile(folder, projections), 'file')
        projectionFile = projections; % a full path
    else
        projectionFile = fullfile(folder, projections);
    end
elseif exist(fullfile(folder, 'projections.mha'), 'file')
    projectionFile = fullfile(folder, 'projections.mha');
elseif exist(fullfile(folder, 'projections.mhd'), 'file')
    projectionFile = fullfile(folder, 'projections.mhd');
else
    error('TIGRE:RTKDataLoader:files', ...
        'No projections.mha or projections.mhd in %s: give the projections file with ''projections''', folder);
end
end


function [projections, opts] = parse_inputs(argin)
% projections: the 'projections' option ('' if not given). opts: the other options, for loadRTKProjections,
% which checks them.
if mod(length(argin),2)
    error('TIGRE:RTKDataLoader:InvalidInput','Invalid number of inputs')
end
projections = '';
opts = {};
for ii=1:2:length(argin)
    if strcmpi(argin{ii},'projections')
        projections = argin{ii+1};
    else
        opts = [opts, argin(ii:ii+1)]; %#ok<AGROW>
    end
end
end
