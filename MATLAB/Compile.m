function []=Compile(varargin)
% This file will compile all the necessary mex files for TIGRE to work. You
% need CUDA nvcc installed in your PC and setup with MATLAB mex.
%
% For AMD GPUs (Compile -backend hip) you need ROCm's hipcc instead, and
% MATLAB's C++ compiler (mex -setup C++).
%
% Options:
%   Compile -backend cuda      GPU backend: cuda, hip, sycl or metal. If not
%                              given, the TIGRE_BACKEND environment variable,
%                              or else the backend of the GPU in this machine
%                              (an error if its compiler is not installed),
%                              or with no GPU found, the first backend whose
%                              compiler is installed (CUDA first). cuda and
%                              hip can be compiled so far.
%   Compile -no_pinned_mem     compile without pinned host memory.
%   Compile -mex_xml file.xml  Windows: the mex configuration file to use.
%
% Plugins (optional parts of TIGRE, not compiled by default):
%   Compile pCT                compile only the proton CT plugin
%                              (MATLAB/Plugins/pCT). Compile core TIGRE first.
%   Compile all                compile core TIGRE and every plugin.
%   Compile('pCT','-pct_pixel',0.5)
%                              proton CT: size the intercept vectors for this
%                              pixel size in mm (default sizes suit 0.25 mm).
%   Compile('pCT','-pct_intercepts',[10 220 100])
%                              proton CT: set the intercept vector lengths
%                              (straight line before the hull, cubic spline
%                              inside it, straight line after it) directly.
%
%
% IMPORTANT:
% Due to hardware limitations we
% have been unable to test in all possible OS and MATLAB versions.
% Please, report any issue with compilation in other systems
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
%% Varargin
disable_pinned=false;
mex_xml_file="";
requested_backend='';
want_all=false;
plugins={};
pct_pixel=[];
pct_intercepts=[];
all_plugins={'pCT'};
if nargin
    skip_next_arg=false;
    for i=1:length(varargin)
        if skip_next_arg
            skip_next_arg=false;
            continue
        end
        if strcmp(varargin{i},'-no_pinned_mem')
            disable_pinned=true;
        elseif strcmp(varargin{i},'-backend')
            if length(varargin)>i
                requested_backend=varargin{i+1};
                skip_next_arg=true;
            else
                error('Error: a backend name is required for -backend (cuda, hip, sycl or metal)');
            end
        elseif strcmp(varargin{i},'-mex_xml')
            if length(varargin)>i
                mex_xml_file=varargin{i+1};
                skip_next_arg=true;
            else
                error('Error: file name is required for -mex_xml');
            end
        elseif strcmpi(varargin{i},'all')
            want_all=true;
        elseif any(strcmpi(varargin{i},all_plugins))
            plugins=[plugins, all_plugins(strcmpi(varargin{i},all_plugins))];
        elseif strcmp(varargin{i},'-pct_pixel')
            if length(varargin)>i && isnumeric(varargin{i+1}) && isscalar(varargin{i+1}) && varargin{i+1}>0
                pct_pixel=double(varargin{i+1});
                skip_next_arg=true;
            else
                error('TIGRE:Compile:InvalidInput','-pct_pixel needs a positive pixel size in mm, e.g. Compile(''pCT'',''-pct_pixel'',0.5)');
            end
        elseif strcmp(varargin{i},'-pct_intercepts')
            if length(varargin)>i && isnumeric(varargin{i+1}) && numel(varargin{i+1})==3 && all(varargin{i+1}>=1)
                pct_intercepts=round(double(varargin{i+1}(:)'));
                skip_next_arg=true;
            else
                error('TIGRE:Compile:InvalidInput','-pct_intercepts needs 3 positive integers, e.g. Compile(''pCT'',''-pct_intercepts'',[10 220 100])');
            end
        else
            warning('Flags not understood, ignoring');
        end
    end
end

% No plugin named: core only (the default). "all": core and every plugin.
% Only plugin names: just those plugins.
build_core=want_all || isempty(plugins);
if want_all
    plugins=all_plugins;
end
plugins=unique(plugins,'stable');

%% GPU backend
% Same rule as the Python build (setup.py): Compile -backend, else
% TIGRE_BACKEND, else the GPU in this machine, else (no GPU found) the first
% backend whose compiler is installed.
addpath('./Utilities/Setup');
[backend, backend_reason]=select_backend(requested_backend);
pending=struct('sycl','Intel GPUs, https://github.com/CERN/TIGRE/issues/885', ...
               'metal','Apple Silicon, https://github.com/CERN/TIGRE/issues/876');
if isfield(pending,backend)
    rmpath('./Utilities/Setup');
    error('TIGRE:Compile:backend',['The %s backend (%s) is not available in this version of TIGRE yet; ' ...
        'it is being added for %s. To compile for NVIDIA GPUs instead, install the CUDA toolkit and run ' ...
        'Compile -backend cuda.'],backend,backend_reason,pending.(backend));
end
fprintf('TIGRE: compiling the %s backend (%s).\n',backend,backend_reason);

%% FLAGS
if disable_pinned
    FLAGS=['-DNO_PINNED_MEMORY'];
else
    FLAGS=['-DNO_FLAGS'];
end

%% Prepare "mex_CUDA_win64.xml" for Windows
if strcmp(backend,'cuda')
    if ispc
        if strlength(mex_xml_file) == 0
            % path to vswhere
            path_to_vswhere = "c:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe";
            % Run vswhere to get version string
            if exist(path_to_vswhere, 'file') == 2
                % VS2017 or later should be installed
                [~, vs_version_string] = system('"'+path_to_vswhere+'" -latest -property installationVersion');
                fprintf('Visual Studio version: %s', vs_version_string);
            else
                % Look for VS2015 or older
                if strcmp("", getenv('VS140COMNTOOLS'))==1
                    vs_version_string="14.0.0.0";
                elseif strcmp("", getenv('VS120COMNTOOLS'))==1
                    vs_version_string="13.0.0.0";
                else
                    error(['Error: Could not detect Visual Studio.' ...
                        ' Please make sure that Visual Studio 2013 or later' ...
                        ' and its C/C++ compiler.']);
                end
            end
        
            % Split version string
            vs_versions = strsplit(vs_version_string, ".");
            vs_major_version = vs_versions{1, 1};
        
            if strcmp("17", vs_major_version)
                mex_xml_file="mex_CUDA_win64_MVS2022.xml";
                vs_version_year="2022";
            elseif strcmp("16", vs_major_version)
                mex_xml_file="mex_CUDA_win64_MVS2019.xml";
                vs_version_year="2019";
            elseif strcmp("15", vs_major_version)
                mex_xml_file="mex_CUDA_win64_MVS2017.xml";
                vs_version_year="2017";
            elseif strcmp("14", vs_major_version)
                mex_xml_file="mex_CUDA_win64_MVS2015.xml";
                vs_version_year="2015";
            elseif strcmp("13", vs_major_version)
                mex_xml_file="mex_CUDA_win64_MVS2013.xml";
                vs_version_year="2013";
            else
                error("Unknown version %s\n", vs_major_version);
            end
            fprintf("Visual Studio %s detected\n", vs_version_year);
        end
        if exist(fullfile(pwd, mex_xml_file), "file") == 2
            copyfile(fullfile(pwd, mex_xml_file), 'mex_CUDA_win64.xml', 'f');
        else
            error('Error: mex xml file not found');
        end
    end

    %% Compile
    if ispc
        mex -setup:'mex_CUDA_win64.xml'
    elseif ismac
        mex -setup:'mex_CUDA_maci64.xml'
    elseif isunix
        mex -setup:'mex_CUDA_glnxa64.xml'
    end

    addpath('./Utilities/Setup');

    if ispc
        currentFolder = cd;
        fileExisting  = (exist(fullfile(currentFolder, 'mex_CUDA_win64.xml'), 'file') == 2);
        if ~fileExisting
            error(sprintf('mex_CUDA_win64.xml not found. You may need to rename the existing files depending on your MVS version')) ;
        end
    end
    [cudapath, cuda_ver]=locate_cuda();
    if isempty(cudapath)
        error(sprintf('CUDA Path not found. \nAdd the path by writing in MATLAB:\nsetenv(''CUDA_PATH'',''your path'')\nWhere "your path" is C:/Program Files/NVIDIA GPU Computing Toolkit/CUDA/v11.2, for example, \nor /usr/local/cuda on linux')) ;
    end
    if ispc
        setenv('CUDA_PATH',cudapath);
    end

    set_cuda_cc_flags(cuda_ver, cudapath);
    GPUARRAY_FLAGS=gpuarray_mex_flags(); % gpuArray support in Ax/Atb if the Parallel Computing Toolbox is installed
else
    % AMD (HIP): the .cu files are compiled with hipcc, the rest with MATLAB's
    % own C++ compiler (mex -setup C++), so no mex_CUDA_*.xml is used.
    rocm=locate_rocm();
    fprintf('TIGRE: compiling for the AMD GPU architectures %s (%s).\n',rocm.arch,rocm.arch_source);
    mex -setup C++
    GPUARRAY_FLAGS={}; % MATLAB's gpuArray is NVIDIA only
    rocm=locate_rocm_flags(rocm, FLAGS);
end

rmpath('./Utilities/Setup');

% Compile for x64 or x32
if ispc
    outdir = './Mex_files/win';
elseif ismac
    outdir = './Mex_files/mac';
elseif isunix
    outdir='./Mex_files/linux';
end
if contains(computer('arch'),'64')
    outdir=[outdir,'64'];
else
    outdir=[outdir,'32'];
end

if build_core
disp('Compiling TIGRE source...')
disp('This may take a couple of minutes....')

if strcmp(backend,'hip')
    compile_core_hip(outdir, FLAGS, rocm);
elseif contains(computer('arch'),'64')
    
    mex('-largeArrayDims', './Utilities/cuda_interface/Ax_mex.cpp', '../Common/CUDA/ray_interpolated_projection.cu', '../Common/CUDA/Siddon_projection.cu', '../Common/CUDA/ray_interpolated_projection_parallel.cu', '../Common/CUDA/Siddon_projection_parallel.cu', '../Common/CUDA/GpuIds.cpp', GPUARRAY_FLAGS{:}, '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/cuda_interface/Atb_mex.cpp', '../Common/CUDA/voxel_backprojection.cu', '../Common/CUDA/voxel_backprojection2.cu', '../Common/CUDA/voxel_backprojection_parallel.cu', '../Common/CUDA/GpuIds.cpp', GPUARRAY_FLAGS{:}, '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/cuda_interface/minTV.cpp', '../Common/CUDA/GD_TV.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/cuda_interface/AwminTV.cpp', '../Common/CUDA/GD_AwTV.cu', '../Common/CUDA/GD_TV.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/cuda_interface/tvDenoise.cpp', '../Common/CUDA/tv_proximal.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/cuda_interface/AddNoise.cpp', '../Common/CUDA/RandomNumberGenerator.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/GPU/getGpuName_mex.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/GPU/getGpuCount_mex.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/cuda_interface/minPICCS.cpp', '../Common/CUDA/PICCS.cu', '../Common/CUDA/GD_TV.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('-largeArrayDims', './Utilities/IO/VarianCBCT/mexReadXim.cpp', '-outdir', outdir, FLAGS)

else
    
    mex( './Utilities/cuda_interface/Ax_mex.cpp', '../Common/CUDA/ray_interpolated_projection.cu', '../Common/CUDA/Siddon_projection.cu', '../Common/CUDA/ray_interpolated_projection_parallel.cu', '../Common/CUDA/Siddon_projection_parallel.cu', '../Common/CUDA/GpuIds.cpp', GPUARRAY_FLAGS{:}, '-outdir', outdir, FLAGS)
    mex( './Utilities/cuda_interface/Atb_mex.cpp', '../Common/CUDA/voxel_backprojection.cu', '../Common/CUDA/voxel_backprojection2.cu', '../Common/CUDA/voxel_backprojection_parallel.cu', '../Common/CUDA/GpuIds.cpp', GPUARRAY_FLAGS{:}, '-outdir', outdir, FLAGS)
    mex( './Utilities/cuda_interface/minTV.cpp', '../Common/CUDA/GD_TV.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex( './Utilities/cuda_interface/AwminTV.cpp', '../Common/CUDA/GD_AwTV.cu', '../Common/CUDA/GD_TV.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex( './Utilities/cuda_interface/tvDenoise.cpp', '../Common/CUDA/tv_proximal.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex( './Utilities/cuda_interface/AddNoise.cpp', '../Common/CUDA/RandomNumberGenerator.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex( './Utilities/GPU/getGpuName_mex.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('./Utilities/GPU/getGpuCount_mex.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex('./Utilities/cuda_interface/minPICCS.cpp', '../Common/CUDA/PICCS.cu', '../Common/CUDA/GD_TV.cu', '../Common/CUDA/GpuIds.cpp', '../Common/CUDA/gpuUtils.cu', '-outdir', outdir, FLAGS)
    mex( './Utilities/IO/VarianCBCT/mexReadXim.cpp', '-outdir', outdir, FLAGS)

end
end % build_core

%% Plugins
for ip=1:numel(plugins)
    switch plugins{ip}
        case 'pCT'
            if strcmp(backend,'cuda')
                compile_pct(outdir, FLAGS, pct_pixel, pct_intercepts, []);
            elseif strcmp(backend,'hip')
                compile_pct(outdir, FLAGS, pct_pixel, pct_intercepts, rocm);
            else
                fprintf('TIGRE: the proton CT plugin is not available for the %s backend yet; not building it.\n',backend);
            end
    end
end

disp('')
disp('Compilation complete')
end

function compile_pct(outdir, FLAGS, pixel, intercepts, rocm)
% Proton CT plugin (MATLAB/Plugins/pCT). The lengths of the per-proton
% intercept vectors are fixed at compile time; larger values cost GPU memory,
% too small values drop intercepts. Defaults suit 0.25 mm pixels.
sizes=[10 220 100]; % straight line in, cubic spline in hull, straight line out
if ~isempty(pixel)
    scale=pixel/0.25;
    sizes(1:2)=max(1,round([10 220]/scale));
end
if ~isempty(intercepts)
    sizes=intercepts;
end
fprintf('Compiling the proton CT plugin (intercept vectors: %d in, %d in hull, %d out)...\n',sizes);
pct_outdir=['./Plugins/pCT/Mex_files/' outdir(numel('./Mex_files/')+1:end)];
if ~exist(pct_outdir,'dir')
    mkdir(pct_outdir);
end
src='../Common/CUDA/plugins/pCT/';
sizes_flags={sprintf('-DvecSizeIn=%d',sizes(1)), sprintf('-DvecSizeCS=%d',sizes(2)), sprintf('-DvecSizeOut=%d',sizes(3))};
if ~isempty(rocm) % AMD GPUs: hipcc for the .cu files, as in compile_core_hip
    mex_hip(rocm, pct_outdir, FLAGS, './Plugins/pCT/cuda_interface/pCTCubicSpline_mex.cpp', ...
            {[src 'improvedForwardProjections.cu'], [src 'improvedForwardProjections_cone.cu']}, {}, [sizes_flags, {['-I' src]}]);
    addpath(pct_outdir);
    return
end
args={'./Plugins/pCT/cuda_interface/pCTCubicSpline_mex.cpp', [src 'improvedForwardProjections.cu'], [src 'improvedForwardProjections_cone.cu'], ...
      '-outdir', pct_outdir, FLAGS, sizes_flags{:}};
if contains(computer('arch'),'64')
    args=['-largeArrayDims', args];
end
mex(args{:});
addpath(pct_outdir);
end

function compile_core_hip(outdir, FLAGS, rocm)
% The same MEX files as the CUDA build, for AMD GPUs. gpuUtils.cu is linked into
% Ax and Atb too: on AMD the projectors ask it whether the GPU interpolates
% textures in hardware. gpuArray support is CUDA only.
c='../Common/CUDA/';
host={[c 'GpuIds.cpp']};
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/Ax_mex.cpp', ...
        {[c 'ray_interpolated_projection.cu'], [c 'Siddon_projection.cu'], [c 'ray_interpolated_projection_parallel.cu'], [c 'Siddon_projection_parallel.cu'], [c 'gpuUtils.cu']}, host, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/Atb_mex.cpp', ...
        {[c 'voxel_backprojection.cu'], [c 'voxel_backprojection2.cu'], [c 'voxel_backprojection_parallel.cu'], [c 'gpuUtils.cu']}, host, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/minTV.cpp', {[c 'GD_TV.cu'], [c 'gpuUtils.cu']}, host, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/AwminTV.cpp', {[c 'GD_AwTV.cu'], [c 'GD_TV.cu'], [c 'gpuUtils.cu']}, host, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/tvDenoise.cpp', {[c 'tv_proximal.cu'], [c 'gpuUtils.cu']}, host, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/AddNoise.cpp', {[c 'RandomNumberGenerator.cu'], [c 'gpuUtils.cu']}, host, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/GPU/getGpuName_mex.cpp', {[c 'gpuUtils.cu']}, {}, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/GPU/getGpuCount_mex.cpp', {[c 'gpuUtils.cu']}, {}, {});
mex_hip(rocm, outdir, FLAGS, './Utilities/cuda_interface/minPICCS.cpp', {[c 'PICCS.cu'], [c 'GD_TV.cu'], [c 'gpuUtils.cu']}, host, {});
mex('-largeArrayDims', './Utilities/IO/VarianCBCT/mexReadXim.cpp', '-outdir', outdir, FLAGS)
end

function rocm=locate_rocm_flags(rocm, FLAGS)
% hipcc flags for the .cu files, as in setup.py, plus MATLAB's headers.
archs=strtrim(strsplit(rocm.arch,','));
offload=cellfun(@(a) ['--offload-arch=' a], archs, 'UniformOutput', false);
flags=[{'-x','hip','-O3','-DUSE_HIP','-DMATLAB_MEX_FILE',FLAGS}, offload];
if ispc
    flags=[flags, {['--hip-path=' rocm.home], '-fms-runtime-lib=dll'}];
    rocm.objext='.obj';
else
    flags=[flags, {'-fPIC','-std=c++14'}];
    rocm.objext='.o';
end
rocm.hipcc_flags=[flags, {['-I' fullfile(matlabroot,'extern','include')], '-I../Common', '-I../Common/CUDA'}];
end

function mex_hip(rocm, outdir, FLAGS, gateway, gpu_sources, host_sources, extra)
% One MEX file for AMD GPUs: the .cu files are compiled with hipcc into object
% files, then mex compiles the gateway and the host .cpp files with MATLAB's
% C++ compiler (HIP headers, __HIP_PLATFORM_AMD__) and links everything with
% the HIP runtime, amdhip64.
objdir=fullfile(outdir,'hip_obj');
if ~exist(objdir,'dir')
    mkdir(objdir);
end
[~,gname]=fileparts(gateway);
objs=cell(1,numel(gpu_sources));
for i=1:numel(gpu_sources)
    [~,name]=fileparts(gpu_sources{i});
    objs{i}=fullfile(objdir,[gname '_' name rocm.objext]);
    args=[rocm.hipcc_flags, extra, {'-c', gpu_sources{i}, '-o', objs{i}}];
    cmd=['"' rocm.hipcc '"' sprintf(' "%s"',args{:})];
    if ispc
        cmd=['"' cmd '"']; % cmd.exe strips the outer quotes
    end
    [status,out]=system(cmd);
    if status~=0
        error('TIGRE:Compile:hipcc','hipcc failed on %s:\n%s\n%s',gpu_sources{i},cmd,out);
    end
end
args=[{'-largeArrayDims', gateway}, host_sources, objs, extra, ...
      {['-I' rocm.include], '-I../Common', '-DUSE_HIP', '-D__HIP_PLATFORM_AMD__', ['-L' rocm.lib], '-lamdhip64'}];
if ~ispc
    args=[args, {['LDFLAGS=$LDFLAGS -Wl,-rpath,' rocm.lib]}];
end
args=[args, {'-outdir', outdir, FLAGS}];
mex(args{:});
end
