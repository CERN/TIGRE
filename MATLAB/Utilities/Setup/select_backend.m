function [backend, reason]=select_backend(requested)
% SELECT_BACKEND  Choose the GPU backend that TIGRE is compiled for.
%
%   [backend, reason]=select_backend(requested) returns the backend ('cuda',
%   'hip', 'sycl' or 'metal') and why it was chosen. requested is the name
%   given to Compile -backend, or empty. If it is empty, the TIGRE_BACKEND
%   environment variable is used. If that is not set either, the backend is
%   that of the GPU in this machine (NVIDIA first, then AMD, then Intel, so a
%   GPU card wins over the integrated GPU of the CPU), with an error if that
%   backend's compiler is not installed. When no GPU is found, the first
%   backend whose compiler is installed is used, in the order above. This is
%   the same rule as the Python build (setup.py).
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
%--------------------------------------------------------------------------
backends={'cuda','hip','sycl','metal'};
if nargin<1
    requested='';
end
requested=lower(strtrim(char(requested)));
reason='set by Compile -backend';
if isempty(requested)
    requested=lower(strtrim(getenv('TIGRE_BACKEND')));
    reason='set by TIGRE_BACKEND';
end
if ~isempty(requested)
    if ~any(strcmp(requested,backends))
        error('TIGRE:Compile:backend','Backend "%s" is not known. Use one of: %s.',requested,strjoin(backends,', '));
    end
    backend=requested;
    return
end
detectors={@detect_cuda,@detect_hip,@detect_sycl,@detect_metal};
gpus=detect_gpu_backends(backends);
if ~isempty(gpus)
    backend=gpus{1};
    gpu_names=struct('cuda','an NVIDIA GPU','hip','an AMD GPU','sycl','an Intel GPU','metal','Apple Silicon');
    reason=detectors{strcmp(backends,backend)}();
    if isempty(reason)
        install=struct('cuda','Install the CUDA toolkit and make sure nvcc is on the PATH, or tell MATLAB where it is with setenv(''CUDA_PATH'',''your path'').', ...
            'hip','Install ROCm and tell MATLAB where it is with setenv(''ROCM_PATH'',''your path''), or put hipcc on the PATH.', ...
            'sycl','Install the oneAPI DPC++/C++ compiler and put icpx (icx on Windows) on the PATH.');
        error('TIGRE:Compile:noCompiler',['TIGRE: this machine has %s, but its compiler was not found. %s ' ...
            'To compile for another backend (for example for another machine), run Compile -backend with one of: %s.'], ...
            gpu_names.(backend),install.(backend),strjoin(backends,', '));
    end
    reason=[gpu_names.(backend),' is in this machine and ',reason];
    return
end
for i=1:numel(backends)
    reason=detectors{i}();
    if ~isempty(reason)
        backend=backends{i};
        reason=[reason,'; no GPU was found in this machine'];
        return
    end
end
error('TIGRE:Compile:noCompiler',['TIGRE could not find a GPU compiler. Install the CUDA toolkit (NVIDIA GPUs) ' ...
    'and make sure nvcc is on the PATH, or tell MATLAB where it is with setenv(''CUDA_PATH'',''your path''); ' ...
    'for AMD GPUs, install ROCm and set ROCM_PATH. ' ...
    'To choose a backend yourself, run Compile -backend cuda (one of: %s).'],strjoin(backends,', '));
end

function gpus=detect_gpu_backends(backends)
% The backends of the GPUs in this machine, in the order of backends.
vendors={'10de','cuda';'1002','hip';'8086','sycl'}; % PCI vendor IDs: NVIDIA, AMD, Intel
found={};
if isunix && ~ismac
    devs=dir('/sys/bus/pci/devices');
    for i=1:numel(devs)
        d=fullfile('/sys/bus/pci/devices',devs(i).name);
        if devs(i).name(1)=='.' || ~exist(fullfile(d,'class'),'file') || ~exist(fullfile(d,'vendor'),'file')
            continue
        end
        pci_class=strtrim(fileread(fullfile(d,'class')));
        vendor=strrep(lower(strtrim(fileread(fullfile(d,'vendor')))),'0x','');
        k=find(strcmp(vendor,vendors(:,1)));
        % 0x03: display controllers (GPUs); 0x12: processing accelerators, as
        % AMD Instinct MI300 shows up. Intel's 0x12 devices are NPUs, not GPUs.
        if ~isempty(k) && (strncmp(pci_class,'0x03',4) || (strncmp(pci_class,'0x12',4) && strcmp(vendor,'1002')))
            found{end+1}=vendors{k,2};
        end
    end
elseif ispc
    [status,out]=system('powershell -NoProfile -Command "(Get-CimInstance Win32_VideoController).PNPDeviceID"');
    if status==0
        for k=1:size(vendors,1)
            if ~isempty(strfind(upper(out),['VEN_',upper(vendors{k,1})]))
                found{end+1}=vendors{k,2};
            end
        end
    end
end
% WSL and some containers do not show the GPU as a PCI device; nvidia-smi
% comes with the NVIDIA driver.
if ~any(strcmp(found,'cuda')) && on_path('nvidia-smi')
    [status,out]=system('nvidia-smi -L');
    if status==0 && strncmp(strtrim(out),'GPU',3)
        found{end+1}='cuda';
    end
end
if ~isempty(detect_metal())
    found{end+1}='metal';
end
gpus=backends(ismember(backends,found));
end

function reason=detect_cuda()
reason='';
if ~isempty(getenv('CUDA_PATH'))
    reason='CUDA_PATH is set';
elseif ~isempty(getenv('CUDA_HOME'))
    reason='CUDA_HOME is set';
elseif on_path('nvcc')
    reason='nvcc is on the PATH';
elseif ispc && exist('C:/Program Files/NVIDIA GPU Computing Toolkit/CUDA/','dir')
    reason='CUDA is installed in C:/Program Files/NVIDIA GPU Computing Toolkit';
elseif ~ispc && exist('/usr/local/cuda','dir')
    reason='CUDA is installed in /usr/local/cuda';
end
end

function reason=detect_hip()
reason='';
if ~isempty(getenv('ROCM_PATH'))
    reason='ROCM_PATH is set';
elseif ~isempty(getenv('ROCM_HOME'))
    reason='ROCM_HOME is set';
elseif ~isempty(getenv('HIP_PATH'))
    reason='HIP_PATH is set';
elseif ~isempty(getenv('HIP_HOME'))
    reason='HIP_HOME is set';
elseif on_path('hipcc')
    reason='hipcc is on the PATH';
elseif ~ispc && exist('/opt/rocm/bin/hipcc','file')
    reason='ROCm is installed in /opt/rocm';
end
end

function reason=detect_sycl()
reason='';
if ispc
    compiler='icx';
else
    compiler='icpx';
end
if on_path(compiler)
    reason=[compiler,' (oneAPI DPC++) is on the PATH'];
end
end

function reason=detect_metal()
reason='';
if ismac && strcmp(computer('arch'),'maca64')
    reason='this is a Mac with Apple Silicon';
end
end

function found=on_path(program)
if ispc
    [status,~]=system(['where ',program]);
else
    [status,~]=system(['which ',program]);
end
found=(status==0);
end
