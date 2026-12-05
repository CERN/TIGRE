function rocm=locate_rocm()
% Finds ROCm and the AMD GPU architectures to compile for, for
% Compile -backend hip. Same rules and messages as the Python build
% (locate_rocm in setup.py):
%   - ROCm: ROCM_PATH, else HIP_PATH, else the install that holds the hipcc
%     on the PATH, else /opt/rocm. HIPCC overrides the compiler.
%   - Architectures: HIP_ARCH (comma-separated, e.g. gfx90a,gfx1100), else
%     the AMD GPUs in this machine, else an error asking for HIP_ARCH.
%   - GPUs without texture hardware (Instinct MI300/MI350) are refused:
%     every TIGRE projector reads through textures (issue #1000).
%
% Returns a struct with fields home, hipcc, include, lib, arch, arch_source.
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
home=getenv('ROCM_PATH');
if isempty(home)
    home=getenv('HIP_PATH');
end
if isempty(home)
    hipcc_on_path=find_on_path('hipcc');
    if ~isempty(hipcc_on_path)
        home=fileparts(fileparts(hipcc_on_path));
    end
end
if isempty(home)
    home='/opt/rocm';
end
home=regexprep(home,'[\\/]+$','');

hipcc=getenv('HIPCC');
if isempty(hipcc)
    hipcc=find_hipcc(home);
end

include=fullfile(home,'include');
if ~exist(fullfile(include,'hip'),'dir')
    error('TIGRE:Compile:rocm','HIP headers not found in %s; set ROCM_PATH to the ROCm install, e.g. setenv(''ROCM_PATH'',''/opt/rocm'').',include);
end

arch=strtrim(getenv('HIP_ARCH'));
if isempty(arch)
    arch=strtrim(getenv('HCC_AMDGPU_TARGET'));
end
if ~isempty(arch)
    arch_source='set in HIP_ARCH';
else
    found=detect_amd_gpus(home);
    if isempty(found)
        error('TIGRE:Compile:rocm',['TIGRE could not find an AMD GPU in this machine to compile for. Set HIP_ARCH to your ' ...
            'GPU''s architecture (rocminfo lists it as gfx...), for example setenv(''HIP_ARCH'',''gfx1100''), or a ' ...
            'comma-separated list such as setenv(''HIP_ARCH'',''gfx90a,gfx1100'').']);
    end
    arch=strjoin(found,',');
    arch_source='found in this machine; set HIP_ARCH to choose others';
end

% AMD architectures without texture/image hardware (comgr ISA metadata ImageSupport=0).
no_textures={'gfx942','gfx950','gfx9-4-generic','gfx1250','gfx1251'};
archs=strtrim(strsplit(arch,','));
bad=archs(cellfun(@(a) any(strcmp(strtok(a,':'),no_textures)), archs));
if ~isempty(bad)
    error('TIGRE:Compile:rocm',['TIGRE cannot be built for %s: these AMD GPUs (Instinct MI300 and MI350 among them) ' ...
        'have no texture hardware, which every TIGRE projector uses (see https://github.com/CERN/TIGRE/issues/1000). ' ...
        'Set HIP_ARCH to other architectures to build for those.'],strjoin(bad,', '));
end

rocm=struct('home',home,'hipcc',hipcc,'include',include,'lib',fullfile(home,'lib'), ...
            'arch',arch,'arch_source',arch_source);
end

function hipcc=find_hipcc(home)
% hipcc in the ROCm install, else the one on the PATH (some packages put it in /usr/bin).
candidates={fullfile(home,'bin','hipcc')};
if ispc
    candidates={fullfile(home,'bin','hipcc.exe'),fullfile(home,'bin','hipcc.bat'),candidates{1}};
end
for i=1:numel(candidates)
    if exist(candidates{i},'file')==2
        hipcc=candidates{i};
        return
    end
end
hipcc=find_on_path('hipcc');
if isempty(hipcc)
    hipcc=candidates{1};
end
end

function archs=detect_amd_gpus(home)
% The architectures (gfx...) of the AMD GPUs in this machine, or {} if none are found.
% rocm_agent_enumerator lists every agent, gfx000 being the CPU; amdgpu-arch lists only GPUs.
tools={fullfile(home,'bin','rocm_agent_enumerator'),fullfile(home,'llvm','bin','amdgpu-arch'), ...
       fullfile(home,'lib','llvm','bin','amdgpu-arch'),'rocm_agent_enumerator','amdgpu-arch'};
archs={};
for i=1:numel(tools)
    tool=tools{i};
    if ispc && ~isempty(fileparts(tool))
        tool=[tool '.exe'];
    end
    if isempty(fileparts(tool))
        tool=find_on_path(tool);
    elseif exist(tool,'file')~=2
        tool='';
    end
    if isempty(tool)
        continue
    end
    [status,out]=system(['"' tool '"']);
    if status~=0
        continue
    end
    found=unique(regexp(out,'gfx[0-9a-f]+','match'));
    found=found(~strcmp(found,'gfx000'));
    if ~isempty(found)
        archs=sort(found);
        return
    end
end
end

function path=find_on_path(program)
if ispc
    [status,out]=system(['where ',program]);
else
    [status,out]=system(['command -v ',program]);
end
path='';
if status==0
    lines=strtrim(strsplit(strtrim(out),newline));
    path=lines{1};
end
end
