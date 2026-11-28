function [VM_proj] = MakeVMproj(material1_proj, material2_proj, energy, varargin)
%MAKEVMPROJ Synthesizes virtual monoenergetic (VM) projections from basis
%material thickness projections.
%
%   VM_proj = MakeVMproj(m1, m2, energy, 'material1', 'Al', 'material2', 'PMMA')
%
%   m1 and m2 are the thickness projections from DeDecompose, energy is in
%   keV. VM_proj = mu1(energy)*m1 + mu2(energy)*m2, with the attenuation
%   coefficients mu from Common/data/NIST_material_attenuation.json,
%   interpolated with a cubic spline. Reconstruct VM_proj with any TIGRE
%   algorithm to get a VM image.
%
%   Optional arguments (name-value pairs, names not case sensitive):
%       'material1'  default 'Al'
%       'material2'  default 'PMMA'
%
%   Method: Keeler A. et al., Technical note: TIGRE-DE for the creation of
%   virtual monoenergetic images from dual-energy cone-beam CT, Med Phys
%   2024, https://doi.org/10.1002/mp.17002 (citeme('TIGRE-DE')).
%
%   Coded by: Andrew Keeler
%   Contact: akeeler@luc.edu
%   Date: February 28, 2024

[material1, material2] = parse_inputs(varargin);

file = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'Common', 'data', 'NIST_material_attenuation.json');
if ~exist(file, 'file')
    error('TIGRE:MakeVMproj:MissingData', 'Attenuation data not found: %s', file);
end
NIST = jsondecode(fileread(file));

for material = {material1, material2}
    if ~isfield(NIST, material{1})
        error('TIGRE:MakeVMproj:InvalidInput', '%s is not (yet) a supported material in the NIST data. Supported materials: %s', ...
            material{1}, strjoin(fieldnames(NIST)', ', '));
    end
end

if ~isnumeric(energy) || ~isscalar(energy)
    error('TIGRE:MakeVMproj:InvalidInput', 'energy must be a number (keV).');
end
if (energy < max(min(NIST.(material1).energy),min(NIST.(material2).energy)) || energy > min(max(NIST.(material1).energy),max(NIST.(material2).energy)))
    warning('Requested energy is outside of expected range.  Results may be unreliable.')
end

%  Compute attenuation coefficients for basis materials at selected energy
material1_att = spline(NIST.(material1).energy, NIST.(material1).mu, energy);
material2_att = spline(NIST.(material2).energy, NIST.(material2).mu, energy);

VM_proj = material1_att*material1_proj + material2_att*material2_proj;
end


function [material1, material2] = parse_inputs(argin)
if mod(numel(argin), 2)
    error('TIGRE:MakeVMproj:InvalidInput', 'Optional arguments must be name-value pairs.');
end
material1 = '';
material2 = '';
for ii = 1:2:numel(argin)
    name = argin{ii};
    val = argin{ii+1};
    if ~ischar(val) && ~isstring(val)
        error('TIGRE:MakeVMproj:InvalidInput', '%s must be text.', char(name));
    end
    if strcmpi(name, 'material1')
        material1 = char(val);
    elseif strcmpi(name, 'material2')
        material2 = char(val);
    else
        error('TIGRE:MakeVMproj:InvalidInput', 'Invalid option "%s". Options: material1, material2', char(name));
    end
end
if isempty(material1)
    warning('Assuming Al for material1');
    material1 = 'Al';
end
if isempty(material2)
    warning('Assuming PMMA for material2');
    material2 = 'PMMA';
end
end
