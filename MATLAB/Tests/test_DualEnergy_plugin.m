function test_DualEnergy_plugin()
% Dual-energy plugin (MATLAB/Plugins/DualEnergy) on tiny synthetic data. CPU only.
% - DeDecompose maps each pixel pair (L, H) with the calibration polynomial,
%   matches low-kV projections by angle ('nearest', 'linear', 'skip') and uses
%   the kV pair it is given (kVl/kVh used to be ignored).
% - MakeVMproj at 100 keV, a tabulated energy, gives exactly the NIST values
%   (the table had 10 instead of 100 keV, so 100 keV was interpolated).
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cal = jsondecode(fileread(fullfile(root, 'Common', 'data', 'dual_energy_calibrations.json')));
poly = @(c, L, H) c(1)*L + c(2)*H + c(3)*L.^2 + c(4)*L.*H + c(5)*H.^2 + c(6)*L.^3 + c(7)*H.*L.^2 + c(8)*L.*H.^2 + c(9)*H.^3;

L = cat(3, [0.1 0.2; 0.3 0.4], [0.5 0.6; 0.7 0.8], [0.9 1.0; 1.1 1.2]);
H = 0.6*L + 0.05;
angles_l = [0.02 1.02 2.02];
angles_h = [0 1 2];
args = {'scanner', 'VarianTrueBeam', 'material1', 'Al', 'material2', 'PMMA'};

% nearest, 80/140 kV (default)
[m1, m2, ang] = DeDecompose(L, angles_l, H, angles_h, args{:});
c = cal.VarianTrueBeam.V_80_140.Al;
d = cal.VarianTrueBeam.V_80_140.PMMA;
assert(isequal(ang, angles_h), 'all high-kV angles should be kept');
for k = 1:3
    assert(max(max(abs(m1(:,:,k) - poly(c, L(:,:,k), H(:,:,k))))) < 1e-12, 'Al thickness should follow the 80/140 kV calibration');
    assert(max(max(abs(m2(:,:,k) - poly(d, L(:,:,k), H(:,:,k))))) < 1e-12, 'PMMA thickness should follow the 80/140 kV calibration');
end

% the kV pair given is used
m1_90 = DeDecompose(L, angles_l, H, angles_h, args{:}, 'kVl', 90, 'kVh', 140);
assert(max(max(abs(m1_90(:,:,1) - poly(cal.VarianTrueBeam.V_90_140.Al, L(:,:,1), H(:,:,1))))) < 1e-12, ...
    'kVl = 90 should use the 90/140 kV calibration');

% linear: halfway between two low-kV projections
m1_lin = DeDecompose(L, [0 1 2], H(:,:,1), 0.5, args{:}, 'interpolation', 'linear');
assert(max(max(abs(m1_lin - poly(c, (L(:,:,1) + L(:,:,2))/2, H(:,:,1))))) < 1e-12, ...
    'linear interpolation halfway should average the two low-kV projections');

% skip: nothing within 0.01 rad, everything within 0.05 rad
[m1_skip, ~, ang_skip] = DeDecompose(L, angles_l, H, angles_h, args{:}, 'interpolation', 'skip', 'tolerance', 0.01);
assert(isempty(m1_skip) && isempty(ang_skip), 'skip should drop projections without a close low-kV angle');
[~, ~, ang_skip] = DeDecompose(L, angles_l, H, angles_h, args{:}, 'interpolation', 'skip', 'tolerance', 0.05);
assert(isequal(ang_skip, angles_h), 'skip should keep projections within the tolerance');

% virtual monoenergetic projection at a tabulated energy
vm = MakeVMproj(m1, m2, 100, 'material1', 'Al', 'material2', 'PMMA');
assert(max(abs(vm(:) - (0.046*m1(:) + 0.0194*m2(:)))) < 1e-9, 'MakeVMproj at 100 keV should use the NIST values');
fprintf('PASS dual-energy plugin: decomposition, angle matching, kV pairs and VM projections\n');
end
