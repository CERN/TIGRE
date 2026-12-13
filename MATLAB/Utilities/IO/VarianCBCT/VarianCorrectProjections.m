function proj = VarianCorrectProjections(counts, angles, datafolder, geo, varargin)
%VARIANCORRECTPROJECTIONS Varian's corrections for projections that were not read from their .xim files
%
%   PROJ = VarianCorrectProjections(COUNTS, ANGLES, DATAFOLDER, GEO) applies
%   the corrections of VarianDataLoader to projections loaded some other way,
%   for example the projections of a Varian scan saved in RTK's format:
%   detector point scatter and kernel-based scatter correction, division by
%   the blank (air) scans, -log, and ring artifact correction (no beam
%   hardening correction).
%
%   COUNTS are the raw detector counts, [nv nu N], with the pixels as stored
%   in the .xim files. ANGLES are the kV source angles in degrees, 1 x N, as
%   VarianDataLoader's (gantry angle + 90). DATAFOLDER is the Varian scan
%   folder, with Scan.xml and the Calibrations folder. GEO is the geometry of
%   the projections (only the detector is used). PROJ are the line
%   integrals, single, [nv nu N], with the pixels as COUNTS.
%
%   Each projection's exposure (KVNormChamber in its .xim file) is not known
%   here, so the projections are scaled to the blank scans with one factor
%   for the whole scan: the brightest pixels the scan reaches, where nothing
%   attenuates the beam, become equal to the blank scan there. (The tube
%   current and pulse length in Scan.xml do not give it accurately: on a
%   COBRA2026 scan they were 26% off.)
%
%   VarianCorrectProjections(..., OPT, VAL) options, as in VarianDataLoader:
%       'dps': detector point scatter correction (default true)
%       'sc': kernel-based scatter correction (default true)
%       'gpuids': GPUs to use (default GpuIds())
%
%   See also VarianDataLoader, RTKDataLoader

[tag_DPS, tag_SC, gpuids] = parse_inputs(varargin{:});

% VarianDataLoader's pixel order (rot90 of the .xim page) is the stored one flipped left-right
proj = single(counts(:, end:-1:1, :));
[Blk, Sec, BlkAirNorm] = BlkLoader(datafolder);

% One exposure for the whole scan: the brightest pixels it reaches equal the blank scan there
n = size(proj, 3);
step = max(1, floor(n / 60));
sorted = sort(proj(:, :, 1:step:n), 3);
brightest = sorted(:, :, max(1, ceil(0.99 * size(sorted, 3))));
clear sorted
ratio = sort(reshape(brightest ./ max(mean(Blk, 3), realmin('single')), [], 1));
scale = ratio(ceil(0.995 * numel(ratio)));
airnorm = scale * mean(BlkAirNorm) * ones(1, n, 'single');

if tag_DPS || tag_SC
    ScCalib = ScCalibFromXML(datafolder);
end
if tag_DPS
    proj = DetectorPointScatterCorrection(proj, geo, ScCalib, gpuids);
    Blk = DetectorPointScatterCorrection(Blk, geo, ScCalib, gpuids);
end
if tag_SC
    proj = ScatterCorrection(ScCalib, Blk, BlkAirNorm, proj, airnorm, geo);
end
% LogNormal compares angles - 90 with the blank scans' gantry angles, from 0 to 360 degrees
angles = mod(angles - 90, 360) + 90;
proj = LogNormal(proj, angles, airnorm, Blk, Sec, BlkAirNorm, gpuids);
proj = EnforcePositive(proj);
proj = RingRemoval(proj);
proj = single(proj(:, end:-1:1, :));
end


function [tag_DPS, tag_SC, gpuids] = parse_inputs(varargin)
p = inputParser;
addParameter(p,'dps', true);
addParameter(p,'sc', true);
addParameter(p,'gpuids',GpuIds())
parse(p,varargin{:});
tag_DPS=p.Results.dps;
tag_SC=p.Results.sc;
gpuids=p.Results.gpuids;
end
