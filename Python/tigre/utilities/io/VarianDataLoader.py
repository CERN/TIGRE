from __future__ import annotations
import numpy as np
from numpy.typing import NDArray
from tigre.utilities.geometry import Geometry
from tigre.utilities.io.varian.utils import PathLike
from tigre.utilities.io.varian.varian_io import (
    ProjData,
    ScanParams,
    ReconParams,
    read_varian_geometry,
    load_projections,
    load_blank_projections,
)
from tigre.utilities.io.varian.scatter import (
    DetScattParams,
    ScattParams,
    correct_detector_scatter,
    correct_scatter,
)
from tigre.utilities.io.varian.beam_hardening import correct_beam_hardening
from scipy.ndimage import median_filter
from tqdm import tqdm


def VarianDataLoader(filepath: PathLike, **kwargs) -> tuple[NDArray, Geometry, NDArray]:
    """Loads raw projection data (xim format) for CBCT scans acquired with Varian OBI
    (Truebeam 2.0 or 2.7). Option to perform detector scatter correction (dps) and FASKS scatter
    correction (sc) based on algorithm described in Sun & Star-Lack 2010
    (doi: 10.1088/0031-9155/55/22/007). Ring artifact correction is also applied.
    NOTE: This function has only been tested on clinical data from Varian Truebeam (Ver 2.7).

    Args:
        filepath (PathLike): folder containing projection data and calibration files.
        kwargs:
            acdc (bool): acceleration-deceleration correction (default: True)
            dps (bool): detector point scatter correction (default: True)
            sc (bool): kernel-based scatter correction (default: True)
            bh (bool): beam hardening correction (default: False). Slow; not yet tested on real data in Python.

    Returns:
        tuple[NDArray, Geometry, NDArray]: log-normalized projections, geometry, projection angles (in radians)
    """
    acdc, dps, sc, bh = parse_inputs(**kwargs)

    scan_params = ScanParams(filepath)
    recon_params = ReconParams(filepath)
    if recon_params.root is None:
        recon_params = None
    geometry = read_varian_geometry(scan_params, recon_params)

    blank_proj_data = load_blank_projections(filepath, scan_params)
    if acdc:
        angular_threshold = scan_params.calculate_angular_threshold()
        proj_data = load_projections(filepath, angular_threshold)
    else:
        proj_data = load_projections(filepath)

    if dps:
        dps_calib = DetScattParams(filepath)
        blank_proj_data.projs = correct_detector_scatter(blank_proj_data.projs, geometry, dps_calib)
        proj_data.projs = correct_detector_scatter(proj_data.projs, geometry, dps_calib)

    if sc:
        sc_calib = ScattParams(filepath)
        proj_data.projs = correct_scatter(proj_data, blank_proj_data, geometry, sc_calib)

    log_projs = log_normalize(proj_data, blank_proj_data)
    if bh:
        log_projs = correct_beam_hardening(log_projs, geometry, filepath, scan_params)
    log_projs = correct_ring_artifacts(log_projs)

    return log_projs, geometry, np.deg2rad(proj_data.angles)


def correct_projections(
    counts: NDArray,
    angles: NDArray,
    filepath: PathLike,
    geometry: Geometry,
    dps: bool = True,
    sc: bool = True,
) -> NDArray:
    """Varian's corrections for projections that were not read from their .xim files (for
    example the projections of a Varian scan saved in RTK's format): detector point scatter and
    kernel-based scatter correction, division by the blank (air) scans, -log, and ring artifact
    correction, as VarianDataLoader does (without beam hardening correction).

    Args:
        counts (NDArray): raw detector counts, shape (N, v, u), pixels as stored in the .xim files
        angles (NDArray): kV source angles in degrees, as VarianDataLoader's (gantry angle + 90)
        filepath (PathLike): Varian scan folder, with Scan.xml and the Calibrations folder
        geometry (Geometry): geometry of the projections (only the detector is used)
        dps (bool): detector point scatter correction (default: True)
        sc (bool): kernel-based scatter correction (default: True)

    Each projection's exposure (KVNormChamber in its .xim file) is not known here, so the
    projections are scaled to the blank scans with one factor for the whole scan: the brightest
    pixels the scan reaches, where nothing attenuates the beam, become equal to the blank scan
    there. (The tube current and pulse length in Scan.xml do not give it accurately: on a
    COBRA2026 scan they were 26% off.)

    Returns:
        NDArray: line integrals, float32, shape and pixel order as counts
    """
    scan_params = ScanParams(filepath)
    blank_proj_data = load_blank_projections(filepath, scan_params)

    # VarianDataLoader flips the .xim pixels left-right; so do the blank scans
    projs = np.ascontiguousarray(counts[..., ::-1], dtype=np.float32)
    blank = blank_proj_data.projs
    if blank.ndim == 3:
        blank = blank.mean(axis=0)
    brightest = np.percentile(projs[:: max(1, len(projs) // 60)], 99, axis=0)
    ratio = brightest / np.maximum(blank, np.finfo(np.float32).tiny)
    projs /= np.float32(np.percentile(ratio, 99.5))
    proj_data = ProjData(projs=projs, angles=np.asarray(angles, dtype=float))
    if dps:
        dps_calib = DetScattParams(filepath)
        blank_proj_data.projs = correct_detector_scatter(blank_proj_data.projs, geometry, dps_calib)
        proj_data.projs = correct_detector_scatter(proj_data.projs, geometry, dps_calib)
    if sc:
        sc_calib = ScattParams(filepath)
        proj_data.projs = correct_scatter(proj_data, blank_proj_data, geometry, sc_calib)
    log_projs = correct_ring_artifacts(log_normalize(proj_data, blank_proj_data))
    return np.ascontiguousarray(log_projs[..., ::-1], dtype=np.float32)


def correct_ring_artifacts(log_projs: NDArray, kernel_size: tuple[int, int] = (1, 9)) -> NDArray:
    """Applies median filter along column dimension to reduce ring artifacts."""
    print("Performing ring artifact correction:")
    log_projs = np.array([median_filter(p, size=kernel_size) for p in tqdm(log_projs)])
    return log_projs


def log_normalize(proj_data: ProjData, blank_proj_data: ProjData) -> NDArray:
    """Applies log normalization: p = -log(I/I0).

    Returns:
        NDArray: log normalized projections
    """
    log_projs = np.zeros_like(proj_data.projs)
    eps = np.finfo(proj_data.projs.dtype).eps

    print("Performing log normalization:")
    for i in tqdm(range(len(proj_data.angles))):
        blank_interp = blank_proj_data.interp_proj(proj_data.angles[i])
        ratio = (blank_interp / (proj_data.projs[i] + eps)) + eps
        ratio[ratio < 1] = 1
        log_projs[i] = np.log(ratio)
    return log_projs


def parse_inputs(**kwargs) -> tuple[bool, bool, bool, bool]:
    """
    Returns tags.
    ACDC: acceleration-deceleration correction (default: True)
    DPS: detector point scatter correction (default: True)
    SC: kernel-based scatter correction (default: True)
    BH: beam hardening correction (default: False)
    """

    acdc = kwargs["acdc"] if "acdc" in kwargs else True
    dps = kwargs["dps"] if "dps" in kwargs else True
    sc = kwargs["sc"] if "sc" in kwargs else True
    bh = kwargs["bh"] if "bh" in kwargs else False
    if sc and not dps:
        RuntimeWarning("dps should be enabled when sc=true.")
    return acdc, dps, sc, bh
