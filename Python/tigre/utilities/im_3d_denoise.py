import numpy as np
from tigre.utilities.cuda_interface._tv_proximal import tvdenoise

from .gpu import GpuIds


def im3ddenoise(img, iter=50, lmbda=15.0, gpuids=None):
    """Total variation denoising of a 3D image, on the GPU.

    Parameters
    ----------
    img : numpy.ndarray
        Image, float32, shape ``(z, y, x)``.
    iter : int, optional
        Number of iterations, 0 or more (0 returns a copy of ``img``). Default 50.
    lmbda : float, optional
        Data-fidelity weight: larger values keep the result closer to ``img``,
        so they denoise less. Default 15.
    gpuids : tigre.utilities.gpu.GpuIds, optional
        GPUs to use. Default: all available.

    Returns
    -------
    numpy.ndarray
        The denoised image.
    """
    if img.ndim != 3:
        raise ValueError(
            f"Expected a 3D array (nZ, nY, nX), got shape {img.shape}. "
            f"For 2D denoising, use tigre.utilities.im2ddenoise()."
        )
    # The CUDA code needs at least one iteration: with 0 it returned memory that
    # was never written, and a negative count ran practically forever.
    if iter < 0:
        raise ValueError(f"The number of iterations should be 0 or more, got {iter}")
    if iter == 0:
        return img.copy()
    imgmin = np.amin(img.ravel())
    img = img - imgmin
    imgmax = np.amax(img.ravel())
    # As MATLAB's im3DDenoise: a constant image gives 0/0 otherwise. The scale
    # is a float32 scalar: a float64 one would make the image float64 (NumPy 2),
    # which the CUDA denoiser does not take.
    img = img / np.float32(imgmax + 2 * np.finfo(np.float64).eps)

    if gpuids is None:
        gpuids = GpuIds()

    img = tvdenoise(img, iter, lmbda, gpuids)

    img *= imgmax
    img += imgmin

    return img
