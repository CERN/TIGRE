import warnings

import numpy as np
from tigre.utilities.cuda_interface import _RandomNumberGenerator as RNG

def add(projections, Gaussian=None, Poisson=None, seed=None, attenuation=None):
    """Add realistic noise to simulated projections.

    Converts the line integrals to photon counts, adds Poisson (quantum) noise
    and Gaussian (electronic) noise, and converts back. Available as
    ``tigre.utilities.CTnoise.add``.

    Parameters
    ----------
    projections : numpy.ndarray
        Noise-free projections (line integrals).
    Gaussian : numpy.ndarray, optional
        Mean and standard deviation of the electronic noise, in photon counts,
        shape ``(2,)``. Default ``[0, 0.5]``.
    Poisson : float, optional
        Photon count of an unattenuated ray (I0). Lower values give noisier
        data. Default 60000, as MATLAB's ``addCTnoise``.
    seed : int, optional
        Seed of the GPU random number generator: the same seed gives the same
        noise. Default: a new one for every call, drawn from NumPy's global
        random state (so ``np.random.seed(...)`` makes a script reproducible).
        Before TIGRE 3.3 the seed was always the same, so every call added
        exactly the same noise.
    attenuation : float
        Linear attenuation coefficient, in 1/mm, of an image value of 1. A ray
        gets ``Poisson * exp(-attenuation * projections)`` photons, so it sets
        how many photons the object absorbs, and with it the noise:

        - If you know the units of the image: 1 for 1/mm (as reconstructions of
          real scans), 0.1 for 1/cm, 0.018 for a density in g/cm³ (water at
          80 keV).
        - If you know a material in it: its attenuation in 1/mm divided by its
          image value. In TIGRE's head phantom soft tissue is 0.4, so
          0.0184 / 0.4 = 0.046.
        - If you know neither: ``A / projections.max()``, with ``A`` the
          attenuation of the thickest ray: about 4 for medical images, 2 for
          industrial ones. Compute it once for a whole dataset, not for each
          image, or small and large objects get the same relative noise.

        If not given, it is ``1 / projections.max()``, as before TIGRE 3.4: the
        most attenuated ray always keeps 37 % of the photons, whatever the
        object. This is deprecated and gives a warning. In TIGRE 4 the default
        will be 1, with an error if the most attenuated ray would then get less
        than one photon.

    Returns
    -------
    numpy.ndarray
        Noisy projections, float32, same shape and units. Rays that get less
        than one photon are set to one photon.

    Examples
    --------
    >>> from tigre.utilities import CTnoise
    >>> noisy = CTnoise.add(proj, Poisson=1e5, Gaussian=np.array([0, 10]), attenuation=1)
    """

    if Poisson is not None:
        if not np.isscalar(Poisson):
            raise ValueError(
                "Poisson value should be an scalar, is " + str(type(Poisson)) + " instead."
            )
    else:
        # same default photon count as MATLAB's addCTnoise
        Poisson = 60000
        if attenuation is None and np.max(projections) > Poisson:
            Poisson = np.max(projections) / 5
    if Gaussian is not None:
        if not isinstance(Gaussian, np.ndarray):
            raise ValueError(
                "Gaussian value should be an array, is " + str(type(Gaussian)) + " instead."
            )
        if Gaussian.shape != (2,):
            raise ValueError("Gaussian shape should be 1x2, is " + str(Gaussian.shape) + "instead.")
    else:
        Gaussian = np.array([0, 0.5])
    if attenuation is None:
        warnings.warn(
            "CTnoise.add without 'attenuation' scales the attenuation to the maximum of the projections, so the "
            "noise is not physical. Pass the attenuation, in 1/mm, of an image value of 1: 1 if your image is in "
            "1/mm, 0.046 for TIGRE's head phantom, or 4/projections.max() if you don't know its units. In TIGRE 4 "
            "the default will be 1.",
            FutureWarning,
            stacklevel=2,
        )
        attenuation = 1 / np.max(projections)
    elif not (np.isscalar(attenuation) and attenuation > 0):
        raise ValueError("attenuation should be a positive scalar, is " + str(attenuation) + " instead.")
    # Python floats: NumPy scalars could turn the float32 projections into float64
    attenuation = float(attenuation)
    Poisson = float(Poisson)
    projections = Poisson * np.exp(-attenuation * projections)

    projections = RNG.add_noise(projections, Gaussian[0], Gaussian[1], seed=seed)
    # a ray can get no photons, or a negative reading from the Gaussian term, where the log is not finite
    np.maximum(projections, 1, out=projections)

    projections = -np.log(projections / Poisson) / attenuation
    projections = np.float32(projections)
    return projections
