"""CTnoise.add: the noise level, and a new realisation every call unless a seed is given.

The GPU random number generator used to be seeded with 1234 on every call, so
every call added exactly the same noise.
"""
import numpy as np
import pytest

import tigre  # noqa: F401  (first: on Windows it puts CUDA's DLLs on the search path)

pytestmark = pytest.mark.gpu

try:
    from tigre.utilities import CTnoise
except ImportError:
    pytest.skip("TIGRE's CUDA extensions are not built", allow_module_level=True)


def _proj():
    return np.random.default_rng(0).random((4, 16, 24), dtype=np.float32) * 5


def test_two_calls_give_different_noise():
    p = _proj()
    assert not np.array_equal(CTnoise.add(p), CTnoise.add(p))


def test_same_seed_same_noise():
    p = _proj()
    a = CTnoise.add(p, seed=7)
    np.testing.assert_array_equal(CTnoise.add(p, seed=7), a)
    assert not np.array_equal(CTnoise.add(p, seed=8), a)


def test_numpy_seed_makes_it_reproducible():
    p = _proj()
    np.random.seed(3)
    a = CTnoise.add(p)
    np.random.seed(3)
    np.testing.assert_array_equal(CTnoise.add(p), a)


def test_negative_seed_is_refused():
    with pytest.raises(ValueError):
        CTnoise.add(_proj(), seed=-1)


def test_noise_level_follows_the_attenuation():
    # 100 mm of 0.04 /mm: I0 exp(-4) photons, so the line integral has a std of exp(2) / sqrt(I0) / 0.04.
    # Without attenuation, every object used to get the noise of exp(-1).
    noisy = CTnoise.add(np.full((4, 64, 64), 100, np.float32), Poisson=1e5, attenuation=0.04, seed=1)
    assert noisy.mean() == pytest.approx(100, abs=0.1)
    assert noisy.std() == pytest.approx(np.exp(2) / np.sqrt(1e5) / 0.04, rel=0.05)
