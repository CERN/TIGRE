import numpy as np
import pytest
from tigre.utilities.im_3d_denoise import im3ddenoise
from tigre.utilities.cuda_interface._AwminTV import AwminTV
from tigre.utilities.cuda_interface._minPICCS import minPICCS
from tigre.utilities.cuda_interface._minTV import minTV


@pytest.mark.parametrize("shape", [(256, 256), (256,)])
def test_non_3d_input_raises_value_error(shape):
    """im3ddenoise needs a 3D array and says so (issue #681)."""
    img = np.random.rand(*shape).astype(np.float32)
    with pytest.raises(ValueError, match="3D array"):
        im3ddenoise(img, iter=5)


# The TV functions with n iterations. 0 iterations returned memory that was never
# written, and a negative number ran practically forever. Both are now handled
# before the GPU is used.
TV_CALLS = {
    "im3ddenoise": lambda img, n: im3ddenoise(img, n),
    "minTV": lambda img, n: minTV(img, 0.01, n),
    "AwminTV": lambda img, n: AwminTV(img, 0.01, n),
    "minPICCS": lambda img, n: minPICCS(img, img, 0.01, n),
}


@pytest.mark.parametrize("name", sorted(TV_CALLS))
def test_zero_iterations_return_the_image(name):
    img = np.random.default_rng(0).random((4, 5, 6), dtype=np.float32)
    np.testing.assert_array_equal(TV_CALLS[name](img, 0), img)


@pytest.mark.parametrize("name", sorted(TV_CALLS))
def test_negative_iterations_raise_value_error(name):
    img = np.random.default_rng(0).random((4, 5, 6), dtype=np.float32)
    with pytest.raises(ValueError, match="0 or more"):
        TV_CALLS[name](img, -1)
