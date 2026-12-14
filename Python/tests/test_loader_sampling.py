"""The scanner loaders' sampling="equidistant" loads exactly num_angles projections."""

import importlib

import numpy as np
import pytest


@pytest.mark.parametrize("loader", ["Nikon", "Bruker", "YXLON", "Diondo"])
@pytest.mark.parametrize("n", [356, 190])
def test_equidistant_gives_num_angles(loader, n):
    module = importlib.import_module("tigre.utilities.io." + loader + "DataLoader")
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
    sub, indices = module.parse_inputs(None, angles, sampling="equidistant", num_angles=50)[:2]
    assert len(indices) == 50 and indices[0] == 0 and indices[-1] == n - 1
    np.testing.assert_array_equal(sub, angles[indices])
