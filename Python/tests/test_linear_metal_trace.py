"""CPU tests for the LI-MAR projection interpolation step."""

import numpy as np
import pytest

from tigre.utilities.linear_metal_trace import linear_metal_trace


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_only_bracketed_gaps_change_and_views_are_independent(dtype):
    measured = np.broadcast_to(np.arange(8, dtype=dtype), (2, 3, 8)).copy()
    measured[1] = 10 - 2 * measured[1]
    trace = np.zeros_like(measured, dtype=bool)
    trace[0, 0, [0, 2, 3, 7]] = True  # left edge, internal run, right edge
    trace[0, 1, :] = True              # no measured rays
    trace[1, 0, [1, 4, 5]] = True     # two gaps and different slope
    proj = np.where(trace, np.nan, measured)
    expected = trace.copy()
    expected[0, 0, [0, 7]] = False
    expected[0, 1] = False

    # Use non-C-order arrays as produced by views of detector stacks.
    corrected, filled = linear_metal_trace(np.asfortranarray(proj), np.asfortranarray(trace))
    assert corrected.dtype == dtype
    np.testing.assert_array_equal(filled, expected)
    np.testing.assert_array_equal(corrected[~trace], measured[~trace])
    np.testing.assert_allclose(corrected[filled], measured[filled], atol=2e-15, rtol=0)
    assert np.all(np.isnan(corrected[trace & ~filled]))
    assert np.all(np.isnan(proj[trace]))


def test_quadratic_gap_exhibits_expected_curvature_bias():
    # Uniform grid, p(u)=u^2. The chord over [0,4] has midpoint error 4.
    proj = np.arange(5, dtype=np.float64)[None, :] ** 2
    trace = np.array([[False, True, True, True, False]])
    corrected, filled = linear_metal_trace(proj, trace)
    np.testing.assert_array_equal(filled, trace)
    np.testing.assert_array_equal(corrected - proj, [[0, 3, 4, 3, 0]])


def test_single_bin_and_clear_rows_remain_unchanged():
    proj = np.array([[np.inf], [-3.5]], dtype=np.float32)
    trace = np.array([[True], [False]])
    corrected, filled = linear_metal_trace(proj, trace)
    np.testing.assert_array_equal(corrected, proj)
    assert not np.any(filled)


@pytest.mark.parametrize(
    ("proj", "trace", "message"),
    [
        (np.zeros((3, 4), dtype=int), np.zeros((3, 4), dtype=bool), "float32 or float64"),
        (np.zeros((3, 4)), np.zeros((3, 4), dtype=int), "Boolean array"),
        (np.zeros((3, 4)), np.zeros((4, 3), dtype=bool), "same shape"),
        (np.full((2, 2), np.nan), np.zeros((2, 2), dtype=bool), "must be finite"),
    ],
)
def test_rejects_invalid_inputs(proj, trace, message):
    with pytest.raises(ValueError, match=message):
        linear_metal_trace(proj, trace)
