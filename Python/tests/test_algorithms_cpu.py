"""Algorithm logic on the CPU, with Ax/Atb replaced by a small dense matrix.

TIGRE's projectors need a GPU, but the algorithms around them are plain NumPy.
Replacing the projectors by an explicit matrix A (and its exact transpose) lets
these tests compare the algorithms with direct linear-algebra solutions.
"""
import numpy as np
import pytest

import tigre
import tigre.algorithms as algs
from tigre.algorithms import iterative_recon_alg as base_mod
from tigre.algorithms import krylov_subspace_algorithms as krylov_mod

N_VOXEL = np.array([2, 3, 3])
N_DET = np.array([2, 3])
N_ANGLES = 5


@pytest.fixture
def problem(monkeypatch):
    rng = np.random.default_rng(1)
    n = int(np.prod(N_VOXEL))
    m = N_ANGLES * int(np.prod(N_DET))
    A = rng.random((m, n)) + np.eye(m, n)  # well conditioned, m > n

    def Ax(img, geo, angles, projection_type="Siddon", **kwargs):
        out = A @ np.asarray(img, dtype=np.float64).ravel()
        return out.reshape(len(angles), *N_DET).astype(np.float32)

    def Atb(proj, geo, angles, backprojection_type="FDK", **kwargs):
        out = A.T @ np.asarray(proj, dtype=np.float64).ravel()
        return out.reshape(N_VOXEL).astype(np.float32)

    for mod in (base_mod, krylov_mod):
        monkeypatch.setattr(mod, "Ax", Ax)
        monkeypatch.setattr(mod, "Atb", Atb)
    monkeypatch.setattr(tigre, "Ax", Ax)
    monkeypatch.setattr(tigre, "Atb", Atb)

    geo = tigre.geometry(mode="cone", nVoxel=N_VOXEL.copy(), default=True)
    geo.nDetector = N_DET.copy()
    geo.dDetector = np.array([1.0, 1.0])
    geo.sDetector = geo.nDetector * geo.dDetector
    angles = np.linspace(0, 2 * np.pi, N_ANGLES, endpoint=False).astype(np.float32)
    x_true = rng.random(n)
    b = A @ x_true
    proj = b.reshape(N_ANGLES, *N_DET).astype(np.float32)
    return A, geo, angles, proj, x_true


def tikhonov(A, b, lmbda):
    n = A.shape[1]
    return np.linalg.solve(A.T @ A + lmbda**2 * np.eye(n), A.T @ b)


def test_lsmr_default_is_undamped_least_squares(problem):
    A, geo, angles, proj, x_true = problem
    x = algs.lsmr(proj, geo, angles, A.shape[1], verbose=False)
    np.testing.assert_allclose(x.ravel(), x_true, rtol=1e-3, atol=1e-3)


def test_lsmr_lambda_sets_damping(problem):
    A, geo, angles, proj, _ = problem
    alg = krylov_mod.LSMR(proj, geo, angles, 2, lmbda=3.0, verbose=False)
    assert alg.lmbda == 3.0
    assert krylov_mod.LSMR(proj, geo, angles, 2, verbose=False).lmbda == 0


def test_hybrid_lsqr_given_lambda_is_tikhonov(problem):
    A, geo, angles, proj, _ = problem
    x = algs.hybrid_lsqr(proj, geo, angles, A.shape[1], lmbda=2.0, verbose=False)
    np.testing.assert_allclose(x.ravel(), tikhonov(A, proj.ravel().astype(float), 2.0), rtol=1e-3, atol=1e-3)


def test_gcv_choice_matches_brute_force():
    rng = np.random.default_rng(2)
    B = rng.random((9, 8)) + np.eye(9, 8)
    b = rng.random(9)
    U, s, _ = np.linalg.svd(B)
    bhat = U.T @ b
    lam = krylov_mod._choose_lambda("gcv", None, None, B, b, bhat, s, np.linalg.norm(b))
    grid = np.linspace(1e-6, s[0], 200001)
    best = grid[np.argmin([krylov_mod._tikhonov_gcv(g, bhat, s) for g in grid])]
    assert lam == pytest.approx(best, rel=1e-2, abs=1e-4)


def test_hybrid_lsqr_gcv_runs(problem):
    A, geo, angles, proj, _ = problem
    rng = np.random.default_rng(2)
    noisy = (proj.ravel() + 0.05 * rng.standard_normal(proj.size)).reshape(proj.shape).astype(np.float32)
    alg = krylov_mod.hybrid_LSQR(noisy, geo, angles, A.shape[1], verbose=False)
    alg.run_main_iter()
    done = alg.lambda_vec[alg.l2l[0] > 0]
    assert len(done) >= 3 and np.all(done > 0)
    rel_res = np.linalg.norm(A @ alg.getres().ravel() - noisy.ravel()) / np.linalg.norm(noisy)
    assert rel_res < 0.1


def test_hybrid_lsqr_noise_level_meets_discrepancy(problem):
    A, geo, angles, proj, _ = problem
    rng = np.random.default_rng(3)
    b = proj.ravel().astype(float)
    noise = rng.standard_normal(b.size)
    noise *= 0.05 * np.linalg.norm(b) / np.linalg.norm(noise)
    noisy = (b + noise).reshape(proj.shape).astype(np.float32)
    x = algs.hybrid_lsqr(noisy, geo, angles, A.shape[1], noiselevel=0.05, verbose=False)
    rel_res = np.linalg.norm(A @ x.ravel() - noisy.ravel()) / np.linalg.norm(noisy.ravel())
    assert rel_res == pytest.approx(0.05, rel=0.05)


def test_flsqr_tv_derivative_pair_is_adjoint():
    rng = np.random.default_rng(4)
    u = rng.random((3, 4, 5))
    y = rng.random((3, 4, 5))
    for ax in range(3):
        lhs = np.sum(krylov_mod._forward_difference(u, ax) * y)
        rhs = np.sum(u * krylov_mod._forward_difference_adjoint(y, ax))
        assert lhs == pytest.approx(rhs, rel=1e-12)
        # D annihilates constants
        assert np.all(krylov_mod._forward_difference(np.ones_like(u), ax) == 0)


@pytest.mark.parametrize("kwargs", [{}, {"lmbda": 0.5}, {"noiselevel": 0.05}])
def test_hybrid_flsqr_tv_runs_and_fits_data(problem, kwargs):
    A, geo, angles, proj, x_true = problem
    x = algs.hybrid_flsqr_tv(proj, geo, angles, 6, verbose=False, **kwargs)
    rel_res = np.linalg.norm(A @ x.ravel() - proj.ravel()) / np.linalg.norm(proj.ravel())
    assert np.all(np.isfinite(x))
    assert rel_res < 0.2


def test_irn_tv_cgls_default_lambda_is_ten(problem):
    A, geo, angles, proj, _ = problem
    alg = krylov_mod.IRN_TV_CGLS(proj, geo, angles, 2, verbose=False)
    assert alg.lmbda == 10


def test_sart_family_reduces_lambda(problem, monkeypatch):
    from tigre.algorithms.art_family_algorithms import OS_SART

    # only the relaxation schedule is under test, not the update itself
    monkeypatch.setattr(OS_SART, "art_data_minimizing", lambda self: None)

    A, geo, angles, proj, _ = problem
    # W and V are given, so the setup does not call the projectors with other geometries
    nblocks = int(np.ceil(N_ANGLES / 2))
    alg = OS_SART(proj, geo, angles, 4, blocksize=2, lmbda=1.0, lmbda_red=0.5, verbose=False,
                  W=np.ones(proj.shape, np.float32), V=np.ones((nblocks, *N_VOXEL[1:]), np.float32))
    alg.run_main_iter()
    assert alg.lmbda == pytest.approx(1.0 * 0.5**4)


def _geo_snapshot(geo):
    return {k: np.array(v, copy=True) if isinstance(v, np.ndarray) else v
            for k, v in vars(geo).items()}


@pytest.mark.parametrize("alg", ["cgls", "lsqr", "lsmr"])
def test_algorithms_leave_geo_unchanged(problem, alg):
    # The algorithms used to expand geo's fields to one value per angle in place,
    # so the same geo could not be reused with a different number of angles. All
    # iterative algorithms go through the same decorator; these three run with
    # the dense-matrix projector.
    A, geo, angles, proj, x_true = problem
    before = _geo_snapshot(geo)
    getattr(algs, alg)(proj, geo, angles, 2, verbose=False)
    after = _geo_snapshot(geo)
    assert after.keys() == before.keys()
    for key in before:
        np.testing.assert_array_equal(np.asarray(after[key]), np.asarray(before[key]), err_msg=key)


@pytest.mark.parametrize(
    ("algorithm", "shared", "blocks"),
    [
        ("sart", True, [[0], [1], [2], [3], [4]]),
        ("sirt", False, [[0, 1, 2, 3, 4]]),
        ("ossart", False, [[4, 2], [0, 3], [1]]),
    ],
)
def test_sart_family_excludes_masked_rows(problem, monkeypatch, algorithm, shared, blocks):
    A, geo, angles, proj, _ = problem

    if algorithm == "ossart":
        # Uneven and reordered blocks, including a completely masked last block.
        def subsets(alphas, blocksize, strategy):
            return [alphas[block] for block in blocks], [np.array(block) for block in blocks]

        monkeypatch.setattr(base_mod, "order_subsets", subsets)

    ids = np.arange(proj.size).reshape(proj.shape)

    def rows(views):
        angle_idx = np.argmin(np.abs(views[:, :1] - angles), axis=1)
        return ids[angle_idx]

    def forward(x, _, views, *args, **kw):
        return (A[rows(views)] @ x.ravel()).astype(np.float32)

    def backward(y, _, views, *args, **kw):
        assert np.isfinite(y).all()
        return (A[rows(views).ravel()].T @ y.ravel()).reshape(N_VOXEL).astype(np.float32)

    monkeypatch.setattr(base_mod, "Ax", forward)
    monkeypatch.setattr(base_mod, "Atb", backward)
    mask = np.ones(proj.shape[1:] if shared else proj.shape, dtype=bool)
    mask[..., 0] = False
    if not shared:
        mask[1] = False
        mask[3, :, 0] = True
    valid = np.broadcast_to(mask, proj.shape)
    corrupted = proj.copy()
    corrupted[~valid] = np.resize([np.nan, np.inf, -np.inf, 1000], np.count_nonzero(~valid))
    W = np.linspace(0.05, 0.1, proj.size, dtype=np.float32).reshape(proj.shape)
    V = np.full((len(blocks), *N_VOXEL[1:]), 2.5, dtype=np.float32)

    options = dict(W=W, V=V, lmbda=0.1, computel2=True, OrderStrategy="ordered", verbose=False)
    if algorithm == "ossart":
        options["blocksize"] = 2
    reconstruct = getattr(algs, algorithm)
    with np.errstate(invalid="raise"):
        result, history = reconstruct(corrupted, geo, angles, 2, sinogram_mask=mask, **options)

    # Physically delete masked rows in each dense linear system before the update.
    expected = np.zeros(A.shape[-1])
    ref_errors = []
    for _ in range(2):
        for block in blocks:
            keep = ids[block][valid[block]]
            matrix = A[keep]
            residual = proj.ravel()[keep] - matrix @ expected
            expected += 0.1 / 2.5 * (matrix.T @ (W.ravel()[keep] * residual))
            expected = np.maximum(expected, 0)
        keep = ids[valid]
        ref_errors.append(np.linalg.norm(proj.ravel()[keep] - A[keep] @ expected))
    np.testing.assert_allclose(result.ravel(), expected, rtol=2e-6)
    np.testing.assert_allclose(history[0], ref_errors, rtol=2e-6)

    zero_filled, _ = reconstruct(np.where(valid, proj, 0), geo, angles, 2, **options)
    assert not np.allclose(zero_filled, result)
    np.testing.assert_array_equal(corrupted[valid], proj[valid])


def test_sirt_all_valid_mask_keeps_legacy_path(problem):
    A, geo, angles, proj, _ = problem
    options = dict(
        W=np.ones_like(proj),
        V=np.full((1, *N_VOXEL[1:]), A.shape[0] * A.shape[1], dtype=np.float32),
        verbose=False,
        computel2=True,
    )
    expected = algs.sirt(proj, geo, angles, 2, **options)
    actual = algs.sirt(proj, geo, angles, 2, sinogram_mask=np.ones(proj.shape[1:]), **options)
    for left, right in zip(actual, expected):
        np.testing.assert_array_equal(left, right)


@pytest.mark.parametrize(
    ("mask", "options", "message"),
    [
        (np.ones((2, 2)), {}, "single detector frame"),
        (np.full((2, 3), 0.5), {}, "only 0"),
        (np.zeros((2, 3), dtype=bool), {}, "at least one ray"),
        (np.eye(2, 3), {"init": "FDK"}, "initialization"),
        (np.eye(2, 3), {"init": "multigrid"}, "initialization"),
    ],
)
def test_sinogram_mask_rejected_before_projection(problem, mask, options, message):
    _, geo, angles, proj, _ = problem
    with pytest.raises(ValueError, match=message):
        algs.sart(proj, geo, angles, 2, sinogram_mask=mask, verbose=False, **options)


def test_incompatible_algorithm_rejects_sinogram_mask(problem):
    _, geo, angles, proj, _ = problem
    with pytest.raises(ValueError, match="supported only"):
        algs.cgls(proj, geo, angles, 2, sinogram_mask=np.eye(2, 3), verbose=False)
