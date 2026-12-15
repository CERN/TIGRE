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


def test_irn_outer_restart_defaults_to_warm_as_matlab(problem):
    A, geo, angles, proj, _ = problem
    assert krylov_mod.IRN_TV_CGLS(proj, geo, angles, 2, verbose=False).outer_restart == "warm"
    prior = np.zeros(geo.nVoxel, dtype=np.float32)
    assert krylov_mod.IRN_PICCS_CGLS(proj, geo, angles, 2, verbose=False, prior=prior).outer_restart == "warm"
    assert krylov_mod.IRN_TV_CGLS(proj, geo, angles, 2, verbose=False, outer_restart="COLD").outer_restart == "cold"
    with pytest.raises(ValueError, match="outer_restart"):
        krylov_mod.IRN_TV_CGLS(proj, geo, angles, 2, verbose=False, outer_restart="hot")


@pytest.mark.parametrize("restart", [True, False])
def test_irn_tv_cgls_honours_restart(problem, monkeypatch, restart):
    """A lost CGLS step restarts CGLS with the same weights only if restart=True;
    with restart=False the reweighting ends there, as in MATLAB's IRN_PICCS_CGLS."""
    A, geo, angles, proj, _ = problem
    calls = {"n": 0}

    def Atb(proj_, geo_, angles_, backprojection_type="FDK", **kwargs):
        calls["n"] += 1
        out = A.T @ np.asarray(proj_, dtype=np.float64).ravel()
        sign = -1 if calls["n"] == 3 else 1  # one wrong adjoint: the next step goes uphill
        return (sign * out).reshape(N_VOXEL).astype(np.float32)

    monkeypatch.setattr(krylov_mod, "Atb", Atb)
    monkeypatch.setattr(tigre, "Atb", Atb)
    alg = krylov_mod.IRN_TV_CGLS(proj, geo, angles, 6, niter_outer=1, lmbda=1e-3,
                                 restart=restart, verbose=False)
    alg.run_main_iter()
    kept = np.count_nonzero(alg.l2l[0])
    # restart=True: the bad step is undone, CGLS restarts and fills every
    # iteration; restart=False: the reweighting stops at the bad step.
    assert kept == (6 if restart else 2)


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


def test_fdk_detector_offset_per_projection(monkeypatch):
    # FDK used to fail on a per-projection offDetector (N, 2) with Wang weights (full circle, displaced
    # detector), and padded the detector by the second projection's v offset. Each projection now gets Wang
    # weights from its own offset, with one ramp for the scan, so that the weights of a ray and of the same
    # ray seen from the other side add up to 2 even though the offset changes.
    from tigre.algorithms import single_pass_algorithms as spa

    filtered = []
    monkeypatch.setattr(spa, "Atb", lambda proj, *args, **kwargs: filtered.append(proj))
    geo = tigre.geometry(mode="cone", nVoxel=np.array([4, 4, 4]), default=True)
    geo.nDetector = np.array([2, 512])
    geo.dDetector = np.array([0.1, 0.1])
    geo.sDetector = geo.nDetector * geo.dDetector
    geo.offDetector = np.array([[0.0, -20.0], [0.0, -20.6]] * 20)  # two offsets in turn
    angles = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    algs.fdk(np.ones((40, 2, 512), dtype=np.float32), geo, angles)
    assert len(filtered) == 1

    geo.check_geo(angles)
    w, zgeo = spa._wang_weights(np.ones((40, 2, 512), dtype=np.float32), geo)
    u = (np.arange(zgeo.nDetector[1]) - zgeo.nDetector[1] / 2 + 0.5) * zgeo.dDetector[1]
    for i, j in ((0, 1), (1, 0)):
        t_i, t_j = u + zgeo.offDetector[i, 1], u + zgeo.offDetector[j, 1]  # from the axis ray
        both = (np.abs(t_i - geo.offDetector[i, 1]) < geo.sDetector[1] / 2) & (
            np.abs(-t_i - geo.offDetector[j, 1]) < geo.sDetector[1] / 2)  # measured from both sides
        opposite = np.interp(-t_i[both], t_j, w[j, 0])
        np.testing.assert_allclose(w[i, 0, both] + opposite, 2, atol=1e-3)
