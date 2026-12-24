"""Small invariance and quadrature checks. Run with python -B -m pytest benchmarks/test_mode_tracking.py."""
from dataclasses import replace

import numpy as np

import mode_sweep as sweep
from track_modes import match, overlaps


def test_true_resonance_not_basis_center():
    cfg = sweep.beer.load_config()
    cfg = replace(cfg, grid=replace(cfg.grid, N_r=128), mode=replace(cfg.mode, m_max=150))
    grid = sweep.beer.build_grid(cfg)
    pf = sweep.beer.build_profiles(cfg, grid)
    modes = sweep.beer.build_modes(cfg, pf)[4]
    moved = tuple(replace(m, r=m.r + .004) for m in modes)
    basis = sweep.beer.build_basis(cfg, grid, moved)
    context = sweep.beer.ops.OperatorContext(cfg, grid, pf, basis)
    quad = sweep.beer.ops.resonant_context(context)
    lo, hi = grid.rs[[0, -1]]
    assert basis.widths == quad.basis.widths
    assert np.all(quad.grid.drs > 0)
    for mode in modes:
        signs = np.sign(mode.m/quad.pf.q - mode.n)
        np.testing.assert_allclose(quad.grid.drs @ signs, 2*mode.r-lo-hi, atol=2e-14, rtol=0)
        np.testing.assert_allclose(quad.grid.drs @ abs(quad.grid.rs-mode.r),
                                   .5*((mode.r-lo)**2 + (hi-mode.r)**2), atol=2e-14, rtol=0)


def test_fixed_width_and_independent_operators():
    ctx, a, _, _ = sweep.prepare(sweep.Case(5))
    ctx2, _, _, _ = sweep.prepare(sweep.Case(5, p=21))
    assert ctx.basis.widths == ctx2.basis.widths
    b = sweep.beer.beer4.build_operators(ctx, split=False)
    for key in ["K", "Od", "G", "Os_n", "M_over_n"]:
        assert (getattr(a, key) != getattr(b, key)).nnz == 0
    for key in ["G_nsqrtT_sgnK", "absK_TsqrtT"]:
        assert (getattr(a, key) != getattr(b, key)).nnz > 0


def test_branch_crossing_with_phase_and_different_m_and_p():
    def data(m, p, phi):
        return dict(n=5, m=np.array(m), r=[.5]*len(m), widths=[.03]*len(m), p=p,
                    lam=np.array([.2+.3j, .1+.31j]), phi=phi, states=np.stack([phi]*4))
    a = data([6, 7], 2, np.eye(4, dtype=complex)[:, [0, 2]])
    # A previously leading m=6 harmonic is now second, with a new phase.
    b = data([5, 6, 7], 3, np.eye(9, dtype=complex)[:, [6, 3]] * [2j, -3j])
    pick, result = match(a, 0, b)
    assert pick == 1 and result["pair_ok"]
    assert result["step_phi"] > .999999
    # Power outside the intersection belongs in the denominator.
    b["phi"][0, 1] = 3.
    np.testing.assert_allclose(overlaps(a,b)[0][0,1], 1/np.sqrt(2), atol=1.e-12)


def test_close_candidates_are_flagged():
    def data(f):
        return dict(n=1, m=[1], p=2, r=[.5], widths=[.03], lam=np.array([1j, 2j]),
                    phi=f, states=np.stack([f]*4))
    a = data(np.eye(2))
    b = data(np.array([[1, 1], [-1, 1]])/np.sqrt(2))
    assert not match(a, 0, b)[1]["pair_ok"]
