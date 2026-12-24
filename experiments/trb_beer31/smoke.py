"""Independent cross-checks. Only this test imports the Python Beer model."""

import argparse
from contextlib import ExitStack
from dataclasses import replace
import sys
from unittest.mock import patch

from run import HERE, Case, build_arguments, executable, run_native, spectrum

import numpy as np
from scipy import linalg

sys.path.insert(0, str(HERE.parents[1] / "benchmarks"))
import compare_beer_spectrum as reference
from src_new import basis, modes


def trb_modes(cfg, pf):
    """Reconstruct the TRB grid cell from q independently of the executable."""
    groups = {}
    for n, harmonics in modes.build_modes(cfg, pf).items():
        group = []
        for mode in harmonics:
            cell = np.searchsorted(pf.q, mode.m/n, side="right")
            centre = cell / cfg.grid.N_r
            if mode.m * cfg.physics.rho_star / centre <= cfg.mode.kyrhoi_max:
                group.append(replace(mode, r=centre))
        groups[n] = tuple(group)
    return groups


def trb_width(cfg):
    def width(r_mode, w0, left_margin, right_margin):
        # Original default-real ratios in the adwq=-2 branch are single precision.
        p = cfg.basis.N_p
        if r_mode < float(np.float32(5/7)*np.float32(p))*w0:
            return float(np.float32(7/5))*r_mode/p
        if 1-r_mode < float(np.float32(4/7)*np.float32(p))*w0:
            return float(np.float32(7/4))*(1-r_mode)/p
        return w0

    return width


def derivative_terms(ctx, a):
    """Add the product derivatives directly to the reference matrix.

    Apply Omega_d to u*W and subtract u*Omega_d(W) analytically. This tests
    the extra G terms in the Fortran code without constructing G here.
    """
    bs = ctx.basis
    n = bs.N_basis
    den, ti = ctx.pf.n_eq, ctx.pf.Ti_eq
    dn, dt = ctx.pf.dln_n_dr, ctx.pf.dln_Ti_dr
    phys = ctx.config.physics
    c = reference.beer4.Closure()
    for mode, sj in zip(bs.modes, bs.blocks, strict=True):
        for dm in (-1, 1):
            si = bs.block_of.get((mode.n, mode.m + dm))
            if si is None:
                continue

            def correction(outer, du):
                v = .5j * dm * phys.rho_star * phys.epsilon * ti * outer * du
                return (bs.W[si] * ctx.grid.rdrs) @ (v * bs.W[sj]).T

            d_t = correction(1., ti * dt)
            d_p = correction(den, -dn / den)
            d_n = correction(den, ti / den * (dt - dn))
            for field, coeff, left, right in ((2, 4, c.b_1, c.b_2), (3, 3, c.b_3, c.b_4)):
                rows = slice(field*n+si.start, field*n+si.stop)
                a[rows, sj] += coeff*d_t + 2*(left+right)*d_n
                a[rows, 2*n+sj.start:2*n+sj.stop] -= 2*left*d_p
                a[rows, 3*n+sj.start:3*n+sj.stop] -= 2*right*d_p


def beer_mirror_delta(op, gyro, a):
    """Remove the three SNU contributions *after* eliminating phi.

    The native code changes radial integrands before eliminating phi. Check
    its result using the opposite order and the independent Python operators.
    """
    n = len(a) // 4
    den, vel, par, perp = [slice(j*n, (j+1)*n) for j in range(4)]
    a[vel, den] -= op.G_T_over_n.toarray()
    a[par, vel] -= 2*op.G_nT.toarray()

    # The SNU G_sgnK heat-flux terms contain +Gamma_2 phi in q_perp.
    k = 2j*np.sqrt(2/np.pi)
    gs = k*op.G_sqrtT_sgnK
    to_flr = k*op.G_nsqrtT_sgnK @ gyro.G2 @ gyro.R_phi
    flr_den = to_flr @ (op.M_T_over_n @ gyro.G1 - gyro.G2 @ op.M_T_over_n)
    flr_perp = to_flr @ gyro.G2 @ op.M_over_n
    a[par, den] -= flr_den.toarray()
    a[par, par] += gs.toarray()
    a[par, perp] -= (gs + flr_perp).toarray()
    a[perp, den] += (flr_den - k*op.G_TsqrtT_sgnK).toarray()
    a[perp, perp] += (gs + flr_perp).toarray()


def check(binary, env, case):
    data = run_native(binary, env, case)
    cfg = reference.load_config()
    cfg = replace(cfg, mode=replace(cfg.mode, n_min=case.ntor, n_max=case.ntor, m_max=case.mmax),
                  basis=replace(cfg.basis, N_p=case.nwaverad, hermite_width=case.delwavescale),
                  grid=replace(cfg.grid, N_r=case.jmaxp1),
                  profile=replace(cfg.profile, R_over_Ln=case.rln,
                                  R_over_LTi=case.rlti, R_over_LTe=case.rlti))
    with ExitStack() as stack:
        stack.enter_context(np.errstate(invalid="ignore" if case.rln == 0 else "raise"))
        if case.trb_basis:
            stack.enter_context(patch.object(reference, "build_modes", trb_modes))
            stack.enter_context(patch.object(basis, "mode_width", trb_width(cfg)))
        ctx, op, gyro, _ = reference.prepare(cfg, case.ntor, split=case.split)
    bs = ctx.basis
    p = case.nwaverad
    starts = {mode.m: block.start+1 for mode, block in zip(bs.modes, bs.blocks, strict=True)}
    expected_labels = []
    for mode, width in zip(bs.modes, bs.widths, strict=True):
        for j in range(p):
            expected_labels.append((starts[mode.m]+j, mode.n, mode.m, j,
                                    np.searchsorted(ctx.pf.q, mode.m/mode.n, side="right"),
                                    starts.get(mode.m-1, 0), starts.get(mode.m+1, 0), mode.r, width))
    np.testing.assert_allclose(data["modes"], expected_labels, rtol=1.e-13, atol=1.e-14)
    ab = reference.spectral_abs(ctx, op)
    operator, model = reference.assemble(ctx, op, gyro, ab, equations="corrected")
    a = operator.toarray()
    if case.product_rule:
        derivative_terms(ctx, a)
    if case.beer_1996:
        beer_mirror_delta(op, gyro, a)
    error = np.linalg.norm(data["A"] - a) / np.linalg.norm(a)
    np.testing.assert_allclose(data["A"], a, atol=2.e-9, rtol=2.e-9)
    if error > 2.e-9:
        raise AssertionError(f"matrix relative error {error:.3e}")

    # The executable updates phi at the midpoint. Compare to eliminating phi
    # and applying a single linear RK2 polynomial to all four fields.
    v = data["initial"].copy()
    for _ in range(case.steps):
        v += case.dtt * (a @ (v + .5*case.dtt*(a @ v)))
    phi = model.sub_fields(v.reshape(4, -1))[2]
    np.testing.assert_allclose(data["state"], v, atol=1.e-10, rtol=1.e-10)
    np.testing.assert_allclose(data["final_phi"], phi, atol=1.e-10, rtol=1.e-10)
    values = linalg.eigvals(a)
    native = spectrum(data)
    lam = native["eigenvalue"]
    np.testing.assert_allclose(lam.real, values.real.max(), atol=1.e-9, rtol=1.e-9)
    np.testing.assert_allclose(np.min(abs(values-lam)), 0, atol=1.e-9)
    print(f"PASS n={case.ntor} P={p} trb_basis={case.trb_basis} flat={case.rln==case.rlti==0} "
          f"product_rule={case.product_rule} beer_1996={case.beer_1996} split={case.split} dim={len(a)} "
          f"matrix_rel={error:.3e} max={np.max(abs(data['A']-a)):.3e} "
          f"RK2={np.linalg.norm(v-data['state']):.3e} phi={np.linalg.norm(phi-data['final_phi']):.3e} "
          f"lambda={lam:.12g} residual={native['residual']:.3e}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    build_arguments(parser)
    parser.add_argument("--peak", action="store_true", help="also check the n=15, P=11 CBC case")
    args = parser.parse_args()
    cases = [Case(), Case(split=False), Case(ntor=5, nwaverad=4, rln=0., rlti=0.), Case(product_rule=True),
             Case(nwaverad=15, trb_basis=True), Case(beer_1996=True),
             Case(nwaverad=15, trb_basis=True, product_rule=True, beer_1996=True)]
    if args.peak:
        cases.extend(Case(ntor=15, nwaverad=11, beer_1996=flag) for flag in (False, True))
    with executable(args) as (binary, env):
        for case in cases:
            check(binary, env, case)


if __name__ == "__main__":
    main()
