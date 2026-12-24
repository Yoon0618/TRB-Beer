"""Compute one-factor convergence cases. Run track_modes.py on the same folder.

python -B benchmarks/mode_sweep.py --out results/modes --n 5 15
python -B benchmarks/mode_sweep.py --out results/modes --n 24 28
"""
import argparse
from dataclasses import dataclass, replace
import os
from pathlib import Path
import time

if __name__ == "__main__":
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
from scipy import linalg
from scipy.sparse.linalg import LinearOperator, eigs
import compare_beer_spectrum as beer


@dataclass(frozen=True)
class Case:
    n: int
    p: int = 11
    width: float = 3.5
    low: int = 0   # additional m below the initial band, negative for trimming
    high: int = 0  # additional m above the initial band
    nr: int = 768

    def key(self):
        return f"n{self.n}_p{self.p}_w{self.width:g}_lo{self.low}_hi{self.high}_r{self.nr}"


def paths(n):
    # Each path starts at the same reference. Sweep outwards in each direction.
    a = Case(n)
    step = .125 if n in (5, 15) else .25
    widths = [step*i for i in range(1, int(1.5/step)+1)]
    result = {
        "grid": [a, replace(a, nr=1536)],
        "p-": [a] + [replace(a, p=i) for i in range(10, 6, -1)],
        "p+": [a] + [replace(a, p=i) for i in range(12, 30)],
        "w-": [a] + [replace(a, width=3.5-v) for v in widths],
        "w+": [a] + [replace(a, width=3.5+v) for v in widths],
        "lower-": [a] + [replace(a, low=-k) for k in (1, 2)],
        "lower+": [a] + [replace(a, low=k) for k in (1, 2, 3)],
        "upper-": [a] + [replace(a, high=-k) for k in (1, 2, 3)],
        "upper+": [a] + [replace(a, high=k) for k in (1, 2, 3)],
    }
    if n == 15:
        b = replace(a, p=21)
        result["w21-"] = [b]+[replace(b, width=b.width-i/4) for i in range(1, 7)]
        result["w21+"] = [b]+[replace(b, width=b.width+i/4) for i in range(1, 7)]
    return result


def prepare(c):
    cfg = beer.load_config()
    cfg = replace(cfg, mode=replace(cfg.mode, n_min=c.n, n_max=c.n, m_max=150),
                  basis=replace(cfg.basis, N_p=c.p, hermite_width=c.width),
                  grid=replace(cfg.grid, N_r=c.nr))
    pf = beer.build_profiles(cfg, beer.build_grid(cfg))
    base = beer.build_modes(cfg, pf)[c.n]
    by_m = {m.m: m for m in base}
    lo, hi = base[0].m, base[-1].m
    if lo-c.low < 1 or hi+c.high > cfg.mode.m_max:
        raise ValueError("m range outside scan limits")
    # Extra harmonics use the closest accepted radial centre; keep the real m
    # for k_parallel, FLR and drifts. These are tests of the boundary extension.
    modes = tuple(replace(by_m[min(hi, max(lo, m))], m=m)
                  for m in range(lo-c.low, hi+c.high+1))
    # Freeze the cap even when changing p. At p=29 this is the ordinary rule.
    margin = np.sqrt(2*29-1) + 3
    widths = tuple(min(c.width*cfg.physics.rho_star, m.r/margin, (1-m.r)/margin)
                   for m in modes)
    return beer.prepare(cfg, c.n, modes=modes, widths=widths)


def eigenpairs(A, scale, center, k):
    """All right eigenvectors or k shift-invert pairs near a stated target."""
    dense = A.toarray(order="F")
    if center is None:
        return linalg.eig(dense, overwrite_a=True)
    shift = center / scale
    dense.ravel(order="F")[::len(dense)+1] -= shift
    lu = linalg.lu_factor(dense, overwrite_a=True)
    solve = LinearOperator(A.shape, matvec=lambda v: linalg.lu_solve(lu, v, check_finite=False),
                           dtype=np.complex128)
    rng = np.random.default_rng(714)
    v0 = rng.normal(size=A.shape[0]) + 1j*rng.normal(size=A.shape[0])
    inv, vec = eigs(solve, k=k, which="LM", tol=1e-10, v0=v0, ncv=2*k+10)
    return shift + 1/inv, vec


def compute(c, file, *, full_limit=2250, k=28, center=None):
    t = time.monotonic()
    ctx, op, gyro, gram = prepare(c)
    bs = ctx.basis
    A, model = beer.assemble(ctx, op, gyro, beer.spectral_abs(ctx, op), "code")
    scale = ctx.config.physics.R_over_a / ctx.config.profile.R_over_Ln
    target = complex(.09, max(.05, .018*c.n - .028))
    if center is None and A.shape[0] > full_limit:
        center = target
    values, right = eigenpairs(A, scale, center, k)
    # Retain the rightmost and the closest to the ITG frequency for tracking.
    idx = np.argsort(-values.real)
    if center is None:
        near = np.argsort(abs(scale*values-target))[:k]
        idx = idx[np.isin(idx, np.union1d(idx[:k], near))]
    v, u = values[idx], np.ascontiguousarray(right[:, idx])
    del right
    res = np.linalg.norm(A@u-u*v, axis=0) / np.maximum(np.abs(v)*np.linalg.norm(u,axis=0), 1e-13)
    if not np.isfinite(res).all() or np.max(res) > 1e-6:
        raise ValueError(f"{c.key()} excessive residual {np.max(res)}")
    fields = u.reshape(4, bs.N_basis, -1)
    phi = model.sub_fields(fields)[2]
    np.testing.assert_allclose(model.rhs(fields), (u*v).reshape(fields.shape),
                               rtol=2e-6, atol=2e-10)
    filename = file.with_suffix(".partial")
    with filename.open("wb") as fp:
        np.savez(fp, lam=scale*v, states=fields, phi=phi, residual=res, gram=gram,
                 m=[mode.m for mode in bs.modes], r=[mode.r for mode in bs.modes],
                 widths=bs.widths, p=c.p, nr=c.nr, n=c.n, scale=scale, dim=A.shape[0],
                 center=np.nan if center is None else center, count=len(values),
                 full=center is None, seconds=time.monotonic()-t)
    filename.replace(file)
    print(f"{c.key()} {A.shape[0]} {'full' if center is None else 'window'} "
          f"lead={v[0]*scale:.7f} elapsed={time.monotonic()-t:.1f}s", flush=True)


def refined_residual(c, folder):
    """Reapply the refined-grid RHS to every retained coarse-grid eigenpair."""
    with np.load(folder / (c.key()+".npz")) as saved:
        ctx, op, gyro, _ = prepare(replace(c, nr=2*c.nr))
        np.testing.assert_array_equal(ctx.basis.widths, saved["widths"])
        A, model = beer.assemble(ctx, op, gyro, beer.spectral_abs(ctx, op), "code")
        x = saved["states"]
        rhs = model.rhs(x).reshape(-1, x.shape[-1])
        expect = x.reshape(rhs.shape)*(saved["lam"]/saved["scale"])
        err = np.linalg.norm(rhs-expect, axis=0)/np.linalg.norm(expect,axis=0)
        # Follow the first candidate locally. This is not a second global search.
        scale = float(saved["scale"])
        old = saved["lam"][0]
        v = x[..., 0].ravel()
        mat = A.toarray(order="F")
        mat.ravel(order="F")[::len(mat)+1] -= old/scale + 2.e-7
        lu = linalg.lu_factor(mat, overwrite_a=True)
        for _ in range(5):
            v = linalg.lu_solve(lu, v)
            v /= np.linalg.norm(v)
        val = np.vdot(v, A @ v)
        res = np.linalg.norm(A @ v - val*v)/abs(val)
        overlap = abs(np.vdot(v, x[..., 0].ravel()))
        if not res < 1.e-7 or not overlap > .99:
            raise ArithmeticError("refined-grid mode did not match")
        print(f"{c.key()} Nr={2*c.nr} old_residual={err[0]:.4e} "
              f"gamma={val.real*scale:.10f} delta_gamma={(val*scale-old).real:.4e} "
              f"delta_imag={(val*scale-old).imag:.4e} state_overlap={overlap:.10f} "
              f"residual={res:.3e}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--full-limit", type=int, help="override default full-spectrum dimension cutoff")
    parser.add_argument("--upgrade", action="store_true",
                        help="replace local-window checkpoints with full spectra below the cutoff")
    parser.add_argument("--paths", nargs="+", choices=list(paths(15)))
    parser.add_argument("--check-grid", action="store_true", help="recheck p=29 at twice the grid size")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for n in args.n:
        if args.check_grid:
            refined_residual(Case(n, p=29), args.out)
            continue
        done = set()
        for name, cases in paths(n).items():
            if args.paths and name not in args.paths:
                continue
            for c in cases:
                file = args.out / (c.key()+".npz")
                if c in done:
                    continue
                done.add(c)
                # Large-n high-order studies use an explicit frequency window.
                limit = args.full_limit
                if limit is None:
                    limit = 3000 if n in (5, 15) or c.p <= 15 else 1200
                previous = None
                if file.exists():
                    if not args.upgrade:
                        continue
                    with np.load(file) as z:
                        if bool(z["full"]) or int(z["dim"]) > limit:
                            continue
                        previous = z["lam"][0]
                compute(c, file, full_limit=limit)
                if previous is not None:
                    with np.load(file) as z:
                        print(f"check {c.key()} lead_diff={abs(previous-z['lam'][0]):.3g}", flush=True)


if __name__ == "__main__":
    main()
