"""격자 오차를 분리한다. n=24 관심 주파수 부근만 비교하고 원본은 변경하지 않는다.

    python -B benchmarks/check_resonant_quadrature.py
    python -B benchmarks/check_resonant_quadrature.py --n 15 --p 21 --nr 640
"""
import argparse
from dataclasses import replace
import os
from types import SimpleNamespace

if __name__ == "__main__":
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"

import compare_beer_spectrum as bench
from src_new import operators as ops


def compare(cfg, n):
    ctx, original, gyro, _ = bench.prepare(cfg, n, split=False)
    ab = bench.spectral_abs(ctx, original)
    quad = ops.resonant_context(ctx)
    refined = bench.beer4.build_operators(ctx)
    signs = {k: v for k, v in vars(refined).items() if k.endswith("_sgnK")}
    absolute = {k: v for k, v in vars(refined).items() if k.startswith("absK")}
    scale = cfg.physics.R_over_a/cfg.profile.R_over_Ln
    target = complex(.105, max(.05, .018*n - .028))
    history = None
    print(f"n={n} P={cfg.basis.N_p} Nr={cfg.grid.N_r} split_nodes={len(quad.grid.rs)}")
    for name, changes in (("raw", {}), ("sign", signs), ("sign+abs", signs | absolute)):
        op = SimpleNamespace(**(vars(original) | changes))
        A, model = bench.assemble(ctx, op, gyro, ab, "corrected")
        values, f = bench.solve(A, scale, target)
        stat, history = bench.measure(ctx, model, f, values, scale, history)
        print(f"{name:8} gamma={stat['gamma']:.10f} imag={stat['imag']:.8f} "
              f"residual={stat['residual']:.2e} phi_overlap={stat['prev_overlap']}", flush=True)
        del A, model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=24)
    parser.add_argument("--p", type=int, default=29)
    parser.add_argument("--nr", type=int, default=640)
    args = parser.parse_args()
    if args.nr < 4 or args.p < 1 or args.n < 1:
        parser.error("n, p must be positive and nr must be at least four")
    cfg = bench.load_config()
    compare(replace(cfg, mode=replace(cfg.mode, n_min=args.n, n_max=args.n, m_max=150),
                    grid=replace(cfg.grid, N_r=args.nr),
                    basis=replace(cfg.basis, N_p=args.p, hermite_width=3.5)), args.n)
