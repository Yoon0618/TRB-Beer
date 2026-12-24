"""작은 TRB 수치 감사. 루트에서 python -B benchmarks/check_trb_numerics.py

결과는 표준 출력으로만 보낸다. 지원되는 n>0 단조 q 설정에서
실제 RHS와 독립적인 약형 L, 곡률 작용, 유리면 분할 구적을 비교한다.
"""

from dataclasses import replace
import os
from pathlib import Path
import sys

if __name__ == "__main__":
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
from scipy import sparse, special
from scipy.sparse.linalg import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks import compare_beer_spectrum as bench


def weak_laplacian(ctx):
    """강형 라플라시안을 부분적분한 식. 적분 구간 양 끝의 경계항도 유지한다."""
    grid, bs = ctx.grid, ctx.basis
    blocks = []
    for mode, s in zip(bs.modes, bs.blocks, strict=True):
        w, dw = bs.W[s], bs.dWdr[s]
        boundary = np.outer(w[:, -1], dw[:, -1]) * grid.rs[-1]
        boundary -= np.outer(w[:, 0], dw[:, 0]) * grid.rs[0]
        blocks.append(boundary - (dw * grid.rdrs) @ dw.T
                      - mode.m**2 * (w * grid.drs / grid.rs) @ w.T)
    return ctx.config.physics.rho_star**2 * sparse.block_diag(blocks, format="csr")


def drift_loss(ctx, op, v):
    """전체 m±1과 반경 격자에 D=i Od_over_T를 먼저 적용한 후 손실을 측정한다."""
    bs, grid, phys = ctx.basis, ctx.grid, ctx.config.physics
    action = {}
    for mode, s in zip(bs.modes, bs.blocks, strict=True):
        value = mode.m * (v[s] @ bs.W[s]) / grid.rs
        derivative = v[s] @ bs.dWdr[s]
        for dm in (-1, 1):
            m = mode.m + dm
            part = 0.5 * phys.rho_star * phys.epsilon * (value - dm * derivative)
            action[m] = action.get(m, 0) + part
    retained = np.zeros_like(v, dtype=complex)
    total = sum(np.abs(row)**2 @ grid.rdrs for row in action.values())
    for mode, s in zip(bs.modes, bs.blocks, strict=True):
        row = action.pop(mode.m)
        retained[s] = bs.W[s] @ (row * grid.rdrs)
    np.testing.assert_allclose(retained, 1j * op.Od_over_T @ v, atol=1e-12, rtol=1e-10)
    missing_m = sum(np.abs(row)**2 @ grid.rdrs for row in action.values())
    return 1 - np.vdot(retained, retained).real / total, missing_m / total


def split_reference(ctx, op):
    """n=15, m'=22의 |K|와 출력 m=23 부호 항을 유리면에서 나눠 적분한다."""
    bs, pf, eps = ctx.basis, ctx.pf, ctx.config.physics.epsilon
    j = next(i for i, m in enumerate(bs.modes) if m.m == 22)
    mode = bs.modes[j]
    assert bs.modes[j + 1].m == mode.m + 1
    edges = np.union1d(np.linspace(ctx.grid.rs[0], 1, 65), [mode.r])
    x, weight = special.roots_legendre(16)
    half = np.diff(edges)[:, None] / 2
    r = (edges[:-1, None] + half * (1 + x)).ravel()
    measure = (half * weight).ravel() * r
    p = np.arange(ctx.config.basis.N_p)[:, None]

    def values(i):
        width = bs.widths[i]
        y = (r - bs.modes[i].r) / width
        psi = special.eval_hermite(p, y) * np.exp(-y*y / 2)
        return psi / np.sqrt(np.sqrt(np.pi) * 2.**p * special.factorial(p) * r * width)

    wj, wi = values(j), values(j + 1)
    k = eps * (mode.m / pf.q_func(r) - mode.n)
    g = -0.5j * eps**2 * r / pf.q_func(r) * np.sqrt(pf.Ti_func(r))
    ref_k = (wj * measure * abs(k)) @ wj.T
    ref_g = (wi * measure * g * np.sign(k)) @ wj.T
    sj, si = bs.blocks[j], bs.blocks[j + 1]
    err_k = np.linalg.norm(op.absK[sj, sj].toarray() - ref_k) / np.linalg.norm(ref_k)
    err_g = np.linalg.norm(op.G_sqrtT_sgnK[si, sj].toarray() - ref_g) / np.linalg.norm(ref_g)
    return err_k, err_g


def check(cfg, n, p, nr, m_max):
    cfg = replace(cfg, mode=replace(cfg.mode, n_min=n, n_max=n, m_max=m_max),
                  grid=replace(cfg.grid, N_r=nr), basis=replace(cfg.basis, N_p=p))
    ctx, op, gyro, gram = bench.prepare(cfg, n)
    ab = bench.spectral_abs(ctx, op)
    matrix, model = bench.assemble(ctx, op, gyro, ab, "corrected")
    code, _ = bench.assemble(ctx, op, gyro, ab, "code")
    scale = cfg.physics.R_over_a / cfg.profile.R_over_Ln
    eig, f = bench.solve(matrix, scale, None)
    stat, _ = bench.measure(ctx, model, f, eig, scale, None)
    phi = model.sub_fields(f.reshape(4, -1))[2]
    loss, outer = drift_loss(ctx, op, phi)
    weak = norm(gyro.L - weak_laplacian(ctx)) / norm(gyro.L)
    defect = norm(matrix - code) / norm(matrix)
    dt = 0.01
    z = dt * eig[0]
    rk_err = scale * np.log(abs(1 + z + z*z/2)) / dt - stat["gamma"]
    print(f"n={n} P={p} Nr={nr} m_max={m_max} gram={gram:.2e} Lweak={weak:.2e}"
          f" A_diff={defect:.2e} residual={stat['residual']:.2e}")
    print(f"  gamma={stat['gamma']:.7f} gamma2={stat['gamma2']:.7f}"
          f" outside={stat['outside']:.5f} last_p={stat['last_p']:.5f}"
          f" loss={loss:.5f} outer_m={outer:.5f} RK2_delta={rk_err:.2e}"
          f" rel50={np.exp(50 * (eig[1]-eig[0]).real):.5f}")
    if n == 15 and p == 11 and m_max >= 23:
        k, g = split_reference(ctx, op)
        print(f"  split_absK={k:.3e} split_signed_G={g:.3e}")
    if max(gram, weak, defect, stat["residual"]) > 1e-7:
        raise AssertionError("직교성, 약형 L, RHS 일치 또는 고유벡터 잔차 점검 실패")


if __name__ == "__main__":
    base = bench.load_config()
    grid = bench.build_grid(base)
    groups = bench.build_modes(base, bench.build_profiles(base, grid))
    print("src_new", {n: (m[0].m, m[-1].m) for n, m in groups.items()})
    for case in [(5, 11, 256, 150), (15, 5, 256, 150), (15, 11, 256, 16),
                 (15, 11, 256, 150), (15, 11, 512, 150), (15, 11, 1024, 150)]:
        check(base, *case)
