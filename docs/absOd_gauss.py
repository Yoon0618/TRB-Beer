"""Gauss–Legendre 실습. 저장소 루트에서 python -B -m docs.absOd_gauss 로 실행한다."""

import numpy as np
from scipy import sparse
from scipy.special import binom, hyp2f1, roots_hermite, roots_legendre

if __name__ == "__main__" and not __package__:
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src_new.basis import hermite_block
from src_new.operators import OperatorContext, project


def gauss_grid(edges, x, w):
    """표준 구간의 점 x와 가중치 w를 각 구간으로 옮겨 한 줄로 잇는다."""
    edges = np.asarray(edges, dtype=float)
    left = edges[:-1]
    right = edges[1:]
    mid = (left + right) / 2
    half = (right - left) / 2

    r = mid[:, None] + half[:, None] * x
    drs = half[:, None] * w
    return r.ravel(), drs.ravel()


def hermite_zeros(N_p):
    """p = 0, ..., N_p-1의 표준 Hermite 영점을 모은다. H_0은 영점이 없다."""
    zeros = [np.empty(0)]
    for p in range(1, N_p):
        xp, _ = roots_hermite(p)
        zeros.append(xp)
    return np.unique(np.concatenate(zeros))


def split_edges(base, center, width, x_zeros):
    """같은 입력 (n, m)에 속한 모든 p가 공유하는 구간 경계."""
    zeros = center + width * x_zeros
    inside = zeros[(base[0] < zeros) & (zeros < base[-1])]
    return np.union1d(base, inside)


def H_fourier(A, B, dm):
    """실수 A, B에 대해 |A cos(theta) + i B sin(theta)|의 복소 푸리에 계수."""
    a, b = np.abs(A), np.abs(B)
    total = a + b
    if dm % 2:
        return np.zeros_like(total, dtype=float)

    k = abs(dm) // 2
    z = np.divide(a - b, total, out=np.zeros_like(total, dtype=float),
                  where=total != 0)
    return (0.5 * total * binom(0.5, k) * z**k
            * hyp2f1(k - 0.5, -0.5, k + 1, z**2))


def build_absOd(ctx: OperatorContext, weight=1.0, *, panels=32, order=6):
    """스칼라 weight와 현재 저장소의 양의 반경 구간을 사용하는 예제."""
    if not np.isscalar(weight):
        raise TypeError("weight must be a scalar")
    if panels < 1 or order < 1:
        raise ValueError("panels and order must be positive")

    bss = ctx.basis
    phys = ctx.config.physics
    P = ctx.config.basis.N_p
    blocks = list(zip(bss.modes, bss.blocks, bss.widths, strict=True))

    base = np.linspace(ctx.grid.rs[0], ctx.grid.rs[-1], panels + 1)
    x_zeros = hermite_zeros(P)
    x, w = roots_legendre(order)
    out = sparse.lil_matrix((bss.N_basis, bss.N_basis), dtype=complex)

    for mode_j, sj, width_j in blocks:
        edges = split_edges(base, mode_j.r, width_j, x_zeros)
        r, drs = gauss_grid(edges, x, w)
        Wj, dWj = hermite_block(r, mode_j.r, width_j, P)
        T = ctx.pf.Ti_func(r)
        coeff = weight * phys.rho_star * phys.epsilon * T
        A = (mode_j.m / r) * Wj
        B = dWj
        signs = np.sign(Wj)
        cache = {}

        for mode_i, si, width_i in blocks:
            dm = abs(mode_i.m - mode_j.m)
            if mode_i.n != mode_j.n or dm % 2:
                continue

            if dm not in cache:
                cache[dm] = H_fourier(A, B, dm)

            if si == sj:
                Wi = Wj
            else:
                Wi, _ = hermite_block(r, mode_i.r, width_i, P)

            AWj = coeff * cache[dm] * signs
            out[si, sj] = project(Wi, AWj, measure=r * drs)

    return out.tocsr()


def demo():
    from src_new.config import load_config
    from src_new.grid import build_grid
    from src_new.profiles import build_profiles
    from src_new.modes import build_modes
    from src_new.basis import build_basis

    # 1. 표준 구간에서 2점 공식은 0~3차까지 맞는다.
    x, w = roots_legendre(2)
    for k in range(4):
        exact = 0.0 if k % 2 else 2 / (k + 1)
        np.testing.assert_allclose(w @ (x**k), exact, atol=1e-14, rtol=0)

    # 2. 손계산 예제. 두 구간의 기여는 -3, +12이다.
    r, drs = gauss_grid([0, 2, 6], x, w)
    values = (1 + r/2) * np.sign(r - 2)
    pieces = (values * drs).reshape(2, 2).sum(axis=1)
    np.testing.assert_allclose(pieces, [-3., 12.], atol=1e-13, rtol=0)
    print("r =", r, "drs =", drs, "integral =", pieces.sum())

    # 3. 실제 기저에 적용. 두 해상도의 상대 변화량을 확인한다.
    cfg = load_config()
    grid = build_grid(cfg)
    pf = build_profiles(cfg, grid)
    for n, modes in build_modes(cfg, pf).items():
        bss = build_basis(cfg, grid, modes)
        ctx = OperatorContext(cfg, grid, pf, bss)
        mat = build_absOd(ctx).toarray()
        finer = build_absOd(ctx, panels=64, order=12).toarray()
        assert np.isfinite(mat).all()
        assert np.isfinite(finer).all()
        for mi, si in bss.block_of.items():
            for mj, sj in bss.block_of.items():
                if mi[0] != mj[0] or (mi[1] - mj[1]) % 2:
                    assert np.count_nonzero(mat[si, sj]) == 0
        diff = np.linalg.norm(mat - finer)
        norm = np.linalg.norm(finer)
        change = diff / norm if norm else np.nan
        print(f"n={n:2d}  shape={mat.shape}  relative change={change:.6%}")


if __name__ == "__main__":
    demo()
