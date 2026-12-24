"""Beer 3+1 선형 성장률과 |omega_d|의 기저 의존성 검사.

    python -B benchmarks/compare_beer_spectrum.py --n 15 16 17 --case local 11 5 256 --case spectral 11 5 256 --case spectral 21 3.5 640
    python -B benchmarks/compare_beer_spectrum.py --n 16 --rotation --equations code corrected
    python -B benchmarks/compare_beer_spectrum.py --flat --n 4 5 6 7 8 9 10
    python -B benchmarks/compare_beer_spectrum.py --n 16 24 --case spectral 25 3.5 768
    python -B benchmarks/compare_beer_spectrum.py --n 4 5 6 7 8 --case spectral 21 3.5 640 --lower-m 0 1 2

각 --case 인자는 방식, N_p, 폭(rho_* 단위), N_r 순서다.
local은 각 입력 기저에 국소 파수를 적용한다. spectral은 투영한
드리프트 행렬의 스펙트럼으로 절댓값을 만든다. 두 방식 모두
프로파일 곱미분 보정을 생략하며, T는 미분의 바깥에서 곱한다.
공통 물리는 src_new/config.yaml, 기본 n, m, p는 configs/default.yaml에서 읽는다.
평행 파수의 절댓값과 부호 가중 G는 기본적으로 공명면에서 구간을 분할한다.
--unsplit을 주면 예전의 사다리꼴 적분을 사용한다.

code는 현재 beer4.py의 RHS, corrected(기본)는 docs/3+1.typ에 따라 수직 압력식의
닫힘 및 열유속 계수를 대조한 버전이다. 원본 파일은 변경하지 않는다.
--lower-m은 첫 모드의 중심을 빌리는 절단 민감도 검사다. 0이 원래 모드 선택이다.
기저 폭을 바꿀 때 경계 보정 전의 무차원 전환점은 width*sqrt(2*N_p-1)이다.
기본 full은 n별 전체 고유값을 구한다. window는 CBC용 탐색점
0.105 + i max(0.05, 0.018 n - 0.028) (vti/Ln 단위)에 가까운 고유값을
최대 12개만 찾으므로 전체 최대 성장률을 보장하지 않는다.
CSV의 gamma, imag는 1위 고유값의 실수부와 허수부, gamma2, imag2는 2위다.
prev_overlap은 같은 n, 방정식, 회전 번호, 이웃 수에서 직전 --case와의 전위 내적 절댓값이다.
위상과 진폭에 무관하며 1에 가까울수록 두 모드의 공간 구조가 비슷하다.
--flat에서는 a/vti 단위를 쓴다. abs_ratio는 온도 섭동에 작용한 absOd와
Od의 노름 비, edge_T는 마지막 m이 차지하는 두 온도 섭동의 제곱 노름 비율이다.
leak_nu3, leak_heat는 온도 섭동이 0일 때 남는 항의 크기를 확인한다.
외부 참고값은 S. S. Kim 외, BOUT++ Workshop (2013) 16쪽의 Cyclone 패널이다.
https://bout.llnl.gov/sites/bout/files/SSKim_eigensolver_ITG.pdf#page=16
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import replace
from datetime import datetime
from itertools import product
import os
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

if __name__ == "__main__":
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"  # 이 프로세스에서만 BLAS 스레드를 제한한다.

import numpy as np
from numpy.polynomial.hermite import hermroots
from scipy import linalg, sparse, special
from scipy.sparse.linalg import LinearOperator, eigs
import yaml

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src_new import beer4, operators as ops
from src_new.basis import build_basis, hermite_block, orthonormality_error
from src_new.config import load_config
from src_new.grid import build_grid
from src_new.model import Model
from src_new.modes import build_modes
from src_new.profiles import build_profiles


def spectral_abs(ctx, op, rotation=None):
    """D = i Od_over_T 는 현재 푸리에 관례에서 실대칭이다.

    D는 m의 홀짝을 바꾼다. 짝수, 홀수 순서로 놓으면 D = [[0,C],[C.T,0]].
    C = U S V.T 이면 |D|의 두 블록은 U S U.T, V S V.T 이다.
    직사각 C의 여분 영공간은 절댓값이 0이므로 thin SVD로 충분하다.
    H = |D|는 유한차원 근사다. 연속 연산자의 절댓값을 투영하는 것과
    유한 기저에서는 차이가 난다. T와 두 번째 T는 각각 M_T로 곱한다.
    """
    D = (1j * op.Od_over_T).tocsr()
    norm = sparse.linalg.norm(D)
    if norm == 0:
        raise ValueError("인접한 m이 없어 드리프트가 0입니다. 모드 범위를 확인하세요.")
    defect = sparse.linalg.norm(D - D.getH()) / norm
    if defect > 2e-8 or sparse.linalg.norm(D.imag) > 1e-12 * norm:
        raise ValueError(f"D의 실대칭성 오차 {defect:.2e}. 반경 격자와 경계를 확인하세요.")
    D = 0.5 * (D.real + D.real.T)
    p = ctx.config.basis.N_p
    modes = ctx.basis.modes
    if rotation is not None:
        Q = sparse.kron(sparse.eye(len(modes)), rotation, format="csr")
        D = Q @ D @ Q.T

    even = np.repeat([m.m % 2 == 0 for m in modes], p)
    rows, cols = np.flatnonzero(even), np.flatnonzero(~even)
    C = D[rows][:, cols].toarray(order="F")
    U, s, Vh = linalg.svd(C, full_matrices=False, overwrite_a=True)
    blocks = [(U * s) @ U.T, (Vh.T * s) @ Vh]
    J = np.argsort(np.r_[rows, cols])
    H = sparse.block_diag(blocks, format="csr")[J][:, J]
    # 고정된 벡터에서 H^2 = D^2를 검사해 잘못된 순열이나 누락된 결합을 검출한다.
    z = np.random.default_rng(23).normal(size=D.shape[0])
    np.testing.assert_allclose(H @ (H @ z), D @ (D @ z), rtol=1e-10, atol=1e-12)
    if rotation is not None:
        H = Q.T @ H @ Q
    MT = ops.build_M(ctx, weight=ctx.pf.Ti_eq)
    absOd = MT @ H
    return absOd, MT @ absOd


def local_abs(ctx, op, rotation=None):
    """국소 파수 대조군. 모든 입력 기저의 정확한 영점에서 구적 구간 분할."""
    bs = ctx.basis
    phys = ctx.config.physics
    p = ctx.config.basis.N_p
    U = np.eye(p) if rotation is None else rotation
    # 정규화한 Hermite 다항식의 선형 결합에 대한 실근.
    coeff = 1 / np.sqrt(np.cumprod(np.r_[1., 2. * np.arange(1, p)]))
    roots = np.concatenate([hermroots(row * coeff) for row in U])
    zeros = np.unique(roots.real[np.abs(roots.imag) < 1e-8])
    base = np.linspace(ctx.grid.rs[0], ctx.grid.rs[-1], 33)
    x, w = special.roots_legendre(6)
    out = np.zeros((2, bs.N_basis, bs.N_basis))
    blocks = list(zip(bs.modes, bs.blocks, bs.widths, strict=True))

    for mj, sj, wj in blocks:
        z = mj.r + wj * zeros
        edges = np.union1d(base, z[(base[0] < z) & (z < base[-1])])
        half = 0.5 * np.diff(edges)[:, None]
        r = (edges[:-1, None] + half * (1 + x)).ravel()
        dr = (half * w).ravel()
        W, dW = hermite_block(r, mj.r, wj, p)
        W, dW = U @ W, U @ dW
        T = ctx.pf.Ti_func(r)
        a, b = np.abs(mj.m / r * W), np.abs(dW)
        t = np.divide(a - b, a + b, out=np.zeros_like(a), where=(a + b) != 0)
        factor = np.sign(W) * (r * dr * T * phys.rho_star * phys.epsilon)
        cache = {}
        for mi, si, wi in blocks:
            dm = abs(mi.m - mj.m)
            if dm % 2:
                continue
            if dm not in cache:
                k = dm // 2
                H = (0.5 * (a + b) * special.binom(0.5, k) * t**k
                     * special.hyp2f1(k - 0.5, -0.5, k + 1, t*t))
                Z = factor * H
                # 출력 행은 원래 기저 그대로이며 입력 열만 원래 좌표로 환산.
                cache[dm] = np.stack((Z.T, (Z * T).T)) @ U
            Wi, _ = hermite_block(r, mi.r, wi, p)
            out[:, si, sj] = Wi @ cache[dm]
    return tuple(sparse.csr_matrix(M) for M in out)


def prepare(cfg, n, lower_m=0, *, split=True, modes=None, widths=None):
    grid = build_grid(cfg)
    pf = build_profiles(cfg, grid)
    if modes is None:
        modes = build_modes(cfg, pf).get(n)
    if not modes:
        raise ValueError(f"n={n}에 허용된 m이 없습니다.")
    if lower_m:
        # 경계 민감도 검사 전용. 공명면이 없는 이웃도 첫 기저의 중심을 빌린다.
        # m을 바꾸므로 k_parallel, Od 등에는 각 이웃의 실제 m이 들어간다.
        first = modes[0]
        if first.m <= lower_m:
            raise ValueError(f"n={n}의 첫 m={first.m}. 양수 m만 추가할 수 있습니다.")
        extra = tuple(replace(first, m=j) for j in range(first.m - lower_m, first.m))
        modes = extra + modes
    bs = build_basis(cfg, grid, modes, widths=widths)
    error = orthonormality_error(bs, grid)
    if error > 1e-7:
        raise ValueError(f"기저 직교 오차 {error:.2e}. N_r을 늘리세요.")

    ctx = ops.OperatorContext(cfg, grid, pf, bs)
    op = beer4.build_operators(ctx, split=split)
    return ctx, op, beer4.build_gyro_operators(ctx), error


def corrected_model(model, o, g, c):
    """수직 압력식을 묶음별로 재구성한다. 소스가 수정되어도 보정이 중복되지 않는다.

    docs/3+1.typ 337-344, 440-450. Beer & Hammett (1996) 식 (101)의 2*nu_3과
    프로젝트가 추가로 유지하는 수직 열유속 mirror 항의 sqrt(2/pi)를 포함한다.
    """
    h = np.sqrt(2 / np.pi)

    def rhs(F):
        dF = model.rhs(F)
        n, V, pa, pp = F
        phi = model.sub_fields(F)[2]
        gyro, flr, flrr = g.G1 @ phi, g.G2 @ phi, g.G3 @ phi
        parallel = (-1j * o.K_nT + 2 * o.G_nT) @ V
        drift = 3 * (o.Od_T @ n) - o.Od @ (pa + 5 * pp)
        heat = h * (
            (o.absK_TsqrtT + 2j * o.G_TsqrtT_sgnK) @ n
            - (o.absK_sqrtT + 2j * o.G_sqrtT_sgnK) @ pp
            - (o.absK_nsqrtT + 2j * o.G_nsqrtT_sgnK) @ flr
        )
        closure = -2 * (
            o.absOd @ (c.a_3 * pa + c.a_4 * pp) - (c.a_3 + c.a_4) * (o.absOd_T @ n)
            + o.Od @ (c.b_3 * pa + c.b_4 * pp) - (c.b_3 + c.b_4) * (o.Od_T @ n)
        )
        potential = (
            o.Os_n @ (gyro + flr) + o.Os_eta_n @ (gyro + 2 * flr + flrr)
            - o.Od_n @ (3 * gyro + 4 * flr + flrr)
        )
        dF[3] = parallel + drift + heat + closure + potential
        return dF

    return replace(model, rhs=rhs)


def analysis_model(op, gyro, equations, closure):
    def model_factory(**kwargs):
        # 작성 중인 beer4.build_model이 넘기는 임시 rhs_test 인자를 무시한다.
        kwargs.pop("rhs_test", None)
        return Model(**kwargs)

    with patch.object(beer4, "Model", model_factory):
        model = beer4.build_model(op, gyro, closure)
    if equations == "corrected":
        model = corrected_model(model, op, gyro, closure)
    return model


def assemble(ctx, op, gyro, ab, equations="corrected"):
    op.absOd, op.absOd_T = ab
    model = analysis_model(op, gyro, equations, beer4.Closure())

    size = ctx.basis.N_basis
    I = sparse.eye(size, format="csr", dtype=complex)
    Z = sparse.csr_matrix(I.shape, dtype=complex)
    columns = []
    for j in range(model.N_fields):
        fields = [I if i == j else Z for i in range(model.N_fields)]
        columns.append(list(model.rhs(fields)))
    A = sparse.bmat(list(zip(*columns, strict=True)), format="csr")
    A.eliminate_zeros()
    rng = np.random.default_rng(44)
    f = rng.normal(size=A.shape[0]) + 1j*rng.normal(size=A.shape[0])
    rhs = model.rhs(f.reshape(model.N_fields, size)).ravel()
    np.testing.assert_allclose(A @ f, rhs, atol=2e-13, rtol=1e-12)
    return A, model


def solve(A, scale, window):
    """전체 스펙트럼과 역반복, 또는 주파수 창 주변의 shift-invert."""
    N = A.shape[0]
    rng = np.random.default_rng(411)
    f = rng.normal(size=N) + 1j*rng.normal(size=N)
    if window is None:
        spectrum = linalg.eigvals(A.toarray(order="F"), overwrite_a=True)
        shift = spectrum[spectrum.real.argmax()] + 3e-8
    else:
        shift = window / scale
    M = A.toarray(order="F")
    M.ravel(order="F")[::N+1] -= shift
    lu = linalg.lu_factor(M, overwrite_a=True)

    def inverse(x):
        return linalg.lu_solve(lu, x, check_finite=False)

    if window is None:
        for _ in range(4):
            f = inverse(f)
            f /= np.linalg.norm(f)
    else:
        op = LinearOperator(A.shape, matvec=inverse, dtype=complex)
        eigenvalues, vectors = eigs(op, k=min(12, N-2), which="LM", v0=f,
                                    ncv=min(36, N), tol=3e-10, maxiter=350)
        spectrum = shift + 1 / eigenvalues
        f = vectors[:, spectrum.real.argmax()]
    # 실수부가 같은 쌍이 있으면 위의 argmax가 고른 고유벡터와 순서를 맞춘다.
    indices = np.argsort(-spectrum.real, kind="stable")
    return spectrum[indices[:2]], f


def radial_profiles(signature, grid):
    """서로 다른 p, 폭, 격자의 계수를 같은 r에서 평가한다."""
    modes, widths, coeffs = signature
    profiles = []
    for mode, width, v in zip(modes, widths, coeffs, strict=True):
        W, _ = hermite_block(grid.rs, mode.r, width, len(v))
        profiles.append(v @ W)
    return np.array(profiles)


def measure(ctx, model, f, eigenvalues, scale, previous):
    bs, grid = ctx.basis, ctx.grid
    F = f.reshape(model.N_fields, bs.N_basis)
    lam, second = eigenvalues
    rhs = model.rhs(F)
    residual = np.linalg.norm(rhs-lam*F) / max(np.linalg.norm(rhs), 1e-14)
    if not np.isfinite(residual) or residual > 2e-7:
        raise ValueError(f"큰 고유벡터 상대 잔차 {residual:.2e}")
    _, _, phi = model.sub_fields(F)
    harmonics = np.array([phi[sl] @ bs.W[sl] for sl in bs.blocks])
    m = np.array([mode.m for mode in bs.modes])
    signature = (bs.modes, bs.widths, phi.reshape(len(m), -1).copy())
    overlap = None
    if previous is not None:
        if previous[0] != bs.modes:
            raise ValueError("서로 다른 m 집합을 비교할 수 없습니다.")
        a = radial_profiles(previous, grid) * np.sqrt(grid.rdrs)
        b = harmonics * np.sqrt(grid.rdrs)
        overlap = abs(np.vdot(a, b)) / (np.linalg.norm(a)*np.linalg.norm(b))
    theta = grid.thetas
    field = harmonics.T @ np.exp(1j*m[:, None]*theta)
    power = grid.rdrs @ np.abs(field)**2
    np.testing.assert_allclose(power.mean(), np.vdot(phi, phi).real, rtol=2e-7)
    mid = np.cos(theta)
    out = (power[mid > 1e-8].sum() + 0.5*power[abs(mid) <= 1e-8].sum()) / power.sum()
    amplitudes = np.abs(phi.reshape(len(m), -1))**2
    stats = dict(gamma=scale*lam.real, imag=scale*lam.imag, gamma2=scale*second.real,
                 imag2=scale*second.imag, residual=residual, outside=out,
                 last_p=amplitudes[:, -1].sum()/amplitudes.sum(),
                 m_peak=m[amplitudes.sum(axis=1).argmax()], prev_overlap=overlap)
    return stats, signature


def flat_checks(ctx, op, gyro, equations, model, f):
    """n0 = T0 = 1. 온도 섭동이 0이면 nu_3 항과 열유속의 온도 부분은 사라진다."""
    c = beer4.Closure()
    x = np.random.default_rng(57).normal(size=ctx.basis.N_basis)
    F0 = np.stack([x, np.zeros_like(x), x, x])
    base = model.rhs(F0)[3]
    no3 = analysis_model(op, gyro, equations, replace(c, a_3=0., b_3=0.))
    # 전위에 붙는 G_nsqrtT_sgnK는 유지한다.
    no_mirror = SimpleNamespace(**(vars(op) | {
        "G_TsqrtT_sgnK": 0*op.G_TsqrtT_sgnK, "G_sqrtT_sgnK": 0*op.G_sqrtT_sgnK,
    }))
    no_heat = analysis_model(no_mirror, gyro, equations, c)
    leak3 = np.linalg.norm(base - no3.rhs(F0)[3]) / np.linalg.norm(x)
    leak_q = np.linalg.norm(base - no_heat.rhs(F0)[3]) / np.linalg.norm(x)
    if equations == "corrected" and max(leak3, leak_q) > 1e-6:
        raise ValueError("온도 섭동 0 검사에 실패했습니다.")

    F = f.reshape(model.N_fields, -1)
    T = F[2:] - F[0]
    drift = np.linalg.norm(op.Od @ T.T)
    ratio = np.linalg.norm(op.absOd @ T.T) / drift if drift > 1e-14 else np.nan
    edge = np.linalg.norm(T[:, ctx.basis.blocks[-1]])**2 / np.linalg.norm(T)**2
    return dict(leak_nu3=leak3, leak_heat=leak_q, abs_ratio=ratio, edge_T=edge)


def run_case(cfg, n, method, rotation, solver, flat, history, lower_m, equations, *, split=True):
    ctx, op, gyro, gram = prepare(cfg, n, lower_m, split=split)
    fn = {"local": local_abs, "spectral": spectral_abs}[method]
    ab = fn(ctx, op)
    scale = cfg.physics.R_over_a / cfg.profile.R_over_Ln if not flat else 1.0
    r0 = cfg.profile.rho_center
    k = n*ctx.pf.q_func(r0)*cfg.physics.rho_star/r0
    # 앞선 CBC 계산에서 양의 허수부를 가진 ITG 후보를 빠르게 찾기 위한 탐색 중심.
    center = complex(.105, max(.05, .018*n-.028)) if solver == "window" else None
    P = cfg.basis.N_p
    rng = np.random.default_rng(1)
    for rot in range(rotation+1):
        test = ab
        drift_error = 0.
        if rot:
            U = np.linalg.qr(rng.normal(size=(P, P)))[0].T
            test = fn(ctx, op, rotation=U)
            drift_error = sparse.linalg.norm(ab[0]-test[0])/sparse.linalg.norm(ab[0])
            if method == "spectral" and drift_error > 1e-10:
                raise ValueError(f"기저 회전 불변성 오차 {drift_error:.2e}")
        A, model = assemble(ctx, op, gyro, test, equations)
        vals, f = solve(A, scale, center)
        row = dict(equations=equations, method=method, split=split, N_p=P, width=cfg.basis.hermite_width,
                   N_r=cfg.grid.N_r,
                   lower_m=lower_m, m_min=ctx.basis.modes[0].m, m_max=ctx.basis.modes[-1].m,
                   n=n, k_theta_rho_i=k, solver=solver, rotation=rot, dim=A.shape[0],
                   unit="a/vti" if flat else "Ln/vti", abs_change=drift_error, gram=gram)
        key = (n, rot, lower_m, equations)
        stats, history[key] = measure(ctx, model, f, vals, scale, history.get(key))
        row.update(stats)
        if flat:
            row.update(flat_checks(ctx, op, gyro, equations, model, f))
        yield row


def draw(rows, path, show_ref):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.5, 8), sharex=True,
                                height_ratios=(2, 1), layout="constrained")
    for panel in (ax, bx):
        panel.spines[["right", "top"]].set_visible(False)
        panel.grid(axis="y", color="#dde5ea")
        panel.set_axisbelow(True)
    ref = (ROOT / "results/postprocesses/eigensolver-comparison"
           / "literature-eigensolver-itg-page16-cyclone-digitized.csv")
    if show_ref and ref.is_file() and len({r["n"] for r in rows}) >= 4:
        data = np.genfromtxt(ref, delimiter=",", names=True)
        for key, label, color in [("full_gyrokinetic_gamma", "GK FULL", "#4d6480"),
                                   ("boutpp_non_fourier_gamma", "BOUT++ 3+1", "#9270a4")]:
            ax.plot(data["k_theta_rho_i"], data[key], "--", lw=1.5,
                    label=label, marker=".", color=color)
    groups = {}
    for r in rows:
        key = (r["equations"], r["method"], r["N_p"], r["width"], r["N_r"],
               r["rotation"], r["lower_m"])
        groups.setdefault(key, []).append(r)
    colors = ["#bc5935", "#00827c", "#4156a2", "#a17719", "#d75c91", "#113753"]
    for j, ((eq, name, p, w, nr, rot, lower_m), group) in enumerate(groups.items()):
        group.sort(key=lambda r: r["n"])
        x = [r["k_theta_rho_i"] for r in group]
        label = f"{eq} / {name}   P={p}   w={w:g}   Nr={nr}" + (f"   rot {rot}" if rot else "")
        if lower_m:
            label += f"   extra m={lower_m}"
        kw = dict(color=colors[j % len(colors)], marker="o", markersize=4.5, lw=1.8)
        ax.plot(x, [r["gamma"] for r in group], label=label, **kw)
        bx.plot(x, [r["imag"] for r in group], **kw)
    scope = "Full spectrum" if rows[0]["solver"] == "full" else "Frequency window only"
    unit = r"L_n/v_{ti}" if rows[0]["unit"] == "Ln/vti" else r"a/v_{ti}"
    ax.set_ylabel(r"$\gamma\," + unit + "$", fontsize=14)
    bx.set_ylabel(r"$\mathrm{Im}(\lambda)\," + unit + "$", fontsize=14)
    bx.set_xlabel(r"$k_\theta\rho_i$", fontsize=14)
    ax.legend(frameon=False, fontsize=9, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    fig.suptitle(f"Beer 3+1     /     {scope}", x=.07, ha="left", fontsize=15)
    fig.savefig(path, dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--n", nargs="+", type=int, help="기본값은 configs/default.yaml의 n 목록")
    parser.add_argument("--case", nargs=4, metavar=("METHOD", "P", "WIDTH", "NR"),
                        action="append", help="local 또는 spectral. 여러 번 지정 가능")
    parser.add_argument("--solver", choices=["full", "window"], default="full")
    parser.add_argument("--equations", nargs="+", choices=["code", "corrected"],
                        default=["corrected"], help="원본 RHS 또는 수직 압력 계수 수정본")
    parser.add_argument("--rotation", type=int, nargs="?", const=1, default=0,
                        help="같은 공간에서 기저를 무작위 직교 회전한 대조군 수")
    parser.add_argument("--lower-m", type=int, nargs="+", default=[0],
                        help="첫 m 아래로 추가할 이웃 수. 공명면을 대신해 첫 기저의 중심을 사용")
    parser.add_argument("--flat", action="store_true", help="평형 기울기 0, a/vti 단위로 검사")
    parser.add_argument("--unsplit", action="store_true", help="이전 사다리꼴 결과 재현용")
    parser.add_argument("--out", type=Path, help="새로 생성할 결과 디렉터리")
    args = parser.parse_args()

    cfg = load_config()
    modes = yaml.safe_load((ROOT / "configs/default.yaml").read_text(encoding="utf-8"))["basis"]
    ns = args.n or range(modes["n_start"], modes["n_end"]+1, modes["n_delta"])
    cfg = replace(cfg, mode=replace(cfg.mode, m_max=modes["m"]))
    if args.flat and args.solver == "window":
        parser.error("평형 기울기가 0인 검사는 전체 스펙트럼을 사용하세요.")
    if cfg.profile.Ti_over_Te != 1:
        parser.error("이 비교는 Ti/Te=1인 경우를 가정합니다.")
    if args.flat:
        cfg = replace(cfg, profile=replace(cfg.profile, R_over_Ln=0., R_over_LTi=0.,
                                           R_over_LTe=0.))
    if min(ns) <= 0 or min(args.lower_m) < 0 or args.rotation < 0:
        parser.error("양수 n과 음이 아닌 이웃 수 및 회전 횟수가 필요합니다.")
    raw = args.case or [("local", modes["p"], cfg.basis.hermite_width, cfg.grid.N_r),
                        ("spectral", modes["p"], cfg.basis.hermite_width, cfg.grid.N_r)]
    try:
        cases = [(key, int(p), float(w), int(nr)) for key, p, w, nr in raw]
    except ValueError:
        parser.error("N_p와 N_r은 정수, 폭은 실수가 필요합니다.")
    for key, p, width, nr in cases:
        if key not in {"local", "spectral"} or p < 1 or not np.isfinite(width) or width <= 0 or nr < 2:
            parser.error("--case 예시로 --case spectral 21 3.5 640 을 사용하세요.")
    if not args.flat and cfg.profile.R_over_Ln <= 0:
        parser.error("Ln 단위의 성장률에는 양의 R_over_Ln이 필요합니다.")
    out = args.out or ROOT / "results/beer-spectrum" / datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    out.mkdir(exist_ok=False, parents=True)
    print(out, flush=True)
    rows = []
    history = {}
    writer = None
    with (out / "spectrum.csv").open("x", encoding="utf-8", newline="") as stream:
        for (method, p, width, nr), lower_m, eq in product(cases, args.lower_m, args.equations):
            for n in sorted(set(ns)):
                c = replace(cfg, mode=replace(cfg.mode, n_min=n, n_max=n),
                            grid=replace(cfg.grid, N_r=nr),
                            basis=replace(cfg.basis, N_p=p, hermite_width=width))
                for row in run_case(c, n, method, args.rotation, args.solver, args.flat,
                                    history, lower_m, eq, split=not args.unsplit):
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=row.keys())
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                    rows.append(row)
                    print(f"{eq} {method} P={p} n={n:2d} rot={row['rotation']} extra={lower_m} "
                          f"gamma={row['gamma']:.7f} second={row['gamma2']:.7f} "
                          f"res={row['residual']:.2e} dAbs={row['abs_change']:.2e}", flush=True)
    draw(rows, out / "spectrum.png", show_ref=not args.flat and args.lower_m == [0])


if __name__ == "__main__":
    main()
