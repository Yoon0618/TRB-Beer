
import numpy as np
from scipy import sparse
from scipy.special import binom, hyp2f1

from src_new.basis import hermite_block
from src_new.grid import panel_boundaries, gauss_quadrature_points_weights
from src_new.operators import OperatorContext, build_M, project

from .basis import hermite_block_zeros


def H_fourier(A, B, dm):
    """
    sqrt(A² cos² θ + B² sin² θ)의 exp(i dm θ) 계수. 

    수치 적분 없이, 정규화된 초월함수의 푸리에 계수를 계산한다.

    정규화는 1/(2π).
    
    """
    a, b = np.abs(A), np.abs(B)
    total = np.asarray(a + b, dtype=float)
    if dm % 2:
        return np.zeros_like(total)

    k = abs(dm) // 2
    x = np.divide(a - b, total, out=np.zeros_like(total), where=total > 0)
    return (0.5 * total * binom(0.5, k) * x**k
            * hyp2f1(k - 0.5, -0.5, k + 1, x**2))


def build_absOd_log_derivative(
    ctx: OperatorContext,
    *,
    group_size=4,
    ):
    """
    k_r = -i W'/W 으로 근사한다.
    """

    if not isinstance(group_size, int) or group_size < 1:
        raise ValueError("group_size must be a positive integer")

    bss = ctx.basis
    grid = ctx.config.grid
    phys = ctx.config.physics

    P = ctx.config.basis.N_p

    shape = (bss.N_basis, bss.N_basis)

    absOd = sparse.lil_matrix(shape, dtype=float)
    absOd_T = sparse.lil_matrix(shape, dtype=float)

    modes = tuple(zip(
        bss.modes,
        bss.blocks,
        bss.widths,
        strict=True,
    ))

    for mode_j, slice_j, width_j in modes:

        # 입력 Hermite 차수 그룹화
        # 한 p씩 계산하면 격자점은 적지만 생성 비용이 크다.
        # 반면 p들을 한번에 묶으면 생성 비용은 적지만 격자점이 많아진다.
        # 따라서, p들을 몇 개씩 묶어 임시 반경 격자를 공유한다.
        for start in range(0, P, group_size):

            stop = min(start + group_size, P)

            orders = range(start, stop)

            group_slice_j = slice(
                slice_j.start + start,
                slice_j.start + stop,
            )

            # 임시 적분 격자 생성
            zeros = hermite_block_zeros(mode_j.r, width_j, orders)

            bounds = panel_boundaries(grid.r_min, grid.r_max, zeros, grid.max_panel_width)

            r, dr = gauss_quadrature_points_weights(bounds, grid.order)

            # 새로운 격자에서 프로파일과 입력 기저 평가
            T = ctx.pf_model.Ti_eq(r)

            W, dW = hermite_block(r, mode_j.r, width_j, P)

            Wj, dWj = W[start:stop], dW[start:stop]

            A = (mode_j.m / r) * Wj
            B = dWj

            coeff = (
                phys.rho_star
                * phys.epsilon
                * T
                * np.sign(Wj)
            )

            # 동일한 |dm|에서 계산 결과 재사용
            absOdWj_by_dm = {}

            for mode_i, slice_i, width_i in modes:

                dm = abs(mode_i.m - mode_j.m)

                if mode_i.n != mode_j.n or dm % 2 != 0:
                    continue

                if dm not in absOdWj_by_dm:

                    H = H_fourier(A, B, dm)

                    absOdWj_by_dm[dm] = coeff * H

                absOdWj = absOdWj_by_dm[dm]

                # 출력 기저 평가
                Wi, _ = hermite_block(r, mode_i.r, width_i, P)

                # 블록 조립
                absOd[slice_i, group_slice_j] = project(Wi, absOdWj, r * dr)

                absOd_T[slice_i, group_slice_j] = project(Wi, absOdWj, T * r * dr)

    return absOd.tocsr(), absOd_T.tocsr()

def hermitian_abs(A, *, tol=2e-8):
    """
    Hermitian 행렬의 절댓값을 dense 배열로 반환한다.
    """

    A = A.toarray() if sparse.issparse(A) else np.asarray(A)

    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Expected a square matrix")

    if not np.isfinite(A).all():
        raise ValueError("Matrix contains NaN or Inf")

    scale = np.linalg.norm(A)

    if scale == 0:
        return np.zeros_like(A)

    # Hermitian 조건 검사
    A_dagger = A.conj().T

    defect = np.linalg.norm(A - A_dagger) / scale

    if defect > tol:
        raise ValueError(
            f"Hermitian defect {defect:.3e} exceeds {tol:.3e}"
        )

    # 미세한 비대칭 제거
    A_herm = (A + A_dagger) / 2

    # 고유값 분해
    eigenvalues, U = np.linalg.eigh(A_herm)

    # 행렬 절댓값
    return (U * np.abs(eigenvalues)[None, :]) @ U.conj().T


def build_absOd_matrix_abs(ctx: OperatorContext, Od_over_T):
    """
    온도를 제거한 드리프트 행렬의 절댓값을 구하고 다시 온도 인자를 복원하여 absOd와 absOd_T를 계산한다.
    """

    D = 1j * Od_over_T

    if D.count_nonzero() == 0:
        raise ValueError(
            "Zero drift block. Check the retained m modes."
        )

    if D.imag.count_nonzero() == 0:
        D = D.real

    H = hermitian_abs(D)

    # 홀수 Δm 블록의 수치 오차 제거
    P = ctx.config.basis.N_p

    m = np.repeat(
        [mode.m for mode in ctx.basis.modes],
        P,
    )

    parity = m % 2
    odd_dm = parity[:, None] != parity[None, :]

    H[odd_dm] = 0.0

    # 온도 인자 복원
    M_T = build_M(ctx, weight=ctx.pf_arr.Ti_eq)

    absOd = M_T @ sparse.csr_matrix(H)
    absOd_T = M_T @ absOd

    return absOd.tocsr(), absOd_T.tocsr()