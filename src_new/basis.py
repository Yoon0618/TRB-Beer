import numpy as np
from numpy.polynomial import Hermite
from scipy.special import roots_hermite

from dataclasses import dataclass
from numpy.typing import NDArray
from .modes import Mode



@dataclass(frozen=True)
class Basis:
    modes: tuple[Mode, ...]
    blocks: tuple[slice, ...]
    block_of: dict[tuple[int, int], slice]
    widths: tuple[float, ...] # width of each block, for L operator

    W: NDArray # shape = (N_basis, N_r)
    dWdr: NDArray # shape = (N_basis, N_r)

    @property
    def N_basis(self) -> int:
        return self.blocks[-1].stop


def build_basis(config, grid, modes) -> Basis:
    bss = config.basis
    N_p = bss.N_p
    
    w0 = bss.hermite_width * config.physics.rho_star
    left_margin, right_margin = edge_margins(config, rule=bss.width_rule)


    blocks = []
    widths = []
    Ws = []
    dWdrs = []

    start = 0
    for mode in modes:
        width=mode_width(r_mode=mode.r, w0=w0, left_margin=left_margin, right_margin=right_margin)

        W_b, dWdr_b = hermite_block(grid.rs, r_center=mode.r, width=width, N_p=N_p)

        block = slice(start, start + len(W_b))
        start = block.stop

        blocks.append(block)
        widths.append(width)
        Ws.append(W_b)
        dWdrs.append(dWdr_b)

    block_of = {
    (mode.n, mode.m): block
    for mode, block in zip(modes, blocks, strict=True)
    }

    return Basis(
        modes=modes,
        blocks=tuple(blocks),
        block_of=block_of,
        widths=tuple(widths),
        W=np.vstack(Ws),
        dWdr=np.vstack(dWdrs),
    )


def hermite_functions(x: NDArray, P: int) -> NDArray:
    """
    Input:
        x: 함수값을 계산할 지점, shape = (len(x),)
        P: number of Hermite polynomials to compute
    Output:
        psi: shape = (P, len(x))

    재귀 관계로 P개의 Hermite 다항식까지의 묶음 계산 후 리턴
    """

    psi = np.zeros((P, len(x)))

    psi[0] = np.pi**-0.25 * np.exp(-x**2 / 2)
    if P > 1:
        psi[1] = np.sqrt(2) * x * psi[0]
    for p in range(1, P - 1):
        psi[p+1] = np.sqrt(2/(p+1)) * x * psi[p] - np.sqrt(p/(p+1)) * psi[p-1]


    return psi


def hermite_block(rs, r_center, width, N_p) -> tuple[NDArray, NDArray]:
    """
    
    """
    x = (rs - r_center) / width

    psi = hermite_functions(x, N_p + 1) # 도함수 계산을 위해 한 차수 더 계산

    dpsi_dx = np.zeros((N_p, len(x)))
    for p in range(N_p):
        dpsi_dx[p] = -np.sqrt((p + 1) / 2) * psi[p + 1]
        if p > 0:
            dpsi_dx[p] += np.sqrt(p / 2) * psi[p - 1]
    
    psi = psi[:N_p]
    factor = 1 / np.sqrt(width * rs) # x -> r, psi -> W
    W = psi * factor
    dWdr = (dpsi_dx / width - psi / ( 2 * rs) ) * factor # 곱 미분
            
    return W, dWdr


def hermite_block_zeros(center, width, orders):
    """
    (n, m) 모드를 구성하는 주어진 차수들의 W와 W'의 영점을 실제 반경 좌표 r에서 구한다.
    """

    x = Hermite.identity()
    zeros = []

    for p in orders:

        # W = 0
        if p > 0:
            zeros.append(roots_hermite(p)[0]) # Hermite 다항식의 영점

        # W' = 0
        H = Hermite.basis(p)

        # W' = 0 ⇔ (x + center/width)(H'_p - x H_p) - H_p/2 = 0
        equation = ( x + center / width ) * ( H.deriv() - x * H ) - 0.5 * H # p + 2 차 다항방정식

        xs = equation.roots()

        is_real = np.isclose(xs.imag, 0.0, atol=1e-10) # 부동소수점 오차로 허수부가 0이 아닌 경우가 있으므로, 허수부가 충분히 작은 경우를 실근으로 간주한다.

        zeros.append(xs.real[is_real])

    if not zeros: # 근이 없으면 빈 어레이 리턴
        return np.empty(0)

    return np.unique(center + width * np.concatenate(zeros))

def edge_margins(config, rule):
    """
    반경 경계 부근에서 절단 오차를 방지하기 위해, Hermite 함수의 유효 범위를 제한한다.
    """
    if rule == "legacy":
        left_margin = 5/7 * config.basis.N_p
        right_margin = 4/7 * config.basis.N_p
        return left_margin, right_margin
    if rule == "turning_point":
        left_margin = np.sqrt( 2*config.basis.N_p - 1 ) + 3 # 3: 꼬리 여유
        right_margin = left_margin
        return left_margin, right_margin
    raise ValueError(f"unknown width_rule: {rule!r}")

def mode_width(r_mode, w0, left_margin, right_margin):
    return min(w0, r_mode/left_margin, (1 - r_mode)/right_margin)


def orthonormality_error(basis, grid) -> float:
    """
    G = ∫ W_k(r) W_k'(r) r dr
    |G - I| << 1 in (n, m) block

    블록별 에러를 계산해 가장 큰 에러를 리턴
    """
    max_error = 0.0

    for block in basis.blocks:
        W = basis.W[block]
        G = ( W.conj() * grid.rdrs ) @ W.T
        I = np.eye(len(W))
        error = np.linalg.norm(G - I, ord=2) # ord 옵션에 대해서 알아봐야 함
        max_error = max(max_error, error)
    
    return max_error