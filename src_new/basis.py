import numpy as np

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

def hermite_functions(x, P) -> NDArray:
    """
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

    
def edge_margins(config, rule):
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