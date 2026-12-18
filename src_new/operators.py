import numpy as np

from dataclasses import dataclass
from numpy.typing import NDArray
from scipy import sparse

from src_new.config import Config
from src_new.grid import Grid
from src_new.profiles import Profiles
from src_new.basis import Basis

@dataclass(frozen=True)
class OperatorContext():
    config: Config
    grid: Grid
    pf: Profiles
    basis: Basis

def project(Wi, AWj, measure):
    """
    <W, AW> = integral W* A W measure
    """
    return ( Wi.conj() * measure ) @ AWj.T

def build_K(ctx: OperatorContext, weight=1.0):
    """
    K = epsilon * ( m/q - n )
    """


    """
    k는 p dense 행렬임.
    우리는 n 별로 나누어 계산 중이므로, n은 고정되어 있고 m, p만 변함.
    따라서, m개의 p dense 행렬을 만들고, 그걸 block diagonal로 합치면 됨.
    
    """
    bss = ctx.basis
    epsilon = ctx.config.physics.epsilon
    q = ctx.pf.q

    blocks = [] # 각 블록 행렬을 담을 리스트

    for mode, slice in zip(bss.modes, bss.blocks, strict=True):
        k_par = weight * epsilon * (mode.m/q - mode.n)
        W = bss.W[slice]
        KW =  k_par * W
        K_block = project(W, KW, measure=ctx.grid.rdrs)
        blocks.append(K_block)

    return sparse.block_diag(blocks, format="csr")

def build_absK(ctx: OperatorContext, weight=1.0):
    """
    abs(K) = epsilon * | m/q - n |
    """
    bss = ctx.basis
    epsilon = ctx.config.physics.epsilon
    q = ctx.pf.q

    blocks = [] # 각 블록 행렬을 담을 리스트

    for mode, slice in zip(bss.modes, bss.blocks, strict=True):
        W = bss.W[slice]

        k_par = epsilon * (mode.m/q - mode.n)
        absKW = weight * np.abs(k_par) * W

        K_block = project(W, absKW, measure=ctx.grid.rdrs)
        blocks.append(K_block)

    return sparse.block_diag(blocks, format="csr")


def build_M(ctx: OperatorContext, weight=1.0):
    """
    M(r): equilibrium profile
    """

    bss = ctx.basis
    rdrs = ctx.grid.rdrs

    blocks = [] # 각 블록 행렬을 담을 리스트

    for mode, slice in zip(bss.modes, bss.blocks, strict=True):
        W = bss.W[slice]
        MW = weight * W
        M_block = project(W, MW, measure=rdrs)
        blocks.append(M_block)

    return sparse.block_diag(blocks, format="csr")

def build_Os(ctx: OperatorContext, weight=1.0):
    """
    Omega_star 연산자는 사실 평형 프로파일 곱셈 연산자의 하위 집합이다.

    Os = i * m' * rho_star * T/r * dln_n_dr
    """

    bss = ctx.basis

    T = ctx.pf.Ti_eq
    dln_n_dr = ctx.pf.dln_n_dr
    drs = ctx.grid.drs

    coeff = 1j * ctx.config.physics.rho_star * weight * T * dln_n_dr

    blocks = []

    for mode, slice in zip(bss.modes, bss.blocks, strict=True):
        Os = mode.m * coeff
        W = bss.W[slice]
        OsW = Os * W
        Os_block = project(W, OsW, measure=drs)
        blocks.append(Os_block)

    return sparse.block_diag(blocks, format="csr")




def build_Od(ctx: OperatorContext, weight=1.0):
    """
    Omega_d는 m <-> m+1, m-1로 연결되는 연산자이다.
    """

    bss = ctx.basis
    grid = ctx.grid
    physics = ctx.config.physics

    T = ctx.pf.Ti_eq

    coeff = -0.5j * physics.rho_star * physics.epsilon

    # 빈 sparse 행렬을 생성
    Od = sparse.lil_matrix(
        (bss.N_basis, bss.N_basis),
        dtype=complex,
    )

    # 
    for mode_j, slice_j in zip(bss.modes, bss.blocks, strict=True):
        Wj = bss.W[slice_j]
        dWj = bss.dWdr[slice_j]

        for dm in (-1, 1):
            slice_i = bss.block_of.get((mode_j.n, mode_j.m + dm))

            if slice_i is None:
                continue

            Wi = bss.W[slice_i]

            OdWj = weight * coeff * T * (
                mode_j.m / grid.rs * Wj - dm * dWj
            )
            Od[slice_i, slice_j] = project(Wi, OdWj, measure=grid.rdrs)

    return Od.tocsr()


def build_G(ctx: OperatorContext, weight=1.0):
    """
    G 연산자는 m <-> m+1, m-1로 연결되는 연산자이다.
    G = 
    """

    bss = ctx.basis
    grid = ctx.grid

    coeff = -0.5j * ctx.config.physics.epsilon**2

    G = sparse.lil_matrix(
        (bss.N_basis, bss.N_basis),
        dtype=complex,
    )

    for mode_j, slice_j in zip(bss.modes, bss.blocks, strict=True):
        Wj = bss.W[slice_j]

        for dm in (-1, 1):
            slice_i = bss.block_of.get((mode_j.n, mode_j.m + dm))

            if slice_i is None:
                continue

            Wi = bss.W[slice_i]

            GWj = weight * coeff * dm * grid.rs / ctx.pf.q * Wj

            G[slice_i, slice_j] = project(Wi, GWj, measure=grid.rdrs)

    return G.tocsr()