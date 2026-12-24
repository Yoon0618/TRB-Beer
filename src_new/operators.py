import numpy as np

from dataclasses import dataclass
from numpy.typing import NDArray
from scipy import sparse

from src_new.config import Config
from src_new.grid import Grid
from src_new.profiles import ProfileModel, ProfileArrays
from src_new.basis import Basis

@dataclass(frozen=True)
class OperatorContext():
    config: Config
    grid: Grid
    pf_model: ProfileModel  
    pf_arr: ProfileArrays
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
    direct integral k는 p dense 행렬임.
    우리는 n 별로 나누어 계산 중이므로, n은 고정되어 있고 m, p만 변함.
    따라서, m개의 p dense 행렬을 만들고, 그걸 block diagonal로 합치면 됨.
    
    """
    bss = ctx.basis
    epsilon = ctx.config.physics.epsilon
    q = ctx.pf_arr.q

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
    q = ctx.pf_arr.q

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

def build_Os(ctx: OperatorContext, weight=1.0, with_eta=False):
    """
    Omega_star 연산자는 사실 평형 프로파일 곱셈 연산자의 하위 집합이다.

    Os = i * m' * rho_star * T/r * dln_n_dr
    """

    bss = ctx.basis

    T = ctx.pf_arr.Ti_eq
    drs = ctx.grid.drs
    
    if with_eta: # eta = dln_Ti_dr / dln_n_dr, eta * dln_n_dr = dln_Ti_dr 이므로, 나누기 0 오류를 방지하기 위해 따로 처리
        gradient = ctx.pf_arr.dln_Ti_dr
    else:
        gradient = ctx.pf_arr.dln_n_dr

    coeff = 1j * ctx.config.physics.rho_star * weight * T * gradient

    blocks = []

    for mode, block in zip(bss.modes, bss.blocks, strict=True):
        Os = mode.m * coeff
        W = bss.W[block]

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

    T = ctx.pf_arr.Ti_eq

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



def build_G(ctx: OperatorContext, weight=1.0, with_signK=False):
    """
    G 연산자는 m <-> m+1, m-1로 연결되는 연산자이다.
    G = 
    """

    bss = ctx.basis
    grid = ctx.grid
    q = ctx.pf_arr.q
    epsilon = ctx.config.physics.epsilon

    coeff = -0.5j * epsilon**2

    G = sparse.lil_matrix(
        (bss.N_basis, bss.N_basis),
        dtype=complex,
    )

    for mode_j, slice_j in zip(bss.modes, bss.blocks, strict=True):
        Wj = bss.W[slice_j]

        if with_signK:
            k_par = epsilon * (mode_j.m/q - mode_j.n)
            Wj = np.sign(k_par) * Wj

        for dm in (-1, 1):
            slice_i = bss.block_of.get((mode_j.n, mode_j.m + dm))

            if slice_i is None:
                continue

            Wi = bss.W[slice_i]

            GWj = weight * coeff * dm * grid.rs / ctx.pf_arr.q * Wj

            G[slice_i, slice_j] = project(Wi, GWj, measure=grid.rdrs)

    return G.tocsr()


def build_absOd(ctx: OperatorContext, weight=1.0):

    bss = ctx.basis
    grid = ctx.grid
    physics = ctx.config.physics

    coeff = physics.rho_star * physics.epsilon * ctx.pf_arr.Ti_eq

    absOd = sparse.lil_matrix(
        (ctx.basis.N_basis, ctx.basis.N_basis),
        dtype=complex,
    )

    for mode_j, slice_j in zip(bss.modes, bss.blocks, strict=True):
        Wj = bss.W[slice_j]
        dWj = bss.dWdr[slice_j]

        for mode_i, slice_i in zip(bss.modes, bss.blocks, strict=True):
            dm = mode_i.m - mode_j.m

            if dm % 2 != 0:
                continue

            Wi = bss.W[slice_i]

            H_hat = ...

            absOdWj = weight * coeff * H_hat * sgn_dr


            absOd[slice_i, slice_j] = project(Wi, absOdWj, measure=grid.rdrs)