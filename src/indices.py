'''
연산자 계산을 위해 필요한 인덱스 집합들을 생성한다.

함수:
    build_indices(param):
        인덱스 집합들을 생성한다.
        입력: param (Parameter) - 인덱스 계산에 필요한 파라미터를 담고 있는 객체
        출력:
            mode_table:
                mode_table[k] = (n, m, p), where k is the index of the basis function.

            index_of_mode: 
                index_of_mode[n, m, p] = k, where k is the index of the basis function.
                존재하지 않는 모드이면 -1을 반환한다.


변수들:     
K: 총 (n, m, p) 모드의 개수
N_n: n 모드의 개수
N_m: m 모드의 개수
N_p: p 모드의 개수
ns = {N1, N2, ..., Nn}
ms = {1, 2, ..., Nm}
ps = {0, 1, ..., Np}

'''

import numpy as np
from dataclasses import dataclass
from numpy.typing import NDArray
import logging
import sympy as sp
from .parameters import Parameters
from profiles import ProfileModel

logger = logging.getLogger(__name__)

@dataclass(frozen=True, slots=True)
class SurfaceInfo:
    rho_index: int
    rho: float
    q: float
    dqdr: float
    width: float

@dataclass(frozen=True, slots=True)
class Indices:
    mode_table: NDArray[np.int64]
    index_of_mode: NDArray[np.int64]

    surface_info: dict[tuple[int, int], SurfaceInfo]
    n_block_slices: dict[int, slice]
    nm_block_slices: dict[tuple[int, int], slice]

    N_k: int

    n_slice: slice
    V_slice: slice
    P_slice: slice

def monotonic_q_root(q_target, param):
    q0 = param.q0
    q1 = param.q1

    a = param.r_start
    b = param.r_end

    r_squared = (q_target - q0) / q1

    # 실근이 없음
    if r_squared < 0.0:
        return None

    rho = np.sqrt(r_squared)

    # 정의역 밖
    if rho < a or rho > b:
        return None

    return float(rho)

def find_rational_surface(
        n: int, m: int, param: Parameters
        ):
    '''
    q(rho_mn) = m/n을 만족하는 rho_mn을 찾는다.

    q(r) - q_mn = 0을 가장 잘 만족하는 r을 찾는다.
    q_profile은 monotonic하다고 가정한다.
    '''
    q_mn = m/n
    rho_mn = monotonic_q_root(q_mn, param) # reverse shear는 다르게 구현해야 함

    # 근이 존재하지 않을 경우
    if rho_mn is None:
        return -1, None

    # 이건 monotonic_q_root에서 이미 한 거니까 필요없음
    # rho가 r 범위를 벗어날 경우
    # if rho_mn <= param.r_start or rho_mn >= param.r_end:
    #     return -1, None

    # rho_mn_index는 rho_mn으로 대체 예정. F[rho_mn_index] -> F_func(rho_mn)
    # rho_mn_index = int(np.argmin(np.abs(profiles.q_profile - q_mn))) # argmin은 가장 작은 index를 반환한다. 동률일 경우 가장 작은 index를 반환한다.
    # rho_mn_snapped = profiles.rs[rho_mn_index] # r 격자에 snap된 rho 값
    
    return rho_mn


def passes_kyrhoi_cutoff(n, m, rho, param):
    '''
    해당 모드가 kyrhoi 조건을 만족하는지 확인한다.
    '''
    if m/rho * param.rho_star > param.kyrhoi_cut:
        return False
    return True


def compute_mode_width(rho, param):
    '''
    모드의 폭을 계산한다.
    '''
    RHO_LOW = 5/7 * param.p * param.w_0
    RHO_HIGH = 1 - 4/7 * param.p * param.w_0

    if rho < RHO_LOW:
        w_mn = 7/5 * rho / param.p
    elif rho > RHO_HIGH:
        w_mn = 7/4 * (1-rho)/param.p
    else:
        w_mn = param.w_0

    return w_mn


def build_surface_info(
        n: int, m: int, param: Parameters, profiles
        ):

    rho_mn_index, rho_mn = find_rational_surface(n=n, m=m, param=param, profiles=profiles)

    if rho_mn_index == -1:
        return None

    if not passes_kyrhoi_cutoff(n=n, m=m, rho=rho_mn, param=param):
        return None

    q_mn = m/n
    dqdr_mn = profiles.dqdr_profile_func(rho_mn)
    width = compute_mode_width(rho_mn, param)

    return SurfaceInfo(
        rho_index=rho_mn_index,
        rho=rho_mn,
        q=q_mn,
        dqdr=dqdr_mn,
        width=width
    )


def build_indices(param: Parameters, profiles) -> Indices:
    logger.info("Building indices...")
    
    ns = list(range(param.n_start, param.n_end + 1, param.n_delta))
    ms = list(range(1, param.m + 1))
    ps = list(range(param.p))

    mode_table: list[tuple[int, int, int]] = [] # shape (K, 3) int ndarray, = [(n1, m1, p1), (n1, m1, p2), (n1, m2, p1) ..., (N, M, P)]
    index_of_mode = np.full(
        (param.n_end + 1, param.m + 1, param.p),
        -1,
        dtype=int,
    )

    surface_info: dict[tuple[int, int], SurfaceInfo] = {}
    n_block_slices: dict[int, slice] = {}
    nm_block_slices: dict[tuple[int, int], slice] = {}

    for n in ns:
        n_start = len(mode_table)

        for m in ms:
            info = build_surface_info(n, m, param, profiles)

            if info is None:
                continue

            surface_info[(n, m)] = info

            nm_start = len(mode_table)
            
            # 모든 조건을 만족한 (n, m) 모드만 생성한다.
            for p in ps:
                k = len(mode_table)
                mode_table.append((n, m, p))
                index_of_mode[n, m, p] = k

            nm_block_slices[(n,m)] = slice(
                nm_start, len(mode_table)
            )

        if len(mode_table) > n_start: # 이 n에 대해 m,p-모드가 추가되었을 때만 저장
            n_block_slices[n] = slice(
                n_start, len(mode_table)
            )

    # 추가적인 데이터 생성
    N_k = len(mode_table) # 총 모드 개수
    n_slice = slice(0, N_k) # 계수 벡터에서 밀도 모드 계수의 인덱스 범위
    V_slice = slice(N_k, 2 * N_k) # 계수 벡터에서 전위 모드 계수의 인덱스 범위
    P_slice = slice(2 * N_k, 3 * N_k) # 계수 벡터에서 압력 모드 계수의 인덱스 범위

    logger.info("Indices built successfully.")

    return Indices(
        mode_table=np.asarray(mode_table, dtype=np.int64),
        index_of_mode=index_of_mode,
        surface_info=surface_info,
        n_block_slices=n_block_slices,
        nm_block_slices=nm_block_slices,
        N_k=N_k,
        n_slice=n_slice,
        V_slice=V_slice,
        P_slice=P_slice,
    )
