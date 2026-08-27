import numpy as np
from numpy.typing import NDArray
import scipy.special as sp
from numpy.polynomial.hermite import Hermite

from dataclasses import dataclass
import logging

from .parameters import Parameters
from .indices import Indices

logger = logging.getLogger(__name__)

@dataclass(slots=True, frozen=True)
class Basis():
    W: NDArray[np.float64]
    dWdr: NDArray[np.float64]
    W_zeross: list[NDArray[np.float64]]
    rdrs: NDArray[np.float64]
    drs: NDArray[np.float64]

def _build_integral_grid(param: Parameters, profiles) -> dict[str, NDArray]:
    '''
    radial 방향에 대한 내적을 계산하기 위해 필요한 rdrs, drs를 만든다.
    
    적분은 다음과 같이 수행한다:
    integrand = rdrs * W_k * W_k' * F(rho)
    I = np.sum(integrand)

    drs는 F에 1/r 가 있을 경우, rdrs의 r과 상쇄되는 경우를 위한 것이다.

    r은 실제 물리적 반지름 r이 아닌, 정규화 반지름 변수 rho의 줄임말이다.

    Input:
        param:
            r_num
            dr
        profiles
            rs = [dr, dr*2, ... 1.0] shape (r_num)
    Output:
        drs = [1/2*dr dr dr dr ... dr 1/2*dr] shape (r_num)
        rdrs = rs*drs
    '''

    # uniform spacing
    drs = np.full((param.r_num), param.dr)

    # trapezoidal rule
    drs[0] *= 0.5
    drs[-1] *= 0.5

    rdrs = profiles.rs * drs

    return {
        "rdrs": rdrs,
        "drs": drs
    }

def eval_zeros_of_hermite_func(N_p: int) -> list[NDArray[np.float64]]:
    """
    zeross: [ W[0]의 영점리스트, W[1]의 영점리스트, ... ]
    W[0]의 영점리스트 = [ z1 z2 z3 ...]
    """

    zeross: list[NDArray[np.float64]] = []
    for p in range(N_p):
        zeros = Hermite.basis(p).roots()
        zeross.append(zeros)
    return zeross

def build_basis(param: Parameters, profiles, indices: Indices) -> Basis:
    logger.info("Building basis functions...")

    # profiles data load
    rs = profiles.rs

    # indices data load
    mode_table = indices.mode_table
    
    integral_vars = _build_integral_grid(param, profiles)
    zeross = eval_zeros_of_hermite_func(param.p)

    # 초기화
    W = np.empty((indices.N_k, len(rs)))
    dWdr = np.empty_like(W)
    W_zeross = []
    for k, (n, m, p) in enumerate(mode_table):
        info = indices.surface_info[(n, m)]
        rho_mn = info.rho
        w_mn = info.width

        xs = (rs - rho_mn) / w_mn
        raw_W = 1/np.sqrt(rs) * sp.eval_hermite(p, xs) * np.exp(-xs**2 / 2)
        raw_dWdr = -(xs/w_mn + 1/(2*rs)) * raw_W
        if p == 0:
            raw_dWdr += 0
        else:
            raw_dWdr += 2*p/w_mn * 1/np.sqrt(rs) * sp.eval_hermite(p-1, xs) * np.exp(-0.5*xs**2)

        norm2 = np.sum(integral_vars["rdrs"] * raw_W**2)
        norm = np.sqrt(norm2)
        W[k, :] = raw_W / norm
        dWdr[k, :] = raw_dWdr / norm
        W_zeross.append(zeross[p])
        
    logger.info("Basis functions built successfully.")

    return Basis(
        W=W,
        dWdr=dWdr,
        W_zeross=W_zeross,
        rdrs=integral_vars["rdrs"],
        drs=integral_vars["drs"],
    )
