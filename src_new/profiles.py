import numpy as np
from numpy.typing import NDArray

from dataclasses import dataclass
from collections.abc import Callable


@dataclass(frozen=True)
class ProfileModel:
    q_func: Callable
    r_of_q: Callable

    n_func: Callable
    Ti_func: Callable

    dln_n_dr_func: Callable
    dln_Ti_dr_func: Callable


@dataclass(frozen=True)
class ProfilesArray:
    # 격자 위의 값, shape = (N_r,)
    q: NDArray[np.float64]
    n_eq: NDArray[np.float64]
    Ti_eq: NDArray[np.float64]

    # 격자 위의 로그 미분
    dln_n_dr: NDArray[np.float64]
    dln_Ti_dr: NDArray[np.float64]
    

def build_profiles(config, grid):
    pf = config.profile

    q_func = lambda r: pf.q0 + pf.q1 * r**2
    q = q_func(grid.rs)
    def r_of_q(q):
        r_square = (q - pf.q0)/pf.q1
        if r_square < 0:
            return None # There is no rational surface for this q
        return np.sqrt(r_square)

    n_eq = eq_profile(grid.rs, pf.R_over_Ln, config)

    Ti_func = lambda r: eq_profile(r, pf.R_over_LTi, config)
    Ti_eq = Ti_func(grid.rs)


    dln_n_dr = dln_eq_profile_dr(
        grid.rs, pf.R_over_Ln, config
    )

    dln_Ti_dr = dln_eq_profile_dr(
        grid.rs, pf.R_over_LTi, config
    )

    if pf.R_over_LTe != pf.R_over_LTi:
        raise NotImplementedError("R/LTe != R/LTi is not implemented yet.")
    
    return Profiles(
        q=q,

        n_eq=n_eq,
        Ti_eq=Ti_eq,

        dln_n_dr=dln_n_dr,
        dln_Ti_dr=dln_Ti_dr,
        
        q_func=q_func,
        Ti_func=Ti_func,
        r_of_q=r_of_q,
    )


def eq_profile(r, R_over_L, config) -> NDArray[np.float64]:
    pf = config.profile

    x = (r - pf.rho_center)/pf.w
    # x0 = (pf.rho_0 - pf.rho_center)/pf.w
    x0 = 0.0 # rho_s = rho_center for now
    profile = np.exp( - pf.w * config.physics.epsilon * R_over_L * (np.tanh(x) - np.tanh(x0)) )

    return profile


def dln_eq_profile_dr(r, R_over_L, config) -> NDArray[np.float64]:
    pf = config.profile

    x = (r - pf.rho_center)/pf.w
    dln_profile_dr = - config.physics.epsilon * R_over_L * 1/np.cosh(x)**2
    return dln_profile_dr