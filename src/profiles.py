import numpy as np
from numpy.typing import NDArray
from dataclasses import dataclass
from typing import Any

import sympy as sp
from sympy import exp, log, tanh, lambdify, simplify, diff
import logging

from .parameters import Parameters

logger = logging.getLogger(__name__)


"""
rs = [dr, 2*dr, ..., 1.0] shape = (r_num,)
q_profile = [q(r) for r in rs] shape = (r_num,)
dqdr_profile = [dq/dr(r) for r in rs] shape = (r_num,)


"""
FloatArray = NDArray[np.float64]

@dataclass(frozen=True, slots=True)
class ProfileModel():
    q_sp: Any
    dqdr_sp: Any


@dataclass(frozen=True, slots=True, kw_only=True)
class Profiles():
    rs: FloatArray
    thetas: FloatArray

    q_profile: FloatArray
    dqdr_profile: FloatArray
    q_profile_root: Any
    dqdr_profile_func: Any

    T_np: Any

    n_hat: FloatArray
    Ti_hat: FloatArray
    Te_hat: FloatArray
    tau_hat: FloatArray
    Pi_hat: FloatArray

    dndr: FloatArray
    dTidr: FloatArray
    dTedr: FloatArray
    dtaudr: FloatArray
    dPidr: FloatArray

    grad_ln_n: FloatArray
    grad_ln_Ti: FloatArray
    grad_ln_Te: FloatArray
    grad_ln_tau: FloatArray
    grad_ln_Pi: FloatArray

    
def build_q_function(param):
    r = sp.symbols("x", real=True)

    if param.q_profile_type == "monotonic":
        q_expr = param.q0 + param.q1 * r**2

    elif param.q_profile_type == "reversed":
        raise NotImplementedError("Reversed q profile is not implemented yet.")

    # domain
    a, b = param.r_start, param.r_end

    q_sp = sp.Poly(q_expr, r)

    return q_sp

def build_q_profile(rs: NDArray, param: Parameters) -> dict:
    logger.info("Building q profile...")

    if param.q_profile_type == "monotonic":
        q_profile_func = lambda r: param.q0 + param.q1 * r**2
        q_profile_root = lambda q: np.sqrt( (q-param.q0)/param.q1 )
        dqdr_profile_func = lambda r: 2 * param.q1 * r
    elif param.q_profile_type == "reversed":
        raise NotImplementedError("Reversed q profile is not implemented yet.")
    
    q_profile = q_profile_func(rs)
    dqdr_profile = dqdr_profile_func(rs)

    logger.info("q profile built successfully.")
    return {
        "q_profile": q_profile,
        "q_profile_root": q_profile_root,
        "dqdr_profile": dqdr_profile,
        "dqdr_profile_func": dqdr_profile_func
    }


def evaluate_on_grid(func, grid):
    value = np.asarray(func(grid), dtype=float)
    return np.broadcast_to(value, grid.shape).copy()

def evaluate_expression_on_grid(expr, symbol, grid):
    func = sp.lambdify(symbol, expr, modules="numpy")
    return evaluate_on_grid(func, grid)

def build_equilibrium_profiles(rs, param: Parameters):
    logger.info("Building equilibrium profiles...")
    # -------------------------------------------------------------------
    # load parameters
    R_Lne = sp.Float(param.R_Lne)
    R_Lte = sp.Float(param.R_Lte)
    R_Lti = sp.Float(param.R_Lti)
    tau = sp.Float(param.tau)
    R_hat = sp.Float(param.R_hat)

    # x = r/a (0~1)
    x = sp.Symbol("x", real=True)

    # use exact rationals for 0.5 and 0.3 if you want
    xx = (x - sp.Rational(1, 2)) / sp.Float(0.3)

    # ------------ equilibrium profiles based on cyclone case -----------

    n_hat_sp   = exp(-0.3*R_Lne/R_hat*tanh(xx))
    Ti_hat_sp  = exp(-0.3*R_Lti/R_hat*tanh(xx))
    Te_hat_sp  = 1/tau * exp(-0.3*R_Lte/R_hat*tanh(xx))
    tau_hat_sp = Ti_hat_sp/Te_hat_sp
    Pi_hat_sp  = n_hat_sp*Ti_hat_sp

    # ------------- derivative of equilibrium profiles -------------------

    dndr_sp = diff(n_hat_sp, x)
    dTidr_sp = diff(Ti_hat_sp, x)
    dTedr_sp = diff(Te_hat_sp, x)
    dtaudr_sp = diff(tau_hat_sp, x)
    dPidr_sp = diff(Pi_hat_sp, x)

    grad_ln_n_sp = diff(log(n_hat_sp), x)
    grad_ln_Ti_sp = diff(log(Ti_hat_sp), x)
    grad_ln_Te_sp = diff(log(Te_hat_sp), x)
    grad_ln_tau_sp = diff(log(tau_hat_sp), x)
    grad_ln_Pi_sp = diff(log(Pi_hat_sp), x)

    # --------------------------------------------------------------------
    # evaluate the profiles at the given radial positions

    n_hat = evaluate_expression_on_grid(n_hat_sp, x, rs)
    Ti_hat = evaluate_expression_on_grid(Ti_hat_sp, x, rs)
    Te_hat = evaluate_expression_on_grid(Te_hat_sp, x, rs)
    tau_hat = evaluate_expression_on_grid(tau_hat_sp, x, rs)
    Pi_hat = evaluate_expression_on_grid(Pi_hat_sp, x, rs)

    dndr = evaluate_expression_on_grid(dndr_sp, x, rs)
    dTidr = evaluate_expression_on_grid(dTidr_sp, x, rs)
    dTedr = evaluate_expression_on_grid(dTedr_sp, x, rs)
    dtaudr = evaluate_expression_on_grid(dtaudr_sp, x, rs)
    dPidr = evaluate_expression_on_grid(dPidr_sp, x, rs)

    grad_ln_n = evaluate_expression_on_grid(grad_ln_n_sp, x, rs)
    grad_ln_Ti = evaluate_expression_on_grid(grad_ln_Ti_sp, x, rs)
    grad_ln_Te = evaluate_expression_on_grid(grad_ln_Te_sp, x, rs)
    grad_ln_tau = evaluate_expression_on_grid(grad_ln_tau_sp, x, rs)
    grad_ln_Pi = evaluate_expression_on_grid(grad_ln_Pi_sp, x, rs)

    return {
        "T_np": sp.lambdify(x, Ti_hat_sp, modules="numpy"),

        "n_hat": n_hat,
        "Ti_hat": Ti_hat,
        "Te_hat": Te_hat,
        "tau_hat": tau_hat,
        "Pi_hat": Pi_hat,

        "dndr": dndr,
        "dTidr": dTidr,
        "dTedr": dTedr,
        "dtaudr": dtaudr,
        "dPidr": dPidr,

        "grad_ln_n": grad_ln_n,
        "grad_ln_Ti": grad_ln_Ti,
        "grad_ln_Te": grad_ln_Te,
        "grad_ln_tau": grad_ln_tau,
        "grad_ln_Pi": grad_ln_Pi
    }

def build_profiles(param: Parameters) -> Profiles:
    logger.info("Building profiles...")

    rs = np.linspace(param.dr, 1.0, param.r_num)
    thetas = np.linspace(0, 2*np.pi, param.theta_num, endpoint=False)
    q_profile_dict = build_q_profile(rs, param)
    equilibrium_profiles_dict = build_equilibrium_profiles(rs, param)

    
    logger.info("Profiles built successfully.")

    return Profiles(
        rs=rs,
        thetas=thetas,
        **q_profile_dict,
        **equilibrium_profiles_dict,
    )
