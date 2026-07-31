import numpy as np
import sympy as sp
from sympy import exp, log, tanh, lambdify, simplify, diff
import logging

logger = logging.getLogger(__name__)


"""
rs = [dr, 2*dr, ..., 1.0] shape = (r_num,)
q_profile = [q(r) for r in rs] shape = (r_num,)
dqdr_profile = [dq/dr(r) for r in rs] shape = (r_num,)


"""
def build_q_profile(rs, param):
    logger.info("Building q profile...")
    if param.q_profile_type == "monotonic":
        q_profile_func = lambda r: param.q0 + param.q1 * r**2
        dqdr_profile_func = lambda r: 2 * param.q1 * r
    elif param.q_profile_type == "reversed":
        raise ValueError("Reversed q profile is not implemented yet.")
    
    q_profile = q_profile_func(rs)
    dqdr_profile = dqdr_profile_func(rs)

    logger.info("q profile built successfully.")
    return {
        "q_profile": q_profile,
        "dqdr_profile": dqdr_profile
    }

def build_equilibrium_profiles(rs, param):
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

    modules = "numpy"
    n_hat      = lambdify(x, n_hat_sp,     modules=modules)(rs)
    Ti_hat     = lambdify(x, Ti_hat_sp,    modules=modules)(rs)
    Te_hat     = lambdify(x, Te_hat_sp,    modules=modules)(rs)
    tau_hat    = lambdify(x, tau_hat_sp,   modules=modules)(rs)
    Pi_hat     = lambdify(x, Pi_hat_sp,    modules=modules)(rs)

    dndr     = lambdify(x, dndr_sp,    modules=modules)(rs)
    dTidr     = lambdify(x, dTidr_sp,    modules=modules)(rs)
    dTedr     = lambdify(x, dTedr_sp,    modules=modules)(rs)
    dtaudr     = lambdify(x, dtaudr_sp,    modules=modules)(rs)
    dPidr     = lambdify(x, dPidr_sp,    modules=modules)(rs)

    grad_ln_n     = lambdify(x, grad_ln_n_sp,    modules=modules)(rs)
    grad_ln_Ti     = lambdify(x, grad_ln_Ti_sp,    modules=modules)(rs)
    grad_ln_Te     = lambdify(x, grad_ln_Te_sp,    modules=modules)(rs)
    grad_ln_tau     = lambdify(x, grad_ln_tau_sp,    modules=modules)(rs)
    grad_ln_Pi     = lambdify(x, grad_ln_Pi_sp,    modules=modules)(rs)

    return {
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

def build_profiles(param):
    logger.info("Building profiles...")

    rs = np.linspace(param.dr, 1.0, param.r_num)
    thetas = np.linspace(0, 2*np.pi, param.theta_num, endpoint=False)
    q_profile_dict = build_q_profile(rs, param)
    equilibrium_profiles_dict = build_equilibrium_profiles(rs, param)

    
    logger.info("Profiles built successfully.")
    return {
        "rs": rs,
        "thetas": thetas,
        **q_profile_dict,
        **equilibrium_profiles_dict,
    }