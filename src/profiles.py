import numpy as np

import sympy as sp
from sympy import exp, log, tanh, lambdify, simplify, diff

"""
rs = [dr, 2*dr, ..., 1.0] shape = (r_num,)
q_profile = [q(r) for r in rs] shape = (r_num,)
dqdr_profile = [dq/dr(r) for r in rs] shape = (r_num,)


"""
def build_q_profile(rs, param):

    if param.q_profile_type == "monotonic":
        q_profile_func = lambda r: param.q0 + (param.q1 - param.q0) * r**2
        dqdr_profile_func = lambda r: 2 * (param.q1 - param.q0) * r
    elif param.q_profile_type == "reversed":
        raise ValueError("Reversed q profile is not implemented yet.")
    
    q_profile = q_profile_func(rs)
    dqdr_profile = dqdr_profile_func(rs)

    return {
        "q_profile": q_profile,
        "dqdr_profile": dqdr_profile
    }

def build_equilibrium_profiles(rs, param):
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
    tau_hat_sp     = Ti_hat_sp/Te_hat_sp

    pi_hat_sp  = n_hat_sp*Ti_hat_sp
    

    # --------------------------------------------------------------------
    # evaluate the profiles at the given radial positions

    modules = "numpy"
    n_hat      = lambdify(x, n_hat_sp,     modules=modules)(rs)
    Ti_hat     = lambdify(x, Ti_hat_sp,    modules=modules)(rs)
    Te_hat     = lambdify(x, Te_hat_sp,    modules=modules)(rs)
    tau_hat    = lambdify(x, tau_hat_sp,   modules=modules)(rs)
    pi_hat     = lambdify(x, pi_hat_sp,    modules=modules)(rs)

    return {
        "n_hat": n_hat,
        "Ti_hat": Ti_hat,
        "Te_hat": Te_hat,
        "tau_hat": tau_hat,
        "pi_hat": pi_hat
    }

def build_profiles(param):

    rs = np.linspace(param.dr, 1.0, param.r_num)
    q_profile_dict = build_q_profile(rs, param)
    equilibrium_profiles_dict = build_equilibrium_profiles(rs, param)
    
    profiles = {}

    for key, value in q_profile_dict.items():
        profiles[key] = value

    for key, value in equilibrium_profiles_dict.items():
        profiles[key] = value

    return profiles