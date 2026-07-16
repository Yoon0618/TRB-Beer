import numpy as np

def build_q_profile(rs, param):

    if param.q_profile_type == "monotonic":
        q_profile_func = lambda r: param.q0 + (param.q1 - param.q0) * r**2
    elif param.q_profile_type == "reversed":
        raise ValueError("Reversed q profile is not implemented yet.")
    
    q_profile = q_profile_func(rs)

    return q_profile

def build_equilibrium_profiles(rs, param):
    # Placeholder for equilibrium profile building logic
    pass

def build_profiles(param):

    rs = np.linspace(param.dr, 1.0, param.r_num)

    q_profile = build_q_profile(rs, param)
    equilibrium_profiles = build_equilibrium_profiles(rs, param)
    
    return {
        "rs": rs,
        "q_profile": q_profile,
        "equilibrium_profiles": equilibrium_profiles
    }