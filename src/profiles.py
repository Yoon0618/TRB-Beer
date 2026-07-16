import numpy as np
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
    


    return {
    }

def build_profiles(param):

    rs = np.linspace(param.dr, 1.0, param.r_num)
    q_profile_dict = build_q_profile(rs, param)
    equilibrium_profiles = build_equilibrium_profiles(rs, param)
    
    return {
        "rs": rs,
        "q_profile": q_profile_dict["q_profile"],
        "dqdr_profile": q_profile_dict["dqdr_profile"],
        "equilibrium_profiles": equilibrium_profiles
    }