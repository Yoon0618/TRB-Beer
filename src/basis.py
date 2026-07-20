import numpy as np
import scipy.special as sp

# 

def build_basis(param, profiles, indices):
    # profiles data load
    rs = profiles["rs"]

    # indices data load
    mode_table = indices["mode_table"]
    index_of_mode = indices["index_of_mode"]
    N_k = indices["N_k"]
    rho_of_mode = indices["rho_of_mode"]
    q_of_mode = indices["q_of_mode"]
    dqdr_of_mode = indices["dqdr_of_mode"]
    w_of_mode = indices["w_of_mode"]
    
    # 
    W = np.empty((N_k, len(rs)))
    dWdr = np.empty_like(W)

    for k, (n, m, p) in enumerate(mode_table):
        rho_mn = rho_of_mode[n, m]
        w_mn = w_of_mode[n, m]

        xs = (rs - rho_mn) / (param.hermite_width * param.rhos0)
        raw_W = 1/np.sqrt(rs) * sp.eval_hermite(p, xs) * np.exp(-xs**2 / 2)
        norm = np.sqrt(np.trapz(raw_W**2, rs))
        W[k, :] = raw_W / norm
    
    for k, (n, m, p) in enumerate(mode_table):
        rho_mn = rho_of_mode[n, m]
        w_mn = w_of_mode[n, m]
        xs = (rs - rho_mn) / (param.hermite_width * param.rhos0)
        # raw_dWdr = 1/np.sqrt(rs) * 1
        

    return {
        "W": W,
        "dWdr": dWdr
    }