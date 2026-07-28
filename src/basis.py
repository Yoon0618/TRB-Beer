import numpy as np
import scipy.special as sp

# 
def _build_integral_grid(param, profiles):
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

    rdrs = profiles["rs"] * drs

    return {
        "rdrs": rdrs,
        "drs": drs
    }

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

    integral_vars = _build_integral_grid(param, profiles)

    # 
    W = np.empty((N_k, len(rs)))
    dWdr = np.empty_like(W)

    for k, (n, m, p) in enumerate(mode_table):
        rho_mn = rho_of_mode[n, m]
        w_mn = w_of_mode[n, m]

        xs = (rs - rho_mn) / w_mn
        raw_W = 1/np.sqrt(rs) * sp.eval_hermite(p, xs) * np.exp(-xs**2 / 2)
        norm2 = np.sum(integral_vars["rdrs"] * raw_W**2)
        norm = np.sqrt(norm2)
        W[k, :] = raw_W / norm
    
    for k, (n, m, p) in enumerate(mode_table):
        rho_mn = rho_of_mode[n, m]
        w_mn = w_of_mode[n, m]
        xs = (rs - rho_mn) / w_mn
        # raw_dWdr = 1/np.sqrt(rs) * 1
        

    return {
        "W": W,
        "dWdr": dWdr,
        **integral_vars,
    }