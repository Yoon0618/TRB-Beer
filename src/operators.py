import numpy as np



def build_same_nm_operators(param, profiles, indices, basis):
    """ 
    delta_(n, n') delta_(m, m') operator들을 생성한다.
    """

    # 필요한 변수들을 가져온다.
    mode_table = indices["mode_table"]
    rho_index_of_mode = indices["rho_index_of_mode"]
    N_k = indices["N_k"]
    q_of_mode = indices["q_of_mode"]
    dqdr_of_mode = indices["dqdr_of_mode"]
    w_of_mode = indices["w_of_mode"]

    n_hat = profiles["n_hat"]

    # 해당 연산자를 초기화한다.
    k_parallel = np.zeros((N_k, N_k), dtype=complex)
    abs_k_parallel = np.zeros((N_k, N_k), dtype=complex)
    one_over_n_k_parallel = np.zeros((N_k, N_k), dtype=complex)

    L_perp = np.zeros((N_k, N_k), dtype=complex)


    # 각 모드에 대해 k_parallel 연산자를 계산한다.
    for i, (n1, m1, p1) in enumerate(mode_table):
        for j, (n2, m2, p2) in enumerate(mode_table):

            # ----------------------------------------------
            # k_parallel: p-1, p+1
            kappa = m1/param.eps * w_of_mode[n1, m1] / q_of_mode[n1, m1]**2 * dqdr_of_mode[n1, m1]
            
            # p-1
            if n1 == n2 and m1 == m2 and (p1 - 1) == p2:
                k_parallel[i, j] += -kappa * ( np.sqrt(p1/2))
                
                one_over_n_k_parallel[i, j] += 1/n_hat[rho_index_of_mode[n1, m1]] * k_parallel[i, j]
            # p+1
            if n1 == n2 and m1 == m2 and (p1 + 1) == p2:
                k_parallel[i, j] += -kappa * ( np.sqrt((p1 + 1)/2))
                one_over_n_k_parallel[i, j] += 1/n_hat[rho_index_of_mode[n1, m1]] * k_parallel[i, j]

            # ---------------------------------------------
            # L_perp: p-2, p, p+2
            L_coeff = param.rhos0**2 / w_of_mode[n1, m1]**2

            # p-2
            if n1 == n2 and m1 == m2 and (p1 - 2) == p2:
                L_perp[i, j] += + L_coeff * ( np.sqrt(p1 * (p1 - 1))/2)
            # p
            if n1 == n2 and m1 == m2 and p1 == p2:
                L_perp[i, j] += - L_coeff * ( (m1**2 * w_of_mode[n1, m1]**2) / (q_of_mode[n1, m1]**2) + p1 + 0.5)
            # p+2
            if n1 == n2 and m1 == m2 and (p1 + 2) == p2:
                L_perp[i, j] += + L_coeff * ( np.sqrt((p1 + 1) * (p1 + 2))/2)
    
    return {
        "k_parallel": k_parallel, 
        "L_perp": L_perp
    }

def build_field_operators(param, profiles, indices, basis):
    """
    T_hat * f 같은 연산자들을 생성한다.
    단순히 모드에 해당하는 필드 값을 곱하면 된다.
    F_k = F(rho_k)
    """

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    N_k = indices["N_k"]
    q_of_mode = indices["q_of_mode"]
    dqdr_of_mode = indices["dqdr_of_mode"]
    rho_of_mode = indices["rho_of_mode"]

    T_hat = profiles["T_hat"]

    # 해당 연산자를 초기화한다.
    multiply_T_hat = np.zeros((N_k), dtype=np.float64)

    for i, (n1, m1, p1) in enumerate(mode_table):
        multiply_T_hat[i] = T_hat[rho_of_mode[n1, m1]]
    
            
def build_operators(param, profiles, indices, basis):
    
    same_nm_operators = build_same_nm_operators(param, profiles, indices, basis)
    # field_operators = build_field_operators(param, profiles, indices, basis)

    return {
        "same_nm_operators": same_nm_operators,
        # "field_operators": field_operators
    }

