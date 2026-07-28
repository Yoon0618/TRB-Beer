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
    
def build_p_operators(param, indices, profiles, basis):
    """
    K, omega_d 연산자는 같은 m,n 일 때만 값이 있다.
    """

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    index_of_mode = indices["index_of_mode"]
    rho_index_of_mode = indices["rho_index_of_mode"]
    N_k = indices["N_k"]
    w_of_mode = indices["w_of_mode"]

    # 기저함수 가져오기
    W = basis["W"]
    rdrs = basis["rdrs"]
    drs = basis["drs"]
    
    # 프로파일 가져오기
    rs = profiles["rs"]
    q_profile = profiles["q_profile"]
    q_of_mode = indices["q_of_mode"]
    dqdr_of_mode = indices["dqdr_of_mode"]
    n = profiles["n_hat"]
    dndr = profiles["dndr"]
    dTdr = profiles["dTidr"]
    grad_ln_n = profiles["grad_ln_n"]
    grad_ln_T = profiles["grad_ln_Ti"]
    T = profiles["Ti_hat"]
    sqrtT = np.sqrt(T)

    # 연산자 초기화
    K = np.zeros((N_k, N_k))
    K_n = np.zeros((N_k, N_k))
    K_one_over_n = np.zeros((N_k, N_k))
    absK_n_sqrtT = np.zeros((N_k, N_k))
    Omega_star_n = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_eta_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)

    for i, (n1, m1, p1) in enumerate(mode_table):
        q_mn = q_of_mode[n1, m1]
        dqdr_mn = dqdr_of_mode[n1, m1]
        w_mn = w_of_mode[n1, m1]
        Omega_star_coef = 1j*m1*param.rho_star
        kappa_mn = param.eps * m1 * w_mn / q_mn**2 * dqdr_mn
        k_mn = m1/q_mn-n1
        k_abs_mn = np.abs( m1/q_profile - n1)
        if k_mn > 0:
            sign_k_mn = 1
        elif k_mn < 0:
            sign_k_mn = -1
        else:
            sign_k_mn = 0

        for j_offset, p2 in enumerate(range(param.p)):
            j = i + j_offset
            rdrs_Wi_Wj = rdrs * W[i] * W[j] 
            drs_Wi_Wj = drs * W[i] * W[j] 
            

            # K_parallel
            if p1-1 == p2:
                K[i, j] += - kappa_mn * np.sqrt(p1/2)
            elif p1+1 == p2:
                K[i, j] += - kappa_mn * np.sqrt((p1+1)/2)

            # k_parallel_n, k_parallel_one_over_n
            i_p_minus = index_of_mode[n1,m1,p1-1] # int. p-1 모드가 있으면 그 인덱스를 반환. 없으면 -1
            i_p_plus = index_of_mode[n1,m1,p1+1] # 동일
            if i_p_minus != -1:
                K_n[i, j] += - kappa_mn * np.sqrt(p1) * np.sum(rdrs*W[i_p_minus]*W[j]*n)
                K_one_over_n[i, j] += - kappa_mn * np.sqrt(p1) * np.sum(rdrs*W[i_p_minus]*W[j]*1/n)
            if i_p_plus != -1:
                K_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * np.sum(rdrs*W[i_p_plus]*W[j]*n)
                K_one_over_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * np.sum(rdrs*W[i_p_plus]*W[j]*1/n)

            # k_parallel_abs_n_sqrtT 
            absK_n_sqrtT[i, j] = - * np.sum(rdrs_Wi_Wj*k_abs_mn*n*sqrtT)

            # omega_star
            Omega_star_n[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*T*dndr)
            Omega_star_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*dndr)
            Omega_star_eta_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*n*grad_ln_T)

    return {
        
    }

def build_Gamma_operator(param, profiles, indices,):
    """
    Laplacian, b, Gamma_1 연산자를 만든다.
    """
    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    index_of_mode = indices["index_of_mode"]
    rho_of_mode = indices["rho_of_mode"]
    rho_index_of_mode = indices["rho_index_of_mode"]
    w_of_mode = indices["w_of_mode"]
    N_k = indices["N_k"]

    # 프로파일 불러오기
    T = profiles["Ti_hat"]

    # 연산자 초기화
    b = np.zeros((N_k, N_k))
    I = np.eye(N_k)
    inv_Gamma_1 = np.empty((N_k, N_k))

    for i, (n1, m1, p1) in mode_table:
        rho_mn = rho_of_mode[n1, m1]
        w_mn = w_of_mode[n1, m1]
        T_mn = T[rho_index_of_mode[n1,m1]]
        L_coef = param.rho_star**2 / w_of_mode[n1, m1]**2
        for j_offset, p2 in enumerate(range(param.p)):
            j = i + j_offset

            if p1-2 == p2:
                L = L_coef * np.sqrt(p1*(p1-1))/2
            elif p1 == p2:
                L = - L_coef * ( m1**2 * w_mn**2 / rho_mn**2 + p1 + 0.5 )
            elif p1+2 == p2:
                L = L_coef * np.sqrt( (p1+1)*(p1+2) )/2
            else:
                L = 0
                
            b[i, j] += - T_mn * L

    inv_Gamma_1 = I + b/2

    return {
        "inv_Gamma_1": inv_Gamma_1
    }

def build_m_operators(param, profiles, indices, basis):
    """
    Omega_d, G 연산자는 delta n만 가지고, m 모드를 섞는다.

    delta n delta m과 다르게 정직하게 이중 for문을 돌려야 한다.
    따라서, n 블록 별로 for 문을 돌려 루프를 최소화한다.

    """

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    index_of_mode = indices["index_of_mode"]
    rho_index_of_mode = indices["rho_index_of_mode"]
    N_k = indices["N_k"]
    rdrs = basis["rdrs"]
    drs = basis["drs"]

    # 연산자 초기화
    Omega_d_one_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_n = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n_sqrtT = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n_sqrtT_sgn = np.zeros((N_k, N_k), dtype=np.complex128)


    for n에_해당하는_인덱스들 in enumerate(각_n블록별_인덱스_묵음):
        for i, (n1, m1, p1) in enumerate(mode_table[n에_해당하는_인덱스들]):
            for j, (n2, m2, p2) in enumerate(mode_table[n에_해당하는_인덱스들]):


                G_coef = 1j/2 * param.eps**2

                # G_n, G_n_sqrtT
                i_m_plus = index_of_mode[n1,m1+1,p1] # int. p-1 모드가 있으면 그 인덱스를 반환. 없으면 -1
                i_m_minus = index_of_mode[n1,m1-1,p1] # 동일
                if i_m_plus != -1:
                    G_n[i, j] += - G_coef * np.sum(rdrs*W[i_m_plus]*W[j]*n*rs/q_profile)
                    G_n_sqrtT[i, j] += - G_coef * np.sum(rdrs*W[i_m_plus]*W[j]*n*sqrtT*rs/q_profile)
                elif i_m_minus != -1:
                    G_n[i, j] += - G_coef * np.sum(rdrs*W[i_m_minus]*W[j]*n*rs/q_profile)
                    G_n_sqrtT[i, j] += + G_coef * np.sum(rdrs*W[i_m_minus]*W[j]*n*sqrtT*rs/q_profile)

def build_M_operators(indices, param, profiles, basis):
    '''
    평형 프로파일 * 섭동 을 계산하는 연산자를 반환한다.
    M 연산자는 같은 m,n 일 때만 값이 있다.
    '''

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    N_k = indices["N_k"]
    rdrs = basis["rdrs"]

    # 기저함수 가져오기
    W = basis["W"]

    # 평형 프로파일 가져오기
    T = profiles["Ti_hat"]
    n = profiles["n_hat"]

    # 연산자 초기화
    M_T = np.zeros((N_k, N_k)) # T * F
    M_one_over_n = np.zeros((N_k, N_k)) # 1/n * f
    M_T_over_n = np.zeros((N_k, N_k)) # T/n * f

    for i, (n1, m1, p1) in enumerate(mode_table):
        for j_offset, p2 in enumerate(range(param.p)):
            j = i + j_offset

            rdrs_Wi_Wk = rdrs * W[i] * W[j] 
            M_T[i, j] = np.sum(rdrs_Wi_Wk * T)
            M_one_over_n[i, j] = np.sum(rdrs_Wi_Wk * 1/n)
            M_T_over_n[i, j] = np.sum(rdrs_Wi_Wk * T/n)

    return {
        "M_T": M_T,
        "M_one_over_n": M_one_over_n,
        "M_T_over_n": M_T_over_n,
    }

def build_operators(param, profiles, indices, basis):
    
    same_nm_operators = build_same_nm_operators(param, profiles, indices, basis)
    # field_operators = build_field_operators(param, profiles, indices, basis)

    M_operators = build_M_operators(indices, param, profiles, basis)

    return {
        "same_nm_operators": same_nm_operators,
        # "field_operators": field_operators,
        **M_operators
    }

