import numpy as np

# def build_same_nm_operators(param, profiles, indices, basis):
#     """ 
#     delta_(n, n') delta_(m, m') operator들을 생성한다.
#     """

#     # 필요한 변수들을 가져온다.
#     mode_table = indices["mode_table"]
#     N_k = indices["N_k"]
    

#     n_hat = profiles["n_hat"]

#     # 해당 연산자를 초기화한다.
#     k_parallel = np.zeros((N_k, N_k), dtype=complex)
#     abs_k_parallel = np.zeros((N_k, N_k), dtype=complex)
#     one_over_n_k_parallel = np.zeros((N_k, N_k), dtype=complex)

#     L_perp = np.zeros((N_k, N_k), dtype=complex)


#     # 각 모드에 대해 k_parallel 연산자를 계산한다.
#     for i, (n1, m1, p1) in enumerate(mode_table):
#         for j, (n2, m2, p2) in enumerate(mode_table):

#             # ----------------------------------------------
#             # k_parallel: p-1, p+1
#             kappa = m1/param.eps * w_of_mode[n1, m1] / q_of_mode[n1, m1]**2 * dqdr_of_mode[n1, m1]
            
#             # p-1
#             if n1 == n2 and m1 == m2 and (p1 - 1) == p2:
#                 k_parallel[i, j] += -kappa * ( np.sqrt(p1/2))
                
#                 one_over_n_k_parallel[i, j] += 1/n_hat[rho_index_of_mode[n1, m1]] * k_parallel[i, j]
#             # p+1
#             if n1 == n2 and m1 == m2 and (p1 + 1) == p2:
#                 k_parallel[i, j] += -kappa * ( np.sqrt((p1 + 1)/2))
#                 one_over_n_k_parallel[i, j] += 1/n_hat[rho_index_of_mode[n1, m1]] * k_parallel[i, j]

#             # ---------------------------------------------
#             # L_perp: p-2, p, p+2
#             L_coeff = param.rhos0**2 / w_of_mode[n1, m1]**2

#             # p-2
#             if n1 == n2 and m1 == m2 and (p1 - 2) == p2:
#                 L_perp[i, j] += + L_coeff * ( np.sqrt(p1 * (p1 - 1))/2)
#             # p
#             if n1 == n2 and m1 == m2 and p1 == p2:
#                 L_perp[i, j] += - L_coeff * ( (m1**2 * w_of_mode[n1, m1]**2) / (q_of_mode[n1, m1]**2) + p1 + 0.5)
#             # p+2
#             if n1 == n2 and m1 == m2 and (p1 + 2) == p2:
#                 L_perp[i, j] += + L_coeff * ( np.sqrt((p1 + 1) * (p1 + 2))/2)
    
#     return {
#         "k_parallel": k_parallel, 
#         "L_perp": L_perp
#     }

# def build_field_operators(param, profiles, indices, basis):
#     """
#     T_hat * f 같은 연산자들을 생성한다.
#     단순히 모드에 해당하는 필드 값을 곱하면 된다.
#     F_k = F(rho_k)
#     """

#     # 필요한 인덱스 변수들을 가져온다.
#     mode_table = indices["mode_table"]
#     N_k = indices["N_k"]
#     q_of_mode = indices["q_of_mode"]
#     dqdr_of_mode = indices["dqdr_of_mode"]
#     rho_of_mode = indices["rho_of_mode"]

#     T_hat = profiles["T_hat"]

#     # 해당 연산자를 초기화한다.
#     multiply_T_hat = np.zeros((N_k), dtype=np.float64)

#     for i, (n1, m1, p1) in enumerate(mode_table):
#         multiply_T_hat[i] = T_hat[rho_of_mode[n1, m1]]

def braket(W_i, W_j=1.0, weight=1.0, F=1.0):
    """
    <W_i | F | W_j> = integral_0^1 rho drho  W_i^* F W_j
    """
    return np.sum(weight * W_i * F * W_j)

def build_p_operators(param, profiles, indices, basis):
    """
    K, omega_d 연산자는 같은 m,n 일 때만 값이 있다. 따라서 연산자들의 값을 0으로 초기화하고, (n, m) 블록 별로 for 문을 돌려 연산자들을 계산한다.
    """

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    index_of_mode = indices["index_of_mode"]
    nm_block_slices = indices["nm_block_slices"]
    N_k = indices["N_k"]

    # 기저함수 가져오기
    W = basis["W"]
    rdrs = basis["rdrs"]
    drs = basis["drs"]
    
    # 프로파일 가져오기
    rs = profiles["rs"]
    q_profile = profiles["q_profile"]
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
    b = np.zeros((N_k, N_k))
    invGamma_1 = np.zeros((N_k, N_k))
    I = np.eye(N_k)
    Omega_star_n = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_eta_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)

    for (n, m), block in nm_block_slices.items():
        info = indices["surface_info"][(n, m)]
        q_mn = info.q
        dqdr_mn = info.dqdr
        w_mn = info.width

        kappa_mn = param.eps * m * w_mn / q_mn**2 * dqdr_mn
        L_coef = param.rho_star**2 / w_mn**2
        T_mn = T[info.rho_index]
        Omega_star_coef = 1j*m*param.rho_star
        k_mn = m/q_mn-n
        k_abs_mn = np.abs( m/q_profile - n)

        if k_mn > 0:
            sign_k_mn = 1
        elif k_mn < 0:
            sign_k_mn = -1
        else:
            sign_k_mn = 0

        # (n, m) 블록 안 모든 p 모드들을 순회한다.
        block_enumerate = enumerate(range(block.start, block.stop))
        for i_local, i in block_enumerate:
            n1, m1, p1 = mode_table[i]
            for j_local, j in block_enumerate:
                n2, m2, p2 = mode_table[j]
                rdrs_Wi_Wj = rdrs * W[i] * W[j] 
                drs_Wi_Wj = drs * W[i] * W[j] 

                # K_parallel
                if p1 - 1 == p2:
                    K[i, j] += - kappa_mn * np.sqrt(p1/2)
                elif p1 + 1 == p2:
                    K[i, j] += - kappa_mn * np.sqrt((p1+1)/2)

                # L
                L = 0
                if p1-2 == p2:
                    L += L_coef * np.sqrt(p1*(p1-1))/2
                elif p1 == p2:
                    L += - L_coef * ( m1**2 * w_mn**2 / q_mn**2 + p1 + 0.5 )
                elif p1+2 == p2:
                    L += L_coef * np.sqrt( (p1+1)*(p1+2) )/2
                b[i, j] += - T_mn * L

                # k_parallel_n, k_parallel_one_over_n
                if p1-1 >= 0: # p-1 모드가 존재하지 않을 가능성 차단
                    i_p_minus = i-1
                    K_n[i, j] += - kappa_mn * np.sqrt(p1/2) * braket(W[i_p_minus], W[j], rdrs, F=n)
                    K_one_over_n[i, j] += - kappa_mn * np.sqrt(p1/2) * braket(W[i_p_minus], W[j], rdrs, F=1/n)
                if p1+1 < param.p: # p+1 모드가 존재하지 않을 가능성 차단:
                    i_p_plus = i+1
                    K_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * braket(W[i_p_plus], W[j], rdrs, F=n)
                    K_one_over_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * braket(W[i_p_plus], W[j], rdrs, F=1/n)

                # k_parallel_abs_n_sqrtT 
                absK_n_sqrtT[i, j] = param.eps * np.sum(rdrs_Wi_Wj*k_abs_mn*n*sqrtT)

                # omega_star
                Omega_star_n[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*T*dndr)
                Omega_star_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*dndr)
                Omega_star_eta_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*n*grad_ln_T)

    invGamma_1 = I + b/2

    return {
        "K": K,
        "K_n": K_n,
        "K_one_over_n": K_one_over_n,

        "absK_n_sqrtT": absK_n_sqrtT,

        "invGamma_1": invGamma_1,
        
        "Omega_star_n": Omega_star_n,
        "Omega_star_n_over_T": Omega_star_n_over_T,
        "Omega_star_eta_n_over_T": Omega_star_eta_n_over_T
    }

# def build_Gamma_operator(param, profiles, indices,):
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
    # ---------------------------- 필요한 변수 불러오기 ----------------------------
    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices["mode_table"]
    index_of_mode = indices["index_of_mode"]
    n_block_slices = indices["n_block_slices"]
    nm_block_slices = indices["nm_block_slices"]
    N_k = indices["N_k"]
    rdrs = basis["rdrs"]
    drs = basis["drs"]

    # 기저함수 가져오기
    W = basis["W"]
    dWdr = basis["dWdr"]

    # 프로파일 가져오기
    rs = profiles["rs"]
    thetas = profiles["thetas"]
    q_profile = profiles["q_profile"]
    n = profiles["n_hat"]
    T = profiles["Ti_hat"]
    sqrtT = np.sqrt(T)

    # ---------------------------- 연산자 초기화 --------------------------------
    Omega_d = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_n = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_one_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)

    absOmega_d = np.zeros((N_k, N_k), dtype=np.complex128)
    absOmega_d_n = np.zeros((N_k, N_k), dtype=np.complex128)

    G_n = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n_sqrtT = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n_sqrtT_sgn = np.zeros((N_k, N_k), dtype=np.complex128)

    G_coef = -1j * 0.5 * param.eps**2
    Omega_d_coef = 1j * 0.5 * param.rho_star * param.eps
    absOmega_d_coef = param.rho_star * param.eps

    # ---------------------------- 연산자 계산 --------------------------------
    for n, block in n_block_slices.items():
        # plus_block = nm_block_slices.get((n, m + 1))
        # minus_block = nm_block_slices.get((n, m - 1))
        print(f"block = {block}, block.start = ")

        block_enumerate = enumerate(range(block.start, block.stop))
        for i_local, i in block_enumerate:
            _, m1, p1 = mode_table[i]
            for j_local, j in block_enumerate:
                _, m2, p2 = mode_table[j]
                sgn_k_parallel = np.sign(m2/q_profile - n)

                if m1 == m2 + 1:
                    Wi_Wj_drs = drs * W[i] * W[j]
                    Wi_dWj_rdrs = rdrs * W[i] * dWdr[j]

                    Omega_d[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T)
                        - np.sum(Wi_dWj_rdrs * T)
                    )
                    Omega_d_n[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T * n)
                        - np.sum(Wi_dWj_rdrs * T * n)
                    )
                    Omega_d_one_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * 1)
                        - np.sum(Wi_dWj_rdrs * 1)
                    )
                    Omega_d_n_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * n)
                        - np.sum(Wi_dWj_rdrs * n)
                    )

                    G_n[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n*rs/q_profile)
                    G_n_sqrtT[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n*sqrtT*rs/q_profile)
                    G_n_sqrtT_sgn[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n*sqrtT*rs/q_profile*sgn_k_parallel)
                elif m1 == m2 - 1:
                    Wi_Wj_drs = drs * W[i] * W[j]
                    Wi_dWj_rdrs = rdrs * W[i] * dWdr[j]

                    Omega_d[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T)
                        + np.sum(Wi_dWj_rdrs * T)
                    )
                    Omega_d_n[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T * n)
                        + np.sum(Wi_dWj_rdrs * T * n)
                    )
                    Omega_d_one_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * 1)
                        + np.sum(Wi_dWj_rdrs * 1)
                    )
                    Omega_d_n_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * n)
                        + np.sum(Wi_dWj_rdrs * n)
                    )

                    G_n[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n*rs/q_profile)
                    G_n_sqrtT[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n*sqrtT*rs/q_profile)
                    G_n_sqrtT_sgn[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n*sqrtT*rs/q_profile*sgn_k_parallel)

                # absOmega_d
                l = m1 - m2
                if l % 2 == 0: # l이 짝수일 때
                    sgnWj = np.sign(W[j])
                    W_mesh, theta_mesh = np.meshgrid(W[j], thetas, indexing="ij")
                    dWdr_mesh, _ = np.meshgrid(dWdr[j], thetas, indexing="ij")
                    rs_mesh, _ = np.meshgrid(rs, thetas, indexing="ij")
                    H = np.abs( m2/rs_mesh * W_mesh * np.cos(theta_mesh) - 1j * dWdr_mesh * np.sin(theta_mesh) )
                    H_FFT = np.fft.rfft(H) # FFT of H for theta
                    H_FFT_l = H_FFT[:, l//2] # select the l-th Fourier component
                    print(f"i = {i}, j = {j}, l = {l}, H_FFT.shape = {H_FFT.shape}, W[i].shape = {W[i].shape}, sgnWj.shape = {sgnWj.shape}")
                    absOmega_d[i, j] = absOmega_d_coef * np.sum(rdrs * W[i] * H_FFT_l * sgnWj)
                    absOmega_d_n[i, j] = absOmega_d_coef * np.sum(rdrs * W[i] * H_FFT_l * sgnWj * n)
                elif l % 2 == 1: # l이 홀수일 때
                    absOmega_d[i, j] = 0
                    absOmega_d_n[i, j] = 0
                else:
                    raise ValueError("Unexpected case in absOmega_d calculation. l must be an integer.")

    return {
        "Omega_d": Omega_d,
        "Omega_d_n": Omega_d_n,
        "Omega_d_one_over_T": Omega_d_one_over_T,
        "Omega_d_n_over_T": Omega_d_n_over_T,

        "absOmega_d": absOmega_d,
        "absOmega_d_n": absOmega_d_n,

        "G_n": G_n,
        "G_n_sqrtT": G_n_sqrtT,
        "G_n_sqrtT_sgn": G_n_sqrtT_sgn
    }

# def build_M_operators(indices, param, profiles, basis):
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
    p_operators = build_p_operators(param, profiles, indices, basis)

    m_operators = build_m_operators(param, profiles, indices, basis)

    return {
        **p_operators,
        **m_operators,
    }

