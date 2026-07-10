import numpy as np
import scipy.special as sp

# 기저함수 벡터 만들기

def build_basis(param, profiles, indices):
    # initialize matrices
    W = np.empty((indices.N_k, param.r_num), dtype=float) # W[k, r] = Wk(r)
    dWdr = np.empty_like(W) # dWdr[k, r] = dWk/dr(r)

    # 베셀 함수의 기저 경우.
    if param.basis=="bessel": 
        # 베셀 함수 영점 alpha[m, p] 계산
        # alpha[m, p] = p+1번째 영점 of J_m
        alpha = np.empty((param.m+1, param.p)) # j_m (alpha[m, p]) = 0
        for m in range(param.m+1):
            alpha[m] = sp.jn_zeros(m, param.p)

        # Wk(r)와 그 도함수들을 미리 계산한다.

        # Wk는 k 값에 따라 달라짐. 이를 미리 다 계산해줌.
        # W = [Wk(k1), Wk(k2), ..., Wk(kK)], shape (K, r_num)
        # Wk(r) = sqrt(2) / J_{m+1}(alpha[m, p]) * J_m(alpha[m, p] * r)

        for i, (n, m, p) in enumerate(ks):
            Wk = np.sqrt(2) / sp.jv(m+1, alpha[m, p]) * sp.jv(m, alpha[m, p] * rs)
            dWdrk = np.sqrt(2) / sp.jv(m+1, alpha[m, p]) * sp.jvp(m, alpha[m, p] * rs) * alpha[m, p]

            W[i] = Wk
            dWdr[i] = dWdrk

            # 대각 행렬들 만들기
            rho_mn_index = mode_radius_indexes[i] # mode의 반지름에 가장 가까운 r의 인덱스

            L[i, i] = - rho_s**2 * alpha[m, p]**2
            J0[i, i] = 1/(1-0.5*L[i, i])
            Dc[i, i] = param.damping_c * (param.mu1 * L[i, i] - param.mu2 * L[i, i]**2)
            M[i, i] = n_hat[rho_mn_index] / Te_hat[rho_mn_index] - n_hat[rho_mn_index] * L[i, i]
            invM[i, i] = 1.0 / M[i, i] if M[i, i] != 0 else 0.0

        print(f"W, dWdr, d2Wdr2 computed. Shapes: {W.shape}")
        print(f"L, M, invM, J0, Dc matrices computed. Shapes: {L.shape}")


    # 에르미트 함수 기저의 경우
    elif param.basis=="hermite":
        #######################################################
        # Wnmp(rho) = 1/sqrt(2 rho w_mn) 1/v_p * H_p(x) * exp(-x^2/2)
        # x = (rho - rho_mn) / w_mn
        # w_mn = 5 rho_s
        # v_p = 2^(p/2) Gamma(p+1)^1/2 pi^1/4

        # 모드별 w_mn 계산
        base_w_mn = param.w_mn 
        p = param.p

        w_modes = np.empty(len(ks), dtype=float)

        for i, (n, m, _) in enumerate(ks):
            r0 = rs[mode_radius_indexes[i]] # mode의 반지름에 가장 가까운 r 값

            w = base_w_mn

            # Same logic as original MATLAB eigensolver_init.m
            if r0 < (5.0 / 7.0) * p * w:
                w = (7.0 / 5.0) * r0 / p

            elif (1.0 - r0) < (4.0 / 7.0) * p * w:
                w = (7.0 / 4.0) * (1.0 - r0) / p

            w_modes[i] = w

        # W 계산
        for i, (n, m, p) in enumerate(ks):
            w_mn = w_modes[i]
            x = (rs - rs[mode_radius_indexes[i]])/w_mn
            v_p = 2**(p/2) * np.sqrt(sp.gamma(p+1)) * np.pi**0.25
            Wk = 1.0/(np.sqrt(2 * rs * w_mn) * v_p) * sp.eval_hermite(p, x) * np.exp(-0.5 * x*x)
            W[i] = Wk

        # dWdr 계산
        for i, (n, m, p) in enumerate(ks):
            w_mn = w_modes[i]
            p_minus_i = p_minus[i]
            p_plus_i = p_plus[i]
            p_2minus_i = p_2minus[i]
            p_2plus_i = p_2plus[i]

            Wk_p_minus = W[p_minus_i] if p_minus_i != -1 else 0
            Wk_p_plus = W[p_plus_i] if p_plus_i != -1 else 0
            Wk_p_2minus = W[p_2minus_i] if p_2minus_i != -1 else 0
            Wk_p_2plus = W[p_2plus_i] if p_2plus_i != -1 else 0

            dWdrk = 1/w_mn * ( np.sqrt(p/2) * Wk_p_minus - w_mn/(2*rs) * W[i] - np.sqrt((p+1)*0.5) * Wk_p_plus )
            dWdr[i] = dWdrk

        # normalize W, dWdr
        for i in range(len(ks)):
            norm = np.sum(W[i] * W[i] * rdr)
            W[i] /= np.sqrt(norm)
            dWdr[i] /= np.sqrt(norm)

    W = np.ascontiguousarray(W)
    dWdr = np.ascontiguousarray(dWdr)