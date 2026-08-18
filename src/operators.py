import numpy as np
from numpy.typing import NDArray
import logging
from dataclasses import dataclass

from .parameters import Parameters
from .indices import Indices
from .basis import Basis

logger = logging.getLogger(__name__)

@dataclass(slots=True, frozen=True)
class Operators():
    K: NDArray
    K_n: NDArray
    K_one_over_n: NDArray
    absK_n_sqrtT: NDArray
    L: NDArray
    L2: NDArray
    invGamma_0: NDArray
    invGamma_1: NDArray
    Poisson_matrix: NDArray
    Omega_star_n: NDArray
    Omega_star_n_over_T: NDArray
    Omega_star_eta_n: NDArray
    Omega_star_eta_n_over_T: NDArray
    I: NDArray
    Omega_d: NDArray
    Omega_d_n: NDArray
    Omega_d_one_over_T: NDArray
    Omega_d_n_over_T: NDArray
    absOmega_d: NDArray
    absOmega_d_n: NDArray
    G: NDArray
    G_n: NDArray
    G_n_sqrtT: NDArray
    G_n_sqrtT_sgn: NDArray
    M_T: NDArray
    M_one_over_n: NDArray
    M_T_over_n: NDArray
    total_fixed_operator: NDArray

def braket(W_i: NDArray, W_j=1.0, weight=1.0, F=1.0) -> np.float64:
    """
    <W_i | F | W_j> = integral_0^1 rho drho  W_i^* F W_j
    """
    return np.sum(weight * W_i * F * W_j)

def build_p_operators(
        param: Parameters, profiles, indices: Indices, basis: Basis
        ) -> dict[str, NDArray]:
    """
    K, omega_d 연산자는 같은 m,n 일 때만 값이 있다. 따라서 연산자들의 값을 0으로 초기화하고, (n, m) 블록 별로 for 문을 돌려 연산자들을 계산한다.
    """

    logger.info("Building p operators...")

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices.mode_table
    index_of_mode = indices.index_of_mode
    nm_block_slices = indices.nm_block_slices
    N_k = indices.N_k

    # 기저함수 가져오기
    W = basis.W
    rdrs = basis.rdrs
    drs = basis.drs
    
    # 프로파일 가져오기
    rs = profiles.rs
    q_profile = profiles.q_profile
    n_hat = profiles.n_hat
    dndr = profiles.dndr
    dTdr = profiles.dTidr
    grad_ln_n = profiles.grad_ln_n
    grad_ln_T = profiles.grad_ln_Ti
    T = profiles.Ti_hat
    sqrtT = np.sqrt(T)
    n_profile = profiles.n_hat
    tau = param.tau

    # --------------------------- 연산자 초기화 -------------------------------
    K = np.zeros((N_k, N_k))
    K_n = np.zeros((N_k, N_k))
    K_one_over_n = np.zeros((N_k, N_k))
    absK_n_sqrtT = np.zeros((N_k, N_k))
    L = np.zeros((N_k, N_k))
    b = np.zeros((N_k, N_k))
    invGamma_0 = np.zeros((N_k, N_k))
    invGamma_1 = np.zeros((N_k, N_k))
    I = np.eye(N_k)
    Omega_star_n = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_eta_n = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_star_eta_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    M_T = np.zeros((N_k, N_k))
    M_one_over_n = np.zeros((N_k, N_k))
    M_T_over_n = np.zeros((N_k, N_k))

    for (n, m), block in nm_block_slices.items():
        info = indices.surface_info[(n, m)]
        rho_mn = info.rho
        q_mn = info.q
        dqdr_mn = info.dqdr
        w_mn = info.width

        kappa_mn = param.eps * m * w_mn / q_mn**2 * dqdr_mn
        L_coef = param.rho_star**2 / w_mn**2
        T_mn = T[info.rho_index]
        n_mn = n_profile[info.rho_index]
        Omega_star_coef = 1j*m*param.rho_star
        k_abs_mn = np.abs( m/q_profile - n)

        # (n, m) 블록 안 모든 p 모드들을 순회한다.
        for i in range(block.start, block.stop):
            n1, m1, p1 = mode_table[i]
            for j in range(block.start, block.stop):
                n2, m2, p2 = mode_table[j]
                rdrs_Wi_Wj = rdrs * W[i] * W[j]
                drs_Wi_Wj = drs * W[i] * W[j]

                # K_parallel
                if p1 - 1 == p2:
                    K[i, j] += - kappa_mn * np.sqrt(p1/2)
                elif p1 + 1 == p2:
                    K[i, j] += - kappa_mn * np.sqrt((p1+1)/2)

                # L
                if p1-2 == p2:
                    L[i, j] += L_coef * np.sqrt(p1*(p1-1))/2
                elif p1 == p2:
                    L[i, j] += - L_coef * ( m1**2 * w_mn**2 / rho_mn**2 + p1 + 0.5 )
                elif p1+2 == p2:
                    L[i, j] += L_coef * np.sqrt( (p1+1)*(p1+2) )/2
                b[i, j] += - T_mn * L[i, j]

                # k_parallel_n, k_parallel_one_over_n
                if p1-1 >= 0: # p-1 모드가 존재하지 않을 가능성 차단
                    i_p_minus = i-1
                    K_n[i, j] += - kappa_mn * np.sqrt(p1/2) * braket(W[i_p_minus], W[j], rdrs, F=n_hat)
                    K_one_over_n[i, j] += - kappa_mn * np.sqrt(p1/2) * braket(W[i_p_minus], W[j], rdrs, F=1/n_hat)
                if p1+1 < param.p: # p+1 모드가 존재하지 않을 가능성 차단:
                    i_p_plus = i+1
                    K_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * braket(W[i_p_plus], W[j], rdrs, F=n_hat)
                    K_one_over_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * braket(W[i_p_plus], W[j], rdrs, F=1/n_hat)

                # k_parallel_abs_n_sqrtT 
                absK_n_sqrtT[i, j] = param.eps * np.sum(rdrs_Wi_Wj*k_abs_mn*n_hat*sqrtT)

                # omega_star
                Omega_star_n[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*T*dndr)
                Omega_star_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*dndr)
                Omega_star_eta_n[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*n_hat*dTdr)
                Omega_star_eta_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*n_hat*grad_ln_T)

                # M
                # if p1 == p2: # 국소 근사일 경우
                #     M_T[i] = T_mn
                #     M_T_over_n[i] = T_mn/n_mn
                #     M_one_over_n[i] = 1/n_mn
                
                # 국소 근사 없이 직접 적분할 경우
                M_T[i, j] = np.sum(rdrs_Wi_Wj * T)
                M_T_over_n[i, j] = np.sum(rdrs_Wi_Wj * T / n_hat)
                M_one_over_n[i, j] = np.sum(rdrs_Wi_Wj / n_hat)

    L2 = L @ L
    invGamma_0 = I + b
    invGamma_1 = I + b/2
    Poisson_matrix = tau*I + (tau + 1)*b

    logger.info("p operators built successfully.")

    return {
        "K": K,
        "K_n": K_n,
        "K_one_over_n": K_one_over_n,

        "absK_n_sqrtT": absK_n_sqrtT,

        "L": L,
        "L2": L2,
        "invGamma_0": invGamma_0,
        "invGamma_1": invGamma_1,
        "Poisson_matrix": Poisson_matrix,

        "Omega_star_n": Omega_star_n,
        "Omega_star_n_over_T": Omega_star_n_over_T,
        "Omega_star_eta_n": Omega_star_eta_n,
        "Omega_star_eta_n_over_T": Omega_star_eta_n_over_T,

        "M_T": M_T,
        "M_one_over_n": M_one_over_n,
        "M_T_over_n": M_T_over_n,
        
        "I": I
    }

def build_m_operators(
        param: Parameters, profiles, indices: Indices, basis: Basis
    ) -> dict[str, NDArray]:
    """
    Omega_d, G 연산자는 delta n만 가지고, m 모드를 섞는다.

    delta n delta m과 다르게 정직하게 이중 for문을 돌려야 한다.
    따라서, n 블록 별로 for 문을 돌려 루프를 최소화한다.

    """
    logger.info("Building m operators...")

    # ---------------------------- 필요한 변수 불러오기 ----------------------------
    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices.mode_table
    index_of_mode = indices.index_of_mode
    n_block_slices = indices.n_block_slices
    nm_block_slices = indices.nm_block_slices
    N_k = indices.N_k
    rdrs = basis.rdrs
    drs = basis.drs

    # 기저함수 가져오기
    W = basis.W
    dWdr = basis.dWdr

    # 프로파일 가져오기
    rs = profiles.rs
    thetas = profiles.thetas
    q_profile = profiles.q_profile
    n_hat = profiles.n_hat
    T = profiles.Ti_hat
    sqrtT = np.sqrt(T)

    # ---------------------------- 연산자 초기화 --------------------------------
    Omega_d = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_n = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_one_over_T = np.zeros((N_k, N_k), dtype=np.complex128)
    Omega_d_n_over_T = np.zeros((N_k, N_k), dtype=np.complex128)

    absOmega_d = np.zeros((N_k, N_k), dtype=np.complex128)
    absOmega_d_n = np.zeros((N_k, N_k), dtype=np.complex128)

    G = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n_sqrtT = np.zeros((N_k, N_k), dtype=np.complex128)
    G_n_sqrtT_sgn = np.zeros((N_k, N_k), dtype=np.complex128)

    G_coef = -1j * 0.5 * param.eps**2
    Omega_d_coef = 1j * 0.5 * param.rho_star * param.eps
    absOmega_d_coef = param.rho_star * param.eps

    sin_theta = np.sin(thetas)
    cos_theta = np.cos(thetas)

    # ---------------------------- 연산자 계산 --------------------------------
    for n, block in n_block_slices.items():
        # H_hat은 j에 따라 변하므로, j 루프 안에서 계산한다.
        for j in range(block.start, block.stop):
            _, m2, p2 = mode_table[j]

            a = m2 / rs * W[j]
            b = dWdr[j]

            logger.debug(f"Computing H for mode {j}")
            H = np.sqrt(
                (a[:, None] * cos_theta[None, :])**2
                + (b[:, None] * sin_theta[None, :])**2
            )
            logger.debug(f"compute FFT for n={n}, m2={m2}, p2={p2} ...")
            H_hat = np.fft.fft(H, axis=1) / param.theta_num
            logger.debug(f"FFT computed for n={n}, m2={m2}, p2={p2}")

            for i in range(block.start, block.stop):
                _, m1, p1 = mode_table[i]
                sgn_k_parallel = np.sign(m2/q_profile - n)

                if m1 == m2 + 1:
                    Wi_Wj_drs = drs * W[i] * W[j]
                    Wi_dWj_rdrs = rdrs * W[i] * dWdr[j]

                    Omega_d[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T)
                        - np.sum(Wi_dWj_rdrs * T)
                    )
                    Omega_d_n[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T * n_hat)
                        - np.sum(Wi_dWj_rdrs * T * n_hat)
                    )
                    Omega_d_one_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * 1)
                        - np.sum(Wi_dWj_rdrs * 1)
                    )
                    Omega_d_n_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * n_hat)
                        - np.sum(Wi_dWj_rdrs * n_hat)
                    )

                    G[i, j] += G_coef * braket(W[i], W[j], rdrs, F=rs/q_profile)
                    G_n[i, j] += G_coef * braket(W[i], W[j], rdrs, F=n_hat*rs/q_profile)
                    G_n_sqrtT[i, j] += G_coef * braket(W[i], W[j], rdrs, F=n_hat*sqrtT*rs/q_profile)
                    G_n_sqrtT_sgn[i, j] += G_coef * braket(W[i], W[j], rdrs, F=n_hat*sqrtT*rs/q_profile*sgn_k_parallel)
                elif m1 == m2 - 1:
                    Wi_Wj_drs = drs * W[i] * W[j]
                    Wi_dWj_rdrs = rdrs * W[i] * dWdr[j]

                    Omega_d[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T)
                        + np.sum(Wi_dWj_rdrs * T)
                    )
                    Omega_d_n[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * T * n_hat)
                        + np.sum(Wi_dWj_rdrs * T * n_hat)
                    )
                    Omega_d_one_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * 1)
                        + np.sum(Wi_dWj_rdrs * 1)
                    )
                    Omega_d_n_over_T[i, j] += Omega_d_coef * (
                        m2 * np.sum(Wi_Wj_drs * n_hat)
                        + np.sum(Wi_dWj_rdrs * n_hat)
                    )

                    G[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=rs/q_profile)
                    G_n[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n_hat*rs/q_profile)
                    G_n_sqrtT[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n_hat*sqrtT*rs/q_profile)
                    G_n_sqrtT_sgn[i, j] += - G_coef * braket(W[i], W[j], rdrs, F=n_hat*sqrtT*rs/q_profile*sgn_k_parallel)

                # absOmega_d
                l = m1 - m2
                if l % 2 == 0: # l이 짝수일 때
                    sgnWj = np.sign(W[j])
                    H_hat_l = H_hat[:, l % param.theta_num]
                    absOmega_d[i, j] = absOmega_d_coef * np.sum(rdrs * W[i] * T * H_hat_l * sgnWj)
                    absOmega_d_n[i, j] = absOmega_d_coef * np.sum(rdrs * W[i] * T * H_hat_l * sgnWj * n_hat)

    logger.info("m operators built successfully.")
    return {
        "Omega_d": Omega_d,
        "Omega_d_n": Omega_d_n,
        "Omega_d_one_over_T": Omega_d_one_over_T,
        "Omega_d_n_over_T": Omega_d_n_over_T,

        "absOmega_d": absOmega_d,
        "absOmega_d_n": absOmega_d_n,

        "G": G,
        "G_n": G_n,
        "G_n_sqrtT": G_n_sqrtT,
        "G_n_sqrtT_sgn": G_n_sqrtT_sgn
    }

def build_fixed_total_operator(param, profiles, indices, basis, operators):
    """
    단순히 행렬로 나타나는 연산자들과 그렇지 않은 연산자들로 나뉜다.

    Gamma 연산자들은 역행렬만 주어지므로 따로 처리해야 한다.
    일단은 단순 행렬 연산자 항들만 만들자.
    """

    # 연산자 행렬 불러오기
    K_n = operators["K_n"]
    K_one_over_n = operators["K_one_over_n"]
    absK_n_sqrtT = operators["absK_n_sqrtT"]

    L = operators["L"]
    L2 = operators["L2"]

    Omega_d = operators["Omega_d"]
    Omega_d_n = operators["Omega_d_n"]
    Omega_d_one_over_T = operators["Omega_d_one_over_T"]

    absOmega_d = operators["absOmega_d"]
    absOmega_d_n = operators["absOmega_d_n"]

    G_n = operators["G_n"]
    G_n_sqrtT_sgn = operators["G_n_sqrtT_sgn"]

    M_one_over_n = operators["M_one_over_n"]
    M_T_over_n = operators["M_T_over_n"]

    # damping operator
    D_c = param.damping_c * ( param.mu1 * L - param.mu2 * L2 )

    # ------------------------------------------------
    # n
    A12 = -1j * K_n + G_n
    A13 = -2 * Omega_d_one_over_T

    # V
    A22 = - (4 + 2 * param.b_5) * Omega_d - 2 * param.a_5 * absOmega_d
    A23 = -1j * K_one_over_n

    # P
    A31 = ( 4/3*np.sqrt(2/np.pi) * (absK_n_sqrtT + 1j* G_n_sqrtT_sgn) + (10/3 + 2*param.b_iso) * Omega_d_n + 2*param.a_iso*absOmega_d_n ) @ M_T_over_n
    A33 = - ( 4/3*np.sqrt(2/np.pi) * (absK_n_sqrtT + 1j* G_n_sqrtT_sgn) + (10/3 + 2*param.b_iso) * Omega_d_n + 2*param.a_iso*absOmega_d_n ) @ M_one_over_n

    A00 = np.zeros_like(A12)

    total_fixed_operator = np.block([
        [A00, A12, A13],
        [A00, A22, A23],
        [A31, A00, A33]
    ])

    damping_operator = np.block([
        [D_c, A00, A00],
        [A00, D_c, A00],
        [A00, A00, D_c],
    ])
    
    return total_fixed_operator + damping_operator

def build_operators(
        param: Parameters, profiles, indices: Indices, basis: Basis
        ) -> Operators:
    logger.info("Building operators...")
    p_operators = build_p_operators(param, profiles, indices, basis)

    m_operators = build_m_operators(param, profiles, indices, basis)

    operators = {**p_operators, **m_operators}

    if logger.isEnabledFor(logging.DEBUG):
        for op_name, op_matrix in operators.items():
            print(f"Operator {op_name} : {type(op_matrix)}, shape {op_matrix.shape}")

    logger.info("Operators built successfully.")

    total_fixed_operator = build_fixed_total_operator(param, profiles, indices, basis, operators)

    logger.info("Fixed total operator built successfully")

    operators = {**operators, "total_fixed_operator": total_fixed_operator}
    return Operators(**operators)

