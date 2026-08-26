import numpy as np
from numpy.typing import NDArray
import logging
from dataclasses import dataclass
from scipy import sparse
from scipy.sparse import csr_matrix, spmatrix
from scipy.integrate import quad

from .parameters import Parameters
from .indices import Indices
from .basis import Basis

logger = logging.getLogger(__name__)

@dataclass(slots=True, frozen=True)
class Operators():
    K: csr_matrix
    K_n: csr_matrix
    K_one_over_n: csr_matrix
    absK_n_sqrtT: csr_matrix

    L: csr_matrix
    L2: csr_matrix
    invGamma_0: csr_matrix
    invGamma_1: csr_matrix
    Poisson_matrix: csr_matrix

    Omega_star_n: csr_matrix
    Omega_star_n_over_T: csr_matrix
    Omega_star_eta_n: csr_matrix
    Omega_star_eta_n_over_T: csr_matrix

    I: csr_matrix

    Omega_d: csr_matrix
    Omega_d_n: csr_matrix
    Omega_d_one_over_T: csr_matrix
    Omega_d_n_over_T: csr_matrix

    absOmega_d: csr_matrix
    absOmega_d_n: csr_matrix

    G: csr_matrix
    G_n: csr_matrix
    G_n_sqrtT: csr_matrix
    G_n_sqrtT_sgn: csr_matrix

    M_T: csr_matrix
    M_one_over_n: csr_matrix
    M_T_over_n: csr_matrix

    total_fixed_operator: spmatrix

    n_from_Phi_1: csr_matrix
    n_from_Phi_2: csr_matrix
    V_from_Phi_1: csr_matrix
    V_from_Phi_2: csr_matrix
    P_from_Phi_1: csr_matrix
    P_from_Phi_2: csr_matrix
    P_from_Phi_3: csr_matrix



def braket(W_i: NDArray, W_j=1.0, weight=1.0, F=1.0) -> np.float64:
    """
    <W_i | F | W_j> = integral_0^1 rho drho  W_i^* F W_j
    """
    return np.sum(weight * W_i * F * W_j)

# def trapezoid

# def build_one_mn_block_operators(block_idx: tuple, block_slice: slice, param, profiles, indices, basis):
#     logger.info("Building p operators...")

#     n, m = block_idx
#     block_size = block_slice.stop - block_slice.start
    
#     # 필요한 인덱스 변수들을 가져온다.
#     mode_table = indices.mode_table

#     # 기저함수 가져오기
#     W = basis.W
#     rdrs = basis.rdrs
#     drs = basis.drs
    
#     # 프로파일 가져오기
#     rs = profiles.rs
#     q_profile = profiles.q_profile
#     n_hat = profiles.n_hat
#     dndr = profiles.dndr
#     dTdr = profiles.dTidr
#     grad_ln_T = profiles.grad_ln_Ti
#     T = profiles.Ti_hat
#     sqrtT = np.sqrt(T)
#     n_profile = profiles.n_hat
#     tau = param.tau

#     # --------------------------- 연산자 초기화 -------------------------------
#     K = np.zeros((block_size, block_size))
#     K_n = np.zeros((block_size, block_size))
#     K_one_over_n = np.zeros((block_size, block_size))
#     absK_n_sqrtT = np.zeros((block_size, block_size))
#     L = np.zeros((block_size, block_size))
#     b = np.zeros((block_size, block_size))
#     invGamma_0 = np.zeros((block_size, block_size))
#     invGamma_1 = np.zeros((block_size, block_size))
#     I = np.eye(block_size)
#     Omega_star_n = np.zeros((block_size, block_size), dtype=np.complex128)
#     Omega_star_n_over_T = np.zeros((block_size, block_size), dtype=np.complex128)
#     Omega_star_eta_n = np.zeros((block_size, block_size), dtype=np.complex128)
#     Omega_star_eta_n_over_T = np.zeros((block_size, block_size), dtype=np.complex128)
#     M_T = np.zeros((block_size, block_size))
#     M_one_over_n = np.zeros((block_size, block_size))
#     M_T_over_n = np.zeros((block_size, block_size))

#     # --------------------------- nm mode의 값 불러오기 ------------------------
#     info = indices.surface_info[block_idx]
#     rho_mn = info.rho
#     q_mn = info.q
#     dqdr_mn = info.dqdr
#     w_mn = info.width

#     kappa_mn = param.eps * m * w_mn / q_mn**2 * dqdr_mn
#     L_coef = param.rho_star**2 / w_mn**2
#     T_mn = T[info.rho_index]
#     n_mn = n_profile[info.rho_index]
#     Omega_star_coef = 1j*m*param.rho_star
#     k_abs_mn = np.abs( m/q_profile - n)

#     # (n, m) 블록 안 모든 p 모드들을 순회한다.
#     for i in range(block_slice.start, block_slice.stop):
#         _, _, p1 = mode_table[i]
#         for j in range(block_slice.start, block_slice.stop):
#             _, _, p2 = mode_table[j]
#             rdrs_Wi_Wj = rdrs * W[i] * W[j]
#             drs_Wi_Wj = drs * W[i] * W[j]

#             # K_parallel
#             if p1 - 1 == p2:
#                 K[i, j] += - kappa_mn * np.sqrt(p1/2)
#             elif p1 + 1 == p2:
#                 K[i, j] += - kappa_mn * np.sqrt((p1+1)/2)

#             # L
#             if p1-2 == p2:
#                 L[i, j] += L_coef * np.sqrt(p1*(p1-1))/2
#             elif p1 == p2:
#                 L[i, j] += - L_coef * ( m**2 * w_mn**2 / rho_mn**2 + p1 + 0.5 )
#             elif p1+2 == p2:
#                 L[i, j] += L_coef * np.sqrt( (p1+1)*(p1+2) )/2
#             b[i, j] += - T_mn * L[i, j]

#             # k_parallel_n, k_parallel_one_over_n
#             if p1-1 >= 0: # p-1 모드가 존재하지 않을 가능성 차단
#                 i_p_minus = i-1
#                 K_n[i, j] += - kappa_mn * np.sqrt(p1/2) * braket(W[i_p_minus], W[j], rdrs, F=n_hat)
#                 K_one_over_n[i, j] += - kappa_mn * np.sqrt(p1/2) * braket(W[i_p_minus], W[j], rdrs, F=1/n_hat)
#             if p1+1 < param.p: # p+1 모드가 존재하지 않을 가능성 차단:
#                 i_p_plus = i+1
#                 K_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * braket(W[i_p_plus], W[j], rdrs, F=n_hat)
#                 K_one_over_n[i, j] += - kappa_mn * np.sqrt((p1+1)/2) * braket(W[i_p_plus], W[j], rdrs, F=1/n_hat)

#             # k_parallel_abs_n_sqrtT 
#             absK_n_sqrtT[i, j] = param.eps * np.sum(rdrs_Wi_Wj*k_abs_mn*n_hat*sqrtT)

#             # omega_star
#             Omega_star_n[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*T*dndr)
#             Omega_star_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*dndr)
#             Omega_star_eta_n[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*n_hat*dTdr)
#             Omega_star_eta_n_over_T[i, j] = Omega_star_coef * np.sum(drs_Wi_Wj*n_hat*grad_ln_T)

#             # M 연산자. 국소 근사 없이 직접 적분
#             M_T[i, j] = np.sum(rdrs_Wi_Wj * T)
#             M_T_over_n[i, j] = np.sum(rdrs_Wi_Wj * T / n_hat)
#             M_one_over_n[i, j] = np.sum(rdrs_Wi_Wj / n_hat)
    
#     L2 = L @ L
#     invGamma_0 = I + b
#     invGamma_1 = I + b/2
#     Poisson_matrix = tau*I + (tau + 1)*b
    
#     return one_mn_block_operators

# def build_mn_block_operators(indices):
#     nm_block_slices = indices.nm_block_slices

#     blocks = []
#     for (n, m), mode_slice in nm_block_slices.items():
#         block = build_one_mn_block_operators(...)
#         blocks.append(block)

#     mn_block_operators = {
#         "K": sparse.block_diag(blocks, format="csr")
#     }

#     return mn_block_operators

def build_p_operators(
        param: Parameters, profiles, indices: Indices, basis: Basis
        ) -> dict[str, NDArray]:
    """
    K, omega_d 연산자는 같은 m,n 일 때만 값이 있다. 따라서 연산자들의 값을 0으로 초기화하고, (n, m) 블록 별로 for 문을 돌려 연산자들을 계산한다.
    """

    logger.info("Building p operators...")

    # 필요한 인덱스 변수들을 가져온다.
    mode_table = indices.mode_table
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
    shape = (N_k, N_k)
    K = np.zeros(shape)
    K_n = np.zeros(shape)
    K_one_over_n = np.zeros(shape)
    absK_n_sqrtT = np.zeros(shape)
    L = np.zeros(shape)
    b = np.zeros(shape)
    # invGamma_0 = np.zeros(shape) # 초기화 불필요
    # invGamma_1 = np.zeros(shape) # 초기화 불필요
    I = np.eye(N_k)
    Omega_star_n = np.zeros(shape, dtype=np.complex128)
    Omega_star_n_over_T = np.zeros(shape, dtype=np.complex128)
    Omega_star_eta_n = np.zeros(shape, dtype=np.complex128)
    Omega_star_eta_n_over_T = np.zeros(shape, dtype=np.complex128)
    M_T = np.zeros(shape)
    M_one_over_n = np.zeros(shape)
    M_T_over_n = np.zeros(shape)

    for (n, m), block in nm_block_slices.items():
        info = indices.surface_info[(n, m)]
        rho_mn = info.rho
        q_mn = info.q
        dqdr_mn = info.dqdr
        w_mn = info.width

        kappa_mn = param.eps * m * w_mn / q_mn**2 * dqdr_mn # K 연산자 계수, K 국소 근사 시에만 사용
        L_coef = param.rho_star**2 / w_mn**2 # Laplacian 연산자 계수
        T_mn = T[info.rho_index] # mn 모드의 반지름에서의 온도
        n_mn = n_profile[info.rho_index] # mn 모드의 반지름에서의 밀도
        Omega_star_coef = 1j*m*param.rho_star # Omega_star 연산자 계수
        k_abs_mn = np.abs( m/q_profile - n) # k_parallel 절댓값

        # radial grid 증강
        # 매끄럽지 않은 점을 알아내서, rs에 추가하기. 추가된 rs를 기준으로 필드량 새로 계산
        m - n*q = 0
        m = n(q0 + q1 r**2)
        m/n - q0 = q1 r**2
        r = +-sqrt(A-B) -> 불연속은 단 하나뿐!
        augmented_rs = 어쩌구
        rdrs_Wi_Wj*k_abs_mn*n_hat*sqrtT + 점 하나.


        # (n, m) 블록 안 모든 p 모드들을 순회한다.
        for i in range(block.start, block.stop):
            _, _, p1 = mode_table[i]
            for j in range(block.start, block.stop):
                _, _, p2 = mode_table[j]
                rdrs_Wi_Wj = rdrs * W[i] * W[j]
                drs_Wi_Wj = drs * W[i] * W[j]

                # K_parallel
                K[i, j] = param.eps * np.sum(rdrs_Wi_Wj * (m/q_profile - n))

                # L
                if p1-2 == p2:
                    L[i, j] += L_coef * np.sqrt(p1*(p1-1))/2
                elif p1 == p2:
                    L[i, j] += - L_coef * ( m**2 * w_mn**2 / rho_mn**2 + p1 + 0.5 )
                elif p1+2 == p2:
                    L[i, j] += L_coef * np.sqrt( (p1+1)*(p1+2) )/2
                b[i, j] += - T_mn * L[i, j]

                # k_parallel_n, k_parallel_one_over_n
                K_n[i, j] = param.eps * np.sum(rdrs_Wi_Wj * n_hat * (m/q_profile - n))
                K_one_over_n[i, j] = param.eps * np.sum(rdrs_Wi_Wj * (m/q_profile - n) / n_hat)

                # k_parallel_abs_n_sqrtT 
                absK_n_sqrtT[i, j] = param.eps * np.sum(rdrs_Wi_Wj*k_abs_mn*n_hat*sqrtT)
                # absK_n_sqrtT[i, j] = param.eps * quad(
                #     lambda rho: rho*W_func(i, rho)*W_func(j, rho)*abs(m/q_func(rho)-n)*n_func(rho)*sqrtT_func(rho),
                #     0, 1, points=[rho_mn])[0] 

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
    n_block_slices = indices.n_block_slices
    N_k = indices.N_k
    
    # 기저함수 가져오기
    W = basis.W
    dWdr = basis.dWdr
    rdrs = basis.rdrs
    drs = basis.drs

    # 프로파일 가져오기
    rs = profiles.rs
    thetas = profiles.thetas
    q_profile = profiles.q_profile
    n_hat = profiles.n_hat
    T = profiles.Ti_hat
    sqrtT = np.sqrt(T)

    # ---------------------------- 연산자 초기화 --------------------------------
    shape = (N_k, N_k)

    Omega_d = np.zeros(shape, dtype=np.complex128)
    Omega_d_n = np.zeros(shape, dtype=np.complex128)
    Omega_d_one_over_T = np.zeros(shape, dtype=np.complex128)
    Omega_d_n_over_T = np.zeros(shape, dtype=np.complex128)

    absOmega_d = np.zeros(shape, dtype=np.complex128)
    absOmega_d_n = np.zeros(shape, dtype=np.complex128)

    G = np.zeros(shape, dtype=np.complex128)
    G_n = np.zeros(shape, dtype=np.complex128)
    G_n_sqrtT = np.zeros(shape, dtype=np.complex128)
    G_n_sqrtT_sgn = np.zeros(shape, dtype=np.complex128)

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

            sgn_k_parallel = np.sign(m2/q_profile - n)
            sgnWj = np.sign(W[j])
            zeros = basis.zeross[p2]

            for i in range(block.start, block.stop):
                _, m1, p1 = mode_table[i]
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
                    H_hat_l = H_hat[:, l % param.theta_num]
                    absOmega_d[i, j] = absOmega_d_coef * np.sum(rdrs * W[i] * T * H_hat_l * sgnWj)
                    absOmega_d_n[i, j] = absOmega_d_coef * np.sum(rdrs * W[i] * T * H_hat_l * sgnWj * n_hat)
                    absOmega_d[i, j] = absOmega_d_coef * interval_split_integral()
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

def build_fixed_total_operator(param: Parameters, ops: dict[str, NDArray]) -> NDArray:
    """
    단순히 행렬로 나타나는 연산자들과 그렇지 않은 연산자들로 나뉜다.

    Gamma 연산자들은 역행렬만 주어지므로 따로 처리해야 한다.
    일단은 단순 행렬 연산자 항들만 만들자.
    """

    # 연산자 행렬 불러오기
    K_n = ops["K_n"]
    K_one_over_n = ops["K_one_over_n"]
    absK_n_sqrtT = ops["absK_n_sqrtT"]

    L = ops["L"]
    L2 = ops["L2"]

    Omega_d = ops["Omega_d"]
    Omega_d_n = ops["Omega_d_n"]
    Omega_d_one_over_T = ops["Omega_d_one_over_T"]

    absOmega_d = ops["absOmega_d"]
    absOmega_d_n = ops["absOmega_d_n"]

    G_n = ops["G_n"]
    G_n_sqrtT_sgn = ops["G_n_sqrtT_sgn"]

    M_one_over_n = ops["M_one_over_n"]
    M_T_over_n = ops["M_T_over_n"]

    # damping operator
    D_c = param.damping_c * ( param.mu1 * L - param.mu2 * L2 )

    # ------------------------------------------------
    # n
    n_from_V = -1j * K_n + G_n
    n_from_P = -2 * Omega_d_one_over_T

    # V
    V_from_V = - (4 + 2 * param.b_5) * Omega_d - 2 * param.a_5 * absOmega_d
    V_from_P = -1j * K_one_over_n

    # P
    P_from_n = ( 4/3*np.sqrt(2/np.pi) * (absK_n_sqrtT + 1j* G_n_sqrtT_sgn) + (10/3 + 2*param.b_iso) * Omega_d_n + 2*param.a_iso*absOmega_d_n ) @ M_T_over_n
    P_from_P = - ( 4/3*np.sqrt(2/np.pi) * (absK_n_sqrtT + 1j* G_n_sqrtT_sgn) + (10/3 + 2*param.b_iso) * Omega_d_n + 2*param.a_iso*absOmega_d_n ) @ M_one_over_n

    total_fixed_operator = sparse.bmat([
        [None, n_from_V, n_from_P],
        [None, V_from_V, V_from_P],
        [P_from_n, None, P_from_P]
    ])

    damping_operator = sparse.block_diag([D_c, D_c, D_c])
    
    return total_fixed_operator + damping_operator

def build_total_potential_operators(param: Parameters, ops: dict[str, NDArray]) -> dict[str, NDArray]:
    n_from_Phi_1 = ops["Omega_star_n_over_T"] - ops["Omega_d_n_over_T"] - ops["Omega_star_eta_n_over_T"]
    n_from_Phi_2 = -ops["Omega_d_n_over_T"] + ops["Omega_star_eta_n_over_T"]

    V_from_Phi_1 = -1j * ops["K"] + ops["G"]
    V_from_Phi_2 = -ops["G"]

    P_from_Phi_1 = -4/3 * ops["Omega_star_n"] + 5/3 * ops["Omega_star_eta_n"] + 2/3 * ops["Omega_d_n"]
    P_from_Phi_2 = 2/3 * ops["Omega_star_n"] - 2 * ops["Omega_star_eta_n"] + 2/3 * ops["Omega_d_n"]
    P_from_Phi_3 = 4/3 * ops["Omega_star_eta_n"] - 4/3 * ops["Omega_d_n"]

    return {
        "n_from_Phi_1": n_from_Phi_1,
        "n_from_Phi_2": n_from_Phi_2,
        "V_from_Phi_1": V_from_Phi_1,
        "V_from_Phi_2": V_from_Phi_2,
        "P_from_Phi_1": P_from_Phi_1,
        "P_from_Phi_2": P_from_Phi_2,
        "P_from_Phi_3": P_from_Phi_3,
    }

def dense_to_sparse(dense_ops_dict: dict[str, NDArray]) -> dict[csr_matrix]:
    """
    convert dense matrix into sparse matrix
    """
    logger.info("converting all operators into scipy sparse matrix...")

    sparse_ops_dict = {}
    for ops_name, dense_ops_mat in dense_ops_dict.items():
        sparse_ops_dict[ops_name] = sparse.csr_matrix(dense_ops_mat)

    logger.info("sparse convert done.")
    return sparse_ops_dict

def build_operators(
        param: Parameters, profiles, indices: Indices, basis: Basis
        ) -> Operators:
    logger.info("Building operators...")

    p_operators = build_p_operators(param, profiles, indices, basis)
    m_operators = build_m_operators(param, profiles, indices, basis)

    sparse_operators = dense_to_sparse({**p_operators, **m_operators})

    if logger.isEnabledFor(logging.DEBUG):
        for op_name, op_matrix in sparse_operators.items():
            print(f"Operator {op_name} : {type(op_matrix)}, shape {op_matrix.shape}")

    logger.info("Operators built successfully.")

    total_fixed_operator = build_fixed_total_operator(param, sparse_operators)
    total_potential_operators = build_total_potential_operators(param, sparse_operators)

    logger.info("Fixed total operator built successfully")

    return Operators(
        **sparse_operators, 
        total_fixed_operator=total_fixed_operator,
        **total_potential_operators,
    )

