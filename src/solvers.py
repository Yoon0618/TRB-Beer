from scipy.linalg import cho_factor, cho_solve
import numpy as np
from scipy.linalg import solveh_banded
import logging

logger = logging.getLogger(__name__)


def solve_inverse(A, x):
    """
    역행렬을 바로 구해서 Gamma_1 연산자를 작용시킨다.

    invGamma_1 Phi = phi -> Phi = invGamma_1^{-1} phi

    """
    logger.debug(f"solve A:{A.shape}, x:{x.shape}")
    return np.linalg.solve(A, x)


def solve_factored(factor, rhs):
    return cho_solve(factor, rhs, check_finite=False)


# https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.solveh_banded.html
def solve_banded(A, x):
    """
    scipy.linalg.solveh_banded를 이용하여 banded matrix를 푼다.
    """
    

    return solveh_banded(A, x, lower=True)

def solve_tridiagonal(A, x):
    pass


def init():
    gamma_solver = "inverse"  # "inverse" or "banded" or "tridiagonal"
    gamma_solvers = {
    "inverse": solve_inverse,
    "banded": solve_banded,
    "tridiagonal": solve_tridiagonal,
    }

    time_advance_method = "RK2"  # "RK2" or "RK4"
    time_advance_methods = {
    # "RK2": solve_RK2,
    # "RK4": solve_RK4,
    }

    apply_Gamma_1 = gamma_solvers[gamma_solver]
    # advance_micro_step = time_advance_methods[time_advance_method]
    
    return apply_Gamma_1

apply_Gamma_1 = init()

def apply_Gamma_2(A, x):
    Gamma_1_x = apply_Gamma_1(A, x)
    return apply_Gamma_1(A, Gamma_1_x) - Gamma_1_x

def solve_gyrokinetic_Poissson_eq(state, indices, operators):
    """
    gyrokinetic Poisson equation를 풀어 phi를 구한다.
    Au = v 형태로 정리한 뒤, u를 구한다.
    
    """
    n = state[indices["n_slice"]]
    P = state[indices["P_slice"]]
    T = operators["M_one_over_n"] * P - operators["M_T_over_n"] * n
    A = operators["Poisson_matrix"]
    invGamma_1 = operators["invGamma_1"]
    Gamma_1_n = apply_Gamma_1(invGamma_1, n)
    Gamma_2_T = apply_Gamma_2(invGamma_1, T)
    rhs = operators["invGamma_0"] @ ( operators["M_T_over_n"] * Gamma_1_n + Gamma_2_T )

    phi = apply_Gamma_1(A, rhs)
    return phi


# def solve_RK2(state, param, matrix):
#     half = state + 0.5 * param["dt"] * ( matrix @ state )
#     next = state + param["dt"] * ( matrix @ half )
#     return next

def postprocessing(F, indices=None):
    """
    ln |F_n(t)| = gamma_n * t + const
    |F_n(t)| = sqrt(F_n(t)^dagger * F_n(t))

    Input:
        F: shape (3 * N_k)
        indices: n별 모드 블록 정보. 생략하면 전체 F의 norm을 계산한다.
    Output:
        lnF: shape (N_n,), 또는 indices가 없으면 scalar
    """
    if indices is None:
        return np.log(np.linalg.norm(F))

    N_k = indices["N_k"]
    n_block_slices = indices["n_block_slices"]
    lnFs = np.empty(len(n_block_slices), dtype=float)

    for i, mode_slice in enumerate(n_block_slices.values()):
        start = mode_slice.start
        stop = mode_slice.stop
        F_n = np.concatenate([
            F[start:stop],
            F[N_k + start:N_k + stop],
            F[2 * N_k + start:2 * N_k + stop],
        ])
        lnFs[i] = np.log(np.linalg.norm(F_n))

    return lnFs

def initialize_state(param, indices, solution):
    """
    초기 상태
    다시 시작 할 때 저장된 상태를 불러오거나, 새로 시작할 때 초기화된 상태를 생성

    초기 상태는 아주 작은 섭동으로 시작한다.
    """
    is_resume = solution is not None
    if is_resume:
        raise ValueError
        initial_state = solution["final_state"]
    else:
        initial_state = np.full(3*indices["N_k"], fill_value=param.F0, dtype=np.complex128)

    return initial_state


def calculate_potential_terms(state, profiles, indices, operators):
    n = state[indices["n_slice"]]
    P = state[indices["P_slice"]]
    T = operators["M_one_over_n"] * P - operators["M_T_over_n"] * n
    phi = solve_gyrokinetic_Poissson_eq(state, indices, operators)
    invGamma_1 = operators["invGamma_1"]
    Phi_1 = apply_Gamma_1(invGamma_1, phi)
    Phi_2 = apply_Gamma_1(invGamma_1, Phi_1)
    Phi_3 = apply_Gamma_1(invGamma_1, Phi_2)

    # Gamma_1_n = apply_Gamma_1(invGamma_1, n)
    # Gamma_1_T = apply_Gamma_1(invGamma_1, T)
    # Gamma_1_square_T = apply_Gamma_1(invGamma_1, Gamma_1_T)
    # Gamma_2_T = Gamma_1_square_T - Gamma_1_T

    K = operators["K"]
    G = operators["G"]
    
    Omega_d_n = operators["Omega_d_n"]
    Omega_d_n_over_T = operators["Omega_d_n_over_T"]
    Omega_star_n = operators["Omega_star_n"]
    Omega_star_n_over_T = operators["Omega_star_n_over_T"]
    Omega_star_eta_n = operators["Omega_star_eta_n"]
    Omega_star_eta_n_over_T = operators["Omega_star_eta_n_over_T"]

    A14 = ( - Omega_star_n_over_T - Omega_d_n_over_T - Omega_star_eta_n_over_T ) @ Phi_1 + ( - Omega_d_n_over_T + Omega_star_eta_n_over_T ) @ Phi_2
    A24 = ( -1j * K + G ) @ Phi_1 - G @ Phi_2
    A34 = ( - 1/3 * Omega_star_eta_n + 2/3 * Omega_d_n ) @ Phi_1 + ( 2/3 * Omega_star_n - 2 * Omega_star_eta_n + 2/3 * Omega_d_n ) @ Phi_2 + ( 4/3 * Omega_star_eta_n - 4/3 * Omega_d_n ) @ Phi_3

    return np.concatenate([A14, A24, A34])

def evaluate_rhs(state, total_fixed_operator, profiles, indices, operators):
    """
    rhs 계산은 단순히 state에 A 행렬을 곱하는 것으로 구할 수 없다.
    dndt항, potential 항이 rhs 계산을 단순한 행렬로 표현할 수 없게 하기 때문이다.

    따라서, 임시 rhs를 계산하고 여기에 dndt, potential 항을 더하여 최종 rhs 계산한 뒤 return한다.
    """
    n_slice = indices["n_slice"]
    P_slice = indices["P_slice"]
    potential_terms = calculate_potential_terms(state, profiles, indices, operators)

    _rhs = total_fixed_operator @ state + potential_terms

    _rhs[P_slice] += 5/3 * operators["M_T"] * _rhs[n_slice]
    rhs = _rhs
    return rhs

def advance_micro_step(state, param, profiles, indices, operators, total_fixed_operator):
    """
    한 마이크로 스텝을 진행한다.

    다음 스텝을 계산하기 위해서는 연산자 행렬과 상태 벡터가 필요하다.

    연산자 행렬은 평형이 고정되어 있으면 변하지 않으므로, 미리 게산된 연산자 행렬을 사용한다.

    상태 벡터의 경우, 밀도, 평행 속도, 압력은 바로 주어지지만, 
    전기 퍼텐셜과 그 gyro-averaged 물리량들은 각각 포아송 방정식과 삼중대각행렬을 풀어야 한다.
    """

    # RK2
    dt = param.dt
    A = total_fixed_operator

    state_half = state + dt/2 * evaluate_rhs(state, A, profiles, indices, operators)
    state_next = state + dt * evaluate_rhs(state_half, A, profiles, indices, operators)

    return state_next
    
def save_state(state, step, param):
    """
    """
    pass

def solve(param, profiles, indices, operators, solution):
    """
    필요한 아웃풋: 모드의 성장률

    모드 성장률의 정의
        ln(abs(phi(t))) = growth_rate * t + const
    
    """

    total_fixed_operator = operators["total_fixed_operator"]
    initial_state = initialize_state(param, indices, solution)
    # micro_states = np.empty((param.N_micro_steps, dim), dtype=np.complex128)
    
    dim = 3 * indices["N_k"]
    # for macro_step in range(param.N_macro_steps):
    #     logger.info(f"Processing macro step {macro_step + 1}/{param.N_macro_steps}")

    #     for micro_step in range(param.N_micro_steps):
    #         logger.debug(f"Processing micro step {micro_step + 1}/{param.N_micro_steps}")
    #         micro_states[micro_step+1] = advance_micro_step(micro_states[micro_step], param, operators)

    #     save_state()

    states = np.empty((param.N_steps, dim), dtype=np.complex128)
    states[0] = initial_state

    n_values = np.asarray(list(indices["n_block_slices"]), dtype=int)
    lnFs = np.empty((param.N_steps, len(n_values)), dtype=np.float64)
    lnFs[0] = postprocessing(states[0], indices)
    for step in range(param.N_steps-1):
        logger.info(f"Processing step {step + 1}/{param.N_steps}")

        states[step+1] = advance_micro_step(states[step], param, profiles, indices, operators, total_fixed_operator)
        lnFs[step+1] = postprocessing(states[step+1], indices)
    
    return {
        "states": states,
        "lnFs": lnFs,
        "n_values": n_values,
    }
