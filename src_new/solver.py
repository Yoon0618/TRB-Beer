import numpy as np
import scipy
from scipy import sparse

from dataclasses import dataclass
from numpy.typing import NDArray


# ============================================================
# Results
# ============================================================

@dataclass(frozen=True)
class TimeResult():
    final_state: NDArray[np.complex128]
    times: NDArray[np.float64] # 
    # history: NDArray[np.complex128] # 각 시간에서의 상태를 모두 저장
    norms: NDArray[np.float64] # 각 시간에서의 상태 벡터의 norm을 저장. history를 저장하지 않고, norm만 저장하면 메모리 사용량을 줄일 수 있음.


@dataclass(frozen=True)
class EigenResult():
    eigenvalues: NDArray[np.complex128]
    states: NDArray[np.complex128]

# ============================================================
# Solver
# ============================================================


def solve(rhs, initial_state, config) -> TimeResult | EigenResult:
    opt = config.solver

    if opt.method == "time":
        return solve_time(
            rhs=rhs, 
            F0=initial_state, 
            opt=opt,
        )

    elif opt.method == "eigenvalue":
        N_fields, N_basis = initial_state.shape

        A = assemble_A(rhs, N_fields, N_basis)
        return solve_eigen(
            A=A,
            shape=initial_state.shape, 
            opt=opt
        )

    else: 
        raise ValueError(f"Unknown solver method: {opt.method}")


# ============================================================
# Time integration solver
# ============================================================


def rk2_step(rhs, F, dt) -> NDArray[np.complex128]:
    F_half = F + 0.5 * dt * rhs(F)
    F_next = F + dt * rhs(F_half)

    return F_next


def rk4_step(rhs, F, dt) -> NDArray[np.complex128]:
    k1 = rhs(F)

    k2 = rhs(F + 0.5 * dt * k1)

    k3 = rhs(F + 0.5 * dt * k2)

    k4 = rhs(F + dt * k3)

    return F + dt/6 * (
        k1 + 2*k2 + 2*k3 + k4
    )

INTEGRATORS = {
    "rk2": rk2_step,
    "rk4": rk4_step,
}



def integrate(rhs, 
              F0, 
              dt, 
              N_steps, 
              integrator,
              observe=None
              ) -> NDArray[np.complex128]:
    F = np.array(F0, dtype=np.complex128, copy=True)

    if observe is not None:
        observe(0.0, F)
    
    for step in range(1, N_steps + 1):
        F = integrator(rhs, F, dt)

        if observe is not None:
            observe(step * dt, F)

    return F



def solve_time(rhs, F0, opt) -> TimeResult:
    if opt.integrator not in INTEGRATORS:
        raise ValueError(f"Unknown integrator: {opt.integrator}")
    
    times = []
    norms = []

    def observe(t, F):
        times.append(t)
        norms.append(np.linalg.norm(F))


    final_state = integrate(
        rhs=rhs,
        F0=F0,
        dt=opt.dt,
        N_steps=opt.N_steps,
        integrator=INTEGRATORS[opt.integrator],
        observe=observe,
    )

    return TimeResult(
        final_state=final_state,
        times=np.array(times),
        norms=np.array(norms),
    )




# ============================================================
# Eigenvalue problem solver
# ============================================================

def solve_eigen(A, shape, opt):
    """
    Assume F(t) = v e^lambda t

    lambda = gamma - i omega_r
    -> growth rate = gamma = Re(lambda)
    -> oscillation frequency = omega_r = -Im(lambda)

    Output:
    - eigenvalues: (k,) array of eigenvalues
    - states: (N_fields, N_basis, k) array of eigenvectors
    -> states[:, :, i] is the eigenvector corresponding to eigenvalues[i]
    -> states[0, :, i] is the eigenvector for the first field

    F = result.states[..., j]

    n, V, P_par, P_perp = F

    """

    N = A.shape[0]
    k = opt.k

    if not 1 <= k <= N:
        raise ValueError(f"Invalid value for k: {k}.")

    if opt.eigen_solver == "full":
        # scipy.linalg.eig의 입력이 dense matrix여야 하므로, sparse matrix를 dense로 변환
        if sparse.issparse(A):
            A = A.toarray() 
        eigenvalues, eigenvectors = scipy.linalg.eig(A)

    if opt.eigen_solver == "iterative":
        eigenvalues, eigenvectors = sparse.linalg.eigs(
            A,
            k=k,
            which="LR",
            tol=1e-8,
            ncv=min(A.shape[0], max(80, 2*k + 1)),
            maxiter=3000,
        )
    
    idx = np.argsort(-eigenvalues.real)[:k] # argsort는 오름 차순이므로, 큰 고윳값 순으로 정렬하기 위해 -를 붙임. 가장 큰 k개만 남기기 위해 슬라이싱.

    eigenvalues = eigenvalues[idx]
    eigenvectors = eigenvectors[:, idx]

    # (N_fields, N_basis, k)로 reshape
    states = eigenvectors.reshape(*shape, -1) # -1은 나머지 차원을 자동으로 계산하도록 함. 여기서는 k가 됨.

    return EigenResult(
        eigenvalues=eigenvalues,
        states=states,
    )


def assemble_A(rhs, N_fields, N_basis):
    """
    테스트 행렬을 rhs에 대입하여 total operator A의 각 열을 추출한다.

    A = ( A11 A12; A21 A22 )
    A ( I 0 ) = ( A11; A21 )

    참고로 현재 우리 rhs는 희소행렬을 받을 수 있다.

    사용 조건
    - rhs가 선형이며 상수항이 없어야 한다.
    - rhs가 각 필드에 희소행렬을 입력하는 연산을 지원해야 한다.
    """

    I = sparse.eye(N_basis, format="csr")
    Z = sparse.csr_matrix((N_basis, N_basis)) # csr 0 행렬

    columns = []

    for j in range(N_fields):
        # [ Z, ..., I, ..., Z ] 만들기
        F = [Z] * N_fields
        F[j] = I

        column = sparse.vstack(rhs(F))
        columns.append(column)

    # columns = [[A11, A21], [A12, A22]]
    # bmat의 입력: [[A11, A12], [A21, A22]]
    # colums[0] = [A11; A21], columns[1] = [A12; A22]
    # hstack -> [A11, A12; A21, A22]

    # return sparse.bmat(list(zip(*columns)), format="csr")
    return sparse.hstack(columns, format="csr")
