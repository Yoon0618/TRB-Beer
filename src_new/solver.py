import numpy as np

from dataclasses import dataclass

@dataclass(frozen=True)
class TimeResult():
    pass


@dataclass(frozen=True)
class EigenResult():
    pass


def solve_rk2(rhs, F0, dt, N_steps, observe=None) -> TimeResult:
    F = np.array(F0, dtype=np.complex128, copy=True)

    if observe is not None:
        observe(0.0, F)
    
    for step in range(1, N_steps + 1):
        F = rk2_step(rhs, F, dt)

        if observe is not None:
            observe(step * dt, F)

    return F


def rk2_step(rhs, F, dt):
    F_half = F + 0.5 * dt * rhs(F)
    F_next = F + dt * rhs(F_half)

    return F_next

def solve_eigen():
    ...

    return EigenResult(

    )


def solve(rhs, initial_state, config):

    if config.solver.method == "rk2":

        times = []
        F_history = []
        norms = []

        def observe(t, F):
            times.append(t)
            F_history.append(F.copy())
            norms.append(np.linalg.norm(F))

        result = solve_rk2(
            rhs=rhs,
            F0=initial_state,
            dt=config.solver.dt,
            N_steps=config.solver.N_steps,
            observe=observe,
        )

    # if config.solver.method == "eigenvalue":

    return result
