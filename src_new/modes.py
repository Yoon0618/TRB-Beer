import numpy as np

from .profiles import ProfileModel


from dataclasses import dataclass


@dataclass(frozen=True)
class Mode:
    n: int
    m: int
    r: float | None # float for rational surface, None for zonal



def build_modes(config, profile_model: ProfileModel) -> dict[int, tuple[Mode, ...]]:
    """
    모든 가능한 (n, m)에 대해서, 유효한 것만 남긴다.
    nm모드에 p를 붙여 mode table을 완성한다.
    for문으로 각각 모드에 대해 W, dWdr를 계산한다.


    n_groups: dict[int, tuple[Mode, ...]] =
        {
        4: (
            Mode(n=4, m=4, r=...),
            Mode(n=4, m=5, r=...),
            ...
        ),
    
        12: (
            Mode(n=12, m=12, r=...),
            Mode(n=12, m=13, r=...),
            ...
        ),
        }
    """

    md = config.mode

    n_groups = {}
    
    for n in range(md.n_min, md.n_max + 1, md.n_delta):
        modes = [] # modes for this n

        for m in range(md.m_max + 1):
            r_mode = profile_model.r_of_q( m/n )

            if r_mode is None or not (md.r_mode_min <= r_mode <= md.r_mode_max):
                continue

            ky_rho = m/r_mode * config.physics.rho_star
            if ky_rho > md.kyrhoi_max:
                continue

            modes.append(Mode(n=n, m=m, r=r_mode))

        if modes: # m이 하나도 없는 경우는 n_groups에 추가하지 않는다.
            n_groups[n] = tuple(modes)

    return n_groups