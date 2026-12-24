"""
1. 고유모드의 시각화

2. 고유값으로 얻은 고유모드의 추적


1. 고유모드의 시각화
결국 우리가 얻은 것은 기저의 계수이다. 이를 이용해 기저함수를 선형 결합하여 고유모드를 시각화할 수 있다.

phi_mp -> phi_m(r) = sum_p phi_mp * W_mp(r) -> phi(r, theta) = sum_m phi_m(r) e^(i m theta)
where toroidal angle zeta = 0


"""

import numpy as np

from src_new import model
from src_new.basis import hermite_block


mode_index = 0

state = result.states[mode_index]

_, _, phi_mp = model.sub_fields(state)


r = np.linspace(cfg.grid.r_min, cfg.grid.r_max, 1000)
theta = np.linspace(-np.pi, np.pi, 1000, endpoint=False)


# def reconstruct_radial_modes(phi_coeffs, basis, r):
#     profiles = []

#     for mode, block, width in zip(
#         basis.modes,
#         basis.blocks,
#         basis.widths,
#         strict=True,
#     ):
#         coeffs = phi_coeffs[block]

#         W, _ = hermite_block(
#             r,
#             mode.r,
#             width,
#             len(coeffs),
#         )

#         profiles.append(coeffs @ W)

#     return np.stack(profiles)


# def reconstruct_poloidal_field(phi_m_r, modes, theta):
#     m = np.array([mode.m for mode in modes])

#     exp_imtheta = np.exp(
#         1j * m[:, None] * theta
#     )

#     return phi_m_r.T @ exp_imtheta