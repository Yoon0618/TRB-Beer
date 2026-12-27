"""저장된 스캔의 성장률과 선택한 고유모드의 전위를 그린다.

저장소 루트에서 실행하는 예
    python -m src_new.postprocess results/scan-001 --n 20 --mode-index 0
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from src_new.basis import hermite_block
from src_new.config import config_from_dict
from src_new.profiles import ProfileModel
from src_new.result_io import load_metadata, load_result


def build_plot_grid(
    r_min,
    r_max,
    N_r=1000,
    N_theta=1000,
):
    """
    계산 당시의 적분점과 독립적인 시각화 격자를 생성한다.
    """
    r = np.linspace(r_min, r_max, N_r)

    theta = np.linspace(
        -np.pi,
        np.pi,
        N_theta,
        endpoint=False,
    )

    return r, theta


def reconstruct_field(data, coeffs, r, theta):
    """
    원하는 시각화 격자에서 물리장을 복원한다.

    coeffs.shape = (N_basis,)
    r.shape = (N_r_plot,)
    theta.shape = (N_theta_plot,)

    Toroidal angle zeta = 0
    """

    f_m = []

    # f_mp -> f_m(r)
    for block, center, width in zip(
        data["blocks"],
        data["centers"],
        data["widths"],
        strict=True,
    ):

        coeffs_m = coeffs[block]

        W, _ = hermite_block(
            r,
            r_center=center,
            width=width,
            N_p=len(coeffs_m),
        )

        f_m.append(coeffs_m @ W)

    field_m_r = np.stack(f_m)

    # f_m(r) -> f(r, theta)
    ms = data["ms"]

    exp_imtheta = np.exp(
        1j * ms[:, None] * theta
    )

    field = field_m_r.T @ exp_imtheta

    return field_m_r, field


def reference_k_theta_rho(n, config):

    pf = ProfileModel(
        config.profile,
        config.physics.epsilon,
    )

    r0 = config.profile.rho_center
    if r0 <= 0:
        raise ValueError("rho_center must be positive for the reference wavenumber.")

    return (
        n * pf.q(r0)
        * config.physics.rho_star / r0
    )


def growth_rate_scale(config):
    R_over_Ln = config.profile.R_over_Ln
    if R_over_Ln <= 0:
        raise ValueError("R_over_Ln must be positive for growth rates in v_ti/L_n.")

    return config.physics.R_over_a / R_over_Ln


def collect_growth_rates(folder, config):
    """각 n의 최대 성장률을 구한다. 고유벡터는 읽지 않는다."""
    scale = growth_rate_scale(config)
    growth = {}
    for path in Path(folder).glob("n[0-9]*.npz"):
        row = load_result(path, keys=["n", "eigenvalues"])
        n = int(row["n"])
        if n in growth:
            raise ValueError(f"Duplicate results for n={n} in {folder}")
        growth[n] = row["eigenvalues"].real.max() * scale

    if not growth:
        raise ValueError(f"No saved eigenmodes in {folder}")

    ns = np.array(sorted(growth))
    return reference_k_theta_rho(ns, config), np.array([growth[n] for n in ns])


def plot_run(folder, n, j=0):
    """n별 최대 성장률과 선택한 n의 j번째 고유모드를 함께 그린다."""
    folder = Path(folder)
    metadata = load_metadata(folder / "run.json")
    config = config_from_dict(metadata["config"])
    if config.solver.method != "eigenvalue":
        raise ValueError("Select an eigenvalue run. Time runs do not contain eigenmodes.")

    path = folder / f"n{n:04d}.npz"
    if not path.is_file():
        available = sorted(int(p.stem[1:]) for p in folder.glob("n[0-9]*.npz"))
        raise ValueError(f"No result for n={n}. Available n values: {available}")

    data = load_result(
        path, keys=["ms", "blocks", "centers", "widths", "phi_mp", "eigenvalues"]
    )
    k = len(data["eigenvalues"])
    if not 0 <= j < k:
        raise ValueError(f"Choose --mode-index in 0..{k - 1} for n={n}.")

    xs, gammas = collect_growth_rates(folder, config)
    x = reference_k_theta_rho(n, config)
    gamma = data["eigenvalues"][j].real * growth_rate_scale(config)

    r, theta = build_plot_grid(config.grid.r_min, config.grid.r_max)
    phi_m_r, phi = reconstruct_field(data, data["phi_mp"][:, j], r, theta)

    fig, (growth, radial, poloidal) = plt.subplots(
        1, 3, figsize=(15, 4.6), layout="constrained"
    )
    fig.suptitle(rf"Beer 3+1     $n={n}$     $j={j}$     $\gamma L_n/v_{{ti}}={gamma:.5f}$")

    growth.axhline(0, linewidth=0.8, color="0.7")
    growth.plot(xs, gammas, "o-", color="#006f79", label="Max per n")
    growth.scatter(x, gamma, marker="D", color="#df612e", zorder=3, label="Selected")
    growth.set(
        title="Growth rate",
        xlabel=r"$k_{\theta,\mathrm{ref}}\rho_{\mathrm{ref}}$",
        ylabel=r"$\gamma L_n/v_{ti}$",
    )
    growth.grid(axis="y", alpha=0.2)
    growth.legend(frameon=False)

    # 각 m의 공명면과 실제 진폭이 집중된 위치를 비교한다.
    image = radial.pcolormesh(
        r, data["ms"], np.abs(phi_m_r), shading="nearest", cmap="magma", rasterized=True
    )
    radial.scatter(data["centers"], data["ms"], s=12, c="white", edgecolors="black",
                   linewidths=0.5, label="Rational surfaces")
    radial.set(title=r"$|\phi_m(r)|$", xlabel=r"$r/a$", ylabel=r"$m$")
    radial.legend(loc="upper left", fontsize="small")
    fig.colorbar(image, ax=radial, pad=0.02)

    image = poloidal.pcolormesh(
        theta / np.pi, r, np.abs(phi), shading="auto", cmap="magma", rasterized=True
    )
    poloidal.set(title=r"$|\phi(r,\theta)|$ at $\zeta=0$", xlabel=r"$\theta/\pi$",
                 ylabel=r"$r/a$", xticks=[-1, -0.5, 0, 0.5, 1])
    fig.colorbar(image, ax=poloidal, pad=0.02)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Directory with run.json and n*.npz")
    parser.add_argument("--n", type=int, required=True, help="Toroidal mode number")
    parser.add_argument("--mode-index", type=int, default=0, help="0 = largest growth rate")
    parser.add_argument("--output", type=Path, help="Save the figure instead of opening a window")
    args = parser.parse_args()

    try:
        fig = plot_run(args.folder, args.n, args.mode_index)
        if args.output:
            fig.savefig(args.output, dpi=160)
            plt.close(fig)
        else:
            plt.show()
    except (OSError, ValueError, KeyError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
