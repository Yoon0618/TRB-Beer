# 연산자 행렬을 시각화하는 함수

from collections.abc import Mapping
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def growth_rate_in_lne_units(param, gamma_raw):
    """Convert ``gamma * a / v_ti`` to ``gamma * L_n / v_ti``.

    The simulation time is normalized to ``a / v_ti``, so a fitted slope is
    ``gamma_raw = gamma_physical * a / v_ti``.  The literature plots use
    ``gamma_physical * L_n / v_ti``.  Since
    ``a / L_n = (R / L_n) / (R / a) = R_Lne / R_hat``, the required
    conversion is ``gamma_raw / (a / L_n) = gamma_raw * R_hat / R_Lne``.
    """
    a_over_lne = float(param.R_Lne) / float(param.R_hat)
    if not np.isfinite(a_over_lne) or a_over_lne <= 0.0:
        raise ValueError(
            "R_Lne / R_hat must be finite and positive to normalize growth rates"
        )
    return np.asarray(gamma_raw, dtype=float) / a_over_lne


def _finish_figure(fig, save_path=None, save=True, show=True):
    """Save/show a figure and always release its Matplotlib resources."""
    output_path = None
    if save:
        if save_path is None:
            raise ValueError("save_path is required when save=True")
        output_path = Path(save_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=300, bbox_inches="tight")

    if show:
        plt.show()
    plt.close(fig)
    return output_path


def visualize_eigenmodes(
    param,
    profiles,
    indices,
    basis,
    solution,
    operators,
    *,
    n_values=None,
    normalize=True,
    phase_align=True,
    save=True,
    show=True,
    save_path=None,
):
    """Visualize the late-time electrostatic-potential mode for each ``n``.

    This solver advances density, parallel velocity, and pressure rather than
    potential.  The potential coefficients are first recovered with the same
    gyrokinetic Poisson solve used by the time integrator.  Each toroidal block
    is then reconstructed as

    ``phi_n(r, theta) = sum_(m,p) phi_(n,m,p) W_(n,m,p)(r) exp(i m theta)``.

    In a time-evolution run, the final state of each ``n`` block is its
    dominant late-time eigenmode (provided the run has reached that regime).

    Parameters
    ----------
    solution : mapping or array_like
        A solution mapping containing ``final_state`` and optionally
        ``n_values``, or the final state vector itself.
    normalize : bool, default=True
        Normalize each panel independently so that its largest absolute real
        value is one.  This makes mode shapes comparable even when their
        growth rates differ.
    phase_align : bool, default=True
        Remove the arbitrary complex phase by making the largest potential
        coefficient in each ``n`` block real and positive.

    Returns
    -------
    dict
        Recovered potential coefficients, reconstructed complex fields, and
        the output path (or ``None`` when not saved).
    """
    from .solvers import calculate_phi

    if isinstance(solution, Mapping):
        if "final_state" not in solution:
            raise KeyError("solution must contain 'final_state'")
        final_state = np.asarray(solution["final_state"])
        solution_n_values = solution.get("n_values")
    else:
        final_state = np.asarray(solution)
        solution_n_values = None

    mode_table = np.asarray(indices.mode_table)
    W = np.asarray(basis.W)
    rs = np.asarray(profiles.rs, dtype=float)
    thetas = np.asarray(profiles.thetas, dtype=float)
    n_blocks = indices.n_block_slices
    num_modes = int(indices.N_k)

    if mode_table.shape != (num_modes, 3):
        raise ValueError(
            f"mode_table must have shape ({num_modes}, 3), got {mode_table.shape}"
        )
    if W.shape != (num_modes, len(rs)):
        raise ValueError(
            f"basis.W must have shape ({num_modes}, {len(rs)}), got {W.shape}"
        )
    if rs.ndim != 1 or thetas.ndim != 1 or len(thetas) < 2:
        raise ValueError("rs and thetas must be 1-D grids with at least two angles")

    if n_values is None:
        n_values = solution_n_values if solution_n_values is not None else n_blocks
    n_values = np.asarray(list(n_values), dtype=int)
    if n_values.ndim != 1 or len(n_values) == 0:
        raise ValueError("n_values must be a non-empty 1-D sequence")

    unavailable = [int(n) for n in n_values if int(n) not in n_blocks]
    if unavailable:
        raise ValueError(f"n modes are not present in the basis: {unavailable}")

    phi_coefficients = calculate_phi(
        state=final_state,
        indices=indices,
        operators=operators,
    )

    # Close the periodic seam so contourf fills the complete disk.
    theta_closed = np.concatenate((thetas, [thetas[0] + 2.0 * np.pi]))
    x = rs[:, None] * np.cos(theta_closed)[None, :]
    y = rs[:, None] * np.sin(theta_closed)[None, :]

    ncols = min(3, len(n_values))
    nrows = int(np.ceil(len(n_values) / ncols))
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(5.5 * ncols, 5.0 * nrows),
        squeeze=False,
    )
    axes_flat = axes.ravel()
    fields = {}

    for panel_index, n in enumerate(n_values):
        n = int(n)
        mode_slice = n_blocks[n]
        block_coefficients = np.asarray(
            phi_coefficients[mode_slice],
            dtype=np.complex128,
        ).copy()

        if phase_align and np.any(block_coefficients):
            dominant = int(np.argmax(np.abs(block_coefficients)))
            block_coefficients *= np.exp(
                -1j * np.angle(block_coefficients[dominant])
            )

        m_values = mode_table[mode_slice, 1]
        angular_basis = np.exp(
            1j * m_values[:, None] * theta_closed[None, :]
        )
        phi = W[mode_slice].T @ (
            block_coefficients[:, None] * angular_basis
        )
        fields[n] = phi

        values = phi.real
        if not np.all(np.isfinite(values)):
            raise ValueError(f"reconstructed potential for n={n} is not finite")

        amplitude = float(np.max(np.abs(values)))
        if normalize and amplitude > 0.0:
            values = values / amplitude
            color_limit = 1.0
            colorbar_label = r"Normalized $\mathrm{Re}(\phi_n)$"
        else:
            color_limit = amplitude if amplitude > 0.0 else 1.0
            colorbar_label = r"$\mathrm{Re}(\phi_n)$"

        levels = np.linspace(-color_limit, color_limit, 51)
        ax = axes_flat[panel_index]
        contour = ax.contourf(
            x,
            y,
            values,
            levels=levels,
            cmap="RdBu_r",
            extend="both",
        )
        fig.colorbar(contour, ax=ax, label=colorbar_label, shrink=0.82)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x/a$")
        ax.set_ylabel(r"$y/a$")
        ax.set_title(f"n={n} late-time mode")

    for ax in axes_flat[len(n_values):]:
        ax.set_visible(False)

    fig.suptitle(f"Electrostatic-potential eigenmodes ({param.basis} basis)")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.97))

    if save_path is None:
        file_name = str(getattr(param, "file_name", "")).strip()
        image_name = f"{file_name}_eigenmodes.png" if file_name else "eigenmodes.png"
        save_path = Path(param.save_dir) / image_name

    output_path = _finish_figure(
        fig,
        save_path=save_path,
        save=save,
        show=show,
    )
    return {
        "potential_coefficients": phi_coefficients,
        "fields": fields,
        "save_path": output_path,
    }


def visualize_combined_eigenmode(
    param,
    profiles,
    indices,
    basis,
    solution,
    operators,
    *,
    n_values=None,
    normalize=True,
    phase_align=True,
    save=True,
    show=True,
    save_path=None,
):
    """Visualize the sum of all selected toroidal modes at ``zeta=0``.

    Unlike :func:`visualize_eigenmodes`, this function preserves the relative
    amplitudes and phases between ``n`` blocks.  If ``phase_align`` is enabled,
    one common phase rotation is applied to the complete set of selected
    potential coefficients before reconstructing

    ``phi(r, theta, 0) = sum_(n,m,p) phi_(n,m,p) W_(n,m,p)(r) exp(i m theta)``.

    Parameters
    ----------
    solution : mapping or array_like
        A solution mapping containing ``final_state`` and optionally
        ``n_values``, or the final state vector itself.
    normalize : bool, default=True
        Normalize the real part of the combined field by its largest absolute
        value.  Relative amplitudes between different ``n`` blocks are never
        normalized independently.
    phase_align : bool, default=True
        Remove only the single arbitrary global complex phase by making the
        largest selected potential coefficient real and positive.

    Returns
    -------
    dict
        Recovered potential coefficients, the combined complex field, values
        shown in the plot, selected mode indices, and the output path.
    """
    from .solvers import calculate_phi

    if isinstance(solution, Mapping):
        if "final_state" not in solution:
            raise KeyError("solution must contain 'final_state'")
        final_state = np.asarray(solution["final_state"])
        solution_n_values = solution.get("n_values")
    else:
        final_state = np.asarray(solution)
        solution_n_values = None

    mode_table = np.asarray(indices.mode_table)
    W = np.asarray(basis.W)
    rs = np.asarray(profiles.rs, dtype=float)
    thetas = np.asarray(profiles.thetas, dtype=float)
    n_blocks = indices.n_block_slices
    num_modes = int(indices.N_k)

    if mode_table.shape != (num_modes, 3):
        raise ValueError(
            f"mode_table must have shape ({num_modes}, 3), got {mode_table.shape}"
        )
    if W.shape != (num_modes, len(rs)):
        raise ValueError(
            f"basis.W must have shape ({num_modes}, {len(rs)}), got {W.shape}"
        )
    if rs.ndim != 1 or thetas.ndim != 1 or len(thetas) < 2:
        raise ValueError("rs and thetas must be 1-D grids with at least two angles")

    if n_values is None:
        n_values = solution_n_values if solution_n_values is not None else n_blocks
    n_values = np.asarray(list(n_values), dtype=int)
    if n_values.ndim != 1 or len(n_values) == 0:
        raise ValueError("n_values must be a non-empty 1-D sequence")
    if len(np.unique(n_values)) != len(n_values):
        raise ValueError("n_values must not contain duplicates")

    unavailable = [int(n) for n in n_values if int(n) not in n_blocks]
    if unavailable:
        raise ValueError(f"n modes are not present in the basis: {unavailable}")

    phi_coefficients = calculate_phi(
        state=final_state,
        indices=indices,
        operators=operators,
    )
    mode_indices = np.concatenate(
        [
            np.arange(n_blocks[int(n)].start, n_blocks[int(n)].stop)
            for n in n_values
        ]
    )
    selected_coefficients = np.asarray(
        phi_coefficients[mode_indices],
        dtype=np.complex128,
    ).copy()

    if phase_align and np.any(selected_coefficients):
        dominant = int(np.argmax(np.abs(selected_coefficients)))
        selected_coefficients *= np.exp(
            -1j * np.angle(selected_coefficients[dominant])
        )

    # Aggregate equal-m contributions first.  This is algebraically identical
    # to a dense mode-by-angle reconstruction, while avoiding a large temporary
    # (number_of_modes, number_of_angles) complex array.
    m_values = mode_table[mode_indices, 1]
    unique_m = np.unique(m_values)
    radial_by_m = np.empty((len(rs), len(unique_m)), dtype=np.complex128)
    for column, m in enumerate(unique_m):
        mask = m_values == m
        radial_by_m[:, column] = (
            W[mode_indices[mask]].T @ selected_coefficients[mask]
        )

    # Close the periodic seam so contourf fills the complete disk.
    theta_closed = np.concatenate((thetas, [thetas[0] + 2.0 * np.pi]))
    angular_basis = np.exp(1j * unique_m[:, None] * theta_closed[None, :])
    combined_field = radial_by_m @ angular_basis
    values = combined_field.real

    if not np.all(np.isfinite(values)):
        raise ValueError("reconstructed combined potential is not finite")

    amplitude = float(np.max(np.abs(values)))
    plotted_values = values.copy()
    if normalize and amplitude > 0.0:
        plotted_values /= amplitude
        color_limit = 1.0
        colorbar_label = r"Normalized $\mathrm{Re}(\sum_n \phi_n)$"
    else:
        color_limit = amplitude if amplitude > 0.0 else 1.0
        colorbar_label = r"$\mathrm{Re}(\sum_n \phi_n)$"

    x = rs[:, None] * np.cos(theta_closed)[None, :]
    y = rs[:, None] * np.sin(theta_closed)[None, :]
    levels = np.linspace(-color_limit, color_limit, 51)

    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    contour = ax.contourf(
        x,
        y,
        plotted_values,
        levels=levels,
        cmap="RdBu_r",
        extend="both",
    )
    fig.colorbar(contour, ax=ax, label=colorbar_label, shrink=0.86)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x/a$")
    ax.set_ylabel(r"$y/a$")
    ax.set_title(r"Combined late-time mode, $\sum_n \phi_n$ at $\zeta=0$")
    fig.suptitle(f"Electrostatic-potential eigenmode ({param.basis} basis)")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.96))

    if save_path is None:
        file_name = str(getattr(param, "file_name", "")).strip()
        image_name = (
            f"{file_name}_combined_eigenmode.png"
            if file_name
            else "combined_eigenmode.png"
        )
        save_path = Path(param.save_dir) / image_name

    output_path = _finish_figure(
        fig,
        save_path=save_path,
        save=save,
        show=show,
    )
    return {
        "potential_coefficients": phi_coefficients,
        "selected_coefficients": selected_coefficients,
        "mode_indices": mode_indices,
        "field": combined_field,
        "plotted_values": plotted_values,
        "save_path": output_path,
    }


def visualize_index_table(mode_table, title="Mode Table"):
    pass

def visualize_operator_matrix(operator_matrix, title="Operator Matrix", mode_table=None):
    """
    연산자 행렬을 시각화하는 함수.

    Parameters:
        operator_matrix (np.ndarray): 시각화할 연산자 행렬.
        title (str): 플롯의 제목.
        mode_table (sequence): 각 k에 대응하는 (n, m, p) 모드 목록.
    """
    fig, ax = plt.subplots(figsize=(10, 7))
    image = ax.imshow(np.abs(operator_matrix), cmap='viridis', aspect='auto')
    colorbar_pad = 0.30 if mode_table is not None else 0.05
    fig.colorbar(image, ax=ax, label='Magnitude', pad=colorbar_pad)

    rows, columns = operator_matrix.shape
    ax.plot(
        [-0.5, columns - 0.5],
        [-0.5, rows - 0.5],
        color='red',
        linewidth=1,
    )

    if mode_table is not None:
        if len(mode_table) != rows or len(mode_table) != columns:
            raise ValueError(
                "mode_table length must match both dimensions of operator_matrix"
            )

        def build_groups(key_function):
            groups = []
            group_start = 0
            current_key = key_function(mode_table[0])

            for k, mode in enumerate(mode_table[1:], start=1):
                key = key_function(mode)
                if not np.array_equal(key, current_key):
                    groups.append((current_key, group_start, k))
                    current_key = key
                    group_start = k

            groups.append((current_key, group_start, len(mode_table)))
            return groups

        n_groups = build_groups(lambda mode: mode[0])
        m_groups = build_groups(lambda mode: mode[:2])

        n_centers = [(start + end - 1) / 2 for _, start, end in n_groups]
        n_labels = [f'$n={n}$' for n, _, _ in n_groups]
        m_centers = [(start + end - 1) / 2 for _, start, end in m_groups]
        m_labels = [f'$m={m}$' for (_, m), _, _ in m_groups]

        m_x_axis = ax.secondary_xaxis('top')
        m_x_axis.set_xticks(m_centers, labels=m_labels)
        m_x_axis.tick_params(length=3, pad=2, labelsize=8, labelrotation=90)

        n_x_axis = ax.secondary_xaxis(1.14)
        n_x_axis.set_xticks(n_centers, labels=n_labels)
        n_x_axis.tick_params(length=0, pad=2)
        for spine in n_x_axis.spines.values():
            spine.set_visible(False)

        m_y_axis = ax.secondary_yaxis('right')
        m_y_axis.set_yticks(m_centers, labels=m_labels)
        m_y_axis.tick_params(length=3, pad=2, labelsize=8)

        n_y_axis = ax.secondary_yaxis(1.16)
        n_y_axis.set_yticks(n_centers, labels=n_labels)
        n_y_axis.tick_params(length=0, pad=2)
        for spine in n_y_axis.spines.values():
            spine.set_visible(False)

        segment_inset = 0.25
        x_transform = ax.get_xaxis_transform()
        y_transform = ax.get_yaxis_transform()

        for _, group_start, group_end in n_groups:
            start = group_start - 0.5 + segment_inset
            end = group_end - 0.5 - segment_inset

            ax.plot(
                [start, end], [1.14, 1.14],
                color='black', linewidth=0.8,
                transform=x_transform, clip_on=False,
            )
            ax.plot(
                [start, start], [1.12, 1.14],
                color='black', linewidth=0.8,
                transform=x_transform, clip_on=False,
            )
            ax.plot(
                [end, end], [1.12, 1.14],
                color='black', linewidth=0.8,
                transform=x_transform, clip_on=False,
            )

            ax.plot(
                [1.16, 1.16], [start, end],
                color='black', linewidth=0.8,
                transform=y_transform, clip_on=False,
            )
            ax.plot(
                [1.14, 1.16], [start, start],
                color='black', linewidth=0.8,
                transform=y_transform, clip_on=False,
            )
            ax.plot(
                [1.14, 1.16], [end, end],
                color='black', linewidth=0.8,
                transform=y_transform, clip_on=False,
            )

        n_boundaries = {group_end - 0.5 for _, _, group_end in n_groups[:-1]}

        for _, _, group_end in m_groups[:-1]:
            boundary = group_end - 0.5
            if boundary not in n_boundaries:
                ax.axvline(
                    boundary, color='white', linewidth=0.5, alpha=0.45,
                )
                ax.axhline(
                    boundary, color='white', linewidth=0.5, alpha=0.45,
                )

        for boundary in n_boundaries:
            ax.axvline(boundary, color='white', linewidth=1.2, alpha=0.9)
            ax.axhline(boundary, color='white', linewidth=1.2, alpha=0.9)

    ax.set_title(title, pad=75 if mode_table is not None else None)
    ax.set_xlabel('Column mode index $k_2$')
    ax.set_ylabel('Row mode index $k_1$')
    plt.show()

def calculate_growth_rates(param, lnFs, n_values=None):
    """
    시간 이력에서 n별 성장률과 ``k_y rho_i``를 계산한다.

    전체 시간의 마지막 20% 구간에서
    ``ln ||F_n(t)|| = gamma_n * t + const``를 선형 회귀한다.
    Cyclone 기준 반경 ``rho=0.5``에서
    ``k_y rho_i = n q(rho) rho_star / rho``를 사용한다.

    Parameters
    ----------
    param : Parameters
        ``n_start``, ``n_end``, ``n_delta``, ``dt``를 가진 시뮬레이션
        파라미터.
    lnFs : array_like
        n별 ``ln ||F_n||``. 형태는 ``(N_t, N_n)``이거나
        ``(N_n, N_t)``이어야 한다.
    n_values : array_like, optional
        ``lnFs``의 n 순서. 생략하면 ``param``의 n 범위를 사용한다.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
        ``n_values``, ``k_y rho_i``, 문헌 단위 성장률
        ``gamma_physical * L_n / v_ti``.
    """
    lnFs = np.asarray(lnFs, dtype=float)
    if lnFs.ndim != 2:
        raise ValueError(
            f"lnFs must be a 2-D array with shape (N_t, N_n) or (N_n, N_t), "
            f"got {lnFs.shape}"
        )

    if n_values is None:
        n_values = np.arange(
            param.n_start,
            param.n_end + 1,
            param.n_delta,
            dtype=int,
        )
    else:
        n_values = np.asarray(n_values, dtype=int)

    if n_values.ndim != 1 or len(n_values) == 0:
        raise ValueError("n_values must be a non-empty 1-D array")

    num_n = len(n_values)

    # 이 프로젝트의 solve()는 시간 축을 먼저 둔다. 참고 코드에서
    # 사용하는 (N_n, N_t) 형태도 바로 그릴 수 있게 허용한다.
    if lnFs.shape[1] == num_n:
        time_series = lnFs
    elif lnFs.shape[0] == num_n:
        time_series = lnFs.T
    else:
        raise ValueError(
            "one axis of lnFs must match the number of n modes "
            f"({num_n}), got {lnFs.shape}"
        )

    num_times = time_series.shape[0]
    if num_times < 2:
        raise ValueError("at least two time samples are required")

    ts = np.arange(num_times, dtype=float) * param.dt
    fit_start_index = min(
        int(np.ceil(0.8 * (num_times - 1))),
        num_times - 2,
    )
    fit_start_time = ts[fit_start_index]
    gammas_raw = np.empty(num_n, dtype=float)

    for i, n in enumerate(n_values):
        lnF = time_series[:, i]
        fit_mask = np.isfinite(lnF) & (ts >= fit_start_time)

        if np.count_nonzero(fit_mask) < 2:
            gammas_raw[i] = np.nan
            print(
                f"Warning: n={n} has fewer than two finite points in the "
                "fit interval; its growth rate is shown as NaN."
            )
            continue

        fit_times = ts[fit_mask]
        fit_values = lnF[fit_mask]
        design_matrix = np.column_stack(
            (fit_times, np.ones_like(fit_times))
        )
        gamma, _ = np.linalg.lstsq(
            design_matrix,
            fit_values,
            rcond=None,
        )[0]
        gammas_raw[i] = gamma

    gammas = growth_rate_in_lne_units(param, gammas_raw)

    rho_reference = 0.5
    q_reference = param.q0 + param.q1 * rho_reference**2
    kyrhois = (
        n_values.astype(float)
        * q_reference
        / rho_reference
        * param.rho_star
    )

    return n_values, kyrhois, gammas


def visualize_lnF(param, lnFs, n_values=None):
    """성장률을 계산하고 ``k_y rho_i``에 대해 그린다."""
    n_values, kyrhois, gammas = calculate_growth_rates(
        param,
        lnFs,
        n_values,
    )

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(
        kyrhois,
        gammas,
        "o-",
        label=r"Growth rate $\gamma L_n/v_{ti}$",
    )
    ax.set_title("Growth rates from time evolution")
    ax.set_xlabel(r"$k_y \rho_i$")
    ax.set_ylabel(r"Growth rate $\gamma L_n/v_{ti}$")

    ax_top = ax.secondary_xaxis("top")
    ax_top.set_xticks(kyrhois)
    ax_top.set_xticklabels([str(int(n)) for n in n_values], fontsize=8)
    ax_top.set_xlabel(r"Toroidal mode number $n$")

    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    plt.show()

    return gammas
