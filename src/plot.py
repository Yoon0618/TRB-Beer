# 연산자 행렬을 시각화하는 함수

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

def visualize_lnF(param, lnFs, n_values=None):
    """
    시간 이력에서 n별 성장률을 계산하고 ``k_y rho_i``에 대해 그린다.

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
    numpy.ndarray
        ``n_values`` 순서의 문헌 단위 성장률
        ``gamma_physical * L_n / v_ti``. 피팅된 원시 기울기
        ``gamma_physical * a / v_ti``에는 ``R_hat / R_Lne``가 곱해진다.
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
            raise ValueError(
                f"n={n}: at least two finite points are required in the fit interval"
            )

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
