# 연산자 행렬을 시각화하는 함수

import matplotlib.pyplot as plt
import numpy as np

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
