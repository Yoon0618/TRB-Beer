import numpy as np
from numpy.typing import NDArray

from dataclasses import dataclass

@dataclass(frozen=True)
class Grid:
    rs   : NDArray[np.float64]
    drs  : NDArray[np.float64]
    rdrs : NDArray[np.float64]

    thetas   : NDArray[np.float64]

def build_grid(config) -> Grid:
    grid = config.grid
    rs = np.linspace(grid.dr, 1.0, grid.N_r)
    trapezoidal_weights = np.concatenate((
        [0.5],
        np.ones(grid.N_r-2, dtype=np.float64),
        [0.5]
    ))
    drs = grid.dr * trapezoidal_weights
    rdrs = rs * drs

    thetas = np.linspace(0, 2*np.pi, grid.N_theta, endpoint=False)

    return Grid(
        rs=rs,
        drs=drs,
        rdrs=rdrs,
        thetas=thetas
    )


def panel_edges(r_min, r_max, panels, breaks):
    """
    주어진 구간 내에 breaks로 분할한다.
    너무 넓은 구간은 임계값 이하가 되도록 다시 분할한다.
    
    """

    # 타입 맞추기
    breaks = np.asarray(breaks, dtype=np.float64)

    # 유효한 점들만 선택한다.
    inside = breaks[
        (breaks > r_min) & (breaks < r_max)
    ]

    # 구간의 양 끝을 점들에 포함시키고, 오름차순 정렬한다.
    grid_points = np.unique(
        np.r_[r_min, inside, r_max]
    )

    # 최대 구간 길이를 계산한다.
    h_max = (r_max - r_min) / panels 

    for point_1, point_2 in zip(grid_points[:-1], grid_points[1:]):
        interval = point_2 - point_1

        if interval > h_max:
            """
            만약 interval = 2.5, h_max = 1.0 이라면,
            이 구간을 3개로 분할해야 한다. 즉, ceil(2.5/1.0) = 3 개로 분할한다.
            
            [p1, p2] -> [p1, p1 + h, p1 + 2h, p2] = 3개의 구간으로 분할
            linspace(p1, p2, 4) = [p1, p1 + h, p1 + 2h, p2] 로 4개를 만들고 필요한 중간의 두개만 취한다
            linspace(p1, p2, N_subpanels + 1)[1:-1] = [p1 + h, p1 + 2h]

            r_로 기존 grid_points에 추가한다.

            """
            N_subpanels = int(np.ceil(interval / h_max))

            # np.linspace(p1, p2, N_subpanels + 1) = [p1, p1 + h, p1 + 2h, ..., p2]
            grid_points = np.r_[grid_points, np.linspace(point_1, point_2, N_subpanels + 1)[1:-1]]

    return np.sort(grid_points) # 이미 정렬 되어 있을건데 굳이 해야하나?

def gauss_quadrature_points_weights(grid_points, order):
    """
    Gauss-Legendre 적분점과 가중치를 계산한다.

    rs는 최종적으로 우리가 함수값을 구해야 하는 반경 격자점이다.
    drs는 각 격자점에서의 적분 가중치이다.

    """

    # Gauss-Legendre 적분점과 가중치를 계산한다.
    x, w = np.polynomial.legendre.leggauss(order)

    """
    ex)
    x = [-0.774597, 0.0, 0.774597]
    w = [0.555556, 0.888889, 0.555556]
    """

    """
    GL 적분의 적분 구간은 [-1, 1] 이다. 따라서, [a, b] 구간으로 변환해야 한다.
    선형 변환하면 

    r = (b-a)/2 * x + (a+b)/2 = A * x + B
    dr = (b-a)/2 * dx = A * dx
    """

    # 각 구간에 대해서 반복문을 돌리지 않고 처리할 수 있다.
    # 각 구간에 대해서 order개의 적분점을 만들고, 이를 모두 합치면 된다.
    A = np.diff(grid_points)[:, None] / 2
    B = grid_points[:-1, None] + A

    rs = A * x + B
    drs = A * w

    return rs.ravel(), drs.ravel() # 1차원으로 펼쳐서 리턴한다.

def build_grid(config, breaks=()) -> Grid:
    g = config.grid

    edges = panel_edges(g.r_min, g.r_max, g.panels, breaks)

    rs, drs = gauss_quadrature_points_weights(edges, g.order)

    thetas = np.linspace(0, 2*np.pi, g.N_theta, endpoint=False)

    return Grid(
        rs=rs,
        drs=drs,
        rdrs=rs * drs,
        thetas=thetas
    )