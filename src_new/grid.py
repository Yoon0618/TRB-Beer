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