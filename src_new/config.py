from dataclasses import dataclass
from pathlib import Path

import yaml


@dataclass(frozen=True)
class ModeConfig:
    n_min: int
    n_delta: int
    n_max: int
    m_max: int

    r_mode_min: float
    r_mode_max: float
    
    kyrhoi_max: float


@dataclass(frozen=True)
class BasisConfig:
    N_p: int
    hermite_width: float
    width_rule: str

@dataclass(frozen=True)
class SolverConfig:
    method: str = "eigenvalue"

    eigen_solver: str = "iterative"
    k: int = 8

    integrator: str = "rk4"
    dt: float = 0.01
    N_steps: int = 1000

@dataclass(frozen=True)
class PhysicsConfig:
    rho_star: float
    R_over_a: float # aspect ratio A = R/a

    @property
    def epsilon(self) -> float: # inverse aspect ratio a/R = 1/A
        return 1.0 / self.R_over_a


@dataclass(frozen=True)
class GridConfig:
    r_min: float
    r_max: float

    panels: int
    order: int

    N_theta: int

    def __post_init__(self):
        if not 0 < self.r_min < self.r_max <= 1.0:
            raise ValueError(f"Expacted 0 < r_min < r_max <= 1.0")


@dataclass(frozen=True)
class ProfileConfig:
    rho_center: float
    w: float

    R_over_Ln: float
    R_over_LTe: float
    R_over_LTi: float
    Ti_over_Te: float

    q0: float
    q1: float

    
@dataclass(frozen=True)
class Config:
    mode: ModeConfig
    basis: BasisConfig
    solver: SolverConfig
    grid: GridConfig
    physics: PhysicsConfig
    profile: ProfileConfig


def load_config(path=Path(__file__).with_name("config.yaml")) -> Config:
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f) # {"grid": {"N_r": 256, "N_theta": 512}}

    return Config(
        mode=ModeConfig(**raw["mode"]),
        basis=BasisConfig(**raw["basis"]),
        physics=PhysicsConfig(**raw["physics"]),
        grid=GridConfig(**raw["grid"]),
        profile=ProfileConfig(**raw["profiles"]),
        solver=SolverConfig(**raw.get("solver", {})), # raw.get("solver", {}): yaml에 solver 항목이 없으면 기본값을 사용하도록 한다.
    )
