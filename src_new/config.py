from dataclasses import dataclass
from math import isfinite
from numbers import Integral, Real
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

    max_panel_width: float
    order: int

    N_theta: int

    def __post_init__(self):
        if not 0 < self.r_min < self.r_max <= 1.0:
            raise ValueError("Expected 0 < r_min < r_max <= 1.0")
        width = self.max_panel_width
        if isinstance(width, bool) or not isinstance(width, Real) or not isfinite(width) or width <= 0:
            raise ValueError("max_panel_width must be a positive finite number.")
        for name, count in (("order", self.order), ("N_theta", self.N_theta)):
            if isinstance(count, bool) or not isinstance(count, Integral) or count < 1:
                raise ValueError(f"{name} must be a positive integer.")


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
class OperatorConfig:
    absOd_method: str | None = None


@dataclass(frozen=True)
class Config:
    mode: ModeConfig
    basis: BasisConfig
    solver: SolverConfig
    grid: GridConfig
    physics: PhysicsConfig
    profile: ProfileConfig
    operators: OperatorConfig


def load_config(path=Path(__file__).with_name("config.yaml")) -> Config:
    
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f)

    return config_from_dict(raw)

def config_from_dict(raw) -> Config:
    """
    딕셔너리에서 설정을 생성한다.

    현재 코드는 config를 npz로 저장하기 위해 dict로 변환하여 저장한다. 
    저장된 dict를 다시 Config 객체로 복원할 때 사용한다.
    """

    return Config(
        mode=ModeConfig(**raw["mode"]),
        basis=BasisConfig(**raw["basis"]),
        physics=PhysicsConfig(**raw["physics"]),
        grid=GridConfig(**raw["grid"]),
        profile=ProfileConfig(**raw["profile"]),
        operators=OperatorConfig(**raw.get("operators", {})),
        solver=SolverConfig(**raw.get("solver", {})),
    )
