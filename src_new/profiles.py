import numpy as np
from numpy.typing import NDArray

from dataclasses import dataclass

from .config import ProfileConfig


@dataclass(frozen=True)
class ProfileModel:
    """
    반경 격자와 독립적인 평형 프로파일의 정의.
    """

    param: ProfileConfig
    epsilon: float

    def __post_init__(self):
        if self.param.R_over_LTe != self.param.R_over_LTi:
            raise ValueError("R/LTe != R/LTi is not implemented yet.")
    
    
    # Safety factor q
    def q(self, r):
        return self.param.q0 + self.param.q1 * r**2

    def r_of_q(self, q: float) -> float | None:
        r_square = (q - self.param.q0)/self.param.q1
        if r_square < 0:
            return None # There is no rational surface for this q
        
        return float(np.sqrt(r_square))


    # Equilibrium profile
    def _eq_profile(self, r, R_over_L):
        """
        sech^2 형태의 평형 프로파일을 정의한다.
        """
        p = self.param

        x = (r - p.rho_center)/p.w
        x0 = 0.0 # rho_s = rho_center for now

        return np.exp( - p.w * self.epsilon * R_over_L * (np.tanh(x) - np.tanh(x0)) )

    def _dln_eq_profile_dr(self, r, R_over_L):
        """
        sech^2 형태의 평형 프로파일의 로그 미분을 정의한다.
        """
        p = self.param

        x = (r - p.rho_center)/p.w

        return - self.epsilon * R_over_L * 1/np.cosh(x)**2

    def n_eq(self, r):
        return self._eq_profile(r, self.param.R_over_Ln)

    def Ti_eq(self, r):
        return self._eq_profile(r, self.param.R_over_LTi)

    def dln_n_eq_dr(self, r):
        return self._dln_eq_profile_dr(r, self.param.R_over_Ln)

    def dln_Ti_eq_dr(self, r):
        return self._dln_eq_profile_dr(r, self.param.R_over_LTi)

    # Sampling
    def sample(self, rs) -> ProfileArrays:
        rs = np.asarray(rs, dtype=np.float64)

        return ProfileArrays(
            q=self.q(rs),
            n_eq=self.n_eq(rs),
            Ti_eq=self.Ti_eq(rs),
            dln_n_dr=self.dln_n_eq_dr(rs),
            dln_Ti_dr=self.dln_Ti_eq_dr(rs),
        )


@dataclass(frozen=True)
class ProfileArrays:
    """
    반경 격자에서 평가한 평형 프로파일.

    각 배열의 shape = (len(rs),)
    """

    # 격자 위의 값, shape = (N_r,)
    q: NDArray[np.float64]
    n_eq: NDArray[np.float64]
    Ti_eq: NDArray[np.float64]

    # 격자 위의 로그 미분
    dln_n_dr: NDArray[np.float64]
    dln_Ti_dr: NDArray[np.float64]
