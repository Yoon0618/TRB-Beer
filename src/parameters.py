from dataclasses import dataclass, field
import logging

logger = logging.getLogger(__name__)

@dataclass
class Parameters():
    # --------------------------------------------------------------------
    # Basis parameters
    basis: str # "hermite" or "bessel"
    n_start: int
    n_delta: int
    n_end: int
    m: int
    p: int

    # --------------------------------------------------------------------
    # Simulation parameters
    method: str # "eigenproblem", "time_evolution"
    dt: float # time step for time evolution method
    T: float # total simulation time for time evolution method
    N_steps: int = field(init=False)
    F0: float # initial perturbation amplitude for time evolution method
    r_start : float
    r_end : float
    r_num : int
    dr : float = field(init=False)
    theta_num : int

    # --------------------------------------------------------------------
    # Physics parameters
    rho_star : float # normalized reference Larmor radius
    kyrhoi_cut : float
    hermite_width : float # Hermite 기저 함수 폭 스케일
    w_0 : float = field(init=False) # Hermite 기저 함수 기본폭 w_0 = hermite_width * rhos0

    R_hat : float # R_hat = R/a, normalized major radius
    eps : float = field(init=False) # eps = a/R = 1/R_hat

    q_profile_type : str # "monotonic" or "reversed"
    q0 : float # q(r) = q0 + q1 * r^2
    q1 : float # 

    R_Lne : float
    R_Lte : float
    R_Lti : float
    tau : float # T_i/T_e

    # --------------------------------------------------------------------
    # Model parameters
    mu1 : float # viscosity coefficient
    mu2 : float # hyper-viscosity coefficient
    gyroaverage : float # turn on/off gyroaverage effect in J0 matrix. 1.0 means on, 0.0 means off.
    damping_glf : float # turn on/off GLF damping effect in D_glf matrix. 1.0 means on, 0.0 means off.
    damping_c : float # turn on/off additional damping effect in Dc matrix. 1.0 means on, 0.0 means off.
    a_5 : float
    b_5 : float
    a_iso : float
    b_iso : float
    
    # --------------------------------------------------------------------
    # output parameters
    suffix: str # file name suffix for saving images
    save_dir : str # directory to save results, relative to the current working directory
    file_name: str # 파일 저장 이름 형식

    def __post_init__(self):
        logger.info("post-initializing Parameters...")
        self.N_steps = int(round(self.T/self.dt))
        self.dr = 1/self.r_num # 분모에 -1을 해줘야 하나?
        self.w_0 = self.hermite_width * self.rho_star
        self.eps = 1/self.R_hat
        logger.info("Parameters post-initialization complete.")

