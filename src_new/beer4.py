import numpy as np

from dataclasses import dataclass

from .model import Model
from . import operators as ops
from . import gyro_operators as gops

class Operators():
    def __init__(self, ctx):
        self.n = ctx.pf.n_eq
        self.T = ctx.pf.Ti_eq

        self.K = ops.build_K(ctx)
        self.K_n = ops.build_K(ctx, weight=self.n)
        self.K_nT = ops.build_K(ctx, weight=self.n*self.T)

        self.absK = ops.build_absK(ctx)

        self.G = ops.build_G(ctx)
        self.G_n = ops.build_G(ctx, weight=self.n)
        self.G_nT = ops.build_G(ctx, weight=self.n*self.T)

        self.M_over_n = ops.build_M(ctx, weight=1.0/self.n)
        self.M_T_over_n = ops.build_M(ctx, weight=self.T/self.n)

        self.Od = ops.build_Od(ctx, weight=1.0)
        self.Od_over_T = ops.build_Od(ctx, weight=1.0/self.T)
        self.Od_T = ops.build_Od(ctx, weight=self.T)

class GyroOperators():
    def __init__(self, ctx):
        self.T = ctx.pf.Ti_eq
        self.n = ctx.pf.n_eq

        self.G1
        self.G2
        self.G3

@dataclass(frozen=True)
class Closure():
    a_1: float = 1.232
    a_2: float = -0.912
    a_3: float = -1.164
    a_4: float = 0.478
    a_5: float = 0.515

    b_1: float = 0.437
    b_2: float = 0.362
    b_3: float = 0.294
    b_4: float = -1.926
    b_5: float = -0.958

def build_operators(ctx):
    return Operators(ctx)

def build_gyro_operators(ctx):
    return GyroOperators(ctx)

def build_model(ops: Operators, gyro_ops: GyroOperators, closure: Closure) -> Model:
    name = "beer4"
    fields = ("n", "V", "P_par", "P_perp")

    o = ops
    g = gyro_ops
    c = closure

    sqrt_2_over_pi = np.sqrt(2/np.pi)

    # n_from_n = 0
    n_from_V = -1j * o.K_n + o.G_n
    n_from_P_par = -o.Od_over_T
    n_from_P_perp = -o.Od_over_T
    n_from_phi = ( o.Os_n_over_T - 2 * o.Od_n_over_T ) @ g.G1 + ( o.Os_eta_n_over_T - o.Od_n_over_T ) @ g.G2

    V_from_n = o.G_T_over_n
    V_from_V = -( 4 + 2 * c.b_5 ) * o.Od - 2 * c.a_5 * o.absOd
    V_from_P_par = -1j * o.K_over_n + o.G_over_n
    V_from_P_perp = - o.G_over_n
    V_from_phi = -1j * o.K @ g.G1 - o.G @ g.G2

    P_par_from_n = 4 * o.Od_T + 2 * sqrt_2_over_pi * o.absK_TsqrtT + 2 * ( c.a_1 + c.a_2 ) * o.absOd_T + 2 * ( c.b_1 + c.b_2 ) * o.Od_T
    P_par_from_V = -3j * o.K_nT + 3 * o.G_nT
    P_par_from_P_par = -7 * o.Od - 2 * sqrt_2_over_pi * ( o.absK_sqrtT + 1j*o.G_sqrtT_sgnK ) - 2 * c.a_1 * o.absOd - 2 * c.b_1 * o.Od
    P_par_from_P_perp = - o.Od + 2j * sqrt_2_over_pi * o.G_sqrtT_sgnK - 2 * c.a_2 * o.absOd - 2 * c.b_2 * o.Od
    P_par_from_phi = ( o.Os_n + o.Os_eta_n - 4 * o.Od_n ) @ g.G1 + ( o.Os_eta_n - o.Od_n + 2j * sqrt_2_over_pi * o.G_nsqrtT_sgnK ) @ g.G2

    P_perp_from_n = 3 * o.Od_T + sqrt_2_over_pi * o.absK_TsqrtT + 2j * o.G_TsqrtT_sgnK + 2 * ( c.a_3 + c.a_4 ) * o.absOd_T + 2 * ( c.b_3 + c.b_4 ) * o.Od_T
    P_perp_from_V = -1j * o.K_nT + 2 * o.G_nT
    P_perp_from_P_par = - o.Od - c.a_3 * o.absOd - c.b_3 * o.Od
    P_perp_from_P_perp = -5 * o.Od - sqrt_2_over_pi * ( o.absK_sqrtT + 2j*o.G_sqrtT_sgnK ) - 2 * c.a_4 * o.absOd - 2 * c.b_4 * o.Od
    P_perp_from_phi = o.Os_n @ ( g.G1 + g.G2 ) + o.Os_eta_n @ ( g.G1 + 2 * g.G2 + g.G3 ) - o.Od_n @ ( 3 * g.G1 + 4 * g.G2 + g.G3 ) - sqrt_2_over_pi * ( o.absK_nsqrtT + 2j * o.G_nsqrtT_sgnK ) @ g.G2
    
    def sub_fields(F):
        n, V, P_par, P_perp = F

        T_par = o.M_over_n @ P_par - o.M_T_over_n @ n
        T_perp = o.M_over_n @ P_perp - o.M_T_over_n @ n
        phi = ...

        return T_par, T_perp, phi
    
    def rhs(F):
        n, V, P_par, P_perp = F
        T_par, T_perp, phi = sub_fields(F)

        dn = n_from_V @ V + n_from_P_par @ P_par + n_from_P_perp @ P_perp + n_from_phi @ phi
        dV = V_from_n @ n + V_from_V @ V + V_from_P_par @ P_par + V_from_P_perp @ P_perp + V_from_phi @ phi
        dP_par = P_par_from_n @ n + P_par_from_V @ V + P_par_from_P_par @ P_par + P_par_from_P_perp @ P_perp + P_par_from_phi @ phi
        dP_perp = P_perp_from_n @ n + P_perp_from_V @ V + P_perp_from_P_par @ P_par + P_perp_from_P_perp @ P_perp + P_perp_from_phi @ phi

        return np.stack([dn, dV, dP_par, dP_perp])

    def rhs_test(F):
        return np.stack([
            -1j * o.K @ field for field in F
        ])
    
    return Model(
        name=name,
        fields=fields,
        rhs=rhs,
        rhs_test=rhs_test,
        sub_fields=sub_fields
    )

