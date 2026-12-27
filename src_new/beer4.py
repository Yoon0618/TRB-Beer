import numpy as np

from dataclasses import dataclass


from .model import Model
from . import operators as ops
from . import gyro as gops
from .absOd import build_absOd_log_derivative, build_absOd_matrix_abs


class Operators():
    def __init__(self, ctx):
        n = ctx.pf_arr.n_eq
        T = ctx.pf_arr.Ti_eq
        sqrtT = np.sqrt(T)

        self.K = ops.build_K(ctx)
        self.K_over_n = ops.build_K(ctx, weight=1.0/n)
        self.K_n = ops.build_K(ctx, weight=n)
        self.K_nT = ops.build_K(ctx, weight=n*T)

        self.absK = ops.build_absK(ctx)
        self.absK_sqrtT = ops.build_absK(ctx, weight=sqrtT)
        self.absK_TsqrtT = ops.build_absK(ctx, weight=T*sqrtT)
        self.absK_nsqrtT = ops.build_absK(ctx, weight=n*sqrtT)

        self.M_over_n = ops.build_M(ctx, weight=1.0/n)
        self.M_T_over_n = ops.build_M(ctx, weight=T/n)

        self.Os = ops.build_Os(ctx, weight=1.0)
        self.Os_n = ops.build_Os(ctx, weight=n)
        self.Os_n_over_T = ops.build_Os(ctx, weight=n/T)
        self.Os_eta_n = ops.build_Os(ctx, weight=n, with_eta=True)
        self.Os_eta_n_over_T = ops.build_Os(ctx, weight=n/T, with_eta=True)

        self.G = ops.build_G(ctx)
        self.G_over_n = ops.build_G(ctx, weight=1.0/n)
        self.G_T_over_n = ops.build_G(ctx, weight=T/n)
        self.G_n = ops.build_G(ctx, weight=n)
        self.G_nT = ops.build_G(ctx, weight=n*T)

        self.G_sqrtT_sgnK = ops.build_G(ctx, weight=sqrtT, with_signK=True)
        self.G_TsqrtT_sgnK = ops.build_G(ctx, weight=T*sqrtT, with_signK=True)
        self.G_nsqrtT_sgnK = ops.build_G(ctx, weight=n*sqrtT, with_signK=True)


        self.Od = ops.build_Od(ctx, weight=1.0)
        self.Od_over_T = ops.build_Od(ctx, weight=1.0/T)
        self.Od_T = ops.build_Od(ctx, weight=T)
        self.Od_n = ops.build_Od(ctx, weight=n)
        self.Od_n_over_T = ops.build_Od(ctx, weight=n/T)

        method = ctx.config.operators.absOd_method

        if method == "log_derivative":
            self.absOd, self.absOd_T = build_absOd_log_derivative(ctx)
        elif method == "matrix_abs":
            self.absOd, self.absOd_T = build_absOd_matrix_abs(
                ctx, self.Od_over_T
            )
        else:
            raise ValueError(f"Unknown absOd_method: {method!r}")


class GyroOperators():
    def __init__(self, ctx):
        T = ctx.pf_arr.Ti_eq
        tau = ctx.config.profile.Ti_over_Te

        L = gops.build_L_blocks(ctx)
        L_T = gops.build_L_blocks(ctx, weight=T)
        b = -L_T

        G1, G2, G3, R_phi = gops.build_gyro_blocks(b, tau)

        self.L = gops.assemble(L)
        self.L_T = gops.assemble(L_T)
        self.G1 = gops.assemble(G1)
        self.G2 = gops.assemble(G2)
        self.G3 = gops.assemble(G3)

        self.R_phi = gops.assemble(R_phi)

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

def build_model(ops: Operators, gyro_ops: GyroOperators, closure: Closure | None = None) -> Model:
    name = "beer4"
    fields = ("n", "V", "P_par", "P_perp")

    o = ops
    g = gyro_ops
    c = Closure() if closure is None else closure # 클로저 계수를 사용자가 지정하지 않으면 기본값을 사용한다.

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

    P_perp_from_n = 3 * o.Od_T + sqrt_2_over_pi * ( o.absK_TsqrtT + 2j * o.G_TsqrtT_sgnK ) + 2 * ( c.a_3 + c.a_4 ) * o.absOd_T + 2 * ( c.b_3 + c.b_4 ) * o.Od_T
    P_perp_from_V = -1j * o.K_nT + 2 * o.G_nT
    P_perp_from_P_par = - o.Od - 2 * c.a_3 * o.absOd - 2 * c.b_3 * o.Od
    P_perp_from_P_perp = -5 * o.Od - sqrt_2_over_pi * ( o.absK_sqrtT + 2j*o.G_sqrtT_sgnK ) - 2 * c.a_4 * o.absOd - 2 * c.b_4 * o.Od
    P_perp_from_phi = o.Os_n @ ( g.G1 + g.G2 ) + o.Os_eta_n @ ( g.G1 + 2 * g.G2 + g.G3 ) - o.Od_n @ ( 3 * g.G1 + 4 * g.G2 + g.G3 ) - sqrt_2_over_pi * ( o.absK_nsqrtT + 2j * o.G_nsqrtT_sgnK ) @ g.G2
    
    def sub_fields(F):
        n, V, P_par, P_perp = F

        T_par = o.M_over_n @ P_par - o.M_T_over_n @ n
        T_perp = o.M_over_n @ P_perp - o.M_T_over_n @ n

        # 준중성식의 우변
        S = (
            o.M_T_over_n @ (g.G1 @ n)
            + g.G2 @ T_perp 
        )

        phi = g.R_phi @ S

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
        # rhs_test=rhs_test,
        sub_fields=sub_fields
    )

