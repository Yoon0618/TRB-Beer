import numpy as np
from scipy import sparse

from .operators import OperatorContext, project

# def build_L(ctx: OperatorContext, local_weight: Callable =None):
#     """
#     delta pp, delta p-2 p', delta p+2 p'으로 구성되어, 한 n m 블록 안에서 3개의 "대각선"을 가진다.

#     따라서 각 대각선을 계산한 후, scipy.sparse.diags를 이용하여 원하는 행렬을 얻을 수 있다.

#     이 행렬은 대칭 행렬이므로 실제로는 main 대각선과 side 대각선 2개만 계산하면 된다.

#     weight의 경우, 이 연산자는 local 근사된 형태로 얻어졌기에 계산에 적분을 사용하지 않는다. 
#     대신 모드 반지름에서의 물리량만 필요하다.
#     따라서, 모드 반지름을 받아 weight를 계산하는 함수를 인자로 받는다.
#     """

#     bss = ctx.basis
#     rho_star = ctx.config.physics.rho_star

#     blocks = []
#     for mode, block, w in zip(bss.modes, bss.blocks, bss.widths, strict=True):
#         N_p = block.stop - block.start
#         p = np.arange(N_p, dtype=np.float64)

#         coeff = rho_star**2 / w**2

#         if local_weight is not None:
#             coeff *= local_weight(mode.r)
        

#         #delta pp'
#         main_diag = - ( ( mode.m*w/mode.r )**2 + p + 0.5 )

#         L_block = sparse.diags(main_diag, format="csr")

#         # delta p-2p' & delta p+2p'
#         if N_p > 2: # side diagonal 성분은 N_p > 2일 때만 있으므로.
#             p_side = p[:-2]

#             side_diag = 0.5*np.sqrt( (p_side + 1) * (p_side + 2) )

#             L_block += sparse.diags(
#                 [side_diag, side_diag], 
#                 offsets=[-2, 2], 
#                 format="csr"
#             )

#         blocks.append(coeff * L_block)

#     return sparse.block_diag(blocks, format="csr")



def build_L_blocks(ctx: OperatorContext, weight=1.0):
    """
    기존의 직교성을 이용한 L 연산자의 정의는 최종적으로 우리가 필요로 하는 자이로 연산자에 적합하지 않다.
    왜냐하면, b = - L_T 이므로 온도 프로파일을 국소 근사해야 기존 삼중 대각 구조가 유지된다.
    
    하지만 결국 우리는 b의 역행렬로 자이로 연산자를 정의하며, 이 자이로 연산자에 p-dense 연산자를 곱하기도 하므로, 장점이 희석된다.

    따라서, 처음부터 L 연산자를 직접 적분으로 정의한다.

    원통 좌표계 라플라시안으로부터 

    L = rho_*^2 [ (x^2 - 2p - 1)/w^2 - (m^2-1/4)/r^2 ]

    """

    bss = ctx.basis
    rho_star = ctx.config.physics.rho_star
    grid = ctx.grid

    coeff = rho_star**2

    blocks = []
    
    for mode, block, w in zip(bss.modes, bss.blocks, bss.widths, strict=True):
        W = bss.W[block]

        N_p, N_r = W.shape
        p = np.arange(N_p, dtype=np.float64)
        p = p[:, None] # (N_p, 1) shape으로 만들어서 브로드캐스팅 가능하게 한다.

        x = (grid.rs - mode.r) / w
        radial_term = ( (x**2 - 2*p - 1) / w**2 )

        angluar_term = (mode.m**2 - 0.25) / grid.rs**2

        LW = weight * coeff * (radial_term - angluar_term) * W

        L_block = project(W, LW, measure=grid.rdrs)

        blocks.append(L_block)

    return np.stack(blocks)


def build_gyro_blocks(b, tau):
    """
    b: pxp 행렬의 스택.
    """
    I = np.eye(b.shape[-1])

    G1 = np.linalg.inv(I + b/2)

    G2 = G1 @ G1 - G1

    G3 = G2 @ (2*G1 - I)

    R_phi = np.linalg.solve(
        tau*I + (1 + tau)*b,
        I + b,
    )

    return G1, G2, G3, R_phi


def assemble(blocks):
    """
    blocks: (N_blocks, N_p, N_p) shape의 3차원 배열.
    출력은 이들을 대각 블록으로 갖는 (N_blocks*N_p, N_blocks*N_p) shape의 2차원 배열.
    """
    return sparse.block_diag(blocks, format="csr")