import numpy as np
from scipy import sparse

from .operators import OperatorContext, project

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