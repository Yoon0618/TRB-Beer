import numpy as np

from src_new.config import load_config
from src_new.grid import build_grid
from src_new.operators import OperatorContext
from src_new.profiles import ProfileModel
from src_new.modes import build_modes
from src_new.basis import build_basis
from src_new import beer4
from src_new.solver import solve
    
config = load_config()

profile_model = ProfileModel(config.profile, config.physics.epsilon)

mode_groups = build_modes(config, profile_model)



results = {}

for n, modes in mode_groups.items():
    roots = 

    grid = build_grid(config, breaks=roots)

    profile_arrays = profile_model.sample(grid.rs)

    basis = build_basis(config, grid, modes)

    ctx = OperatorContext(
        config=config, 
        grid=grid, 
        pf_model=profile_model,
        pf_arr=profile_arrays, 
        basis=basis
    )

    ops = beer4.build_operators(ctx)
    gyro_ops = beer4.build_gyro_operators(ctx)

    model = beer4.build_model(ops, gyro_ops) # 즉석에서 클로저 계수를 지정하려면 입력에 closure=beer4.ClosureC(a_1=1.0, ...) 추가

    F0 = np.full((model.N_fields, basis.N_basis), 1e-6, dtype=np.complex128)
    
    result = solve(model.rhs, F0, config)

    results[n] = result

"""
위의 것들은 결국 연산자 적분을 위한 것임.

A_kk' ~ ∫ W_k(r) A W_k'(r) r dr ~ sum( W[k] * A_k' * W[k'] * r * dr )
W는 basis에서,
r, dr은 grid,
A가 profile이면 profiles에서 가져오면 됨.

데이터 형식은 어떻게 해야 좋을까?
"""


"""
solve를 위해 필요한 것은 결국 A, F0 뿐임.

F0는 사실상 문제가 안되고, A가 문제지.

A를 구하기 위해서는 
- 장 방정식
- 각 항을 구성하는 연산자
가 필요함.

연산자는 몇가지 버전이 있는데
1. 원본         partial_parallel = k_parallel               또는 abs(Omega_d)
2. 표현 Phi = Gamma_1 phi 또는 abs(Omega_d) ~ |k_theta cos theta + k_r sin theta)|
2. 행렬 표현     
3. 수치 구현     ~ k x

계층이 확실하지가 않다.

따라서 방정식, 연산자를 유연하게 바꿀 수 있게 하기 위해서

config에 연산자의 수치 선택 옵션을 넣는다(ex: local vs integral)

그리고 다음처럼 해주면
ops:
    K = build_K(config)
    K_n = build_K(weight=n_eq, config)
    G = build_G(config)

model:
    n_from_n = - K * n + G * V ...
    n_from_V = ...
나름 유연한 구조가 될 수 있을 것 같다.

다만 고민인 점은
1. 연산자와 방정식을 한 파일에서 다룰 것인지(실제 계산이 아니라 정의 부분)
2. 데이터 구조를 어떻게 할 것인지
이다.

개인적으로 
build_O 함수를 operators.py에 두고, model.py에서는 모델 클래스를 정의하고,
beer4.py에서 이 둘을 불러와서 위처럼 필요한_연산자들 = build_ops(), model = build_model(ops) 이런 식으로 하는 것이 깔끔할 것 같다.

이후 solver에서

solve(mdoel.rhs, F0, config) 만 넘기게 된다.


"""

# field_ops = build_field_operators(model, grid, profiles, basis)
# potential_ops = build_potential_operators(model, )

# A = assemble_system(model, field_ops, potential_ops)
# F0 = initial_state(model, config.initial_state)
# result = solve(A, F0, config.solver)

"""
solver를 어떻게 구성해야 할까? rhs는 LinearOperator를 사용하면 고윳값 구하는데도 바로 쓸 수 있을거다.

n 별로 분리하는 풀이와 솔버 설정에 따라 solver를 바꾸는 것을 지원해야 한다.
대충 이렇게 짤 수 있을 거다.

def solve(rhs, F0, config):
    if config.solver.type == "eigenvalue":
        solver = EigenvalueSolver(rhs, F0, config.solver)
    if config.solver.type == "rk2":
        solver = Rk2Solver(rhs, F0, config.solver)

    block_result = []
    for n in n_groups:
        block = blocks[n]
        block_result.append(solver(rhs[block], F0[block], config)) # rhs를 어떻게 슬라이싱하지?

    return Result(block_result)

"""