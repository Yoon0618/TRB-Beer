import numpy as np

def build_operators(param, profiles, indices):
    # 일단 가장 간단한 연산자인 k_parallel 연산자를 구현해보자.
    
    # 필요한 변수들을 가져온다.
    mode_table = indices["mode_table"]
    q_of_mode = indices["q_of_mode"]
    dqdr_of_mode = indices["dqdr_of_mode"]

    # 해당 연산자를 초기화한다.
    k_parallel = np.zeros((len(mode_table), len(mode_table)), dtype=complex)

    # 각 모드에 대해 k_parallel 연산자를 계산한다.
    for k1 in mode_table:
        n1, m1, p1 = k1
        for k2 in mode_table:
            n2, m2, p2 = k2
            
            kappa = m1/param.R * param.w_mn / q_of_mode[n1, m1]**2 * dqdr_of_mode[n1, m1]

            if n1 == n2 and m1 == m2 and p1 - 1 == p2:
                k_parallel[k1, k2] += -kappa * ( np.sqrt(p1/2))

            elif n1 == n2 and m1 == m2 and p1 + 1 == p2:
                k_parallel[k1, k2] += -kappa * ( np.sqrt((p1 + 1)/2))

    return {"k_parallel": k_parallel}