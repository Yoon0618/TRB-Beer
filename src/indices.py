'''
연산자 계산을 위해 필요한 인덱스 집합들을 생성한다.

함수:
    build_indices(param):
        인덱스 집합들을 생성한다.
        입력: param (Parameter) - 인덱스 계산에 필요한 파라미터를 담고 있는 객체
        출력:
            mode_table:
                mode_table[k] = (n, m, p), where k is the index of the basis function.

            index_of_mode: 
                index_of_mode[n, m, p] = k, where k is the index of the basis function.
                존재하지 않는 모드이면 -1을 반환한다.

    test_kyrhoi(n, m, p):
        해당 모드가 kyrhoi 조건을 만족하는지 확인한다.
        입력: n, m, p (int) - 모드의 인덱스
        출력: bool

    rho_index_of_mode[n, m] = rho_mn_index, where rho_mn_index is the index of rho_mn in rs.
    rho_of_mode[n, m] = rho_mn, where q(rho_mn) = m/n

    q_index_of_mode[n, m] = q_mn_index, where q_mn_index is the index of q_mn in q_profile.
    q_of_mode[n, m] = q_mn, where q_mn = m/n

변수들:     
K: 총 (n, m, p) 모드의 개수
N_n: n 모드의 개수
N_m: m 모드의 개수
N_p: p 모드의 개수
ns = {N1, N2, ..., Nn}
ms = {1, 2, ..., Nm}
ps = {0, 1, ..., Np}

- mode index coupling map을 생성한다.

'''

import numpy as np

def find_rho_mn(q_mn, q_profile, rs):
    '''
    q(rho_mn) = m/n을 만족하는 rho_mn을 찾는다.

    q(r) - q_mn = 0을 가장 잘 만족하는 r을 찾는다.
    q_profile은 monotonic하다고 가정한다.
    '''

    rho_mn_index = int(np.argmin(np.abs(q_profile - q_mn))) # argmin은 가장 작은 index를 반환한다. 동률일 경우 가장 작은 index를 반환한다.
    rho_mn = rs[rho_mn_index]
    return rho_mn_index

def build_indices(param, profiles):
    kyrhoi_cut = param.kyrhoi_cut
    q_profile = profiles["q_profile"]
    q_min, q_max = np.min(q_profile), np.max(q_profile)
    rs = profiles["rs"]
    dqdr_profile = profiles["dqdr_profile"]

    ns = list(range(param.n_start, param.n_end + 1, param.n_delta))
    ms = list(range(1, param.m + 1))
    ps = list(range(param.p))

    RHO_LOW = 5/7 * param.p * param.w_0
    RHO_HIGH = 1 - 4/7 * param.p * param.w_0

    mode_table = [] # shape (K, 3) int ndarray, = [(n1, m1, p1), (n1, m1, p2), (n1, m2, p1) ..., (N, M, P)]
    index_of_mode = np.full((len(ns), len(ms), len(ps)), -1, dtype=int) # shape (N_n, N_m, N_p) int ndarray, 

    n_block_indices = [] # [ (110 111 112 120 121 122 ...), (210 211 212 ...), ...] shape (N_n)
    nm_block_indices = [] # [ (110 111 112 ...), (120 121 122 ...), ...] shape (N_n, N_m) list of list of int, where k_ij is the index of the basis function with n_i and m_j.

    rho_index_of_mode = np.full((len(ns), len(ms)), -1, dtype=int) 
    rho_of_mode = np.full((param.n_end + 1, param.m + 1), -1.0, dtype=float) 

    # q_index_of_mode = np.full((len(ns), len(ms)), -1, dtype=int) 
    q_of_mode = np.full((param.n_end + 1, param.m + 1), -1.0, dtype=float) 
    dqdr_of_mode = np.full((param.n_end + 1, param.m + 1), -1.0, dtype=float) 

    w_of_mode = np.full((param.n_end + 1, param.m + 1), -1.0, dtype=float)

    counter = 0

    for n in ns:
        for m in ms:
            q_mn = m/n

            # q_mn이 q_profile 범위 안에 있는지 확인한다.
            if q_mn < q_min or q_mn > q_max:
                continue
            
            # 모드의 반경 위치를 기록한다.
            rho_mn_index = find_rho_mn(q_mn, q_profile, rs)
            rho_mn = rs[rho_mn_index]

            # 모드가 kyrhoi 조건을 만족하는지 확인한다.
            if m/rho_mn * param.rhos0 > kyrhoi_cut:
                continue
            
            # 가장자리 근처의 모드는 폭을 조정해준다.
            if rho_mn < RHO_LOW:
                w_mn = 7/5 * rho_mn / param.p
            elif rho_mn > RHO_HIGH:
                w_mn = 7/4 * (1-rho_mn)/param.p
            else:
                w_mn = param.w_0
            
            # 모든 조건을 만족한 (n, m) 모드만 생성한다.
            for p in ps:
                mode_table.append((n, m, p))
                index_of_mode[ns.index(n), ms.index(m), ps.index(p)] = counter
                
                counter += 1
            
            rho_index_of_mode[n, m] = rho_mn_index
            rho_of_mode[n, m] = rho_mn
            # q_index_of_mode[n, m] = q_mn_index
            q_of_mode[n, m] = q_mn
            dqdr_of_mode[n, m] = dqdr_profile[rho_mn_index]
            w_of_mode[n, m] = w_mn

    # 추가적인 데이터 생성
    N_k = len(mode_table)


    return {
        "mode_table": mode_table,
        "index_of_mode": index_of_mode,
        "N_k": N_k,
        "rho_of_mode": rho_of_mode,
        "rho_index_of_mode": rho_index_of_mode,
        "q_of_mode": q_of_mode,
        "dqdr_of_mode": dqdr_of_mode,
    }
