import numpy as np
import time

# 코드 실행 과정을 아주 상세히 CLI로 남길 수 있게 하자.

'''
더미 함수를 몇개 만들어서 실제 코드를 흉내내며 간편하게 개발하자.
'''

def dummy(step: int, T):
    # for문을 step 수 만큼 T초 동안 돌린다.
    for i in range(step):
        time.sleep(T/step)

    # 더미 출력으로 0을 반환한다.
    print("asdf")
    return 0

def get_parameters(step, T):
    return dummy(step, T)

def calc_profiles(step, T):
    return dummy(step, T)
    
def calc_index_tables(step, T):
    return dummy(step, T)

def calc_operators(step, T):
    return dummy(step, T)

def construct_matrix(step, T):
    return dummy(step, T)

def solve_LF(step, T):
    return dummy(step, T)

def run():
    parameters = get_parameters(4, 0.1)

    profiles = calc_profiles(10000, 1)

    index_tables = calc_index_tables(10000, 2)

    operators = calc_operators(100000, 6)

    matrix = construct_matrix(100, 4)

    solution = solve_LF(10000, 8)

run()