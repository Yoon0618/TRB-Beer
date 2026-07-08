import numpy as np
import matplotlib.pyplot as plt

# 진자 운동을 spectral method, fourier basis로 풀어보자. 나름 주기 운동이니, 푸리에가 적당할 것이다.

'''
사용할 기저는 다음과 같다:

theta(t) = sum_k theta_k exp(-i omega_k t)


'''
