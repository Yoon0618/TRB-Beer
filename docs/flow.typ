#import "preamble.typ": *
#show: setup

= 수치 구현

== 큰 흐름

dF/dt = AF를 풀어야 함

F는 그냥 벡터고, 연산자 행렬 A가 필요함

행렬 A의 각 블록 행렬은 한 모멘트에 대한 연산자 행렬을 나타냄

연산자 행렬은 각 연산자 행렬들의 합임

연산자 행렬은 함수 내적으로 계산됨

함수 내적은 기저함수와 프로파일의 곱을 적분하여 계산함

*내적 계산이 사실상 이 코드의 핵심임.*

연산자를 O, 기저함수를 B, 어떤 함수를 P라고 하면 B와 P의 내적은 다음과 같이 정의한다.

$
O = braket(B, P) = 1/(4pi^2) integral_0^1 rho dif rho integral_0^(2pi) dif theta integral_0^(2pi) dif zeta B(rho, theta, zeta) P(rho, theta, zeta)
$

구해야 하는 연산자들의 예시는 다음과 같다.

$
  braket(k, tilde(nabla)^2_perp F) \
  braket(k, macron(D)^rho_"diff" (F)) \
  braket(k, omega_"di" F) \
  braket(k, macron(mu)_"neo" hat(Omega)_i^"neo") \
  braket(k, h rho_star/rho pdv(hat(p)_i, rho) (1/hat(T)pdv(tilde(phi), theta) - 1/hat(n)pdv(tilde(Omega)_i, theta))) \
  braket(p, h i m rho_star/rho (1/hat(n)_i pdv(tilde(Omega)_i, rho) - tilde(Omega)_i/hat(n)_i pdv(ln(hat(n)_i), rho)) tilde(p)_(i, m n)) \
$

이것은 매우 복잡한 작업이다... 그러니 일단 연산자들은 구현했다고 치고, 더미 연산자들로 둔 후 다른 부분들을 먼저 구현하자.

그러면 남은 것은 파라미터 로딩, 행렬 조립, 시간 적분, 데이터 저장 뿐이다.

파라미터 로딩은 `parameters.py`에서 담당한다.

행렬 조립은 `operators.py`에서 담당한다.

시간 적분(또는 고윳값 계산)은 `solver.py`에서 담당한다.

데이터 저장은 `io.py`에서 담당한다.

===


