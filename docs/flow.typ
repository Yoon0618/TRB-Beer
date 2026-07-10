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

시간 적분(또는 고윳값 계산)은 `solvers.py`에서 담당한다.

데이터 저장은 `io.py`에서 담당한다.

== 각 파일별 구체적인 스펙

=== `run.py`

실행 인자를 전달받고 계산에 필요한 함수들을 하나씩 호출하여 최종적으로 결과 저장까지 한 곳에서 관리함

=== `parameters.py`

연산자 연산에 필요한 파라미터가 확정되지 않았지만, 필수적으로 필요한 파라미터들을 `param` dataclass에 저장하도록 만들자.

=== `profiles.py`

연산자 연산에 필요한 프로파일을 만든다.

벤치마크를 위해, cyclon base case의 프로파일을 사용한다.

각 평형 프로파일들, q, 이들의 도함수가 rho의 함수로 필요하다.

=== `indices.py`

연산자 연산에 필요한 인덱스 집합들을 만든다.

=== `operators.py`

수행하는 역할은 크게 두가지이다.

- 내적 계산을 통한 연산자 만들기

- 연산자를 결합하여 최종 행렬 A 만들기

전자는 일단 미루고, 후자만 구현한다.

=== `solvers.py`

행렬 A와 파라미터들을 받아 solution을 생성한다.

솔버의 종류는 RK2, eigensolver 두가지이다.

=== `io.py` 

파일 입출력을 담당한다.

이전 run에서 이어서 계산할 수 있도록 불러오거나, run 결과를 저장한다.

== Flow chart

시작단계

arg를 받는게 시작. 

