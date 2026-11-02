#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/quill:0.7.3": *

// preamble의 템플릿과 사용자 정의 markrect를 실제로 가져옴
#import "preamble.typ": setup, markrect, markul, markhl

#let gradpa = $grad_parallel$
#let varlap = $hat(nabla)^2_perp$
#let vvarlap = $hat(hat(nabla))^2_perp$
#show math.equation: it => { // 각진 v를 기본으로 설정
  show regex("v"): math.upright
  it
}

#let vup(x) = vb(math.upright(x)) // vb + upright

// preamble의 set/show 규칙을 이 문서 전체에 적용
#show: setup

#outline()

사용하는 수학들을 정리한 문서.

= Model

== Fluid equations

=== Original equations

- density equation

$
  dv(n, t) 
  + [ 1/2 varlap vb(v)_Psi ] dot grad T_perp
  + B gradpa u_parallel/B 
  - ( 1 + eta_perp 1/2 varlap ) i omega_* Psi 
  + ( 2 + 1/2 varlap ) i omega_d Psi
  + i omega_d ( p_parallel + p_perp )
  = 0
$

- parallel velocity equation

  $
    dv(u_parallel, t) 
    + B gradpa p_parallel/B 
    + gradpa Psi
    + ( p_perp + 1/2 varlap Psi ) gradpa ln B
    + 4 i omega_d u_parallel
    + 2 abs(omega_d) nu_5 u_parallel
    = 0
  $

- parallel pressure equation

$
  dv(p_parallel, t) 
  + [ 1/2 varlap vb(v)_Psi ] dot grad T_perp
  + ( ( 3 + beta_parallel ) k_parallel^2) / ( sqrt(2) D_parallel abs(k_parallel) + nu_(i i) ) T_parallel
  + 3 gradpa u_parallel
  - u_parallel gradpa ln B
  - ( 1 + eta_parallel + eta_perp 1/2 varlap ) i omega_* Psi \
  + ( 4 + 1/2 varlap ) i omega_d Psi
  + i omega_d ( 7 p_parallel + p_perp - 4 n )
  + 2 abs(omega_d) ( nu_1 T_parallel + nu_2 T_perp )
  = - 2/3 nu_(i i) ( p_parallel - p_perp )
$

- perpendicular pressure equation

$
  dv(p_perp, t) 
  + [ 1/2 varlap vb(v)_Psi ] dot grad p_perp
  + [ vvarlap vb(v)_Psi ] dot grad T_perp
  + k_parallel^2 / ( sqrt(2) D_perp abs(k_parallel) + nu_(i i) ) ( T_perp + 1/2 varlap Psi ) \
  + B^2 gradpa (u_parallel/B^2)
  - ( 1 + 1/2 varlap + eta_perp ( 1 + 1/2 varlap + vvarlap ) ) i omega_* Psi \
  + ( 3 + 3 1/2 varlap + vvarlap ) i omega_d Psi
  + i omega_d ( 5 p_perp + p_parallel - 3 n )
  + 2 abs(omega_d) ( nu_3 T_parallel + nu_4 T_perp )
  = 1/3 nu_(i i) ( p_parallel - p_perp )
$

where

$n$, perturbed guding center density, 
$u_parallel$, parallel velocity,
$p_parallel$, parallel pressure,
$p_perp$, perpendicular pressure.


$
  1/2 varlap Psi = b pdv(Gamma_0^(1\/2) , b) Phi \
  vvarlap Psi = b pdv(, b, 2) (b Gamma_0^(1\/2)) Phi
$

$
  nu_j equiv nu_(j r) + i abs(omega_d)/omega_d nu_(j i) \
  nu_1 = \
  ...
$

- Notataion
- Normalization
=== Linearized equations

대부분의 항은 이미 선형이다. 비선형항은 $Psi$와 $F$의 곱으로 이루어진 항들이다:

$
  dv(F, t) = pdv(F, t) + vb(v)_Psi dot grad F \
  [ 1/2 varlap vb(v)_Psi ] dot grad F \
  [ vvarlap vb(v)_Psi ] dot grad F \
$

따라서 선형화된 방정식은 다음과 같다.

- Linearized density equation

$
  pdv(n, t) 
  + B gradpa u_parallel/B 
  - ( 1 + eta_perp 1/2 varlap ) i omega_* Psi 
  + ( 2 + 1/2 varlap ) i omega_d Psi
  + i omega_d ( p_parallel + p_perp )
  = 0
$

- Linearized parallel velocity equation

$
  pdv(u_parallel, t) 
  + B gradpa p_parallel/B 
  + gradpa Psi
  + ( p_perp + 1/2 varlap Psi ) gradpa ln B
  + 4 i omega_d u_parallel
  + 2 abs(omega_d) nu_5 u_parallel
  = 0
$

- Linearized parallel pressure equation

$
  pdv(p_parallel, t) 
  + ( ( 3 + beta_parallel ) k_parallel^2 ) / ( sqrt(2)D_parallel abs(k) + nu_(i i) ) T_parallel
  + 3 gradpa u_parallel
  - u_parallel gradpa ln B
  - ( 1 + eta_parallel + eta_perp 1/2 varlap ) i omega_* Psi \
  + ( 4 + 1/2 varlap ) i omega_d Psi
  + i omega_d ( 7 p_parallel + p_perp - 4 n )
  + 2 abs(omega_d) ( nu_1 T_parallel + nu_2 T_perp )
  = - 2/3 nu_(i i) ( p_parallel - p_perp )
$

- Linearized perpendicular pressure equation

$
  pdv(p_perp, t) 
+ k_parallel^2 / ( sqrt(2) D_perp abs(k_parallel) + nu_(i i) ) ( T_perp + 1/2 varlap Psi )
  + B^2 gradpa (u_parallel/B^2)
  - ( 1 + 1/2 varlap + eta_perp ( 1 + 1/2 varlap + vvarlap ) ) i omega_* Psi \
  + ( 3 + 3 1/2 varlap + vvarlap ) i omega_d Psi
  + i omega_d ( 5 p_perp + p_parallel - 3 n )
  + 2 abs(omega_d) ( nu_3 T_parallel + nu_4 T_perp )
  = 1/3 nu_(i i) ( p_parallel - p_perp )
$

=== Equation simplification

+ Spectral method를 적용하기 편한 형태로 계수와 연산자들을 정리한다.

$
  B gradpa F/B = gradpa F - F gradpa ln B
$

$
  B^2 gradpa (F/B^2) = gradpa F - 2 F gradpa ln B
$

$
  beta_parallel equiv (32-9pi)/(3pi-8), quad
  D_parallel equiv 2sqrt(pi)/(3pi-8), quad
  D_perp equiv sqrt(pi)/2
$

$
  3 + beta_parallel = 3 + (32-9pi)/(3pi-8) = (9pi-24 + 32 - 9pi)/(3pi-8) = 8/(3pi-8) \
  ( 3 + beta_parallel ) / ( sqrt(2) D_parallel abs(k_parallel) + nu_(i i) ) 
  = 8/(3pi-8) / ( sqrt(2) 2 sqrt(pi)/(3pi-8) abs(k_parallel) + nu_(i i) ) 
  = 8/(3pi-8) / ( sqrt(8 pi)/(3pi-8) abs(k_parallel) + nu_(i i) )
  = 1/( sqrt(pi/8) abs(k_parallel) + (3pi-8)/8 nu_(i i) )
$

$
  1/( sqrt(2) D_perp abs(k_parallel) + nu_(i i) ) = 1/( sqrt(2) sqrt(pi)/2 abs(k_parallel) + nu_(i i) ) = 1/( sqrt(pi/2) abs(k_parallel) + nu_(i i) )
$



=== 각 연산자를 짧게 이름 붙여 정리해보자.

Let

$
  gradpa equiv - i k_parallel \
  1/2 varlap Psi equiv (Gamma_1 - 1) Psi\
  1/2 varlap i omega_* Psi equiv (Gamma_1 - 1) i omega_* Psi \
  1/2 varlap i omega_d Psi equiv (Gamma_1 - 1) i omega_d Psi \
  ( ( 3 + beta_parallel ) k_parallel^2 ) / ( sqrt(2)D_parallel abs(k) + nu_(i i) ) equiv Q_parallel \
  k_parallel^2 / ( sqrt(2) D_perp abs(k_parallel) + nu_(i i) )  equiv Q_perp \
  gradpa ln B equiv G \
  vvarlap Psi equiv 2(Gamma_1 + 1)^2 Psi \
  vvarlap i omega_* Psi equiv 2(Gamma_1 + 1)^2 i omega_* Psi \
  vvarlap i omega_d Psi equiv 2(Gamma_1 + 1)^2 i omega_d Psi \
$

- density equation

$
  pdv(n, t)
  + i k_parallel u_parallel
  + G u_parallel
  - i omega_* Psi
  + eta_perp (Gamma_1 - 1) i omega_* Psi
  + 2 i omega_d Psi
  + (Gamma_1 - 1) i omega_d Psi
  + i omega_d ( p_parallel + p_perp )
  = 0
$

- parallel velocity equation

$
  pdv(u_parallel, t)
  + i k_parallel p_parallel
  + G p_parallel
  + i k_parallel Psi
  + G p_perp
  + G (Gamma_1 - 1) Psi
  + 4 i omega_d u_parallel
  + 2 abs(omega_d) nu_5 u_parallel
  = 0
$

$
  pdv(p_parallel, t)
  + Q_parallel T_parallel
  + 3 i k_parallel u_parallel
  - G u_parallel
  - ( 1 + eta_parallel ) i omega_* Psi
  - eta_perp (Gamma_1 - 1) i omega_* Psi \
  + 4 i omega_d Psi
  + (Gamma_1 - 1) i omega_d Psi
  + i omega_d ( 7 p_parallel + p_perp - 4 n )
  + 2 abs(omega_d) ( nu_1 T_parallel + nu_2 T_perp )
  = - 2/3 nu_(i i) ( p_parallel - p_perp )
$

- perpendicular pressure equation

$
  pdv(p_perp, t)
  + Q_perp ( T_perp + (Gamma_1 - 1) Psi )
  + i k_parallel u_parallel
  - 2 G u_parallel
  - ( 1 + eta_perp ) i omega_* Psi
  - ( 1 + eta_perp ) (Gamma_1 - 1) i omega_* Psi
  - eta_perp 2 (Gamma_1 + 1)^2 i omega_* Psi \
  + 3 i omega_d Psi
  + 3 (Gamma_1 - 1) i omega_d Psi
  + 2 (Gamma_1 + 1)^2 i omega_d Psi
  + i omega_d ( 5 p_perp + p_parallel - 3 n )
  + 2 abs(omega_d) ( nu_3 T_parallel + nu_4 T_perp )
  = 1/3 nu_(i i) ( p_parallel - p_perp )
$

이제 변수별로 정리하면

$
  &pdv(n, t) = () &n + () &u_parallel + () &p_parallel + () &p_perp + () &Psi \
  &pdv(u_parallel, t) = () &n + () &u_parallel + () &p_parallel + () &p_perp + () &Psi \
  &pdv(p_parallel, t) = () &n + () &u_parallel + () &p_parallel + () &p_perp + () &Psi + Q_parallel T_parallel \
  &pdv(p_perp, t) = () &n + () &u_parallel + () &p_parallel + () &p_perp + () &Psi + Q_perp T_perp \
$

- Padé approximation of $Gamma_0^(1\/2)$

Padé approximation으로 $Gamma_0^(1\/2)$를 근사하면 FLR 효과를 간단하게 표현할 수 있다. $Gamma_1 equiv Gamma_0^(1\/2)$로 정의하자.

$
  Gamma_1 = Gamma_0^(1\/2) approx (1+b\/2)^(-1)
$

$
  b pdv(Gamma_1 , b) = - b/2 1/(1+b\/2)^2 = - Gamma_1 b/2 1/(1+b\/2) = - Gamma_1 (-1 + 1 + b/2)/(1+b\/2) = - Gamma_1 ( -Gamma_1 + 1 ) = Gamma_1 ( Gamma_1 - 1)
$

$
  b pdv(, b, 2) (b Gamma_1) = b pdv(, b) (Gamma_1 + b pdv(Gamma_1, b)) = b pdv(, b) (Gamma_1 + Gamma_1^2 - Gamma_1) = 2 b Gamma_1 pdv(Gamma_1, b) = 2 Gamma_1^2 ( Gamma_1 - 1 ) = 2 Gamma_1^2 ( Gamma_1 - 1 )
$
$
  1/2 varlap Psi = b pdv(Gamma_1 , b) Phi = Gamma_1 ( Gamma_1 - 1) Phi = ( Gamma_1 - 1 ) Psi "or" = Gamma_2 Phi\
  vvarlap Psi = b pdv(, b, 2) (b Gamma_1) Phi = 2 Gamma_1 ( Gamma_1 + 1 )^2 Phi = 2 ( Gamma_1 + 1 )^2 Psi "or" Gamma_3 Phi
$

where $Gamma_2 equiv Gamma_1 ( Gamma_1 - 1), Gamma_3 equiv 2 Gamma_1 ( Gamma_1 + 1 )^2$


== Gyrokinetic Poisson equation

gyro center density의 준중성 조건은 다음과 같다:

$
  n_e = n/(1+b/2) - b 1/2 1/(1+b/2)^2 T_perp + (Gamma_0 - 1) Phi
$

전자의 단열 반응을 가정하자.

$
  n_e = tau ( Phi - chevron.l Phi chevron.r )
$

where $tau equiv T_(i 0)\/T_(e 0)$ and $chevron.l Phi chevron.r$ is a flux surface average of $Phi$.

Zonal flow가 없으면 $chevron.l Phi chevron.r = 0$이다.

그러면 $n$과 $T_perp$가 주어지면 $Phi$를 구할 수 있다.

$
  tau Phi = Gamma_1 n + Gamma_2 T_perp + ( Gamma_1 - 1 ) Phi \
  ( tau - Gamma_1 + 1 ) Phi = Gamma_1 n + Gamma_2 T_perp
$

여기서 $Gamma_0$는 $Gamma_1^2$로 근사한다.

// T를 p와 n으로 나타내기?
== Toroidal closure

Spectral method를 위한 $abs(omega_d)$ 연산자를 구현해야 한다.

먼저, 주어진 정보는 다음과 같다:

#image("/assets/image-9.png")

해석해보자. 각각의 basis 모드가 local wave vector를 가진다고 한다. 
$
  vup(k)(vup(r)) = vup(k)_r (vup(r)) vu(e)_r + vup(k)_theta (vup(r)) vu(e)_theta + vup(k)_zeta (vup(r)) vu(e)_zeta
$

$vup(k)_theta$는 각도에 대한 기저가 Fourier 기저이므로, 바로 나온다. 
하지만 반경 방향 기저는 Hermite-Gauss이므로, 어떤 하나의 wave number를 가진다고 하기 어렵다. 
하지만, 어떤 반지름 주변에서 사인파처럼 거동한다고 보면 그곳에서의 wave number를 정의할 수 있다.

이 조건을 흔히 WKB 조건이라 한다. 간단히 말하면 파장에 비해 진폭이 천천히 변하고, 파수도 천천히 변해야 의미있는 파수가 나온 다는 것이다.

우리가 사용하는 HG 기저는 높은 차수에서 이 조건을 만족한다. 하지만 저차 모드들은 영점이 1개, 2개 수준이므로 눈으로 봐도 파수라는 물리량을 찾기 어렵다.

그래서 이 연산자 구현이 원하는 결과를 줄 수 있을지는 확인해보아야 한다.

== Profiles and parameters


= 연산자 정리

각 연산자들이 행렬로 표현될 수 있다고 가정하자.

그러면 최종적으로 다음 형태로 정리될 것이다:

$
  pdv(, t) vec(n, u_parallel, p_parallel, p_perp) = M vec(n, u_parallel, p_parallel, p_perp)
$

$
  B = mat(
    B_(n n), B_(n u_parallel), B_(n p_parallel), B_(n p_perp);
    B_(u_parallel n), B_(u_parallel u_parallel), B_(u_parallel p_parallel), B_(u_parallel p_perp);
    B_(p_parallel n), B_(p_parallel u_parallel), B_(p_parallel p_parallel), B_(p_parallel p_perp);
    B_(p_perp n), B_(p_perp u_parallel), B_(p_perp p_parallel), B_(p_perp p_perp)
  ) 
$

따라서 각 연산자들을 행렬 행렬 형태로 정리하기만 하면 된다.

고유한 연산자들을 모두 나열해보자.

- density equation

$
  gradpa u_parallel \
  u_parallel gradpa ln B \
  i omega_* Psi \
  eta_perp 1/2 varlap i omega_* Psi \
  i omega_d Psi \
  1/2 varlap i omega_d Psi \
  i omega_d p_parallel \
$

- parallel velocity equation

새로운 것만 쓰면
$
  1/2 varlap Psi gradpa ln B \
  abs(omega_d) nu_5 u_parallel \
$

- parallel pressure equation

역시 새로운 것만 쓰면

$
  k_parallel^2 / ( sqrt(pi/8) abs(k_parallel) + (3pi-8)/8 nu_(i i) ) T_parallel  \
  eta_parallel i omega_* Psi \
$

- perpendicular pressure equation

역시 새로운 것만 써보면

$
  eta_perp vvarlap i omega_* Psi \
  vvarlap i omega_d Psi \
$

이렇게 약 13개의 고유한 연산자가 존재한다.

이제 각 연산자를 해석해보자.

== $gradpa F$

자기장 방향으로 변화율을 구하는 연산자이다.


= 기저 함수에서 연산자 표현

기저 함수를 정하면 연산자를 간략화할 수 있다?

== 기저함수

방정식의 해를 다음과 같이 가정하자.

$
  F = sum_k F_k 
$

= 행렬 방정식으로 정리