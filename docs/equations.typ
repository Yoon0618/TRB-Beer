#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/quill:0.7.3": *

// preamble의 템플릿과 사용자 정의 markrect를 실제로 가져옴
#import "preamble.typ": setup, markrect, markul, markhl

// preamble의 set/show 규칙을 이 문서 전체에 적용
#show: setup

#outline()

사용하는 수학들을 정리한 문서.

= Physics


== Notation & Normalization

Quantity :

$
  n   &: "ion gyro-center density"
  & V_parallel &: "ion parallel velocity"
  & P &: "ion pressure" \

  T   &: "ion temperature"
  & phi &: "electric potential"
  & Q &: "heat flux" \

  n_e &: "electron gyro center density"
  & T_e &: "electron temperature"
  & A &:
$

$V_"th"$ : 열 운동에 의한 속력 $sqrt(T/m)$


Normalization :
$
  
  f = f_0 + f_1 = f_"ref" ( hat(f) + rho_* tilde(f) ), hat(f) = f_0/f_"ref", tilde(f) = f_1/(rho_* f_"ref"), \
  
  a nabla f_0 = hat(nabla) f_0, tilde(nabla)_perp f_1 = rho_* a nabla_perp f_1, 
  hat(nabla)_parallel f_1 = a nabla_parallel f_1, 
  t_"ref" pdv(f, t) = pdv(f, macron(t)) \
  
  rho = r/a, rho_* = rho_(s,"ref")/a, rho_(s,"ref") = c_(s,"ref")/omega_(c,"ref"), \
  
  c_(s,"ref") = sqrt(T_"ref"/m_i), omega_(c,"ref") = (e_i B_"ref")/m_i, t_"ref" = a/c_(s,"ref"), macron(t) = t/t_"ref"\

  rho_i = v_(t i)/omega_i quad ("ion thermal gyroradius") \
  v_(t i) = sqrt(T_i/m_i) quad ("ion thermal velocity") \
  omega_i = (e B)/(m_i) quad ("ion cyclotron frequency") \
  rho_i = rho_(s,"ref") sqrt(T_i/T_(i,"ref")) 1/hat(B) = rho_(s,"ref") sqrt(hat(T)_i (r))/hat(B) \
$

평형과 섭동의 정규화 상수를 달리함으로서 비슷한 스케일($hat(f) ~ tilde(f) ~ 1$)에 있게 한다.

Normalization factor:

$
  phi_"ref" = T_"ref"/e_i, P_"ref" = n_"ref" T_"ref", V_"ref" = c_(s,"ref")
$
Note: $f_"ref"$ is *constant*(not the value on magnetic axis)

Notation:
$
f &= f_0 + f_1,
  & dv(, t) &= pdv(, t) + va(V)_Phi dprod nabla,
  & va(V)_f &= (1 / B) hat(b) cprod nabla f, \
Phi &= Gamma_1 phi = Gamma_0^(1 / 2) phi,
  & Gamma_0 &= 1 / (1 + b),
  & b &= -rho_i^2 nabla_perp^2, \
delta Phi &= Gamma_2 phi = b pdv(Gamma_1, b) phi,
  & delta chi &= Gamma_3 phi = (b pdv(, b))^2 Gamma_1 phi,
  & upright(i) omega_(ast.op) &= (T_0 / (e B)) hat(b) cprod nabla ln n_0 dprod nabla, \
upright(i) omega_d &= T_0 / (2 e B) (hat(b) cprod va(chi) + hat(b) cprod nabla ln B) dprod nabla,
  & eta_i &= n_0 / T_0 (T_0)' / (n_0)',
  & Q_(i parallel 1)^(upright("LD")) &= -2 n_0 sqrt(2 / pi) V_(upright("th")) (upright(i) k_parallel T_1 / abs(k_parallel)).
$

단, $V_(parallel 0) = phi_0 = 0$, $V_parallel = V_(parallel 1)$, $phi = phi_1$이다. 

$n$은 ion guiding center density, $V_parallel$은 이온 평행 속력, $P$는 이온 압력, $T$는 ion 온도, $Phi$는 gyro-averaged potential, $phi$는 potential, 이다.
$m_i$는 이온 질량이다. $rho_i$는 Lamor radius이다.


$nu_j$는 토로이달 닫음 계수이다. Beer-Hammett model은 gyrokinetic 결과와 맞추기 위한 계수들을 도입하는데, 논문에 값이 주어져 있다.

다만 주어진 값들은 '4+2' 혹은 '3+1' model에 맞추어진 값이지, 우리의 '3+0' model에 맞추어진 것이 아니다.

따라서 정확한 값은 직접 계산하여 맞추어야 하나, 일단은 단순히 등방화 과정을 따른다고 가정한다.

$
  p = (p_parallel + 2 p_perp)/3, T_parallel = T_perp \
  cases(
    pdv(p_parallel, t) = -2 abs(omega_d) ( nu_1 T_parallel + nu_2 T_perp ) + dots ,
    pdv(p_perp, t) = -2 abs(omega_d) ( nu_3 T_parallel + nu_4 T_perp) + dots 
  )


  quad("Beer-Hammett '3+1' model") \

  pdv(p, t) = -2 abs(omega_d) ( nu_1 + nu_2 + 2 nu_3 + 2 nu_4 )/3 T + dots \

  nu_"iso" approx ( nu_1 + nu_2 + 2 nu_3 + 2 nu_4 )/3
$

$
  nu_j = (a_j, b_j) = a_j + i b_j (|omega_d|)/omega_d \
  nu_j |omega_d| = a_j|omega_d| + i b_j omega_d \

  nu_1 = (1.232, 0.437) \
  nu_2 = (-0.912, 0.362) \
  nu_3 = (-1.164, 0.294) \
  nu_4 = (0.478, -1.926) \
  nu_5 = (0.515, -0.958) \

  nu_"iso" approx (-0.351, -0.822)
$

== Governing equations: Beer '3+0' model

3개의 모멘트 시간 진화 방정식과, 여러 closure들로 구성된다.

=== Moment equations

$
dv(n, t) &= -n_0 B nabla_parallel V_(parallel 1) / B
  - (2 e n_0) / T_0 upright(i) omega_d Phi
  - 2 / T_0 upright(i) omega_d P_1
  + (e n_0) / T_0 eta_i upright(i) omega_(ast.op) delta Phi
  - (e n_0) / T_0 upright(i) omega_d delta Phi \
dv(V_parallel, t) &= - e / m_i nabla_parallel Phi
  - 1 / (m_i n_0) nabla_parallel P_1
  - e / m_i delta Phi nabla_parallel ln B
  - 4 upright(i) omega_d V_(parallel 1)
  - 2 abs(omega_d) nu_5 V_(parallel 1) \
dv(P, t) &= -2/3 B nabla_parallel Q_(i parallel 1)^(upright("LD")) / B
  - 10 / 3 n_0 upright(i) omega_d T_1
  + 5 / 3 T_0 dv(n, t)
  + 2 / 3 e n_0 upright(i) omega_(ast.op) (delta Phi + eta_i delta chi)
  - 2 / 3 e n_0 upright(i) omega_d (2 delta Phi + delta chi)
  - 2 n_0 abs(omega_d) nu T_1
$


=== Closures

- Gyrokinetic Poisson equation

준중성 방정식에 전자의 단열 반응을 가정하면, 라플라시안 방정식 형태로 변환 가능하다.

$
n_(e 1) + n_0 (1 - Gamma_0) (e phi / T_0) = macron(n)_i = Gamma_1 n_(i 1) + (n_0 / T_0) Gamma_2 T_1 quad ("SI") \
rho_* n_"ref" tilde(n)_e + n_"ref" hat(n) (1-Gamma_0) rho_* tilde(phi)/hat(T) = rho_* n_"ref" tilde(macron(n))_i = rho_* n_"ref" Gamma_1 tilde(n)_i + (n_"ref" hat(n))/(T_"ref" hat(T)) rho_* T_"ref" Gamma_2 tilde(T)
\
tilde(n)_e + hat(n)/hat(T) (1-Gamma_0) tilde(phi) = tilde(macron(n))_i = Gamma_1 tilde(n)_i + hat(n)/hat(T) Gamma_2 tilde(T) <- "assume" Gamma_0 1/hat(T) approx 1/hat(T) Gamma_0
$


$
  n_(e 1) &= n_0 exp[e(phi-chevron.l phi chevron.r)/T_(e 0)] quad ("adiabatic reponse") \
  &approx n_0/T_(e 0) e ( phi - chevron.l phi chevron.r ) quad ("Taylor expansion")
  
$

Zonal 성분이 없다고 가정하면, $chevron.l phi chevron.r = 0$이므로

$ 
  n_(e 1) = n_0/T_(e 0) e phi = n_0 T_0/T_(e 0) e/T_0 phi = n_0 T_0/T_(e 0) 1/hat(T) e/T_"ref" phi = n_0 tau rho_* 1/hat(T)tilde(phi) , quad tau equiv T/T_e \ 
  tilde(n)_e = n_(e 1) / (rho_* n_"ref") approx tau hat(n)/hat(T)tilde(phi)
$

이를 준중성 식에 대입하고 정리하면

$ markrect(
  (tau I + I - Gamma_0) tilde(phi) = hat(T)/hat(n) Gamma_1 tilde(n) + Gamma_2 tilde(T) quad ("Normalized Poisson eq.")
)
$

이다. 여기서 $I$는 항등 연산자이다. 즉, potential은 밀도와 온도로 구할 수 있다.


- Toroidal closure ($abs(omega_d)$)

반경 기저함수를 Hermite 함수로 잡게되면, Fourier basis가 아니므로 하나의 파수를 가지지 않는다. 하지만 적절한 조건과 작은 영역에 대해서는 충분히 한 파수를 정의할 수 있다.

$W$가 느리게 변하는 함수 $A$와 큰 파수를 가지는 함수의 곱으로 근사할 수 있다고 하자.
$
W_k (r) approx A(r) e^(i k_(r,k) r) \

W'_k = (A' + A i k_(r,k)) e^(i k_(r,k) r) approx i k_(r,k) A e^(i k_(r,k) r) = i k_(r,k) W_k <- A'/A << k_(r,k) \
k_r = -i W'/W = -i pdv(,r) ln W\
$
각도 방향 파수는 basis가 Fourier이므로

$
k_theta = m/r
$


=== Linearized equations

RHS는 $5/3 T_0 dv(n, t)$ 항을 제외하면, 선형인 항들로만 구성된다. LHS의 $E times B$ 항만 주의하면 된다.

평형은 시간에 무관하고 평형 평행 유동 및 평형 전기장은 없다고 둔다.

$
  pdv(n_1, t) + vb(V)_Phi dot grad n_0 &= -n_0 B nabla_parallel V_(parallel 1) / B
  - (2 e n_0) / T_0 upright(i) omega_d Phi
  - 2 / T_0 upright(i) omega_d P_1
  + (e n_0) / T_0 eta_i upright(i) omega_* delta Phi
  - (e n_0) / T_0 upright(i) omega_d delta Phi \

  pdv(V_(parallel 1), t) &= - e / m_i nabla_parallel Phi
  - 1 / (m_i n_0) nabla_parallel P_1
  - e / m_i delta Phi nabla_parallel ln B
  - 4 upright(i) omega_d V_(parallel 1)
  - 2 abs(omega_d) nu_5 V_(parallel 1) \
  
  pdv(P_1, t) + vb(V)_Phi dot grad P_0 &= -2/3 B nabla_parallel Q_(parallel 1)^(upright("LD")) / B
  - 10 / 3 n_0 upright(i) omega_d T_1
  + 5 / 3 T_0 (pdv(n_1, t) + vb(V)_Phi dot grad n_0) \
  &+ 2 / 3 e n_0 upright(i) omega_* (delta Phi + eta_i delta chi)
  - 2 / 3 e n_0 upright(i) omega_d (2 delta Phi + delta chi)
  - 2 n_0 abs(omega_d) nu T_1 
$

$vb(V)_Phi dot grad n_0, vb(V)_Phi dot grad P_0$ 항은 $i omega_*$ 항으로 바꿀 수 있다.

$
  vb(V)_Phi dot grad n_0 &= 1/B vb(b) times grad Phi dot grad n_0 \
  &= -1/B vb(b) times grad n_0 dot grad Phi \
  &= -n_0/B vb(b) times (grad n_0)/n_0 dot grad Phi \
  &= -n_0/B vb(b) times grad ln n_0 dot grad Phi \
  &= -(e n_0)/T_0 ( T_0/(e B) vb(b) times grad ln n_0 dot grad ) Phi \
  &= -(e n_0)/T_0 (i omega_*) Phi
$

$
  grad P_0 &= grad( n_0 T_0 ) \ 
  &= T_0 grad n_0 + n_0 grad T_0 \
  &= P_0 ( (grad n_0)/n_0 + (grad T_0)/T_0 ) \
  &= P_0 ( grad ln n_0 + grad ln T_0 ) \
  "Since" eta_i = (grad ln T_0)/(grad ln n_0) \
  grad P_0 &= P_0 (1 + eta_i) grad ln n_0 = T_0 (1+eta) grad n_0 \
  
  vb(V)_Phi dot grad P_0 &= T_0 (1+eta_i) vb(V)_Phi dot grad n_0 \
  &= -T_0 (1 + eta_i) ( (e n_0)/T_0 i omega_* Phi ) \
  &= -e (1+eta_i) n_0 i omega_* Phi 
$

=== Normalized-linearized equations

- density equation

$
  pdv(n_1, t) - (e n_0)/T_0 (i omega_*) Phi &= -n_0 B nabla_parallel V_(parallel 1) / B
  - (2 e n_0) / T_0 upright(i) omega_d Phi
  - 2 / T_0 upright(i) omega_d P_1
  + (e n_0) / T_0 eta_i upright(i) omega_* delta Phi
  - (e n_0) / T_0 upright(i) omega_d delta Phi quad ("정규화 전")
$

$
  pdv(n_1, t) = pdv( rho_* n_"ref" tilde(n), t_"ref" macron(t)) = rho_* n_"ref" / t_"ref" pdv(tilde(n), macron(t))
$

$
  (e n_0)/T_0 (i omega_*) Phi = (e n_"ref" hat(n))/(T_"ref" hat(T)) i 1/t_"ref" hat(omega)_* rho_* T_"ref"/e tilde(Phi) = rho_* n_"ref"/t_"ref" hat(n)/hat(T) i hat(omega)_* tilde(Phi)
$

$
  -n_0 B nabla_parallel V_(parallel 1)/B 
  = - n_"ref" hat(n) B_"ref" hat(B) 1/a hat(nabla)_parallel (rho_* V_"ref" tilde(V)_parallel)/(B_"ref" hat(B)) 
  = - rho_* n_"ref" V_"ref" 1/a hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) 
  = - rho_* n_"ref"/t_"ref" hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) <- V_"ref" = c_(s,"ref") = a/t_"ref"
  
  \
  // - 1/t_"ref" rho_*  hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) \
  // 뭐여 왜 틀려. GPT 복붙한건가?
$

$
  (2 e n_0) / T_0 upright(i) omega_d Phi = 2e n_"ref"/t_"ref" 1/T_"ref" hat(n)/hat(T) i hat(omega)_d rho_* T_"ref"/e tilde(Phi)  = 2 rho_* n_"ref"/t_"ref" hat(n)/hat(T) i hat(omega)_d tilde(Phi)
$

$
  2 / T_0 upright(i) omega_d P_1 = 2/T_"ref" 1/hat(T) i 1/t_"ref" hat(omega)_d rho_*  P_"ref" tilde(P) = rho_* n_"ref"/t_"ref" 2/hat(T) i hat(omega)_d tilde(P) <- P_"ref" = n_"ref" T_"ref"
$

$
  (e n_0) / T_0 eta_i upright(i) omega_* delta Phi = rho_* n_"ref"/t_"ref" eta_i hat(n)/hat(T) i hat(omega)_* tilde(delta Phi)
$

$
  (e n_0) / T_0 upright(i) omega_d delta Phi = rho_* n_"ref"/t_"ref" hat(n)/hat(T) i hat(omega)_d tilde(delta Phi)
$

->

$
  pdv(tilde(n), macron(t)) - hat(n)/hat(T) i hat(omega)_* tilde(Phi) = - hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) - 2 hat(n)/hat(T) i hat(omega)_d tilde(Phi) - 2/hat(T) i hat(omega)_d tilde(P) + eta_i hat(n)/hat(T) i hat(omega)_* tilde(delta Phi) - hat(n)/hat(T) i hat(omega)_d tilde(delta Phi)
$

$ markrect(
  pdv(tilde(n), macron(t)) = + hat(n)/hat(T) i hat(omega)_* tilde(Phi) - hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) - 2 hat(n)/hat(T) i hat(omega)_d tilde(Phi) - 2/hat(T) i hat(omega)_d tilde(P) + eta_i hat(n)/hat(T) i hat(omega)_* tilde(delta Phi) - hat(n)/hat(T) i hat(omega)_d tilde(delta Phi) quad ("Normalized density eq.")
)
$

- parallel velocity equation

$
  pdv(V_(parallel 1), t) &= - e / m_i nabla_parallel Phi
  - 1 / (m_i n_0) nabla_parallel P_1
  - e / m_i delta Phi nabla_parallel ln B
  - 4 upright(i) omega_d V_(parallel 1)
  - 2 abs(omega_d) nu_5 V_(parallel 1) 
$

$
  pdv(V_(parallel 1), t) = pdv( rho_* c_(s,"ref") tilde(V)_parallel, t_"ref" macron(t) ) = rho_* c_(s,"ref")/t_"ref" pdv(tilde(V)_parallel, macron(t))
$

$
  e / m_i nabla_parallel Phi = e/m_i 1/a hat(nabla)_parallel rho_* T_"ref"/e tilde(Phi) = c_(s"ref")^2 rho_* / a = rho_* c_(s"ref") / t_"ref" hat(nabla)_parallel tilde(Phi)
$

$
  1 / (m_i n_0) nabla_parallel P_1 = 1/(m_i n_"ref" hat(n)) 1/a hat(nabla)_parallel rho_* P_"ref" tilde(P) = rho_* T_"ref"/m_i 1/a 1/hat(n) hat(nabla)_parallel tilde(P) = rho_* c_"ref" / t_"ref" 1/hat(n) hat(nabla)_parallel tilde(P) 
$

$
  e / m_i delta Phi nabla_parallel ln B = e/m rho_* T/e tilde(delta Phi) 1/a hat(nabla)_parallel ln (B_"ref" hat(B)) = rho_* c_"ref"/t_"ref" tilde(delta Phi) hat(nabla)_parallel ln hat(B)
$

$
  omega_d V_(parallel 1) = 1/t_"ref" hat(omega)_d rho_* c_"ref" tilde(V)_parallel = rho_* c_"ref"/t_"ref" hat(omega)_d tilde(V)_parallel
$


$ markrect(
  pdv(tilde(V)_parallel, macron(t)) = 
  - hat(nabla)_parallel tilde(Phi) 
  - 1/hat(n) hat(nabla)_parallel tilde(P) 
  - tilde(delta Phi) hat(nabla)_parallel ln hat(B)
  - 4 i hat(omega)_d tilde(V)_parallel
  - 2 nu_5 hat(abs(omega_d)) tilde(V)_parallel quad ("Normalized velocity eq.")
)
$

- Pressure equation

$
  pdv(P_1, t) - e (1+eta_i) n_0 i omega_* Phi  &= -2/3 B nabla_parallel Q_(parallel 1)^(upright("LD")) / B
  - 10 / 3 n_0 upright(i) omega_d T_1
  + 5 / 3 T_0 (pdv(n_1, t) - (e n_0)/T_0 i omega_* Phi ) \
  &+ 2 / 3 e n_0 upright(i) omega_* (delta Phi + eta_i delta chi)
  - 2 / 3 e n_0 upright(i) omega_d (2 delta Phi + delta chi)
  - 2 n_0 abs(omega_d) nu T_1 
$

$
  P_"ref" = n_"ref" T_"ref"
$

$
  pdv(P_1, t) = rho_* (n_"ref" T_"ref")/t_"ref" pdv(tilde(P), macron(t))
$
  
$
  - e (1+eta_i) n_0 i omega_* Phi = - e (1+eta_i) n_"ref" hat(n) i 1/t_"ref" hat(omega)_* rho_*T_"ref"/e tilde(Phi) = - rho_* (n_"ref" T_"ref")/t_"ref" (1+eta_i) hat(n) i hat(omega)_* tilde(Phi)
$

$
  Q_1 = - i 2 sqrt(2/pi) n_0  V_"th" i k_parallel/abs(k_parallel) T_1 = - i 2 sqrt(2/pi) n_"ref" hat(n) c_"ref" sqrt(hat(T)) sgn(k_parallel) rho_* T_"ref" tilde(T)
$
$ V_"th" = sqrt(T_0/m) = sqrt(T_"ref"/m) sqrt(hat(T)) = c_"ref" sqrt(hat(T)) $
$
  B nabla_parallel Q_(parallel 1)^(upright("LD")) / B = B_"ref" hat(B) 1/a hat(nabla)_parallel = B_"ref" hat(B) 1/a hat(nabla)_parallel 1/(B_"ref" hat(B)) (- i 2 sqrt(2/pi)) n_"ref" hat(n) c_"ref" sqrt(hat(T)) sgn(k_parallel) rho_* T_"ref" tilde(T) \
  = -i 2 sqrt(2/pi) rho_* (n_"ref" T_"ref") / t_"ref" hat(B) hat(nabla)_parallel [ (hat(n)sqrt(hat(T))) /hat(B) sgn(k_parallel) tilde(T) ]
$

$
  10 / 3 n_0 upright(i) omega_d T_1 = 10/3 n_"ref" hat(n) i 1/t_"ref" hat(omega)_d rho_* T_"ref" tilde(T) = 10/3 i rho_* (n_"ref" T_"ref") / t_"ref" hat(n) hat(omega)_d tilde(T)
$

$
  5 / 3 T_0 (pdv(n_1, t) + vb(V)_Phi dot grad n_0) = 5/3 T_"ref" hat(T) ( pdv(rho_* n_"ref" tilde(n), t_"ref" macron(t)) - rho_* n_"ref"/t_"ref" hat(n)/hat(T) i hat(omega)_* tilde(Phi) ) = 5/3 rho_* (n_"ref" T_"ref") / t_"ref" ( hat(T) pdv(tilde(n), macron(t)) - hat(n) i hat(omega)_* tilde(Phi) )
$

$
  2 / 3 e n_0 upright(i) omega_* (delta Phi + eta_i delta chi) = 2/3 e n_"ref" hat(n) i 1/t_"ref" hat(omega)_* rho_* T_"ref"/e ( tilde(delta Phi) + eta_i tilde(delta chi) )
  = 2/3 rho_* (n_"ref" T_"ref") / t_"ref" hat(n) i hat(omega)_* ( tilde(delta Phi) + eta_i tilde(delta chi) )
$

$
  2 n_0 abs(omega_d) nu T_1 = 2 rho_* (n_"ref" T_"ref")/t_"ref" hat(n) nu hat(abs(omega_d)) tilde(T) 
$

#box(
  stroke: .048em,
  radius: 0pt,
  inset: (x: .4em, y: .4em),
)[
  $pdv(tilde(P), macron(t)) &=
    + (1 + eta_i) hat(n) i hat(omega)_* tilde(Phi)
    + i 4/3 sqrt(2/pi)
      hat(B) hat(nabla)_parallel [
      (hat(n)sqrt(hat(T))) / hat(B)
      sgn(k_parallel) tilde(T) ]
    - 10/3 i hat(n) hat(omega)_d tilde(T)
    + 5/3 (
      hat(T) pdv(tilde(n), macron(t))
      - hat(n) i hat(omega)_* tilde(Phi)
    )
    \
    &+ 2/3 hat(n) i hat(omega)_*
      (tilde(delta Phi) + eta_i tilde(delta chi))
    - 2/3 hat(n) i hat(omega)_d
      (2 tilde(delta Phi) + tilde(delta chi))
    - 2 nu hat(n) hat(abs(omega_d)) tilde(T) quad ("Normalized pressure eq.")$ 
]
  
== Unique operators

$
  f: "arbitrary normalized perturbed field" \

  hat(n)/hat(T) i hat(omega)_* f \
  eta_i hat(n)/hat(T) i hat(omega)_* f \
  (1+eta_i) hat(n) i hat(omega)_* f \
  hat(n) i hat(omega)_* eta_i f \

  i hat(omega)_d f \
  hat(n)/hat(T) i hat(omega)_d f \
  1/hat(T) i hat(omega)_d f \
  nu hat(abs(omega_d)) f \


  hat(nabla)_parallel f \
  hat(n) hat(B) hat(nabla)_parallel f/hat(B) \
  hat(n) hat(nabla)_parallel f \
  f hat(nabla)_parallel ln hat(B) \

  hat(B) hat(nabla)_parallel [ (hat(n)sqrt(hat(T)))/hat(B) sgn(k_parallel) tilde(T) ] \
  hat(T) pdv(tilde(n), macron(t)) \
  
$

== Gyrokinetic Poisson equation

준중성 조건은 $tilde(n), tilde(T)$로 $phi$를 구할 수 있게 하는 클로저 역할을 한다.



== Gyroaverage

입자의 Guiding center가 느끼는 electric potential은 실제 전위 $phi$가 아닌 gyro-averaged potential $Phi$이다.

이 둘 사이의 관계식은 다음과 같다.
$
  Phi = Gamma_1 phi, quad Gamma_1 approx 1/(1+b\/2), quad b = -rho_i^2 laplacian_perp = k_perp^2 rho_i^2, quad laplacian_perp = - k_perp^2
$

$
  because Gamma_0 (b) approx 1/(1+b), quad Gamma_1 (b) = Gamma_0^(1\/2) (b) approx 1/(1+b\/2)
$

이러한 관계를 가지는 이유는 간략히만 정리하면


= Numerical scheme

== Spectral method

Solution을 기저함수의 선형 결합으로 근사하여 미분방정식을 행렬방정식으로 바꾸어 푼다.

=== Basis function

다음과 같은 기저 함수를 사용한다.

$
  F &= sum_(m n) F_(n m)(rho, t) e^(i(m theta - n zeta)) \
$

$
  F_(m n) (rho, t) = sum_p F(t) W_(m n p)(rho)
$

Non zonal mode, 즉 $n != 0, m != 0$일 때는 Hermite function을 radial basis로 사용한다.
Zonal mode는 Bessel basis를 사용한다.

$
  W_(m n p)(rho) equiv 1/( sqrt(2 rho w_(m n)) nu_p ) H_p (x) e^(-x^2\/2)
$
where $x = (rho - rho_(m n))/w_(m n), quad q(rho_(m n)) = m/n, quad nu_p = 2^(p/2) Gamma(p+1)^(1/2) pi^(1/4)$

- Recurrence relation



=== Basis representation of operators

각 항들이 이제 다음 연산자들과의 조합으로 표현되므로, Hermite 기저에서 연산자 표현을 정리하자.

$
  nabla_parallel f \
  i omega_d f \
  |omega_d| f \
  B nabla_parallel tilde(Q)_(i parallel)^(upright("LD")) / B \
  i omega_* f \
  Gamma_1 f, Gamma_2 f, Gamma_3 f \
  b = - rho_i^2 nabla_perp^2
$

==== Parallel motion, $hat(nabla)_parallel, hat(k)_parallel$

$
  hat(nabla)_parallel &= a nabla_parallel \
  hat(k)_parallel &= a k_parallel \
  hat(nabla)_parallel f &= a/B vb(B) dot grad f \
  vb(B) &= B^theta hat(e)_theta + B^zeta hat(e)_zeta (B^rho = 0 because "circular concentric eq.") \
  hat(nabla)_parallel f &= a/B (B^theta hat(e)_theta dot grad f + B^zeta hat(e)_zeta dot grad f) \
  &= a/B (B^theta 1/r pdv(, theta) + B^zeta 1/R pdv(, zeta)) f \
  &= B^theta/B a/r ( pdv(, theta) + B^zeta/B^theta r/R pdv(, zeta)) f <- B^theta approx (B^T r)/(q R), q approx r/R B^zeta/B^theta \
  &= B^T/B a/(q R) ( pdv(, theta) + q pdv(, zeta)) f <- B^T approx B \
  &= epsilon (1/q pdv(, theta) + pdv(, zeta)) f <- epsilon equiv a/R \
$

Basis function에 대해서는 더 간략화가 가능하다.

$
  F &= sum_(m n) F(rho, t) e^(i(m theta - n zeta)) \
  hat(nabla)_parallel F &= sum_(m n) epsilon (1/q i m - i n) F(rho, t) e^(i(m theta - n zeta)) \
  &= sum_(m n) i epsilon (m/q - n) F(rho, t) e^(i(m theta - n zeta)) \


hat(k)_parallel = epsilon(m/q -n)"로 정의하면," \



  hat(nabla)_parallel F &= sum_(m n) i hat(k)_parallel F(rho, t) e^(i(m theta - n zeta)) \
  hat(k)_parallel(rho) &equiv epsilon (m/q(rho) - n) \
  &= epsilon m (1/q(rho) - 1/q_(m n)) 
$

$rho approx rho_(m n)$ 근처에서 $1/q$를 근사하자.

$
  1/q approx 1/q_(m n) + pdv(1\/q, rho)|_(m n) (rho - rho_(m n)) = 1/q_(m n) - 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

이를 위 식에 대입하고 정리하면,

$
  hat(k)_parallel approx - epsilon m 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

$rho$의 함수로 정리되었다. 실제로 기저 함수에 곱하여보자. 각도 방향으로는 아무 영향을 주지 않으므로, 반경 방향 기저 함수 $W_(m n p)(rho)$를 곱한 경우를 생각한다. Gaussian-Hermite 기저의 경우를 생각해보자.

$
  W_(m n p)(rho) equiv 1/( sqrt(2 rho w_(m n)) nu_p ) H_p (x) e^(-x^2\/2)
$
where $x = (rho - rho_(m n))/w_(m n), quad q(rho_(m n)) = m/n, quad nu_p = 2^(p/2) Gamma(p+1)^(1/2) pi^(1/4)$

즉 $x$의 함수로 다루는 것이 더 편리하다. $hat(k)_parallel$을 $x$로 다시 쓰면,
$
  hat(k)_parallel = - epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n) x = -kappa_(m n) x \
  kappa_(m n) equiv epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n)
$
이다. 

Hermite 함수의 성질에 의해 다음이 성립한다.
$
   x H_p = p H_(p-1) + 1/2 H_(p+1)
$

따라서

$
  hat(k)_parallel W_(m n p)(rho) &= - kappa_(m n) 1/( sqrt(2 rho w_(m n)) nu_p ) e^(-x^2\/2) ( p H_(p-1) + 1/2 H_(p+1) ) \
  &= - kappa_(m n) [ sqrt(p/2) W_(m n p-1) + sqrt((p+1)/2) W_(m n p+1) ]
$

마지막 정리 과정은 TRB 27p. 참고

국소 근사를 행렬로 바꾸면,

$
  &hat(k)_(parallel k k') = braket(k, hat(k)_parallel, k') = -kappa_(m n) delta_(m m') delta_(n n') [ sqrt(p/2) braket(W_(p-1), W_p') + sqrt((p+1)/2) braket(W_(p+1), W_p') ] \
  
  &hat(k)_(parallel k k')^("local") = -kappa_(m n) delta_(m m') delta_(n n') [ sqrt(p/2) delta_(p-1, p') + sqrt((p+1)/2) delta_(p+1, p') ] quad kappa_(m n) equiv epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n)
$

로 써진다.

평형 프로파일 $hat(F)$이 $hat(k)$ 앞에 곱해진 경우에도 full profile을 함께 적분한다.

$
  markrect(
    (hat(F)(rho) hat(k)_parallel)_(k k') = epsilon delta_(m m') delta_(n n') integral_0^1 rho dif rho W_k(rho) hat(F)(rho) (m'/q(rho) - n') W_k'(rho)
  )
$

따라서 $K_(parallel n)$에는 $hat(F)=hat(n)$을, $K_(parallel 1/n)$에는 $hat(F)=1/hat(n)$을 사용한다.


- $abs(hat(k)_parallel)$

한편 $abs(hat(k)_parallel)$ 연산자는 언뜻 보았을 때는
$
  hat(abs(k))_(parallel k k') = abs(hat(k)_parallel)_(k k')
$
일 것 같지만, 전혀 그렇지 않다. 이는 $hat(k)$ 유도과정에서 $k$의 선형성을 사용하였기 때문이다$(k prop x, x H_p ~ H_(p-1) + H_(p+1))$. $abs(k)$는 선형성이 없으므로, 전혀 다른 연산자가 된다. 따라서 $abs(k)$ 연산자는 직접 계산해야 한다.

상세한 유도과정은 아직 따라가지 못했다. 다만 결과는 직관적이다. 국소화 근사 없는 $q$로 바로 적분한다.

$
markrect(
  hat(abs(k_parallel))_(k k') = delta_(m m') delta_(n n') epsilon integral_0^1 rho dif rho abs(m/q - n) W_k (rho) W_k' (rho) )  \ 
$

국소화 근사를 사용하면 
$
  
  hat(abs(k))_(parallel k k') approx abs(kappa_(m n)) delta_(m m') delta_(n n') braket(W_p, abs(x), W_p') \
$
이다. 다만 이 경우에도 행렬은 $(n m)$ 블록에서 dense하여 근사 없는 연산자를 채택했다.

- 실제 방정식의 항들

$k_parallel$은 field에 무관하므로, $"field" times k_parallel$ 형태의 연산자는 단순히 field를 곱하여 적분하면 된다. 

$
  ( hat(F) hat(nabla)_parallel )_(k k') = braket(k, hat(F) hat(nabla)_parallel, k')
$

하지만 $nabla_parallel "field" times "purterbation"$ 형태의 연산자는 더 풀어써야 한다. 그중 B field와 엮인 항을 보자.

$
  hat(B) hat(nabla)_parallel f/hat(B) = hat(nabla)_parallel f + hat(B) f hat(nabla)_parallel 1/hat(B) = hat(nabla)_parallel f - f hat(nabla)_parallel ln hat(B).
$

축대칭에서 자기장은

$
  hat(B)(rho, theta) = 1/(1+ delta cos theta), quad delta equiv epsilon rho \
  hat(B) = 1 - delta cos theta + delta^2 cos^2 theta + ... \
  approx 1 - delta cos theta \
  ln (1+x) = x - x^2/2 + ... \
  ln hat(B) = ln (1 - delta cos theta) = - delta cos theta - delta^2/2 cos^2 theta ... \
  approx - delta cos theta = - epsilon rho cos theta
$

이다. $hat(nabla)_parallel = epsilon (1/q pdv(, theta) + pdv(, zeta))$이므로,

$
  hat(nabla)_parallel ln hat(B) = epsilon (1/q pdv(, theta) + pdv(, zeta)) (-epsilon rho cos theta) \
  = epsilon^2 rho/q sin theta
$

따라서 이 항은 $m <-> m plus.minus 1$을 연결한다.

$
  sin theta = -i (e^(i theta) - e^(-i theta))/2 \
  (sin theta) phi_k = -i/2 [ phi_(m+1,n,p) - phi_(m-1,n,p) ] \
$

따라서 $G = hat(nabla)_parallel ln hat(B)$ 연산자를 쓰면

$
  G_(k k') = epsilon^2 braket(k, rho/q sin theta, k') \
  = -i/2 epsilon^2 [ braket(k, rho/q e^(i theta), k') - braket(k, rho/q e^(-i theta), k') ] \
  = -i/2 epsilon^2 delta_(n n') [ integral_0^1 rho d rho W_k (rho) rho/q(rho) W_k (rho) 1/(2pi) integral_0^(2pi) d theta e^(i (m'+1-m)theta ) - integral_0^1 rho d rho W_k (rho) rho/q(rho) W_k (rho) 1/(2pi) integral_0^(2pi) d theta e^(i (m'-1-m)theta )] \

  = -i/2 epsilon^2 delta_(n n') [ delta_(m,m'+1) braket(W_k, rho/q(rho), W_k') - delta_(m,m'-1) braket(W_k, rho/q(rho), W_k') ] \
$

결론적으로, 문제의 항을 정의된 연산자들로 표현하면

$
  hat(B) hat(nabla)_parallel f/hat(B) = hat(nabla)_parallel f - G f
$

이다.

실제 방정식에 등장하는 $hat(nabla)_parallel$ 관련 항들은 다음과 같다:

$
  hat(nabla)_parallel f \
  hat(n) hat(B) hat(nabla)_parallel f/hat(B) = hat(n) hat(nabla)_parallel f - hat(n) f hat(nabla)_parallel ln hat(B) \
  hat(n) hat(nabla)_parallel f \
  f hat(nabla)_parallel ln hat(B) \
$

편의를 위해 각 연산자를 다음과 같이 이름 붙이자:

$
  K_parallel equiv -i hat(nabla)_parallel equiv "k_parallel" \
  K_(parallel n) equiv -i hat(n) hat(nabla)_parallel equiv "k_parallel_n" \
  "k abs" equiv ["작업 필요"] equiv "k_abs" \

  G equiv hat(nabla)_parallel ln hat(B) = epsilon^2 rho/q sin theta equiv "G" \  
  G_n equiv hat(n) hat(nabla)_parallel ln hat(B) equiv "G_n" \  
$

정규화 전의 $k$와 구분하기 위해 대문자 $K$를, gradient의 첫글자를 따서 $G$로 명명하였다.

==== derivative of radial basis function

TRB 26p.


증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.


==== Perpendicular Laplacian $hat(nabla)_perp^2$, Gyro-average operator $Gamma$

TRB 26p.

증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.

gyro-averaged potential $Phi$를 이 연산자를 활용해 구할 수 있다.

$
  Phi = Gamma_0^(1\/2) phi, Gamma_0^(1\/2) = (1+b/2)^(-1) \
$


$
  tilde(nabla)_perp^2 W_(m n p)(rho) approx
$

$ 
  tilde(nabla)_perp^2 = rho_*^2 a^2 nabla_perp^2 \
  tilde(nabla)^2_(perp k k') = rho_*^2/w_(m n)^2 [ sqrt(p(p-1))/2 delta_(p-2, p') - { (m^2 w_(m n)^2)/rho_(m n)^2 + p+1/2} delta_(p, p') + sqrt((p+1)(p+2))/2 delta_(p+2, p') ] 
$

따라서, $tilde(nabla)_perp^2$ 행렬은 $(n, m)$ 블록 안에서 특수한 형태를 띄게 된다. 더 나아가, 홀수 $p$와 짝수 $p$로 행렬을 분리하면 각각의 행렬은 삼중대각행렬이 된다.

$
  L = mat(
    (n,m), 0, ..., 0;
    0, (n', m'), ..., 0;
    dots.v, dots.v, dots.down, 0;
    0, 0, 0, (n'', m'')
  )
  \
  (n, m) = 

$



- Gyro-average operator, $Gamma_1$

$
  Gamma_1 = 1/(1+b/2) \
  b = - rho_i^2 nabla_perp^2 \
  b = - rho_i^2 nabla_perp^2 = - rho_(s,"ref")^2 hat(T)_i /hat(B)^2 (1/rho_(s,"ref")^2 tilde(nabla)_perp^2) = - hat(T)_i/hat(B)^2 tilde(nabla)_perp^2 \
$

Hermite 기저는 $rho approx rho_(m n)$에 국소화 되므로, $hat(T)_i (r) approx hat(T)_i (rho_(m n))$로 근사할 수 있다. 여기에 $hat(B) approx 1$로 근사하면 $b$ 연산자 또한 삼중대각화된다.

$
  b_(k k') = braket(k, b, k') = - hat(T)_i (rho_(m n)) tilde(nabla)^2_(perp k k') \
$

다만, $Gamma_1$은 $b$의 역연산자이므로, 삼중대각행렬을 푸는 것이 $Gamma_1$의 작용이 된다.

$
Gamma_1 = (1+b/2)^(-1). \
Phi = Gamma_1 phi -> (1+b/2) Phi = phi.
$

삼중대각행렬은 Thomas algorithm으로 빠르게 풀 수 있다.

- Higher-order FLR operators $Gamma_2$ & $Gamma_3$

$
  Gamma_2 equiv b pdv(Gamma_1, b), Gamma_3 equiv (b pdv(, b))^2 Gamma_1
$

$
  D equiv b pdv(, b) \
  Gamma_2 = D Gamma_1 = b pdv(, b) 1/(1+b/2) = b ( -1/2 1/(1+b/2)^2 ) = -1/2 b Gamma_1^2
$

한편 $Gamma_1$의 양변에 $1/(1+b/2)$를 가하면
$  
  ( 1 + b/2 ) Gamma_1 = 1 \
  ( 1 + b/2 ) Gamma_1^2 = Gamma_1 \

  b/2 Gamma_1^2 = - Gamma_1^2 + Gamma_1
$
따라서
$
  Gamma_2 = Gamma_1^2 - Gamma_1.
$

- $Gamma_3$
$
  Gamma_3 = D^2 Gamma_1 = D Gamma_2 = D(Gamma_1^2 - Gamma_1) = D Gamma_1^2 - Gamma_2 \
  D Gamma_1^2 = b pdv(, b) 1/(1+b/2)^2 = b (-(1+b/2))/(1+b/2)^4 = -b 1/(1+b/2)^3 = -b Gamma_1^3 \

  (1+b/2) Gamma_1^3 = Gamma_1^2 \
  b Gamma_1^3 = 2 Gamma_1^2 - 2 Gamma_1^3 \

  Gamma_3 = 2 Gamma_1^3 - 2 Gamma_1^2 - (Gamma_1^2 - Gamma_1) = 2 Gamma_1^3 - 3 Gamma_1^2 + Gamma_1.

$

정리하면,

$
  Phi &= Gamma_1 phi \
  delta Phi &= Gamma_2 phi = (Gamma_1^2 - Gamma_1 ) phi \
  delta chi &= Gamma_3 phi = (2 Gamma_1^3 - 3 Gamma_1^2 + Gamma_1) phi
$

$
  Phi' = Gamma_1^2 phi = Gamma_1 Phi \
  Phi'' = Gamma_1^3 phi = Gamma_1 Phi' \
  --> "solve" Phi -> "solve" Phi' -> "solve" Phi'' -> "get" Phi, delta Phi, delta chi
$



==== Poisson bracket, $i omega$
TRB basis 6, 10p.

$
  i omega_* f equiv T_0/(e B) vb(b) times grad ln n_0 dot grad f = T_0/(e B n_0) [n_0, f]
$



자기장은 원평형, large-aspect-ratio 가정에서 다음과 같이 주어진다.

$
  B = B_0 R_0/R, R = R_0 + r cos theta \
  B = B_0/(1+r/R_0cos theta), epsilon equiv 1/A equiv a/R_0 approx r/R_0 \
  B = B_0/(1+epsilon rho cos theta)
$



- $i omega_*$ 증명

$
  i omega_* f_1 equiv T_0/(e B) vb(b) times grad ln n_0 dot grad 
$

$
  i omega_(* k k') = ?
$

필요한 가정
+ 축대칭 평형 : $f_0 = f_0 (r)$
+ 동심원 평형
+ large-aspect-ratio : $vb(b) approx hat(vb(e))_zeta$

$
  grad f(r) = pdv(f, r) hat(vb(e))_r \
  grad ln n_"eq" = pdv(ln n_"eq", r) hat(vb(e))_r \
  vb(b) times grad ln n_"eq" = hat(vb(e))_zeta times hat(vb(e))_r pdv(ln n_"eq", r) \
  = hat(vb(e))_theta pdv(ln n_"eq", r) \
  grad f(r, theta, zeta) = pdv(f, r) hat(vb(e))_r + 1/r pdv(f, theta) hat(vb(e))_theta + 1/R pdv(f, zeta) hat(vb(e))_zeta \
  vb(b) times grad ln n_"eq" dot grad f = pdv(ln n_"eq", r) 1/r pdv(, theta) f \
  i omega_* = T_0/(e B) pdv(ln n_0, r) 1/r pdv(, theta) \
  = (T_"ref" hat(T))/(e B_"ref" hat(B)) 1/a^2 pdv(ln hat(n), rho) 1/rho pdv(, theta) \
  i hat(omega)_* = i t_"ref" omega_* \
  = i underbrace((a/c_(s,"ref")) (T_"ref" hat(T))/(e B_"ref" hat(B)) 1/a^2, C_omega_*) pdv(ln hat(n), rho) 1/rho pdv(, theta) \
  C_omega_* = 1/a hat(T)/hat(B) c/c^2 T/(e B) \
  = 1/a hat(T)/hat(B) c m_i/T_"ref" T_"ref" /(e B_"ref") \
  = 1/a hat(T)/hat(B) c/omega \
  = hat(T)/hat(B) rho_* \
  = hat(T) rho_* <- B approx B_"ref" hat(B) = 1 \

  i hat(omega)_* = rho_* hat(T)(rho) pdv(ln hat(n), rho) 1/rho pdv(, theta) quad "(Normalized)"
$

우리의 기저에 적용해보자.

$
  phi_k = W_k (rho) e^(i (m theta - n zeta) ) \
  i hat(omega)_* phi_k = hat(T) pdv(ln hat(n), rho) 1/rho pdv(, theta) W_k (rho) e^(i (m theta - n zeta) ) \
  = hat(T) pdv(ln hat(n), rho) 1/rho (i m) phi_k \
  = i m hat(T) pdv(ln hat(n), rho) 1/rho phi_k
$

프로파일이 곱해져 있으므로, 적분을 통해 연산자의 행렬를 계산해야 한다.

$
  i hat(omega)_(* k k') = braket(k, i hat(omega)_*, k') \
  markrect(
    i hat(omega)_(* k k') = i m' rho_* delta_(n n') delta_(m m') integral_0^1 dif rho hat(T)(rho) pdv(ln hat(n), rho) W_k (rho) W_k'(rho)
  )
  $

- 실제 방정식의 항들

$ 
  eta_i = dv(T, r) / T n / dv(n, r) = (nabla ln T_(i 0))/(nabla ln n_0) = pdv(ln hat(T), rho) / pdv(ln hat(n), rho) = hat(n)/hat(T) pdv(hat(T),rho)/pdv(hat(n),rho) 
$
$
  i hat(omega)_* phi_k = i m hat(T) pdv(ln hat(n), rho) 1/rho phi_k
$


$
  hat(n)/hat(T) i hat(omega)_* phi_k = i m hat(n) pdv(ln hat(n), rho) 1/rho phi_k = i m pdv(hat(n), rho) 1/rho phi_k \

  eta_i hat(n)/hat(T) i hat(omega)_* phi_k = pdv(ln hat(T), rho) / pdv(ln hat(n), rho) hat(n)/hat(T) i m hat(T) pdv(ln hat(n), rho) 1/rho phi_k = i m hat(n) pdv(ln hat(T), rho) 1/rho phi_k \

  hat(n) i hat(omega)_* eta_i phi_k  = hat(n) i m hat(T) pdv(ln hat(n), rho) 1/rho pdv(ln hat(T), rho) / pdv(ln hat(n), rho) phi_k = i m hat(n) hat(T) pdv(ln hat(T), rho) 1/rho phi_k = i m hat(n) pdv(hat(T), rho) 1/rho phi_k \

  (1+eta_i) hat(n) i hat(omega)_* phi_k = hat(n) i hat(omega)_* phi_k + eta_i hat(n) i hat(omega)_* phi_k = i m hat(T) pdv(hat(n), rho) 1/rho phi_k + i m hat(n) pdv(hat(T), rho) 1/rho phi_k \
$

편의를 위해, 각 연산자에 이름을 붙이자.

$
  Omega_* &equiv i hat(omega)_* equiv "Omega_star" \
  Omega_(*n/T) &equiv hat(n)/hat(T) i hat(omega)_* equiv "Omega_star_n_over_T" \
  Omega_(*eta n/T) &equiv eta_i hat(n)/hat(T) i hat(omega)_* equiv "Omega_star_eta_n_over_T" \
  Omega_(*n) &equiv hat(n) i hat(omega)_* equiv "Omega_star_n" \
  Omega_(*eta n) &equiv eta_i hat(n) i hat(omega)_* equiv "Omega_star_eta_n" \
$

정규화 전의 $omega$와 구분하기 위하여 대문자 $Omega$를 사용하였다. $star$는 $Omega_d$와 구분하기 위해 유지하였다.

각 연산자의 행렬 원소:

$
  
$

- $i omega_d$ 증명

$
  i omega_d equiv T_(i 0)/(2 e B) ( hat(b) times vb(chi) + hat(b) times grad ln B ) dot grad
$

$
  R = R_0 + r cos theta \
  hat(vb(e))_R = grad R = cos theta hat(vb(e))_r - sin theta hat(vb(e))_theta \
  B = B_"ref" R_"ref"/R = B_"ref" R_"ref"/(R_0 + r cos theta) \
  ln B = ln B_"ref" R_"ref" - ln R \
  grad ln B = - (grad R) / R = - hat(vb(e))_R / R \
  vb(b) approx hat(vb(e))_zeta quad ("large aspect ratio") \
  hat(vb(e))_zeta times hat(vb(e))_r = hat(vb(e))_theta, hat(vb(e))_zeta times hat(vb(e))_theta = - hat(vb(e))_r \
  vb(b) times grad ln B = 1/R hat(vb(e))_zeta times hat(vb(e))_R = 1/R ( cos theta hat(vb(e))_theta + sin theta hat(vb(e))_r ) \
  vb(b) times grad ln B dot grad f = 1/R (1/r cos theta pdv(f, theta) + sin theta pdv(f, r) ) <- grad f = pdv(f, r) hat(vb(e))_r + 1/r pdv(f, theta) hat(vb(e))_theta + 1/R pdv(f, zeta) hat(vb(e))_zeta \
  vb(chi) approx grad ln B quad ("증명 없이 사용한다.") \
  i omega_d = T_0/(e B) 1/R (1/r cos theta pdv(, theta) + sin theta pdv(, r) ) quad ("정규화 전")\

  i hat(omega)_d = i t_"ref" omega_d \
  i hat(omega)_d = underbrace(t_"ref" T_"ref"/(e B) 1/a 1/R, C_omega_d ) hat(T) ( 1/rho cos theta pdv(, theta) + sin theta pdv(, rho) ) <- (B_"ref" R_"ref" = B R) \
  C_omega_d = t_"ref" c^2 m_i/(e B_"ref") 1/a 1/R_"ref" = t_"ref" c^2/omega 1/a^2 epsilon = c/omega 1/a epsilon = rho_* epsilon \

  i hat(omega)_d = rho_* epsilon hat(T) ( 1/rho cos theta pdv(, theta) + sin theta pdv(, rho) )

$

기저 함수에 적용하고 행렬 표현으로 정리하자.

$
  i hat(omega)_d phi_k = rho_* epsilon hat(T) ( 1/rho cos theta (i m ) phi_k + sin theta pdv(, rho) phi_k )
$

$
  cos theta = (exp(i theta) + exp(-i theta)) / 2 \
  sin theta = - i (exp(i theta) - exp(-i theta)) / 2 \
$

$
  i hat(omega)_d phi_k = rho_* epsilon hat(T) [ 
    
    1/rho i m 1/2 W_k e^(-i n zeta)( e^(i(m+1) theta) + e^(i(m-1) theta) ) 
    -
    i 1/2 W'_k e^(-i n zeta) (e^(i(m+1) theta) - e^(i(m-1) theta))
    ] \
    
    = i 1/2 rho_* epsilon hat(T) [ m/rho W_k e^(-i n zeta)( e^(i(m+1) theta) + e^(i(m-1) theta) ) 
    - W'_k e^(-i n zeta) (e^(i(m+1) theta) - e^(i(m-1) theta))
    ]
$

해석적으로, $W'$은 다른 기저함수의 선형결합으로 표현할 수 있다. 하지만 이는 유한차수 근사, 균일하지 않은 $w_(m n)$으로 인해 좋은 근사가 아니다. 따라서 $braket(W_p, W_p')$를 수치적으로 계산한다.

$W$ 간의 내적 또한, 직교성은 같은 $m$에서만 성립하므로, 직접 적분하여야 한다.

$
  (i hat(omega)_d)_(k k') = braket(k, i hat(omega)_d, k') 
  = i 1/2 rho_* epsilon delta_(n n') [ m' braket(W_k, hat(T)/rho, W_k') {delta_(m,m'+1) +  delta_(m, m'-1)} - braket(W_k, hat(T), W'_k') {delta_(m,m'+1) - delta_(m, m'-1)} ] \

  markrect(
    (i hat(omega)_d)_(k k') =
    i 1/2 rho_* epsilon delta_(n n') [ delta_(m,m'+1) { m' braket(W_k, hat(T)/rho, W_k') - braket(W_k, hat(T), W'_k') } + delta_(m,m'-1) { m' braket(W_k, hat(T)/rho, W_k') + braket(W_k, hat(T), W'_k')}  ] 
  )
$





- 실제 방정식의 항들

$
  i hat(omega)_d f \
  hat(n)/hat(T) i hat(omega)_d f \
  1/hat(T) i hat(omega)_d f \
  
$

$omega_d$는 $omega_*$와 다르게 field가 곱해져 있지 않아서, 단순히 보이는 field를 같이 적분해주면 된다.

편의를 위해, 각 연산자에 이름을 붙이자.
$
  Omega_(d) equiv i hat(omega)_d equiv "Omega_d" \
  Omega_(d n/T) equiv hat(n)/hat(T) i hat(omega)_d equiv "Omega_d_n_over_T" \
  Omega_(d 1/T) equiv 1/hat(T) i hat(omega)_d equiv "Omega_d_one_over_T" \
$

정규화 전의 $omega$와 구분하기 위하여 대문자 $Omega$를 사용하였다. $d$는 $Omega_*$와 구분하기 위해 유지하였다.

- 각 연산자들의 행렬 원소

$
markrect(
    (i hat(omega)_(d 1/T))_(k k') =
    i 1/2 rho_* epsilon delta_(n n') [ delta_(m,m'+1) { m' braket(W_k, 1/rho, W_k') - braket(W_k, W'_k') } + delta_(m,m'-1) { m' braket(W_k, 1/rho, W_k') + braket(W_k, W'_k')}  ] 
  ) \

markrect(
    (i hat(omega)_(d n/T))_(k k') =
    i 1/2 rho_* epsilon delta_(n n') [ delta_(m,m'+1) { m' braket(W_k, hat(n)/rho, W_k') - braket(W_k, hat(n), W'_k') } + delta_(m,m'-1) { m' braket(W_k, hat(n)/rho, W_k') + braket(W_k, hat(n), W'_k')}  ] 
  ) \
$

==== Toroidal closure $abs(omega_d)$

- 방정식의 항

$
  nu hat(abs(omega_d)) f  <- nu_j |omega_d| = a_j|omega_d| + i b_j omega_d \
  = a hat(abs(omega_d)) f +  b i hat(omega)_d f
$


$
abs(omega_d) approx (rho_i V_(upright("ti")) / R) abs(k_theta cos theta + k_r sin theta) \
hat(abs(omega_d)) = t_"ref" abs(omega_d) = underbrace((a / c_(s,"ref")) (rho_(s,"ref") sqrt(hat(T))/hat(B)) (c_(s,"ref") sqrt(hat(T))) 1/R 1/a, C) abs(hat(k)_theta cos theta + hat(k)_r sin theta) <- t_"ref" = a/c_(s,"ref"), quad rho_i = rho_(s,"ref") sqrt(hat(T))/hat(B), quad V_"ti" = c_(s,"ref") sqrt(hat(T)) \

C = rho_* hat(T)/hat(B) a/R = rho_* hat(T) a B_"ref"/(B R) R_"ref"/R_"ref" = rho_* epsilon hat(T) \

-> markrect(
  hat(abs(omega_d)) = rho_* epsilon hat(T) abs(hat(k)_theta cos theta + hat(k)_r sin theta)
)
$

$
hat(k)_r = -i pdv(, rho) ln W \
hat(k)_theta = m/rho
$

Let $h_k (rho, theta) equiv abs(m/rho cos theta + hat(k)_r sin theta) $

$
  h_k (rho, theta) W_k (rho) &= abs(m/rho cos theta + hat(k)_r sin theta) abs(W_k (rho)) sgn(W_k (rho)) \
  &= abs(m/rho W_k (rho) cos theta + hat(k)_r W_k (rho) sin theta) sgn(W_k) \
  &= abs(m/rho W_k (rho) cos theta - i pdv(W, rho) sin theta) sgn(W_k) \
  &= H_k (rho, theta) sgn(W_k)
$

$W_(k') = 0$인 점에서는 $sgn(W_(k')) = 0$을 사용한다.
이 선택은 단일 점의 적분값에는 영향을 주지 않지만, radial grid를 증가시키며 수렴 확인 필요.

행렬 표현
$
  hat(abs(omega_d))_(k k') = braket(k, hat(abs(omega_d)), k') = delta_(n n') epsilon rho_* integral_0^1 rho d rho hat(T) W_k (rho) h_k' (rho, theta) W_k' (rho) 1/(2pi) integral_0^(2pi) e^(i(m'-m)theta) d theta
$

위 방법으로 다시 쓰면,
$
  hat(abs(omega_d))_(k k') = delta_(n n') epsilon rho_* integral_0^1 rho d rho hat(T) W_k (rho) sgn(W_k') 1/(2pi) integral_0^(2pi) H_k' (rho, theta) e^(i(m'-m)theta) d theta
$

$theta$에 대한 적분은 $H$에 대한 Fourier transform이므로,

$
  hat(H)_k' (rho, m-m') equiv 1/(2pi) integral_0^(2pi) H_k' (rho, theta) e^(-i(m-m')theta) d theta \

  -> hat(abs(omega_d))_(k k') = delta_(n n') epsilon rho_* integral_0^1 rho d rho hat(T)(rho) W_k (rho) hat(H)_k'(rho, m-m') sgn(W_k') 
 
$

이때 $H$는 $pi$의 주기를 가진다(증명 필요). 
$Delta m equiv m-m'$이 홀수일 경우 지수함수의 주기는 $pi$의 짝수배가 된다. 그러면 적분에 대한 기여가 상쇄되어 총 적분은 0이 된다(증명 필요).


$
  hat(H)_(k', ell) = cases(
  0 & "if" ell " is odd",
  "FT coefficient of " H_(k') & "if" ell " is even",
)
quad ell = m - m'
$
표기법

$
  Omega_(d,"abs") equiv hat(abs(omega_d)) equiv "Omega_d_abs" \

$

==== Heat flux $Q_parallel$

$
  -2/3 B nabla_parallel Q_(i parallel 1)^(upright("LD")) / B, quad
  Q_(i parallel 1)^(upright("LD")) &= -2 n_0 sqrt(2 / pi) V_(upright("th")) (upright(i) k_parallel T_1 / abs(k_parallel))
$

$
  ("Normalized") = 4/3 sqrt(2/pi)
      hat(B) hat(nabla)_parallel [
      (hat(n)sqrt(hat(T))) / hat(B)
      i sgn(hat(k)_parallel) tilde(T) ]
$

Let $4/3 sqrt(2/pi) = C$, $hat(a) = hat(n)sqrt(hat(T))$, $hat(S)=sgn(hat(k)_parallel)$. then

$
  ("Normalized") &= C hat(B) hat(nabla)_parallel [ i hat(a) / hat(B) hat(S) tilde(T) ] \
  &= C hat(B) hat(a) [ i 1/hat(B) hat(nabla)_parallel hat(S) tilde(T) + i (hat(nabla)_parallel 1/hat(B) ) hat(S) tilde(T)] <- hat(nabla)_parallel a = 0 \
  &= C hat(a) [ i hat(nabla)_parallel hat(S) tilde(T) - i ( hat(nabla)_parallel ln hat(B)) hat(S) tilde(T) ]\
  &= C hat(a) [ - abs(hat(k)_parallel) tilde(T) - i(hat(nabla)_parallel ln hat(B)) hat(S) tilde(T) ] <- i hat(k)_parallel = hat(nabla)_parallel, hat(k)_parallel sgn(hat(k)_parallel) = abs(hat(k)_parallel) \

  "first term" &= - C hat(a) abs(hat(k)_parallel) tilde(T) \
  "second term" &= - i C hat(a) (hat(nabla)_parallel ln hat(B)) hat(S) tilde(T)
$

표기

$
  K_(parallel|| sqrt(T)) equiv sqrt(hat(T)) abs(hat(k)_parallel) equiv "K_parallel_abs_sqrtT" \
  G_(sqrt(T) sgn) equiv sqrt(hat(T)) (hat(nabla)_parallel ln hat(B)) hat(S) = "G_sqrtT_sgn"
$

$
  -> "Heat flux term" = - C K_(parallel|| n sqrt(T)) tilde(T) - i C G_(n sqrt(T) sgn) tilde(T)
$


행렬 표현

$
  K_(parallel|| sqrt(T) k k') = braket(k, sqrt(hat(T)) abs(hat(k)_parallel), k') \
  G_(sqrt(T) sgn k k') = braket(k, sqrt(hat(T)) (hat(nabla)_parallel ln hat(B)) sgn(hat(k)_parallel), k')
$



==== Equilibrium profile multiplication operator $M$

방정식에는 다음과 같은 항이 존재한다:

$
  hat(T) pdv(tilde(n), macron(t)) \
  hat(F)(rho) hat(O) tilde(f) \
  tilde(T) = 1/hat(n) tilde(P) - hat(T)/hat(n) tilde(n)
$

$
  M_T equiv hat(T)(rho) equiv "M_T" \
  M_(1/n) equiv 1/hat(n)(rho) equiv "M_one_over_n" \
  M_(T/n) equiv hat(T)(rho)/hat(n)(rho) equiv "M_T_over_n" \
$

multiplication의 M를 따왔다.

$
  M_(T k k') = braket(k, hat(T), k') = delta_(n n') delta_(m m') integral_0^1 rho dif rho W_k hat(T) W_k'
$

$
  tilde(T) = M_(1/n) tilde(P) - M_(T/n) tilde(n)
$

=== PDE to Matrix equation

$ markrect(
  pdv(tilde(n), macron(t)) = + hat(n)/hat(T) i hat(omega)_* tilde(Phi) - hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) - 2 hat(n)/hat(T) i hat(omega)_d tilde(Phi) - 2/hat(T) i hat(omega)_d tilde(P) + eta_i hat(n)/hat(T) i hat(omega)_* tilde(delta Phi) - hat(n)/hat(T) i hat(omega)_d tilde(delta Phi) quad ("Normalized density eq.")
)
$


$ markrect(
  pdv(tilde(V)_parallel, macron(t)) = 
  - hat(nabla)_parallel tilde(Phi) 
  - 1/hat(n) hat(nabla)_parallel tilde(P) 
  - tilde(delta Phi) hat(nabla)_parallel ln hat(B)
  - 4 i hat(omega)_d tilde(V)_parallel
  - 2 nu_5 hat(abs(omega_d)) tilde(V)_parallel quad ("Normalized velocity eq.")
)
$

#box(
  stroke: .048em,
  radius: 0pt,
  inset: (x: .4em, y: .4em),
)[
  $pdv(tilde(P), macron(t)) &=
    + (1 + eta_i) hat(n) i hat(omega)_* tilde(Phi)
    + i 4/3 sqrt(2/pi)
      hat(B) hat(nabla)_parallel [
      (hat(n)sqrt(hat(T))) / hat(B)
      sgn(k_parallel) tilde(T) ]
    - 10/3 i hat(n) hat(omega)_d tilde(T)
    + 5/3 (
      hat(T) pdv(tilde(n), macron(t))
      - hat(n) i hat(omega)_* tilde(Phi)
    )
    \
    &+ 2/3 hat(n) i hat(omega)_*
      (tilde(delta Phi) + eta_i tilde(delta chi))
    - 2/3 hat(n) i hat(omega)_d
      (2 tilde(delta Phi) + tilde(delta chi))
    - 2 nu hat(n) hat(abs(omega_d)) tilde(T) quad ("Normalized pressure eq.")$ 
]

각 항들을 앞서 정의한 연산자들로 바꾸면,

$
  pdv(tilde(n), macron(t)) &= 
  + Omega_(* n/T) Gamma_1 phi 
  - i K_(parallel n) tilde(V)_parallel 
  + G_n tilde(V)_parallel
  - 2 Omega_(d n/T) Gamma_1 phi 
  - 2 Omega_(d 1/T) tilde(P) 
  + Omega_(* eta n/T) Gamma_2 phi 
  - Omega_(d n/T) Gamma_2 phi \

  pdv(tilde(V)_parallel, macron(t)) &= 
  -i K_parallel Gamma_1 phi 
  - i K_(parallel 1/n) tilde(P) 
  - G Gamma_2 phi
  - 4 Omega_d tilde(V)_parallel 
  - 2 a_5 Omega_(d "abs") tilde(V)_parallel 
  - 2 b_5 Omega_d tilde(V)_parallel \

  pdv(tilde(P), macron(t)) &= 
  + Omega_(* n) Gamma_1 phi 
  + Omega_(* eta n) Gamma_1 phi 
  - 4/3 sqrt(2/pi) ( K_(parallel|| n sqrt(T)) 
  + i G_(n sqrt(T) sgn) ) tilde(T)
  - 10/3 Omega_(d n) tilde(T) 
  + 5/3 M_T pdv(tilde(n), macron(t)) \
  &- 5/3 Omega_(* n) Gamma_1 phi 
  + 2/3 Omega_(* n) Gamma_2 phi 
  + 2/3 Omega_(* eta n) Gamma_3 phi 
  - 4/3 Omega_(d n) Gamma_2 phi 
  - 2/3 Omega_(d n) Gamma_3 phi
  - 2 a_"iso" Omega_(d "abs" n) tilde(T) - 2 b_"iso" Omega_(d n) tilde(T)
$

이 된다.

변수별로 정리하면

$
  pdv(tilde(n), macron(t)) &= 
  ( -i K_(parallel n) + G_n ) tilde(V)_parallel

  - 2 Omega_(d 1/T) tilde(P) 

  + Omega_(* n/T) Gamma_1 phi 
  - 2 Omega_(d n/T) Gamma_1 phi 
  + Omega_(* eta n/T) (Gamma_1^2-Gamma_1) phi 
  - Omega_(d n/T) (Gamma_1^2-Gamma_1) phi \

  &= 
  ( -i K_(parallel n) + G_n ) tilde(V)_parallel

  - 2 Omega_(d 1/T) tilde(P) 

  + ( +Omega_(* n/T) Gamma_1 - Omega_(d n/T) (Gamma_1+Gamma_1^2) + Omega_(* eta n/T) (Gamma_1^2-Gamma_1) ) phi \



  pdv(tilde(V)_parallel, macron(t)) &= 
  ( - (4 + 2 b_5) Omega_d 
  - 2 a_5 Omega_(d "abs")
  )
  tilde(V)_parallel

  - i K_(parallel 1/n) tilde(P) 

  + ( - i K_parallel Gamma_1 - G (Gamma_1^2-Gamma_1) ) 
  phi 

  \

  pdv(tilde(P), macron(t)) &= 
  ( 
  - 4/3 sqrt(2/pi) ( K_(parallel|| n sqrt(T)) 
  + i  G_(n sqrt(T) sgn) )
  - 10/3 Omega_(d n) 
  - 2 a_"iso" Omega_(d "abs" n)
  - 2 b_"iso" Omega_(d n)
  )
  tilde(T)

  +5/3 M_T pdv(tilde(n), macron(t)) \

  &+ ( 
    2/3 Omega_(* n) (Gamma_1^2 - 2 Gamma_1) 
  + 2/3 Omega_(* eta n) (2Gamma_1^3 - 3Gamma_1^2 + 5/2 Gamma_1) 
  - 2/3 Omega_(d n) (2Gamma_1^3 - Gamma_1^2 - Gamma_1) 
  ) 
  phi

$

$
  "Temperature term" = ( 
  - 4/3 sqrt(2/pi) ( K_(parallel|| n sqrt(T)) 
  + i G_(n sqrt(T) sgn) )
  - (10/3 + 2 b_"iso") Omega_(d n) 
  - 2 a_"iso" Omega_(d "abs" n)
  )
  (M_(1/n) tilde(P) - M_(T/n) tilde(n)) <- tilde(T) = 1/hat(n) tilde(P) - hat(T)/hat(n) tilde(n) \

  = (
  - 4/3 sqrt(2/pi) ( K_(parallel|| n sqrt(T)) 
  + i G_(n sqrt(T) sgn) )
  - (10/3 + 2 b_"iso") Omega_(d n) 
  - 2 a_"iso" Omega_(d "abs" n)
  ) M_(1/n) tilde(P) 
  \
  + (
  4/3 sqrt(2/pi) ( K_(parallel|| n sqrt(T)) 
  + i G_(n sqrt(T) sgn) )
  + ( 10/3 + 2 b_"iso" )Omega_(d n) 
  + 2 a_"iso" Omega_(d "abs" n)
  )
  M_(T/n) tilde(n)
$


각 항의 연산자를 $A_(i j)$로 놓으면,

$
  pdv(, macron(t)) vec(tilde(n), tilde(V)_parallel, tilde(P)) = mat(0, A_(1 2), A_(1 3), A_(1 4);
   0, A_(2 2), A_(2 3), A_(2 4);
   A_(3 1), 0, A_(3 3), A_(3 4);
   )
  vec(tilde(n), tilde(V)_parallel, tilde(P), phi) 
  + vec(0,0,5/3 M_T pdv(tilde(n), macron(t)))
$

$
  5/3 M_T pdv(tilde(n), macron(t)) 
  &= 5/3 M_T ( A_(1 2) V + A_(1 3) P + A_(1 4) phi )
  &= 5/3 M_T vec(0, A_(1 2), A_(1 3), A_(1 4)) dot vec(tilde(n), tilde(V)_parallel, tilde(P), phi) 
$
$phi$ given by gyrokinetic Poisson equation.

== Thomas algorithm

삼중대각행렬을 $O(n)$으로 풀 수 있는 알고리즘.

Gyro-average 연산자를 통해 gyro-averaged potential을 구하기 위해서는 삼중 대각 행렬을 풀어야 한다.

더 정확히는, 다음을 풀어야 한다.
Padé 근사로 정의한 gyro-average 연산자는

$
  Phi = Gamma_1 phi,
  quad Gamma_1 = (I + b / 2)^(-1),
  quad b = -rho_i^2 nabla_perp^2
$

이다. $Gamma_1$의 역역산자를 직접 구하지 않고 다음 선형계를 직접 푼다.

$
  A Phi = phi,
  quad A = Gamma_1^(-1) = I + b / 2
$


$
  mat(
    Gamma_(1 1), Gamma_(1 2), Gamma_(1 3), ..., Gamma_(1 N);
    Gamma_(2 1), Gamma_(2 2), Gamma_(2 3), ..., Gamma_(2 N);
    dots.v, dots.v, dots.v, dots.down, dots.v,;
    Gamma_(N 1), Gamma_(N 2), Gamma_(N 3), ..., Gamma_(N N);
  ) vec(Phi_1, Phi_2, Phi_3, dots.v, Phi_N) = vec(phi_1, phi_2, phi_3, dots.v, phi_N) 
$

계수들을 $(n,m)$ 모드별로 묶으면 각 블록 행렬은 삼중대각행렬이 된다.

$
  
$

== Thomas algorithm

Thomas algorithm은 삼중대각 선형계를 행렬의 크기에 비례하는 $O(N)$ 연산으로 푸는 알고리즘이다.

Padé 근사로 정의한 gyro-average 연산자는

$
  Phi = Gamma_1 phi,
  quad Gamma_1 = (I + b / 2)^(-1),
  quad b = -rho_i^2 nabla_perp^2
$

이므로, $Gamma_1 = A^(-1)$을 명시적으로 구성하지 않고 다음 선형계를 직접 푼다.

$
  A Phi = phi,
  quad A = Gamma_1^(-1) = I + b / 2
$

여기서 $I$는 항등연산자이다. 따라서 Thomas algorithm에 입력되는 행렬은 $Gamma_1$ 자체가 아니라 그 역연산자인 $A = I + b / 2$이다.

$A$는 $n$과 $m$을 바꾸지 않으므로, 전체 행렬은 $(n, m)$별 블록대각행렬이다. 즉,

$
  A_(n m p, n' m' p')
  = delta_(n n') delta_(m m') A_(p p')^(n m)
$

이며, 고정된 $(n, m)$ 블록에서는

$
  A_(p p')^(n m)
  = delta_(p p') + 1 / 2 b_(p p')^(n m)
$

를 이용하여

$
  sum_(p') A_(p p')^(n m) Phi_(n m p') = phi_(n m p)
$

를 푼다.

TRB의 Hermite 기저에서 $b$의 반경방향 부분은 $p$를 $p - 2$, $p$, $p + 2$에만 결합한다. 따라서 원래의 $p = 0, 1, 2, dots.h$ 순서에서는 행렬이 두 칸 떨어진 대각선을 가지며, 그대로는 보통 의미의 삼중대각행렬이 아니다.

이를 짝수와 홀수 $p$로 분리한다. 하나의 parity $sigma = 0, 1$을 고정하고

$
  p_j = 2 (j - 1) + sigma,
  quad j = 1, 2, dots.h, M_sigma
$

로 재배열하면, 각 $(n, m, sigma)$에 대해 독립적인 삼중대각 선형계를 얻는다. 이 블록에서

$
  x_j = Phi_(n m p_j),
  quad s_j = phi_(n m p_j)
$

로 두고, 아래쪽 대각성분, 주대각성분, 위쪽 대각성분을 각각

$
  a_j = 1 / 2 b_(p_j, p_(j - 1))^(n m),
  quad d_j = 1 + 1 / 2 b_(p_j, p_j)^(n m),
  quad c_j = 1 / 2 b_(p_j, p_(j + 1))^(n m)
$

로 정의한다. 경계에서는 $a_1 = 0$, $c_(M_sigma) = 0$으로 둔다. 그러면 풀어야 할 선형계는

$
  mat(
    d_1, c_1, 0, dots.h, 0;
    a_2, d_2, c_2, dots.h, 0;
    0, a_3, d_3, dots.down, dots.v;
    dots.v, dots.down, dots.down, d_(M_sigma - 1), c_(M_sigma - 1);
    0, dots.h, 0, a_(M_sigma), d_(M_sigma)
  )
  vec(
    x_1,
    x_2,
    x_3,
    dots.v,
    x_(M_sigma)
  )
  =
  vec(
    s_1,
    s_2,
    s_3,
    dots.v,
    s_(M_sigma)
  )
$

이 된다.

Thomas algorithm은 먼저 전진 소거를 수행한다. 보조 변수 $beta_j$, $g_j$, $y_j$를 도입하여

$
  beta_1 = d_1,
  quad y_1 = s_1 / beta_1
$

로 시작하고, $j = 2, 3, dots.h, M_sigma$에 대해

$
  g_j = c_(j - 1) / beta_(j - 1),
  quad beta_j = d_j - a_j g_j,
  quad y_j = (s_j - a_j y_(j - 1)) / beta_j
$

를 순서대로 계산한다.

그다음 후진 대입을 수행한다. 먼저

$
  x_(M_sigma) = y_(M_sigma)
$

로 두고, $j = M_sigma - 1$부터 $j = 1$까지 역순으로

$
  x_j = y_j - g_(j + 1) x_(j + 1)
$

를 계산한다. 마지막으로 짝수와 홀수 블록의 해를 원래 $p = 0, 1, 2, dots.h$ 순서로 다시 배치하면 gyro-averaged potential의 계수 $Phi_(n m p)$를 얻는다.

한 $(n, m)$ 블록의 전체 radial basis 수를 $N_p$라 하면, 두 parity 블록을 모두 푸는 계산량과 추가 저장공간은 $O(N_p)$이다. 또한 평형과 기저가 고정되어 행렬 $A$가 변하지 않고 우변 $phi$만 바뀌는 경우에는 $beta_j$와 $g_j$를 한 번 계산하여 재사용할 수 있다.

TRB의 `invtridiag` 루틴은 이름과 달리 역행렬을 명시적으로 만들지 않는다. 위의 전진 소거와 후진 대입으로 $A x = s$를 직접 푼다. 계산 과정에서는 모든 $beta_j$가 0이 아니어야 하며, 어떤 $beta_j$가 0에 매우 가까우면 pivoting을 포함한 다른 선형계 풀이가 필요하다.

위의 짝수·홀수 분리는 resonant helical mode에 사용하는 Hermite 기저에 해당한다. 반경방향 Bessel 기저에서는 $b$가 대각행렬이므로 각 계수를 해당 주대각성분으로 나누면 되고, Thomas algorithm이 필요하지 않다.

$A = I + b / 2$라 두고, $p = 0, 1, dots.h, N_p - 1$로 둔다.

전체 모드 지수를 $k = (n, m, p)$로 쓰면 선형계의 원소별 표현은

$
  sum_(n') sum_(m') sum_(p')
  A_(n m p, n' m' p') Phi_(n' m' p')
  = phi_(n m p)
$

이다. $A$는 $n$과 $m$을 바꾸지 않으므로,

$
  A_(n m p, n' m' p')
  = delta_(n n') delta_(m m') A_(p p')^(n m),
  quad
  A_(p p')^(n m)
  = delta_(p p') + 1 / 2 b_(p p')^(n m)
$

로 쓸 수 있다.

Hermite 기저에서 $b$는 같은 $(n,m)$ 블록 안의
$p - 2$, $p$, $p + 2$만 결합한다. 다음과 같이 세 대각성분을 정의하자.

$
  ell_p^(n m) &= 1 / 2 b_(p, p - 2)^(n m), \
  d_p^(n m) &= 1 + 1 / 2 b_(p p)^(n m), \
  u_p^(n m) &= 1 / 2 b_(p, p + 2)^(n m).
$

그러면

$
  A_(p p')^(n m)
  = ell_p^(n m) delta_(p', p - 2)
  + d_p^(n m) delta_(p' p)
  + u_p^(n m) delta_(p', p + 2)
$

이고, 각 $p$에 대한 방정식은

$
  ell_p^(n m) Phi_(n m (p - 2))
  + d_p^(n m) Phi_(n m p)
  + u_p^(n m) Phi_(n m (p + 2))
  = phi_(n m p)
$

가 된다. 존재하지 않는 $p - 2$ 또는 $p + 2$ 모드에 대응하는 항은
첫 행과 마지막 행에서 생략한다.

이하 하나의 $(n,m)$ 블록 안에서는 위첨자 $(n,m)$를 생략한다.
자연스러운 $p = 0, 1, 2, dots.h$ 순서에서 위 선형계는

$
  mat(
    d_0, 0, u_0, 0, 0, 0, dots.h;
    0, d_1, 0, u_1, 0, 0, dots.h;
    ell_2, 0, d_2, 0, u_2, 0, dots.h;
    0, ell_3, 0, d_3, 0, u_3, dots.h;
    0, 0, ell_4, 0, d_4, 0, dots.down;
    0, 0, 0, ell_5, 0, d_5, dots.down;
    dots.v, dots.v, dots.v, dots.v, dots.down, dots.down, dots.down
  )
  vec(
    Phi_(n m 0),
    Phi_(n m 1),
    Phi_(n m 2),
    Phi_(n m 3),
    Phi_(n m 4),
    Phi_(n m 5),
    dots.v
  )
  =
  vec(
    phi_(n m 0),
    phi_(n m 1),
    phi_(n m 2),
    phi_(n m 3),
    phi_(n m 4),
    phi_(n m 5),
    dots.v
  )
$

와 같다. 즉, 원래 $p$ 순서에서는 주대각선과 두 칸 떨어진
위·아래 대각선만 0이 아니다.

서로 다른 $(n,m)$ 모드들을
$(n_1,m_1), (n_2,m_2), dots.h, (n_J,m_J)$라 하자.
각 $(n_i,m_i)$ 블록의 계수벡터를

$
  Phi^(n_i m_i)
  = vec(
    Phi_(n_i m_i 0),
    Phi_(n_i m_i 1),
    Phi_(n_i m_i 2),
    dots.v
  ),
  quad
  phi^(n_i m_i)
  = vec(
    phi_(n_i m_i 0),
    phi_(n_i m_i 1),
    phi_(n_i m_i 2),
    dots.v
  )
$

로 정의하면 전체 선형계는

$
  mat(
    A^(n_1 m_1), 0, dots.h, 0;
    0, A^(n_2 m_2), dots.h, 0;
    dots.v, dots.v, dots.down, dots.v;
    0, 0, dots.h, A^(n_J m_J)
  )
  vec(
    Phi^(n_1 m_1),
    Phi^(n_2 m_2),
    dots.v,
    Phi^(n_J m_J)
  )
  =
  vec(
    phi^(n_1 m_1),
    phi^(n_2 m_2),
    dots.v,
    phi^(n_J m_J)
  )
$

가 된다. 따라서 각 $(n,m)$ 블록은 서로 독립적으로

$
  (I + b / 2)^(n_1 m_1) Phi^(n_1 m_1)
  &= phi^(n_1 m_1), \
  (I + b / 2)^(n_2 m_2) Phi^(n_2 m_2)
  &= phi^(n_2 m_2), \
  &dots.v \
  (I + b / 2)^(n_J m_J) Phi^(n_J m_J)
  &= phi^(n_J m_J)
$

을 만족한다.

이제 하나의 $(n,m)$ 블록에서 $p$를 짝수와 홀수로 나눈다.

$
  Phi_"even"^(n m)
  = vec(
    Phi_(n m 0),
    Phi_(n m 2),
    Phi_(n m 4),
    dots.v
  ),
  quad
  Phi_"odd"^(n m)
  = vec(
    Phi_(n m 1),
    Phi_(n m 3),
    Phi_(n m 5),
    dots.v
  )
$

로 정의하고, $phi_"even"^(n m)$과 $phi_"odd"^(n m)$도 같은 방식으로
정의한다. 즉, 원래 계수벡터의 순서를

$
  Phi^(n m)
  ->
  vec(
    Phi_"even"^(n m),
    Phi_"odd"^(n m)
  )
$

로 재배열한다.

$p$가 $p - 2$와 $p + 2$에만 결합하므로 짝수 $p$는 짝수 $p$와만,
홀수 $p$는 홀수 $p$와만 결합한다. 따라서 재배열된 선형계는

$
  mat(
    A_"even"^(n m), 0;
    0, A_"odd"^(n m)
  )
  vec(
    Phi_"even"^(n m),
    Phi_"odd"^(n m)
  )
  =
  vec(
    phi_"even"^(n m),
    phi_"odd"^(n m)
  )
$

가 된다. 두 parity 블록은 각각

$
  A_"even"^(n m)
  = mat(
    d_0, u_0, 0, dots.h;
    ell_2, d_2, u_2, dots.h;
    0, ell_4, d_4, dots.down;
    dots.v, dots.down, dots.down, dots.down
  ),
  quad
  A_"odd"^(n m)
  = mat(
    d_1, u_1, 0, dots.h;
    ell_3, d_3, u_3, dots.h;
    0, ell_5, d_5, dots.down;
    dots.v, dots.down, dots.down, dots.down
  )
$

와 같은 삼중대각행렬이다.

원소별로도 짝수와 홀수 방정식은 각각

$
  ell_(2 j) Phi_(n m (2 j - 2))
  + d_(2 j) Phi_(n m (2 j))
  + u_(2 j) Phi_(n m (2 j + 2))
  &= phi_(n m (2 j)), \
  ell_(2 j + 1) Phi_(n m (2 j - 1))
  + d_(2 j + 1) Phi_(n m (2 j + 1))
  + u_(2 j + 1) Phi_(n m (2 j + 3))
  &= phi_(n m (2 j + 1))
$

로 분리된다. 첫 행과 마지막 행에서는 범위를 벗어나는 항을 생략한다.

== Time evolution of coefficient vector

Explicit midpoint method (RK2)를 이용하여 계수 벡터의 시간 진화를 계산한다.

$
bold(F)_(alpha, i + 1 / 2) &= bold(F)_(alpha, i) + (Delta t / 2) bold(A) bold(F)_(alpha, i) \
bold(F)_(alpha, i + 1) &= bold(F)_(alpha, i) + Delta t bold(A) bold(F)_(alpha, i + 1 / 2)
$

계수 벡터를 $bold(F)(t)$라고 하면, 시간 진화 방정식은 다음과 같다.

$
dv(bold(F)(t), t) = bold(A) bold(F)(t)
$

== Numerical integral

컴퓨터를 이용해 적분을 수행하기 위해 수치적 방법이 사용되어야 한다.

$
  I = integral_0^1 f(rho) d rho 
$

`eigensolver_ITG`, `TRB` 는 수치 적분법으로 사다리꼴 방법을 사용한다.

하지만 이 방법은 몇몇 새로운 연산자 계산에는 적합하지 않다.

=== 사다리꼴 방법

도메인을 이산화한 뒤, 각 구간 끝에서의 점으로부터 영역의 넓이를 사다리꼴로 보고 더한다.

$
  I = integral_0^1 f(rho) d rho &= [integral_0^r_1 + integral_(r_1)^r_2 + integral_(r_2)^r_3 + ... + integral_(r_(n-1))^1] f(rho) d rho \
  &approx 1/2 Delta rho [ f(0) + f(r_1) ] + 1/2 Delta rho  [ f(r_1) + f(r_2) ] + ... + 1/2 Delta rho  [ f(r_(n-1)) + f(1) ] \
  
  &= Delta rho ( 1/2 f(rho_1) + sum_(q=2)^(N-1) f(rho_q) + 1/2 f(rho_N) )
$


=== 적분 구간 분할 법

사다리꼴 방법은 매끄러운 함수에 대해서는 잘 작동하지만, 미분 불가능한 함수나, 불연속 함수에서 큰 오차를 만든다.

이 문제를 해결하기 위해서는 적분 구간을 나누어 함수를 매끄러운 함수로 만드는 것이다.

함수의 불연속 점의 위치를 $rho_(d, 1), rho_(d, 2), ... rho_(d, N)$ 이라 하면,

$
  I = integral_0^1 f(rho) d rho &= [integral_0^rho_(d,1) + integral_(rho_(d,1))^rho_(d,2) + integral_(rho_(d,2))^rho_(d,3) + ... + integral_(rho_(d,n-1))^1] f(rho) d rho \
$

으로 나눌 수 있다. 이제 각 적분은 매끄러운 함수에 대한 적분이므로 기존 적분법으로 적분할 수 있다.

우리가 사용하는 연산자들에서 이런 문제가 발생하는 경우는

$
  sgn(k_parallel), quad sgn(W_k), quad abs(W_k)
$

등이다.

다행히, 대수적으로 영점을 구할 수 있으므로 적분 구간 분할은 어렵지 않다. (Bessel 제외)

=== 구현

직접 구현하거나, `scipy.integrate`의 `quad`를 사용할 수 있다.

직접 구현하는 경우, piecewise 계산과 적분 계산을 모두 구현해야 한다.

적분 계산 구현은 라이브러리를 사용하자. Gauss-Legendre 방법은 `numpy.polynomial.legendre`의 `leggauss`를 사용하면 된다.

`quad`는 breakpoints를 입력 받아 QUADPACK 기반의 adaptive quadrature로 적분을 계산한다.

두 방법 중 어느것이 더 좋은 성능을 낼지는 비교해봐야 한다. 일단은 빠른 구현이 가능한 quad를 사용한다.