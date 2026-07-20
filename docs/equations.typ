#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/quill:0.7.3": *

// preamble의 템플릿과 사용자 정의 markrect를 실제로 가져옴
#import "preamble.typ": setup, markrect, markul, markhl

// preamble의 set/show 규칙을 이 문서 전체에 적용
#show: setup

#outline()


= Physics

사용하는 수학들을 정리한 문서.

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

=== Notation & Normalization


$V_"th"$는 뭐지?? -> 열 운동에 의한 속력 $sqrt(T/m)$


Normalization :
$
  
  f = f_0 + f_1 = f_"ref" ( hat(f) + rho_* tilde(f) ), hat(f) = f_0/f_"ref", tilde(f) = f_1/(rho_* f_"ref"), \
  
  a nabla f_0 = hat(nabla) f_0, tilde(nabla)_perp f_1 = rho_* a nabla_perp f_1, 
  hat(nabla)_parallel f_1 = a nabla_parallel f_1, 
  t_"ref" pdv(f, t) = pdv(f, macron(t)) \
  
  rho = r/a, rho_* = rho_(s,"ref")/a, rho_(s,"ref") = c_(s,"ref")/omega_(c,"ref"), \
  
  c_(s,"ref") = sqrt(T_"ref"/m_i), omega_(c,"ref") = (e_i B_"ref")/(m_i c), t_"ref" = a/c_(s,"ref"), macron(t) = t/t_"ref"\
$

Normalization factor:

$
  phi_"ref" = T_"ref"/e_i, P_"ref" = n_"ref" T_"ref", V_"ref" = rho_(s,"ref")/t_"ref" = (rho_* a)/t_"ref" = rho_* c_(s,"ref")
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
$m_i$는 이온 질량이다. $rho_i$는 $a rho_*$이다.


$nu_j$는 토로이달 닫음 계수이다. Beer-Hammett model은 gyrokinetic 결과와 맞추기 위한 계수들을 도입하는데, 논문에 값이 주어져 있다.

다만 주어진 값들은 '4+2' 혹은 '3+1' model에 맞추어진 값이지, 우리의 '3+0' model에 맞추어진 것이 아니다.

따라서 정확한 값은 직접 계산하여 맞추어야 하나, 일단은 단순히 등방화 과정을 따른다고 가정한다.

$
  p = (p_parallel + 2 p_perp)/3, T_parallel = T_perp \
  cases(
    pdv(p_parallel, t) = 2 abs(omega_d) ( nu_1 T_parallel + nu_2 T_perp ) + dots ,
    pdv(p_perp, t) = 2 abs(omega_d) ( nu_3 T_parallel + nu_4 T_perp) + dots 
  )


  quad("Beer-Hammett '3+1' model") \

  pdv(p, t) = 2 abs(omega_d) ( nu_1 + nu_2 + 2 nu_3 + 2 nu_4 )/3 T + dots \

  nu_"iso" approx ( nu_1 + nu_2 + 2 nu_3 + 2 nu_4 )/3
$

$
  nu_j = (a_j, b_j) = a_j + i b_j (|omega_d|)/omega_d \
  |omega_d|nu_j = a_j|omega_d| + i b_j omega_d \

  nu_1 = (1.232, 0.437) \
  nu_2 = (-0.912, 0.362) \
  nu_3 = (-1.164, 0.294) \
  nu_4 = (0.478, -1.926) \
  nu_5 = (0.515, -0.958) \

  nu_"iso" = ()
$

=== Closures

- Gyrokinetic Poisson equation

준중성 방정식에 전자의 단열 반응을 가정하면, 라플라시안 방정식 형태로 변환 가능하다.

$
n_(e 1) + n_0 (1 - Gamma_0) (e phi / T_0) = macron(n)_i = Gamma_1 n_(i 1) + (n_0 / T_0) Gamma_2 T_1 quad ("SI") \

tilde(n)_e + (1 - Gamma_0) tilde(phi) = tilde(macron(n))_i = Gamma_1 tilde(n)_i + Gamma_2 tilde(T)_i quad ("Normalized")
$


$
  n_(e 1) = n_0 exp[e(phi-chevron.l phi chevron.r)/T_(e 0)] approx n_0/T_(e 0) e ( phi - chevron.l phi chevron.r )
  
$

Zonal 성분이 없다고 가정하면, $chevron.l phi chevron.r = 0$이므로

$ 
  n_(e 1) = n_0/T_(e 0) phi = n_0 T_0/T_(e 0) e/T_0 phi = n_0 tau rho_* tilde(phi) , quad tau equiv T/T_e \ 
  tilde(n)_e = n_(e 1) / (rho_* n_0) approx tau tilde(phi)
$

이를 준중성 식에 대입하고 정리하면

$
  (tau I + I - Gamma_0) tilde(phi) = Gamma_1 tilde(n)_i + Gamma_2 tilde(T)_i
$

이다. 여기서 $I$는 항등 연산자이다. 즉, potential은 밀도와 온도로 구할 수 있다.


- Toroidal closure ($abs(omega_d)$)

$
approx (rho V_(upright("ti")) / R) abs(k_theta cos theta + k_r sin theta)
$

== Linearized equations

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
  &= (e n_0)/T_0 ( T_0/(e B) vb(b) times grad ln n_0 dot grad ) Phi \
  &= (e n_0)/T_0 (i omega_*) Phi
$

$
  grad P_0 &= grad( n_0 T_0 ) \ 
  &= T_0 grad n_0 + n_0 grad T_0 \
  &= P_0 ( (grad n_0)/n_0 + (grad T_0)/T_0 ) \
  &= P_0 ( grad ln n_0 + grad ln T_0 ) \
  "Since" eta_i = (grad ln T_0)/(grad ln n_0) \
  grad P_0 &= P_0 (1 + eta_i) grad ln n_0 = T_0 (1+eta) grad n_0 \
  
  vb(V)_Phi dot grad P_0 &= T_0 (1+eta_i) vb(V)_Phi dot grad n_0 \
  &= T_0 (1 + eta_i) ( (e n_0)/T_0 i omega_* Phi ) \
  &= e (1+eta_i) n_0 i omega_* Phi 
$

== Normalized-linearized equations

- density equation

$
  pdv(n_1, t) + (e n_0)/T_0 (i omega_*) Phi &= -n_0 B nabla_parallel V_(parallel 1) / B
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
  pdv(tilde(n), macron(t)) + hat(n)/hat(T) i hat(omega)_* tilde(Phi) = - hat(n) hat(B) hat(nabla)_parallel tilde(V)_parallel/hat(B) - 2 hat(n)/hat(T) i hat(omega)_d tilde(Phi) - 2/hat(T) i hat(omega)_d tilde(P) + eta_i hat(n)/hat(T) i hat(omega)_* tilde(delta Phi) - hat(n)/hat(T) i hat(omega)_d tilde(delta Phi) quad ("Normalized density eq.")
$



== Gyrokinetic Poisson equation

준중성 조건은 $tilde(n), tilde(T)$로 $phi$를 구할 수 있게 하는 클로저 역할을 한다.



== Gyroaverage

입자의 Guiding center가 느끼는 electric potential은 실제 전위 $phi$가 아닌 gyro-averaged potential $Phi$이다.

이 둘 사이의 관계식은 다음과 같다.
$
  Phi = Gamma_1 phi, Gamma_1 = 1/(1+b\/2), b = -k_perp^2 rho_i^2
$

이러한 관계를 가지는 이유는 간략히만 정리하면

$
  (phi_k) = 
$

= Numerical scheme

== Spectral method

Solution을 기저함수의 선형 결합으로 근사하여 미분방정식을 행렬방정식으로 바꾸어 푼다.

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


i hat(k)_parallel = hat(nabla)_parallel"로 정의하면," \



  hat(nabla)_parallel F &= sum_(m n) i hat(k)_parallel F(rho, t) e^(i(m theta - n zeta)) \
  hat(k)_parallel &equiv epsilon (m/q - n) \
  &= epsilon m (1/q - 1/q_(m n)) 
$

$rho approx rho_(m n)$ 근처에서 $1/q$를 근사하자.

$
  1/q approx 1/q_(m n) + pdv(1\/q, rho)|_(m n) (rho - rho_(m n)) = 1/q_(m n) - 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

이를 위 식에 대입하고 정리하면,

$
  hat(k)_parallel approx - epsilon m 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

$rho$의 함수로 정리되었다. 실제로 기저 함수에 곱하여보자. 각도 방향으로는 아무 영향을 주지 않으므로, 반경 방향 기저 함수 $W_(m n p)(rho)$를 곱한 경우를 생각한다. Gaussian-Hermite 기저를 사용한다.

$
  W_(m n p)(rho) equiv 1/( sqrt(2 rho w_(m n)) nu_p ) H_p (x) e^(-x^2\/2)
$
where $x = (rho - rho_(m n))/w_(m n), quad q(rho_(m n)) = m/n, quad nu_p = 2^(p/2) Gamma(p+1)^(1/2) pi^(1/4)$

즉 $x$의 함수로 다루는 것이 더 편리하다. $hat(k)_parallel$을 $x$로 다시 쓰면,
$
  hat(k)_parallel = - epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n) x = kappa_(m n) x \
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

마지막으로 행렬로 바꾸면,

$
  &hat(k)_(parallel k k') = braket(k, hat(k)_parallel, k') = -kappa_(m n) delta_(m m') delta_(n n') [ sqrt(p/2) braket(W_(p-1), W_p') + sqrt((p+1)/2) braket(W_(p+1), W_p') ] \
  
  &markrect(
    hat(k)_(parallel k k') = -kappa_(m n) delta_(m m') delta_(n n') [ sqrt(p/2) delta_(p-1, p') + sqrt((p+1)/2) delta_(p+1, p') ] quad kappa_(m n) equiv epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n)
  )
$

로 써진다.

- $abs(hat(k)_parallel)$

한편 $abs(hat(k)_parallel)$ 연산자는 언뜻 보았을 때는
$
  hat(abs(k))_(parallel k k') = abs(hat(k)_parallel)_(k k')
$
일 것 같지만, 전혀 그렇지 않다. 이는 $hat(k)$ 유도과정에서 $k$의 선형성을 사용하였기 때문이다$(x H_p)$. $abs(k)$는 선형성이 없으므로, 전혀 다른 연산자가 된다. 따라서 $abs(k)$ 연산자는 직접 계산해야 한다.

상세한 유도과정은 따라가지 않았다. 다만 결과는 직관적이다. 국소화 근사 없는 $q$로 바로 적분한다.

$
markrect(
  hat(abs(k))_(parallel k k') = delta_(m m') delta_(n n') epsilon integral_0^1 rho dif rho abs(m/q - n) W_k (rho) W_k' (rho) )  \ 
$

국소화 근사를 사용하면 
$
  
  hat(abs(k))_(parallel k k') approx abs(kappa_(m n)) delta_(m m') delta_(n n') braket(W_p, abs(x), W_p') \
$
이다. 다만 이 경우에도 행렬은 $(n m)$ 블록에서 dense하여 근사 없는 연산자를 채택했다.

=== derivative of radial basis function

TRB 26p.


증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.


==== Perpendicular Laplacian $hat(nabla)_perp^2$, Gyro-average operator $Gamma$

TRB 26p.

증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.

자기장에 수직한 방향으로의 미분이므로, 반경 방향 기저에만 작용한다.

또한, gyro-averaged potential $Phi$도 구할 수 있다.

$
  Phi = Gamma_0^(1\/2) phi, Gamma_0^(1\/2) = (1+b/2)^(-1) \
$


$
  tilde(nabla)_perp^2 W_(m n p)(rho) approx
$

#image("/assets/image.png")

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
  rho_i = v_(t i)/omega_i quad ("ion thermal gyroradius") \
  v_(t i) = sqrt(T_i/m_i) quad ("ion thermal velocity") \
  omega_i = (e B)/(m_i c) quad ("ion cyclotron frequency") \
  rho_(s,"ref") = c_(s,"ref")/omega_i quad ("ion sound gyroradius") \
  c_(s,"ref") = sqrt(T_(i,"ref")/m_i) quad ("ion sound velocity") \
  rho_i = rho_(s,"ref") sqrt(T_i/T_(i,"ref")) = rho_(s,"ref") sqrt(tilde(T)_i (r)) \

  b = - rho_i^2 nabla_perp^2 = - (rho_(s,"ref")^2 tilde(T)_i (r) ) (1/rho_(s,"ref")^2 tilde(nabla)_perp^2) = - tilde(T)_i (r) tilde(nabla)_perp^2 \
$

Hermite 기저는 $rho approx rho_(m n)$에 국소화 되므로, $tilde(T)_i (r) approx tilde(T)_i (rho_(m n))$로 근사할 수 있다. 그러면 $b$ 연산자 또한 삼중대각화된다.

$
  b_(k k') = braket(k, b, k') = - tilde(T)_i (rho_(m n)) tilde(nabla)^2_(perp k k') \
$

다만, $Gamma_1$은 $b$의 역연산자이므로, 삼중대각행렬을 푸는 것이 $Gamma_1$의 작용이 된다.

$
Gamma_1 = (1+b/2)^(-1). \
Phi = Gamma_1 phi -> (1+b/2) Phi = phi.
$

삼중대각행렬은 Thomas algorithm으로 빠르게 풀 수 있다.

- Hiher-order FLR operators $Gamma_2$ & $Gamma_3$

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

증명은 아직 못했다.

$
  [f, g] equiv vb(b) times grad f dot grad g approx hat(J)/r [ pdv(f, r) pdv(g, theta) - pdv(f, theta) pdv(g, r) ]
$

where $J_0 = 1/(R r)$, Jacobian of torus. $hat(J) = J/J_0$, normalized Jacobian.

$
  i omega_* f equiv T_0/(e B) vb(b) times grad ln n_0 dot grad f = T_0/(e B n_0) [n_0, f]
$

$
  i omega_d f equiv T_0/(2 e B) ( vb(b) times vb(chi) + vb(b) times grad ln B ) dot grad f approx T_0/(e B^2) [B, f] quad (vb(chi) approx grad ln B)
$

11p
$
  (2c)/(B^2) [B, F_1] = h_0/t_0 tilde(F)_0/tilde(phi)_0 (2 rho_(s 0)^2)/B [B, tilde(F)]
$



자기장은 원평형, large-aspect-ratio 가정에서 다음과 같이 주어진다.

$
  B = B_0 R_0/R, R = R_0 + r cos theta \
  B = B_0/(1+r/R_0cos theta), epsilon equiv 1/A equiv a/R_0 approx r/R_0 \
  B = B_0/(1+epsilon cos theta)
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

  i hat(omega)_* = hat(T)(rho) pdv(ln hat(n), rho) 1/rho pdv(, theta) quad "(Normalized)"
$

우리의 기저에 적용해보자.

$
  phi_k = W_k (rho) e^(i (m theta - n zeta) ) \
  i hat(omega)_* phi_k = hat(T) pdv(ln hat(n), rho) 1/rho pdv(, theta) W_k (rho) e^(i (m theta - n zeta) ) \
  = hat(T) pdv(ln hat(n), rho) 1/rho (i m) phi_k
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
  eta_i = dv(T, r) / T n / dv(n, r) = (nabla ln T_(i 0))/(nabla ln n_0) \
  n_0 eta_i omega_* = \
  n_0 eta_i omega_* \
  n_0/T_(i 0) eta_i omega_* \
  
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
  i hat(omega)_d = underbrace(t_"ref" T_"ref"/(e B) 1/a hat(T)/R, C_omega_d ) ( 1/rho cos theta pdv(, theta) + sin theta pdv(, rho) ) <- (B_"ref" R_"ref" = B R) \
  C_omega_d = t_"ref" c^2 m_i/(e B_"ref") 1/a 1/R_"ref" hat(T) = t_"ref" c^2/omega 1/a^2 epsilon = c/omega 1/a epsilon = rho_* epsilon \

  i hat(omega)_d = rho_* epsilon ( 1/rho cos theta pdv(, theta) + sin theta pdv(, rho) )

$

기저 함수에 적용하고 행렬 표현으로 정리하자.

$
  i hat(omega)_d phi_k = rho_* epsilon ( 1/rho cos theta (i m ) phi_k + sin theta pdv(, rho) phi_k )
$

$
  cos theta = (exp(i theta) + exp(-i theta)) / 2 \
  sin theta = (exp(i theta) - exp(-i theta)) / (2 i) \
$

$
  i hat(omega)_d phi_k = rho_* epsilon [ 
    
    1/rho i m 1/2 (W_(m+1,n,p) + W_(m-1,n,p)) 
    +
    1/(2 i) (W'_(m+1,n,p) - W'_(m-1,n,p))

    ]
$

해석적으로, $W'$은 다른 기저함수의 선형결합으로 표현할 수 있다. 하지만 이는 유한차수 근사, 균일하지 않은 $w_(m n)$으로 인해 좋은 근사가 아니다. 따라서 $braket(W_p, W_p')$를 수치적으로 계산한다.

== Thomas algorithm

삼중대각행렬을 $O(n)$으로 풀 수 있는 알고리즘.

== Time evolution of coefficient vector

Mid-point leap-frog method를 이용하여 계수 벡터의 시간 진화를 계산한다.

$
bold(F)_(alpha, i + 1 / 2) &= bold(F)_(alpha, i) + (Delta t / 2) bold(A) bold(F)_(alpha, i) \
bold(F)_(alpha, i + 1) &= bold(F)_(alpha, i) + Delta t bold(A) bold(F)_(alpha, i + 1 / 2)
$

계수 벡터를 $bold(F)(t)$라고 하면, 시간 진화 방정식은 다음과 같다.

$
dv(bold(F)(t), t) = bold(A) bold(F)(t)
$
