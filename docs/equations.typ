#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/mannot:0.3.1": markrect, markul, markhl
#import "@preview/quill:0.7.3": *

#import "@preview/equate:0.3.3": equate
#show: equate.with(breakable: true)
#set math.equation(numbering: "(1)")
#set math.equation(numbering: "(1)")
#show math.equation: it => {
  if it.block and not it.has("label") and it.numbering != none [
    #counter(math.equation).update(v => v - 1)
    #math.equation(it.body, block: true, numbering: none)
  ] else {
    it
  }
}
#show ref: it => {
  // provide custom reference for equations
  if it.element != none and it.element.func() == math.equation {
    // optional: wrap inside link, so whole label is linked
    link(it.target)[eq.~#it.element.numbering]
  } else {
    it
  }
}


#set heading(numbering: (..nums) => {
  let ns = nums.pos()
  let level = ns.len()

  if level == 1 {
    numbering("I.", ns.at(0))
  } else if level == 2 {
    numbering("1.", ns.at(1))
  } else if level == 3 {
    numbering("1.1.", ns.at(1), ns.at(2))
  }
})

// heading 들여쓰기
#show heading.where(level: 2): it => {
  pad(left: 1.5em)[#it]
}

#show heading.where(level: 3): it => {
  pad(left: 3em)[#it]
}

#outline()


= Physics

사용하는 수학들을 정리한 문서.

== Governing equations: Beer '3+0' model

3개의 모멘트 시간 진화 방정식과, 여러 closure들로 구성된다.

=== Moment equations

$
dv(n, t) &= -n_"eq" B nabla_parallel V_(parallel 1) / B
  - (2 e n_"eq") / T_"eq" upright(i) omega_d Phi
  - 2 / T_"eq" upright(i) omega_d P_1
  + (e n_"eq") / T_"eq" eta_i upright(i) omega_(ast.op) delta Phi
  - (e n_"eq") / T_"eq" upright(i) omega_d delta Phi \
dv(tilde(V)_parallel, t) &= - e / m_i nabla_parallel Phi
  - 1 / (m_i n_"eq") nabla_parallel P_1
  - e / m_i delta Phi nabla_parallel ln B
  - 4 upright(i) omega_d V_(parallel 1)
  - 2 abs(omega_d) nu_5 V_(parallel 1) \
dv(P, t) &= -2/3 B nabla_parallel Q_(i parallel 1)^(upright("LD")) / B
  - 10 / 3 n_"eq" upright(i) omega_d T_1
  + 5 / 3 T_"eq" dv(n, t)
  + 2 / 3 e n_"eq" upright(i) omega_(ast.op) (delta Phi + eta_i delta chi)
  - 2 / 3 e n_"eq" upright(i) omega_d (2 delta Phi + delta chi)
  - 2 n_"eq" abs(omega_d) nu T_1
$

=== Notation & Normalization


$V_"th"$는 뭐지??


Normalization :
$
  
  f = f_0 + f_1 = f_"ref" ( hat(f) + rho_* tilde(f) ), hat(f) = f_0/f_"ref", tilde(f) = f_1/(rho_* f_"ref"), \
  
  a nabla f_0 = hat(nabla) f_0, tilde(nabla)_perp f_1 = rho_* a nabla_perp f_1, 
  hat(nabla)_parallel f_1 = a nabla_parallel f_1, 
  t_0 pdv(f, t) = pdv(f, macron(t)) \
  
  rho = r/a, rho_* = rho_(s "ref")/a, rho_(s "ref") = c_(s "ref")/omega_(c "ref"), \
  
  c_(s "ref") = sqrt(T_"ref"/m_i), omega_(c "ref") = (e_i B_"ref")/(m_i c), t_0 = a/c_(s "ref"), macron(t) = t/t_0\
$

Normalization factor:

$
  phi_"ref" = T_"ref"/e_i, P_"ref" = n_"ref" T_"ref", V_"ref" = rho_(s "ref")/t_"ref" = (rho_* a)/t_"ref" = rho_* c_(s "ref")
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
  & upright(i) omega_(ast.op) &= (T_"eq" / (e B)) hat(b) cprod nabla ln n_"eq" dprod nabla, \
upright(i) omega_d &= T_"eq" / (2 e B) (hat(b) cprod va(chi) + hat(b) cprod nabla ln B) dprod nabla,
  & eta_i &= n_"eq" / T_"eq" (T_"eq")' / (n_"eq")',
  & Q_(i parallel 1)^(upright("LD")) &= -2 n_"eq" sqrt(2 / pi) V_(upright("th")) (upright(i) k_parallel T_1 / abs(k_parallel)).
$

단, $phi$ = $phi_1$이다. 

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
n_(e 1) + n_"eq" (1 - Gamma_0) (e phi / T_"eq") = macron(n)_i = Gamma_1 n_(i 1) + (n_"eq" / T_"eq") Gamma_2 T_"eq" quad ("SI") \

tilde(n)_e + (1 - Gamma_0) tilde(phi) = tilde(macron(n))_i = Gamma_1 tilde(n)_i + Gamma_2 tilde(T)_i_i quad ("Normalized")
$


$
  n_(e 1) = n_"eq" exp[e(phi-chevron.l phi chevron.r)/T_(e,"eq")] approx n_"eq"/T_(e,"eq") e ( phi - chevron.l phi chevron.r )
  
$

Zonal 성분이 없다고 가정하면, $chevron.l phi chevron.r = 0$이므로

$ 
  n_(e 1) = n_"eq"/T_(e,"eq") phi = n_"eq" T_"eq"/T_(e,"eq") e/T_"eq" phi = n_"eq" tau rho_* tilde(phi) , quad tau equiv T/T_e \ 
  tilde(n)_e = n_(e 1) / (rho_* n_"eq") approx tau tilde(phi)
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

RHS는 $5/3 T_"eq" dv(n, t)$ 항을 제외하면, 선형인 항들로만 구성된다. LHS의 $E times B$ 항만 주의하면 된다.

평형은 시간에 무관하고 평형 평행 유동 및 평형 전기장은 없다고 둔다.

$
  pdv(tilde(n)_i, t) + vb(V)_Phi dot grad n_0 &= -n_0 B nabla_parallel tilde(V)_(i parallel) / B
  - (2 e n_0) / T_(i 0) upright(i) omega_d Phi
  - 2 / T_(i 0) upright(i) omega_d tilde(P)_i
  + (e n_0) / T_(i 0) eta_i upright(i) omega_(ast.op) delta Phi
  - (e n_0) / T_(i 0) upright(i) omega_d delta Phi \

  pdv(tilde(V)_(i parallel), t) &= - e / m_i nabla_parallel Phi
  - 1 / (m_i n_0) nabla_parallel tilde(P)_i
  - e / m_i delta Phi nabla_parallel ln B
  - 4 upright(i) omega_d tilde(V)_(i parallel)
  - 2 abs(omega_d) nu_5 tilde(V)_(i parallel) \
  
  pdv(tilde(P)_i, t) + vb(V)_Phi dot grad P_(i 0) &= -2/3 B nabla_parallel tilde(Q)_(i parallel)^(upright("LD")) / B
  - 10 / 3 n_0 upright(i) omega_d tilde(T)_i
  + 5 / 3 T_(i 0) dv(n_i, t)
  + 2 / 3 e n_0 upright(i) omega_(ast.op) (delta Phi + eta_i delta chi)
  - 2 / 3 e n_0 upright(i) omega_d (2 delta Phi + delta chi)
  - 2 n_0 abs(omega_d) nu tilde(T)_i 
$

$vb(V)_Phi dot grad n_0, vb(V)_Phi dot grad P_0$ 항은 $i omega_*$ 항으로 바꿀 수 있다.

$
  vb(V)_Phi dot grad n_0 &= 1/B vb(b) times grad Phi dot grad n_0 \
  &= -1/B vb(b) times grad n_0 dot grad Phi \
  &= -n_0/B vb(b) times (grad n_0)/n_0 dot grad Phi \
  &= -n_0/B vb(b) times grad ln n_0 dot grad Phi \
  &= (e n_0)/T_(i 0) ( T_(i 0)/(e B) vb(b) times grad ln n_0 dot grad ) Phi \
  &= (e n_0)/T_(i 0) (i omega_*) Phi
$

$
  grad P_0 &= grad( n_0 T_0 ) \ 
  &= T_0 grad n_0 + n_0 grad T_0 \
  &= P_0 ( (grad n_0)/n_0 + (grad T_0)/T_0 ) \
  &= P_0 ( grad ln n_0 + grad ln T_0 ) \
  "Let" eta = (grad ln T_0)/(grad ln n_0) \
  grad P_0 &= P_0 (1 + eta ) grad ln n_0 = T_0 (1+eta) grad n_0 \
  
  vb(V)_Phi dot grad P_0 &= T_0 (1+eta) vb(V)_Phi dot grad n_0 \
  &= T_0 (e n_0)/T_(i 0) (i omega_*) Phi \
  &= e n_0 i omega_* Phi 
$

== Normalized-Linearized equations

$
  -n_"eq" B nabla_parallel V_(parallel 1)/B = - n_0 hat(n) B_0 hat(B) nabla_parallel (V_0 tilde(V)_parallel)/(B_0 hat(B)) = - rho_* c_(s 0) hat(n) hat(B) nabla_parallel tilde(V)_parallel/hat(B) \

$


== Gyrokinetic Poisson equation

준중성 조건은 $tilde(n), tilde(T)$로 $phi$를 구할 수 있게 하는 클로저 역할을 한다.



== Gyroaverage

입자의 Guiding center가 느끼는 electric potential은 실제 전위 $phi$가 아닌 gyro-averaged potential $Phi$이다.

이 둘 사이의 관계식은 다음과 같다.
$
  Phi = Gamma_1 phi, Gamma_1 = 1/(1+b\/2), b = k_perp^2 rho_i^2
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

==== Parallel motion, $hat(nabla)_parallel, k_parallel$

$
  hat(nabla)_parallel &= a nabla_parallel \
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
  &= sum_(m n) i k_parallel F(rho, t) e^(i(m theta - n zeta)) \
  k_parallel &equiv epsilon (m/q - n) \
  &= epsilon m (1/q - 1/q_(m n)) 
$

$rho approx rho_(m n)$ 근처에서 $1/q$를 근사하자.

$
  1/q approx 1/q_(m n) + pdv(1\/q, rho)|_(m n) (rho - rho_(m n)) = 1/q_(m n) - 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

이를 위 식에 대입하고 정리하면,

$
  k_parallel approx - epsilon m 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

$rho$의 함수로 정리되었다. 실제로 기저 함수에 곱하여보자. 각도 방향으로는 아무 영향을 주지 않으므로, 반경 방향 기저 함수 $W_(m n p)(rho)$를 곱한 경우를 생각한다. Gaussian-Hermite 기저를 사용한다.

$
  W_(m n p)(rho) equiv 1/( sqrt(2 rho w_(m n)) nu_p ) H_p (x) e^(-x^2\/2)
$
where $x = (rho - rho_(m n))/w_(m n), quad q(rho_(m n) = m/n), quad nu_p = 2^(p/2) Gamma(p+1)^(1/2) pi^(1/4)$

즉 $x$의 함수로 다루는 것이 더 편리하다. $k_parallel$을 $x$로 다시 쓰면,
$
  k_parallel = - epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n) x = kappa_(m n) x \
  kappa_(m n) equiv epsilon m w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n)
$
이다. 

Hermite 함수의 성질에 의해 다음이 성립한다.
$
   x H_p = p H_(p-1) + 1/2 H_(p+1)
$

따라서

$
  k_parallel W_(m n p)(rho) &= - kappa_(m n) 1/( sqrt(2 rho w_(m n)) nu_p ) e^(-x^2\/2) ( p H_(p-1) + 1/2 H_(p+1) ) \
  &= - kappa_(m n) [ sqrt(p/2) W_(m n p-1) + sqrt((p+1)/2) W_(m n p+1) ]
$

마지막 정리 과정은 TRB 27p. 참고

마지막으로 행렬로 바꾸면,

$
  k_(parallel k k') &= braket(k, k_parallel, k') = -kappa_(m n) delta_(m m') delta_(n n') [ sqrt(p/2) braket(W_(p-1), W_p') + sqrt((p+1)/2) braket(W_(p+1), W_p') ] \
  &= -kappa_(m n) delta_(m m') delta_(n n') [ sqrt(p/2) delta_(p-1, p') + sqrt((p+1)/2) delta_(p+1, p') ]
$

로 써진다.

==== derivative of radial basis function

TRB 26p.


증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.


==== Perpendicular Laplacian $hat(nabla)_perp^2$, Gyro-average operator $Gamma$

TRB 26p.

증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.

자기장에 수직한 방향으로의 미분이므로, 반경 방향 기저에만 작용한다.

또한, gyro-averaged potential $Phi$도 구할 수 있다.

$
  Phi = Gamma_0^(1\/2) phi, Gamma_0^(1\/2) = (1+b/2)^(-1) \
  (1+b/2) Phi = phi
$


$
  tilde(nabla)_perp^2 W_(m n p)(rho) approx
$

#image("/assets/image.png")

$ 
  tilde(nabla)_perp^2 = rho_* a nabla_perp^2 \
  tilde(nabla)^2_(perp k k') = rho_*^2/w_(m n)^2 [ sqrt(p(p-1))/2 delta_(p-2, p') - { (m^2 w_(m n)^2)/rho_(m n)^2 + p+1/2} delta_(p, p') + sqrt((p+1)(p+2))/2 delta_(p+2, p') ] 
$


- Gyro-average operator, $Gamma_1, Gamma_2, Gamma_3$

$
  Gamma_1 = 1/(1+b/2), Gamma_2 = b pdv(Gamma_1, b), Gamma_3 = (b pdv(, b))^2 Gamma_1 \
  b = - rho_i^2 nabla_perp^2 \
  rho_i = v_(t i)/omega_i quad ("ion thermal gyroradius") \
  v_(t i) = sqrt(T_i/m_i) quad ("ion thermal velocity") \
  omega_i = (e B)/(m_i c) quad ("ion cyclotron frequency") \
  rho_(s 0) = c_(s 0)/omega_i quad ("ion sound gyroradius") \
  c_(s 0) = sqrt(T_(i 0)/m_i) quad ("ion sound velocity") \
  rho_i = rho_(s 0) sqrt(T_i/T_(i 0)) = rho_(s 0) sqrt(tilde(T)_i (r)) \

  b = - rho_i^2 nabla_perp^2 = - (rho_(s 0)^2 tilde(T)_i (r) ) (1/rho_(s 0)^2 tilde(nabla)_perp^2) = - tilde(T)_i (r) tilde(nabla)_perp^2 \
$

Hermite 기저는 $rho approx rho_(m n)$에 국소화 되므로, $tilde(T)_i (r) approx tilde(T)_i (rho_(m n))$로 근사할 수 있다. 그러면 $b$ 연산자 또한 삼중대각화된다.

$
  b_(k k') = braket(k, b, k') = - tilde(T)_i (rho_(m n)) tilde(nabla)^2_(perp k k') \
$

==== Poisson bracket, $i omega$
TRB basis 6, 10p.

증명은 아직 못했다.

$
  [f, g] equiv vb(b) times grad f dot grad g approx hat(J)/r [ pdv(f, r) pdv(g, theta) - pdv(f, theta) pdv(g, r) ]
$

where $J_0 = 1/(R r)$, Jacobian of torus. $hat(J) = J/J_0$, normalized Jacobian.

$
  i omega_* f equiv T_(i 0)/(e B) vb(b) times grad ln n_0 dot grad f = T_(i 0)/(e B n_0) [n_0, f]
$

$
  i omega_d f equiv T_(i 0)/(2 e B) ( vb(b) times vb(chi) + vb(b) times grad ln B ) dot grad f approx T_(i 0)/(e B^2) [B, f] quad (vb(chi) approx grad ln B)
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

증명 없이 다음을 사용한다:
#image("/assets/image-1.png")
$
  i omega_d tilde(f) = 
$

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
