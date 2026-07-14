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

= Notation & Normalization

Normalization :
$
  
  F = F_"eq" + F_1, hat(F) = F_"eq"/F_0, tilde(F) = F_1/(rho_* F_0), \
  
  a nabla F_"eq" = hat(nabla) F_"eq", tilde(nabla)_perp F_1 = rho_* a nabla_perp F_1, 
  hat(nabla)_parallel F_1 = a nabla_parallel F_1, 
  t_0 pdv(F, t) = pdv(F, macron(t))\
  
  rho = r/a, rho_* = rho_(s 0)/a, rho_(s 0) = c_(s 0)/omega_(c 0), \
  
  c_(s 0) = sqrt(T_0/m_i), omega_(c 0) = (e_i B_0)/(m_i c), t_0 = a/c_(s 0), macron(t) = t/t_0\
$

Normalization factor:

$
  tilde(phi)_0 = rho_* T_0/e_i, tilde(p)_0 = rho_* n_0 T_0, tilde(n)_0 rho_* n_0, tilde(T)_0 = rho_* T_0 \

  phi_0 = T_0/e_i, p_0 = n_0 T_0, V_0 = rho_(s 0)/t_0 = (rho_* a)/t_0 = rho_* c_(s 0)
$




// operators
// $
//   [f, g] equiv rho_(s 0)^2 vb(b) times grad f dot grad g = rho_*^2/rho [ pdv(f, rho) pdv(g, theta) - pdv(g, rho) pdv(f, theta) ] \

//   i omega_"d" tilde(F) equiv 2 rho_(s 0) a vb(b) times grad tilde(F) dot grad ln B = 2 rho_* a/R [ 1/rho cos theta pdv(tilde(F), theta) - sin theta pdv(tilde(F), rho) ]
// $

Note: $F_0$ is *constant*(not the value on magnetic axis)

= Equations

사용하는 수식들을 정리한 문서.

== Governing equations: Beer '3+0' equations

3개의 모멘트 시간 진화 방정식과, 여러 closure들로 구성된다.

=== Moments

$
dv(n_i, t) &= -n_0 B nabla_parallel tilde(V)_(i parallel) / B
  - (2 e n_0) / T_(i 0) upright(i) omega_d Phi
  - 2 / T_(i 0) upright(i) omega_d tilde(P)_i
  + (e n_0) / T_(i 0) eta_i upright(i) omega_(ast.op) delta Phi
  - (e n_0) / T_(i 0) upright(i) omega_d delta Phi \
dv(tilde(V)_(i parallel), t) &= - e / m_i nabla_parallel Phi
  - 1 / (m_i n_0) nabla_parallel tilde(P)_i
  - e / m_i delta Phi nabla_parallel ln B
  - 4 upright(i) omega_d tilde(V)_(i parallel)
  - 2 abs(omega_d) nu_5 tilde(V)_(i parallel) \
dv(P_i, t) &= -2/3 B nabla_parallel tilde(Q)_(i parallel)^(upright("LD")) / B
  - 10 / 3 n_0 upright(i) omega_d tilde(T)_i
  + 5 / 3 T_(i 0) dv(n_i, t)
  + 2 / 3 e n_0 upright(i) omega_(ast.op) (delta Phi + eta_i delta chi)
  - 2 / 3 e n_0 upright(i) omega_d (2 delta Phi + delta chi)
  - 2 n_0 abs(omega_d) nu tilde(T)_i
$

=== Notations

$
f &= f_0 + tilde(f),
  & dv(, t) &= pdv(, t) + va(V)_Phi dprod nabla,
  & va(V)_f &= (1 / B) hat(b) cprod nabla f, \
Phi &= Gamma_1 phi = Gamma_0^(1 / 2) phi,
  & Gamma_0 &= 1 / (1 + b),
  & b &= -rho_i^2 nabla_perp^2, \
delta Phi &= Gamma_2 phi = b pdv(Gamma_1, b) phi,
  & delta chi &= Gamma_3 phi = (b pdv(, b))^2 Gamma_1 phi,
  & upright(i) omega_(ast.op) &= (T_(i 0) / (e B)) hat(b) cprod nabla ln n_0 dprod nabla, \
upright(i) omega_d &= (T_(i 0) / (2 e B)) (hat(b) cprod va(chi) + hat(b) cprod nabla ln B) dprod nabla,
  & eta_i &= (n_0 / T_(i 0)) ((T_(i 0))' / n_0'),
  & tilde(Q)_(i parallel)^(upright("LD")) &= -2 n_0 sqrt(2 / pi) V_(upright("th")) (upright(i) k_parallel tilde(T)_i / abs(k_parallel)).
$

$nu$는 토로이달 닫음 계수이다. Beer 논문에 값이 주어져 있다.

$
  nu_5 = -8.927+ 12.649i
$

=== Closures

- Gyrokinetic Poisson equation

$
n_(e 1) + n_0 (1 - Gamma_0) (e phi / T_(i 0)) = macron(n)_i = Gamma_1 n_(i 1) + (n_0 / T_(i 0)) Gamma_2 T_(i 0) quad ("SI") \

tilde(n)_e + (1 - Gamma_0) tilde(phi) = tilde(macron(n))_i = Gamma_1 tilde(n)_i + Gamma_2 tilde(T)_i_i quad ("Normalized")
$

전자의 단열 반응을 가정하면, 라플라시안 방정식 형태로 변환 가능하다.

$
  n_(e 1) = n_0 exp[e(phi-chevron.l phi chevron.r)/T_(e 0)] approx n_0/T_(e 0) e ( phi - chevron.l phi chevron.r )
  
$

Zonal 성분이 없다고 가정하면, $chevron.l phi chevron.r = 0$이므로

$ 
  n_(e 1) = n_0 T_(i 0)/T_(e 0) e/T_(i 0) phi = n_0 tau rho_* tilde(phi) \ 
  tilde(n)_e = n_(e 1) / (rho_* n_0) approx tau tilde(phi), quad tau equiv T_i/T_e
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
RHS는 이미 선형인 항들로만 구성된다. LHS의 $E times B$ 항만 주의하면 된다.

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

== Basis representation of operators

각 항들이 이제 다음 연산자들로 표현되므로, Hermite 기저에서 연산자 표현을 정리하자.

$
  nabla_parallel f \
  i omega_d f \
  |omega_d| f \
  B nabla_parallel tilde(Q)_(i parallel)^(upright("LD")) / B \
  i omega_* f \
  Gamma_1 f, Gamma_2 f, Gamma_3 f \
  b = rho_i^2 nabla_perp^2
$

=== Parallel motion

$
  nabla_parallel f &= 1/B vb(B) dot grad f \
  vb(B) &= B^theta hat(e)_theta + B^zeta hat(e)_zeta (B^rho = 0 because "circular concentric eq.") \
  nabla_parallel f &= 1/B (B^theta hat(e)_theta dot grad f + B^zeta hat(e)_zeta dot grad f) \
  &= 1/B (B^theta 1/r pdv(, theta) + B^zeta 1/R pdv(, zeta)) f \
  &= B^theta/B 1/r ( pdv(, theta) + B^zeta/B^theta r/R pdv(, zeta)) f <- B^theta approx (B^T r)/(q R), q approx r/R B^zeta/B^theta \
  &= B^T/B 1/(q R) ( pdv(, theta) + q pdv(, zeta)) f <- B^T approx B \
  &= 1/R (1/q pdv(, theta) + pdv(, zeta)) f
$

Basis function에 대해서는 더 간략화가 가능하다.

$
  F &= sum_(m n) F(rho, t) e^(i(m theta - n zeta)) \
  nabla_parallel F &= sum_(m n) 1/R (1/q i m - i n) F(rho, t) e^(i(m theta - n zeta)) \
  &= sum_(m n) i k_parallel F(rho, t) e^(i(m theta - n zeta)) \
  k_parallel &equiv 1/R (m/q - n) \
  &= m/R (1/q - 1/q_(m n)) 
$

$rho approx rho_(m n)$ 근처에서 $1/q$를 근사하자.

$
  1/q approx 1/q_(m n) + pdv(1\/q, rho)|_(m n) (rho - rho_(m n)) = 1/q_(m n) - 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

이를 위 식에 대입하고 정리하면,

$
  k_parallel approx - m/R 1/q_(m n)^2 pdv(q, rho)|_(m n) (rho - rho_(m n))
$

$rho$의 함수로 정리되었다. 실제로 기저 함수에 곱하여보자. 각도 방향으로는 아무 영향을 주지 않으므로, 반경 방향 기저 함수 $W_(m n p)(rho)$를 곱한 경우를 생각한다. Gaussian-Hermite 기저를 사용한다.

$
  W_(m n p)(rho) equiv 1/( sqrt(2 rho w_(m n)) nu_p ) H_p (x) e^(-x^2\/2)
$
where $x = (rho - rho_(m n))/w_(m n), quad q(rho_(m n) = m/n), quad nu_p = 2^(p/2) Gamma(p+1)^(1/2) pi^(1/4)$

즉 $x$의 함수로 다루는 것이 더 편리하다. $k_parallel$을 $x$로 다시 쓰면,
$
  k_parallel = - m/R w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n) x = kappa_(m n) x \
  kappa_(m n) equiv m/R w_(m n)/q_(m n)^2 pdv(q, rho)|_(m n)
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

=== derivative of radial basis function

TRB 26p.


증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.


=== Perpendicular Laplacian

TRB 26p.

증명은 아직 하지 못했다. TRB의 식을 일단 그대로 수록해놓았다.

자기장에 수직한 방향으로의 미분이므로, 반경 방향 기저에만 작용한다.

이미 정규화가 완료되어, $tilde(nabla)_perp^2 = hat(b)$ 이다. 따라서 gyro-average 연산자 $Gamma$들도 바로 구해진다.

또한, gyro-averaged potential $Phi$도 구할 수 있다.

$
  Phi = Gamma_0^(1\/2) phi, Gamma_0^(1\/2) = (1+b/2)^(-1) \
  (1+b/2) Phi = phi
$


$
  tilde(nabla)_perp^2 W_(m n p)(rho) approx
$

#image("/assets/image.png")

=== Poisson bracket, $i omega$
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
