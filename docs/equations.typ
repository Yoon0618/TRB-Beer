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

$nu$는 토로이달 닫음 계수이다.

=== Closures

- Gyrokinetic Poisson equation

$
tilde(n)_e + n_0 (1 - Gamma_0) (e phi / T_(i 0)) = bar(n)_i = Gamma_1 tilde(n)_i + (n_0 / T_(i 0)) Gamma_2 tilde(T)_i
$

전자의 단열 반응을 가정하면, 라플라시안 방정식 형태로 변환 가능하다.

- Toroidal closure ($abs(omega_d)$)

$
approx (rho V_(upright("ti")) / R) abs(k_theta cos theta + k_r sin theta)
$

== Linearized equations
RHS는 이미 선형인 항들로만 구성된다. LHS의 $E times B$ 항만 주의하면 된다.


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
