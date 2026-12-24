#import "@preview/physica:0.9.8": *


#let gradpa = $grad_parallel$
#let varlap = $hat(nabla)^2_perp$
#let vvarlap = $hat(hat(nabla))^2_perp$
#let par = $parallel$
#let Vpar = $V_parallel$

$
  p &= n T \
  p_0 + tilde(p) &= (n_0 + tilde(n)) (T_0 + tilde(T)) \
  &= n_0 T_0 + tilde(n) T_0 + n_0 tilde(T) + tilde(n) tilde(T) \
  tilde(p) &= tilde(n) T_0 + n_0 tilde(T) + tilde(n) tilde(T) \
  &= tilde(n) T_0 + n_0 tilde(T) \
  tilde(T) &= tilde(p)/n_0 - tilde(n) T_0/n_0 = \
$

- Density eq.

$
  dv(n_1, t) 
  + vb(upright(V_Phi)) dot grad n_0 
  + n_0 B gradpa V_(par 1)/B
  + (2 e n_0)/T_0 i omega_d Phi_1
  + 1/T_0 i omega_d (p_(par 1) + p_(perp 1))
  - (e n_0)/T_0 eta_i i omega_* delta Phi_1
  + (e n_0)/T_0 i omega_d delta Phi_1
  = 0
$

- Paralllel velocity eq.

$
  dv(V_(par 1), t) 
  + e/m gradpa Phi_1
  + 1/(m_i n_0) gradpa p_(par 1)
  + 1/m_i (T_(perp 1) - T_(par 1)) gradpa ln B
  + 4 i omega_d V_(par 1)
  + 2 abs(omega_d) nu_5 V_(par 1)
  = 0
$

- Parallel Temp. eq.

$
  dv(T_(par 1), t) 
  + vb(upright(V_Phi)) dot grad T_0
  + B/n_0 gradpa q_(par 1)/B
  + 2 T_0 B gradpa V_(par 1)/B
  + 2/n_0 ( q_(perp 1) + p_0 V_(par 1) - p_0 V_1^"neo") gradpa ln B \
  + 2 e i omega_d Phi_1
  + 1/n_0 i omega_d ( 3 p_(par 1) - p_(perp 1) )
  + i omega_d ( 3 T_(par 1) + T_(perp 1) )
  + 
  +
  + 
  = S(T_parallel)
$

등방화해서 spec이랑 같아지는 지 확인할 것!

- BH -> Ko $p_par$

$
  n dv(T_par,t) 
  + T dv(n,t) 
  + gradpa q_par 
  + 3 gradpa u_par 
  - u_par gradpa ln B 
  - ( 1 + eta_par + eta_perp 1/2 varlap ) i omega_* Psi
  + ( 4 + 1/2 varlap ) i omega_d Psi  \
  + i omega_d ( 7 p_par + p_perp - 4 n )
  + 2 abs(omega_d) ( nu_1 T_par + nu_2 T_perp )
  = - 2/3 nu_(i i) ( p_par - p_perp )
$

$dv(n, t)$ 대입

$
  n dv(T_par, t)
  //
  +
  [ 
  - p_0 B gradpa V_(par 1)/B
  - (2 e n_0) i omega_d Phi_1
  - i omega_d ( p_(par 1) + p_(perp 1) )
  + e n_0 eta_i i omega_* delta Phi_1
  - e n_0 i omega_d delta Phi_1
  ]
  //

$


BH 3+1 -> Ko + FLR : 실패. 3+1과 Ko의 항 생략이 다름. 4+2에서 3+1로 갈 때 서로 다른 선택을 했기 때문임.

따라서,
BH 4+2 -> Ko + FLR을 해야 함. 여기에 -> 3+0 까지 해서 spec과 비교해야 함.

의문: BH -> Ko하기 위해 그냥 평형 프로파일, 차원 상수들만 곱했던데, 이것만 해도 Flux-tube -> Global, Profile normalization -> Constant normalization이 되는 건가?

-> 3+1 global model을 명시한 preprint를 발견함