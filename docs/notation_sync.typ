#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/quill:0.7.3": *

// preamble의 템플릿과 사용자 정의 markrect를 실제로 가져옴
#import "preamble.typ": setup, markrect, markul, markhl

// preamble의 set/show 규칙을 이 문서 전체에 적용
#show: setup

#outline()

= Original Beer-Hammett "3+1" equations

#image("/assets/image.png")

#image("/assets/image-1.png")

#image("/assets/image-2.png")

#image("/assets/image-4.png")

#image("/assets/image-5.png")

#image("/assets/image-6.png")

#image("/assets/image-7.png")

#image("/assets/image-8.png")



- 필드량은 이미 섭동량임

- 정규화도 이미 되어있음  

$
  
$

= Our "3+0" equations

#image("/assets/image-3.png")

$
  
$

= Notation 대응 table

#figure(
  table(
    columns: (auto, auto, auto, auto),
    inset: 10pt,
    align: horizon,
    table.header(
      [*Quantity*], [*Beer-Hammett*], [*TRB*], [*Description*],
    ),

    [High-order FLR, $b pdv(Gamma_0^(1\/2), b), b pdv(,b,2) (b Gamma_0^(1\/2))$],
    $ 1/2 hat(nabla)^2_perp Psi, hat(hat(nabla))^2_perp Psi $,
    $Gamma_2 phi, Gamma_3 phi$,
    [Beer는 lap 뒤에 $Psi$가 옴. TRB는 $Gamma_i$ 뒤에 $phi$가 옴.],

    [electric potential],
    $Phi$,
    $phi$,
    [],

    [gyroaveraged electric potential],
    $Psi$,
    $Phi$,
    [],

    [Toroidal term],
    $i omega_d equiv (v_t^2/(Omega B^2)) vb(B) cprod grad B dot grad$,
    $i omega_d = T_(i 0)/(2 e B) ( hat(vb(b)) cprod vb(chi) + hat(vb(b)) cprod grad ln B) dot grad$,
    [],

    [diamagnetic frequency],
    $i omega_* equiv -(c T)/(e B n_0) grad n_0 dot hat(vb(b)) cprod grad$,
    $T_(i 0)/(e B) hat(vb(b)) cprod grad ln n_0 dot grad$,
    [],

    [q closure],
    [$q_parallel = - (3 + beta_parallel) / (sqrt(2) D_parallel abs(k_parallel) + nu_(i i)) i k_parallel T_parallel, \ q_perp = - 1 / (sqrt(2) D_perp abs(k_parallel) + nu_(i i)) i k_parallel ( T_perp + 1/2 hat(nabla)^2_perp Psi )$],
    [$Q^"LD"_(i parallel) = - 2 n_0 sqrt(2/pi) V_"th" (i k_parallel tilde(T)_i) \/ abs(k_parallel)$]

  )
)

= 그냥 쓰기

복잡한 역정규화 과정 없이, 그냥 눈에 보이는 p들을 비교하며 쓰기

$
  dv(n, t) = 
  - n_0 B nabla_parallel V/B 
  - (2 e n_0)/T_0 i omega_d Phi 
  - 1/T_0 i omega_d ( P_parallel + P_perp )
  + (e n_0)/T_0 eta_perp i omega_* delta Phi
  - (e n_0)/T_0 i omega_d delta Phi
$

$
  dv(V, t) = 
  - e/m nabla_parallel Phi 
  - 1/(m n_0) nabla_parallel P_parallel
  - 1/(m n_0) P_parallel nabla_parallel ln B
  + 1/(m n_0) P_perp nabla_parallel ln B
  - e/m delta Phi nabla_parallel ln B
  - 4 i omega_d V
  - 2 abs(omega_d) nu_5 V
$

위 두개는 dt가 섭동만인지 평형도 포함인지 봐야 함. 아래 P 하다가 i omega_d가 없길래 알아챔.

$
  dv(P_parallel, t)
  + n_0 ( 3 + beta_parallel ) / ( sqrt(2) D_parallel abs(k_parallel) + nu_(i i) ) k_parallel^2 T_parallel
  + 3 n_0 T_0 nabla_parallel V
  - n_0 T_0 V nabla_parallel ln B
  + 4 e n_0 i omega_d Psi
  - e n_0 eta_perp 1/2 laplacian_perp i omega_* Psi
  + 4 e n_0 i omega_d Psi \
  + e n_0 1/2 laplacian_perp i omega_d Psi
  + i omega_d ( 4 P_parallel + 3 n_0 T_parallel + n_0 T_perp )
  + n_0 2 abs(omega_d) ( nu_1 T_parallel + nu_2 T_perp )
  = - 2/3 nu_(i i) ( P_parallel - P_perp )
$

$
  dv(P_perp, t)
  + n_0 1/(sqrt(2) D_perp abs(k_parallel) + nu_(i i))  k_parallel^2 T_perp 
  + e n_0 1/(sqrt(2) D_perp abs(k_parallel) + nu_(i i)) 1/2 hat(nabla)^2_perp Psi
  + n_0 T_0 B^2 nabla_parallel (V/B^2)
  + e n_0 i omega_d 3 Psi \
  - ( 1 + eta_perp ) e n_0 1/2 laplacian_perp i omega_* Psi
  - eta_perp e n_0 hat(hat(nabla))^2_perp i omega_* Psi
  + 3 e n_0 i omega_d Psi \
  + 3 e n_0 1/2 laplacian_perp i omega_d Psi
  + e n_0 hat(hat(nabla))^2_perp i omega_d Psi
  + i omega_d ( 3 P_perp + 2 n_0 T_perp + 2 n_0 T_parallel )
  + 2 n_0 abs(omega_d) ( nu_3 T_parallel + nu_4 T_perp )
  = 1/3 nu_(i i) ( P_parallel - P_perp )
$