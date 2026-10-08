// Beer와 TRB 원문 표기를 유지하는 독립 문서.
#set document(title: "Beer 3+1의 역정규화와 TRB 3+0 비교", author: "TRB-Beer")
#set page(paper: "a4", margin: (x: 18mm, y: 18mm), numbering: "1")
#set text(font: ("Libertinus Serif", "Noto Sans KR"), size: 10pt, lang: "ko")
#set par(leading: 0.65em, justify: true)
#set heading(numbering: "1.1")
#set math.equation(numbering: "(1)", supplement: [식])
#show math.equation: set text(size: 9.5pt)

#align(center)[
  #text(size: 17pt, weight: "bold")[Beer 3+1의 역정규화와 TRB 3+0 비교]
]

Beer의 3+1 방정식을 역정규화하고, TRB spec의 3+0 방정식과 비교한다.
정규화된 식은 Beer 논문의 표기를 그대로 사용하고, SI 단위로 복원한 식은
TRB 자료의 표기를 사용한다. 두 문헌에서 뜻이 다른 기호는 대응표에서 구분한다.

== Beer 3+1

참고 문헌은 다음과 같다.

- Beer and Hammett, “Toroidal gyrofluid equations for simulations of tokamak
  turbulence,” _Physics of Plasmas_ *3*, 4046–4064 (1996).
  #link("https://doi.org/10.1063/1.871538")[doi:10.1063/1.871538].
  정규화는 원문 식 (34)–(35), FLR 정의는 식 (26)–(27),
  3+1 모델과 닫음은 식 (95)–(101)을 따른다.
  #link("zotero://select/library/items/N7Z5V8VP")[Zotero].
- 「자료 TRB 2026-03-07」의 첨부 material.pdf p. 1 및 TRB_Beer_spec.md.
  #link("zotero://select/library/items/XKH8WQV4")[Zotero].

본문에서 “Beer 식 (98)”처럼 쓴 번호는 논문 번호이고,
자동으로 붙는 수식 번호는 이 문서의 번호이다.

=== Normalized Equations

이 절에서는 Beer의 $n$, $u_parallel$, $p_parallel$, $p_perp$,
$T_parallel$, $T_perp$, $Phi$, $Psi$를 그대로 쓴다.
이들은 모두 정규화된 *섭동량*이다. 특히 여기의 $Phi$는 전기 퍼텐셜이고,
$Psi$가 자이로 평균 퍼텐셜이다.
온도 섭동은 $T_parallel=p_parallel-n$,
$T_perp=p_perp-n$이며, 이 절의 $t$, $k_parallel$, $nabla_parallel$도
Beer의 정규화 변수이다.


==== 두 문헌의 정의와 단위계

*다음 표는 차원 있는 정의*이다. 이 표의 Beer 식에 있는 $c$를
정규화된 네 모멘트 식에 그대로 남기는 것이 아니다.
무차원 속도와 미분의 척도는 @derivative-normalization 에서 별도로 전개한다.

#table(
 columns: (0.8fr, 1.6fr, 1.6fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*정의*], [*Beer 원문: Gaussian*], [*TRB 자료: SI*]),
 [전기 퍼텐셜], $Phi$, $phi$,
 [자이로 평균 퍼텐셜], $Psi=Gamma_0^(1/2)Phi$, $Phi=Gamma_1 phi$,
 [전기 퍼텐셜의 $E times B$ 속도],
   $bold(v)_Phi=frac(c,B)hat(b) times nabla Phi$,
   $arrow(V)_phi=frac(1,B)hat(b) times nabla phi$,
 [자이로 평균 퍼텐셜의 $E times B$ 속도],
   $bold(v)_Psi=frac(c,B)hat(b) times nabla Psi$,
   $arrow(V)_Phi=frac(1,B)hat(b) times nabla Phi$,
 [물질 미분],
   $frac(d,d t)=frac(partial,partial t)+bold(v)_Psi dot nabla$,
   $frac(d,d t)=frac(partial,partial t)+arrow(V)_Phi dot nabla$,
 [열속도], $v_t=sqrt(T_0/m)$, $V_"th"=sqrt(T_(i 0)/m_i)$,
 [자이로 주파수], $Omega=e B/(m c)$, $e B/m_i$,
 [자이로 반경], $rho=v_t/Omega$, $rho_i=m_i V_"th"/(e B)$,
)
Beer의 $bold(v)_Psi$ 정의는 원문 식 (42)–(47) 다음 문단(p. 4052)에 있다.
*TRB에서 대응하는 기호는 $arrow(V)_Phi$이다.*
두 문헌에서 자이로 평균 퍼텐셜의 이름이 다르므로 $bold(v)_Psi$와
$arrow(V)_Phi$를 비교해야 한다.
TRB의 일반 정의 $arrow(V)_f=(1/B)hat(b) times nabla f$에
$f=delta Phi$, $delta Phi+delta chi$를 넣은 표현도 이 정의에서 나온다.

공통으로 $B$는 평형 자기장의 크기이고 $hat(b)=bold(B)/B$이다.
$
 nabla_parallel=hat(b) dot nabla, quad
 nabla_perp=nabla-hat(b)nabla_parallel.
$
평행 속도 $u_parallel$와 $tilde(V)_(i parallel)$는 자기장 방향의 유체 속도이며,
퍼텐셜에서 정해지는 수직 속도 $bold(v)_Psi$, $arrow(V)_Phi$와 다르다.
$n$과 $n_i$는 이온 자이로 중심 밀도이다. 압력·온도·열유속의
$parallel$, $perp$ 첨자는 각각 평행·수직 모멘트를 구분한다.
$n_e$는 전자 밀도이고, 뒤의 $macron(n)_i$는 자이로 평균한 이온 자이로 중심 밀도이다.

온도 $T_0$, $T_(i 0)$는 에너지 단위이다. SI 수치 대입은 J 단위로 하며,
K 또는 eV로 주어진 값을 그대로 J로 취급하지 않는다.
$e>0$는 여기서 비교하는 단일 전하 이온의 전하량이다.
반경 방향으로 감소하는 국소 평형을 기준으로
$
 L_n^(-1)=-frac(d ln n_0,d r), quad
 L_(T_parallel)^(-1)=-frac(d ln T_(parallel 0),d r), quad
 L_(T_perp)^(-1)=-frac(d ln T_(perp 0),d r).
$
이하의 시간·길이 단위는 유한한 $L_n>0$에서 정의한다.
밀도가 평탄하여 $L_n$이 발산하면 이 정규화를 사용하지 말고
마지막 절의 고정 기준 길이 $a$ 등으로 정규화해야 한다.
평형 기울기의 부호는 $upright(i)omega_*$의 정의에 유지한다.

==== Beer의 네 모멘트 식

#block(sticky: true)[*밀도 — Beer 식 (98)*]
$
 frac(d n,d t)
 &+ [frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla T_perp
 + B nabla_parallel frac(u_parallel,B) \
 &- (1+frac(eta_perp,2)hat(nabla)_perp^2) upright(i)omega_* Psi
 + (2+frac(1,2)hat(nabla)_perp^2) upright(i)omega_d Psi \
 &+ upright(i)omega_d (p_parallel+p_perp)=0.
$ <beer-density>

#block(sticky: true)[*평행 속도 — Beer 식 (99)*]
$
 frac(d u_parallel,d t)
 &+ B nabla_parallel frac(p_parallel,B)+nabla_parallel Psi
 + (p_perp+frac(1,2)hat(nabla)_perp^2 Psi)nabla_parallel ln B \
 &+4 upright(i)omega_d u_parallel+2 abs(omega_d)nu_5 u_parallel=0.
$ <beer-velocity>

#block(sticky: true)[*평행 압력 — Beer 식 (100)*]
$
 frac(d p_parallel,d t)
 &+ [frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla T_perp
 +frac((3+beta_parallel)k_parallel^2 T_parallel,
       sqrt(2)D_parallel abs(k_parallel)+nu_(i i)) \
 &+3 nabla_parallel u_parallel-u_parallel nabla_parallel ln B
 -(1+eta_parallel+frac(eta_perp,2)hat(nabla)_perp^2) upright(i)omega_* Psi \
 &+(4+frac(1,2)hat(nabla)_perp^2) upright(i)omega_d Psi
 +upright(i)omega_d (7 p_parallel+p_perp-4 n) \
 &+2 abs(omega_d)(nu_1 T_parallel+nu_2 T_perp)
 =-frac(2,3)nu_(i i)(p_parallel-p_perp).
$ <beer-parallel-pressure>

#block(sticky: true)[*수직 압력 — Beer 식 (101)*]
$
 frac(d p_perp,d t)
 &+ [frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla p_perp
 +[hat(hat(nabla))_perp^2 bold(v)_Psi] dot nabla T_perp \
 &+frac(k_parallel^2,sqrt(2)D_perp abs(k_parallel)+nu_(i i))
    (T_perp+frac(1,2)hat(nabla)_perp^2 Psi)
 +B^2 nabla_parallel frac(u_parallel,B^2) \
 &-[1+frac(1,2)hat(nabla)_perp^2
    +eta_perp (1+frac(1,2)hat(nabla)_perp^2+hat(hat(nabla))_perp^2)]
      upright(i)omega_* Psi \
 &+(3+frac(3,2)hat(nabla)_perp^2+hat(hat(nabla))_perp^2)
      upright(i)omega_d Psi
 +upright(i)omega_d (5 p_perp+p_parallel-3 n) \
 &+2 abs(omega_d)(nu_3 T_parallel+nu_4 T_perp)
 =frac(1,3)nu_(i i)(p_parallel-p_perp).
$ <beer-perpendicular-pressure>

위 네 식의 물질 미분은 *무차원* $frac(d,d t)=frac(partial,partial t)+bold(v)_Psi dot nabla$이다.
차원 있는 정의와의 변환은 @derivative-normalization 을 따른다.
$hat(nabla)_perp^2$와 $hat(hat(nabla))_perp^2$는 보통의 라플라시안이 아니라,
Beer 식 (26)–(27)의 다음 연산자이다.
이 hats는 공간 미분을 정규화했다는 표시가 아니라 *FLR 연산자의 원문 이름*이다.
$
 Psi=Gamma_0^(1/2)Phi, quad
 frac(1,2)hat(nabla)_perp^2 Psi
 =b frac(partial Gamma_0^(1/2),partial b)Phi, \
 hat(hat(nabla))_perp^2 Psi
 =b frac(partial^2,partial b^2)(b Gamma_0^(1/2))Phi.
$ <beer-flr>
Beer의 원래 $Gamma_0 (b)=exp(-b)I_0 (b)$에서 $I_0$는 제1종 변형 Bessel 함수이다.
차원 있는 국소 Fourier 표현에서는
$b=k_perp^2 T_(perp 0)/(m Omega^2)=k_perp^2 rho^2$이다.
이 자이로 반경에는 평형 수직 온도가 들어간다.
TRB는 실공간에서 $b=-rho_i^2 nabla_perp^2$로 쓰고,
$Gamma_0$의 구체적인 근사도 따로 선택한다.
두 문헌의 $Gamma_0$를 같은 기호라는 이유로 동일한 함수로 간주하지 않는다.

$eta_parallel=L_n/L_(T_parallel)$,
$eta_perp=L_n/L_(T_perp)$이다.
Beer 식 (96)–(97)의 평행 열유속 닫음은
$
 q_parallel=-frac(3+beta_parallel,
   sqrt(2)D_parallel abs(k_parallel)+nu_(i i))
   upright(i)k_parallel T_parallel, \
 q_perp=-frac(1,sqrt(2)D_perp abs(k_parallel)+nu_(i i))
   upright(i)k_parallel (T_perp+frac(1,2)hat(nabla)_perp^2 Psi),
$ <beer-heat-flux>
$
 beta_parallel=frac(32-9 pi,3 pi-8), quad
 D_parallel=frac(2 sqrt(pi),3 pi-8), quad D_perp=frac(sqrt(pi),2).
$
이다. @approximation-list 의 국소 Fourier 조건에서
$nabla_parallel=upright(i)k_parallel$를 쓰면
두 압력식의 분수항은 각각 $nabla_parallel q_parallel$,
$nabla_parallel q_perp$가 된다.

속도식의 토로이달 항에는 별도로 Beer 식 (95)
$
 q_parallel+q_perp=-2 upright(i)frac(abs(omega_d),omega_d)nu_5 u_parallel
$
를 사용한다. 이는 @beer-heat-flux 의 평행 열유속 닫음과 적용되는 항이 다르다.
Beer는 식 (100)–(101)을 만들 때 열유속의 mirror 항을 이미 생략했다.

#pagebreak()
=== Normalization factors

==== Beer 원문의 정규화

Beer 식 (34)–(35)는 다음과 같다.
*왼쪽은 정규화된 양, 오른쪽은 차원 있는 양*이다.
원문은 양쪽에 같은 기호를 사용하므로, 이 식도 원문 표기를 유지한다.
$
 (t,k_parallel,k_perp)
 = (frac(t v_t,L_n),k_parallel L_n,k_perp rho),
$ <beer-coordinate-normalization>
$
 frac(rho,L_n)(Phi,n,u,p,q,r,s)
 = (frac(e Phi,T_0),frac(n_1,n_0),frac(u_1,v_t),
    frac(p_1,n_0 m v_t^2),frac(q_1,n_0 m v_t^3),
    frac(r_1,n_0 m v_t^4),frac(s_1,n_0 m v_t^5)).
$ <beer-field-normalization>

여기서 $v_t=sqrt(T_0/m)$, $rho=v_t/Omega$이며,
원문은 Gaussian 단위의 $Omega=e B/(m c)$를 사용한다.
$rho/L_n$은 길이 정규화뿐 아니라 *모든 섭동의 진폭 정규화*에 포함된다.
역정규화할 때 이 인자를 빠뜨리면 특히 비선형항의 크기가 달라진다.

이하의 SI 복원에서는 TRB의 $T_(i 0)$, $m_i$, $rho_i$,
$V_"th"=sqrt(T_(i 0)/m_i)$를 사용한다.
SI의 이온 자이로 반경은
$
 rho_i=frac(m_i V_"th",e B).
$
이다. 원문의 Gaussian $E times B$ 속도 $(c/B)hat(b) times nabla Phi$는
SI에서는 $(1/B)hat(b) times nabla phi$가 된다.
전기 퍼텐셜의 기호가 달라지는 것은 단위계 때문이 아니라 두 문헌의 표기 차이이다.

==== Beer와 TRB의 대응

아래 표의 오른쪽 열은 *TRB의 차원 있는 양으로 표현한 Beer의 무차원 변수*이다.
표의 열로 두 표기 체계를 구분하며, 별도의 정규화 첨자는 붙이지 않는다.
*이 표의 단위 환산은 $n_0,T_(i 0),V_"th",rho_i,L_n$의 기준점 값을 고정해 수행한다.*
이는 환산 규약이다. Beer가 평형의 모든 미분을 0으로 놓았다는 뜻은 아니며,
원문의 항별 처리와 차수 정리는 @beer-term-normalization 에 따로 정리한다.
뒤의 SI 방정식 안에 나타나는 $n_0$, $T_(i 0)$, $B$의 공간 의존성과 구별해야 한다.
표의 고정값을 공간마다 변하는 평형값으로 바꾸어 미분 밖으로 꺼내는 것은
단위 변환이 아니며, @local-products 에서 별도로 다룬다.

#table(
 columns: (1fr, 1.15fr, 2fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*물리량*], [*Beer*], [*TRB 표기로 쓴 환산식*]),
 [시간], $t$, $(V_"th"/L_n)t$,
 [평행 / 수직 파수], $(k_parallel,k_perp)$, $(L_n k_parallel,rho_i k_perp)$,
 [밀도 섭동], $n$, $(L_n/rho_i)tilde(n)_i/n_0$,
 [평행 속도], $u_parallel$, $(L_n/rho_i)tilde(V)_(i parallel)/V_"th"$,
 [자이로 평균 $E times B$ 속도], $bold(v)_Psi$, $(L_n/(rho_i V_"th"))arrow(V)_Phi$,
 [평행 압력 섭동], $p_parallel$, $(L_n/rho_i)tilde(P)_(i parallel)/(n_0 T_(i 0))$,
 [수직 압력 섭동], $p_perp$, $(L_n/rho_i)tilde(P)_(i perp)/(n_0 T_(i 0))$,
 [평행 / 수직 온도 섭동], $(T_parallel,T_perp)$,
   $(L_n/(rho_i T_(i 0)))(tilde(T)_(i parallel),tilde(T)_(i perp))$,
 [전기 퍼텐셜], $Phi$, $(L_n/rho_i)e phi/T_(i 0)$,
 [자이로 평균 퍼텐셜], $Psi$, $(L_n/rho_i)e Phi/T_(i 0)$,
 [평행 / 수직 열유속], $(q_parallel,q_perp)$,
   $(L_n/(rho_i n_0 T_(i 0) V_"th"))(tilde(Q)_(i parallel),tilde(Q)_(i perp))$,
 [주파수 / 충돌률], $(omega_d,omega_*,nu_(i i))$,
   $(L_n/V_"th")(omega_d,omega_*,nu_(i i))$,
)

TRB 자료는 $f=f_0+tilde(f)$로 쓰며, 여기의 물결표는 *차원 있는 섭동*이다.
3+1의 압력과 온도에는 Beer의 $parallel$, $perp$ 첨자를 그대로 유지한다.
따라서 $P_(i parallel)=n_0 T_(i 0)+tilde(P)_(i parallel)$이고,
$P_(i perp)=n_0 T_(i 0)+tilde(P)_(i perp)$이다.
등방 평형에서 $P=n T$를 섭동 전개하고 $tilde(n)_i tilde(T)$를 제외하면 다음 1차 관계를 얻는다.
이 제외는 원문의 모멘트 차수에 맞춘 것이며, 정확한 유한 진폭 상태방정식과 구분한다.
$
 tilde(P)_(i parallel)=T_(i 0)tilde(n)_i+n_0 tilde(T)_(i parallel), quad
 tilde(P)_(i perp)=T_(i 0)tilde(n)_i+n_0 tilde(T)_(i perp).
$

정규화된 밀도식, 속도식, 압력식 전체에 각각
$
 frac(rho_i,L_n)frac(n_0 V_"th",L_n), quad
 frac(rho_i,L_n)frac(V_"th"^2,L_n), quad
 frac(rho_i,L_n)frac(n_0 T_(i 0)V_"th",L_n)
$
를 곱하면 SI 단위로 복원된다.
예를 들어 속도식의 $nabla_parallel Psi$는
$(e/m_i)nabla_parallel Phi$가 되고,
평행 압력식의 열유속항은
$
 frac(n_0 V_"th"^2(3+beta_parallel)k_parallel^2,
   sqrt(2)D_parallel V_"th" abs(k_parallel)+nu_(i i))
   tilde(T)_(i parallel)
$
가 된다. 이 분모의 두 항은 모두 충돌률과 같은 $upright(s)^(-1)$ 차원을 갖는다.


==== 미분 연산자와 대류항의 정규화 <derivative-normalization>

미분 연산자도 반드시 정규화한다.
Beer 식 (34)의 시간 단위는 $L_n/V_"th"$,
평행 길이 단위는 $L_n$, 수직 길이 단위는 $rho_i$이다.
기준값을 상수로 고정한 국소 좌표에서 chain rule을 적용하면 다음 표를 얻는다.
오른쪽의 미분은 SI 좌표에 대한 미분이다. 함수 $f$의 진폭 단위는 별도로 곱한다.

#table(
 columns: (1.8fr, 2.4fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*Beer의 무차원 연산자*], [*SI 연산자로 쓴 표현*]),
 $frac(partial,partial t)$, $(L_n/V_"th")frac(partial,partial t)$,
 $nabla_parallel$, $L_n nabla_parallel$,
 $nabla_perp$, $rho_i nabla_perp$,
 $nabla_perp^2$, $rho_i^2 nabla_perp^2$,
 $upright(i)k_parallel$, $L_n upright(i)k_parallel$,
 $abs(k_parallel)$, $L_n abs(k_parallel)$,
 $frac(upright(i)k_parallel,abs(k_parallel))$,
   $frac(upright(i)k_parallel,abs(k_parallel))$,
 $nabla_parallel ln B$, $L_n nabla_parallel ln B$,
 $B nabla_parallel frac(f,B)$, $L_n B nabla_parallel frac(f,B)$,
 $B^2 nabla_parallel frac(f,B^2)$, $L_n B^2 nabla_parallel frac(f,B^2)$,
 $upright(i)omega_*$, $(L_n/V_"th")upright(i)omega_*$,
 $upright(i)omega_d$, $(L_n/V_"th")upright(i)omega_d$,
 $abs(omega_d)$, $(L_n/V_"th")abs(omega_d)$,
)
$nabla$ 전체에 하나의 길이 척도를 곱해서는 안 된다.
평행 성분과 수직 성분의 척도가 다르기 때문이다.
곡선 좌표에서는 이에 맞추어 metric과 Jacobian도 변환해야 한다.
위 표가 기하학 계수를 생략하라는 뜻은 아니다.
$nabla_perp^2$ 행은 통상적인 공간 미분에 대한 것으로,
@beer-flr 의 두 modified Laplacian에는 적용하지 않는다.
$b$ 자체가 무차원이므로 $frac(partial,partial b)$에는 별도의 길이 단위가 붙지 않는다.
공간적으로 변하는 $rho_i$가 $b$에 포함되면 그 계수까지 남겨야 하며,
일반적으로 $b$를 단순히 무차원 $-nabla_perp^2$로 바꿀 수 없다.

*시간 미분과 평행 전기력.*

밀도식의 시간 미분은 두 척도를 모두 넣으면
$
 frac(rho_i,L_n)frac(n_0 V_"th",L_n)
  [frac(L_n,V_"th")frac(partial,partial t)]
  [frac(L_n,rho_i)frac(tilde(n)_i,n_0)]
 =frac(partial tilde(n)_i,partial t)
$
가 된다. 속도식에서도
$
 frac(rho_i,L_n)frac(V_"th"^2,L_n)
  (L_n nabla_parallel)
  [frac(L_n,rho_i)frac(e Phi,T_(i 0))]
 =frac(e,m_i)nabla_parallel Phi
$
이다. 위 두 등식은 고정 기준 단위의 chain rule이다.
시간 미분에서는 정규화 인자의 시간 독립성, 평행 미분에서는 그 인자의 평행 방향 독립성이면 충분하다.
실제 평형 함수의 미분을 고차항으로 버리는 판단과 구분해야 한다.
Beer의 항별 적용은 @beer-term-normalization 에서 설명한다.

*대류항.*

$E times B$ 속도의 단위는 $rho_i V_"th"/L_n$이다.
$arrow(V)_Phi dot hat(b)=0$이므로 이 속도와 곱해지는 미분은 수직 성분이다.
따라서 무차원 속도와 무차원 미분을 함께 복원하면
$
 [frac(L_n,rho_i V_"th")arrow(V)_Phi] dot (rho_i nabla_perp)
 =frac(L_n,V_"th")arrow(V)_Phi dot nabla.
$ <advection-normalization>
시간 미분과 같은 $L_n/V_"th"$가 나오는 것이 중요하다.
이를 밀도 섭동의 진폭 척도와 결합하면
$
 frac(rho_i,L_n)frac(n_0 V_"th",L_n)
 [frac(L_n,rho_i V_"th")arrow(V)_Phi dot (rho_i nabla_perp)]
 [frac(L_n,rho_i)frac(tilde(n)_i,n_0)]
 =arrow(V)_Phi dot nabla tilde(n)_i
$
가 된다. 그러므로 Beer의 무차원 $frac(d,d t)$는 SI의
$(L_n/V_"th")[frac(partial,partial t)+arrow(V)_Phi dot nabla]$에 대응한다.
속도만 바꾸거나 미분만 바꾸면 이 관계를 얻지 못한다.

*자기장으로 나눈 평행 미분.*

$
 B nabla_parallel frac(f,B)=nabla_parallel f-f nabla_parallel ln B, \
 B^2 nabla_parallel frac(f,B^2)=nabla_parallel f-2 f nabla_parallel ln B.
$ <parallel-product-identities>
이 두 식은 곱미분의 *정확한 항등식*이다.
$B$를 고정 단위로 나누어 무차원화해도 그 상수는 분자·분모에서 소거된다.
하지만 공간에 따라 변하는 $B$까지 상수로 놓을 수는 없으며,
$nabla_parallel ln B$는 남는다.
또한 $nabla dot bold(B)=0$이면
$
 nabla dot (f hat(b))=B nabla_parallel frac(f,B)
$
가 정확히 성립한다. 열유속 발산의 이 기하학적 항등식과,
Beer가 닫음에서 열유속 mirror 항을 생략한 모형 근사는 서로 다른 단계이다.

==== 평형 계수를 미분 밖으로 꺼낼 때의 추가 항 <local-products>

실제 공간 의존성을 갖는 평형값을 환산식에 넣으면, 예를 들어
$
 nabla_perp [frac(L_n,rho_i n_0)tilde(n)_i]
 =frac(L_n,rho_i n_0)nabla_perp tilde(n)_i
  +tilde(n)_i nabla_perp frac(L_n,rho_i n_0)
$
이다. 마지막 항을 버리고 첫 항만 쓰는 것은 곱미분 항의 생략이다.
곡률 연산자에서 온도를 미분 밖으로 꺼낼 때도
$
 upright(i)omega_d (T_(i 0)tilde(n)_i)
 =T_(i 0)upright(i)omega_d tilde(n)_i
   +tilde(n)_i upright(i)omega_d T_(i 0)
$
의 마지막 항이 생긴다. 뒤의 등방 압력 전개에서 이를 제외하는 것은
빠른 수직 섭동에 대해 Beer의 ordering으로 고차항을 생략한 것으로,
곱미분의 정확한 결과와 구별한다. 그 근거는 @beer-term-normalization 에 명시한다.
압력의 $L_n/(rho_i n_0 T_(i 0))$,
퍼텐셜의 $e L_n/(rho_i T_(i 0))$도 같은 점검이 필요하다.

이 문서의 SI 식은 정규화 기준값을 동결한 국소 변환을 사용한다.
이를 실제 평형 계수로 읽을 때에는 위와 같은 계수 미분항을 추가로 생략한
국소식이며, 임의의 전역 평형에 대한 정확한 변수변환이라고 주장하지 않는다.
평형 기울기를 모두 0으로 둔다는 뜻도 아니다.
$nabla ln n_0$, $nabla ln T_(i 0)$, $nabla ln B$에서 유래해
원문에 명시된 $omega_*$, $eta_i$, $omega_d$, mirror 항은 그대로 유지한다.
새로 생기는 곱미분 항을 “느린 계수”라는 말만으로 없애지 않고,
전역화할 때 다시 포함하거나 해당 ordering으로 제외할 수 있는지 확인해야 한다.

==== FLR 연산자의 대응

TRB 원문의 정의는
$
 Phi=Gamma_1 phi=Gamma_0^(1/2)phi, quad
 delta Phi=Gamma_2 phi=b frac(partial Gamma_1,partial b)phi, \
 delta chi=Gamma_3 phi=(b frac(partial,partial b))^2 Gamma_1 phi
$
이다. Beer의 고차 FLR 연산자는
$
 b frac(partial^2,partial b^2)(b Gamma_1)phi
 &= (2 b frac(partial Gamma_1,partial b)
       +b^2 frac(partial^2 Gamma_1,partial b^2))phi \
 &= delta Phi+delta chi.
$ <flr-identity>

따라서 진폭 척도까지 포함한 대응은 다음과 같다.
#table(
 columns: (1.8fr, 2fr), inset: 6pt, stroke: 0.4pt + luma(75%),
 table.header([*Beer의 무차원 표현*], [*TRB의 차원 있는 양으로 표현*]),
 $Psi$, $(L_n/rho_i)(e/T_(i 0))Phi$,
 $(1/2)hat(nabla)_perp^2 Psi$, $(L_n/rho_i)(e/T_(i 0))delta Phi$,
 $hat(hat(nabla))_perp^2 Psi$, $(L_n/rho_i)(e/T_(i 0))(delta Phi+delta chi)$,
)
특히 $hat(hat(nabla))_perp^2 Psi$를 $delta chi$ 하나로 치환하면 안 된다.


*FLR 미분 항등식과 공간 연산자의 교환은 다르다.*

@flr-identity 는 선택한 스칼라 함수 $Gamma_1 (b)$에 대한 정확한 곱미분이다.
반면 공간적으로 변하는 계수와 미분을 교환하는 다음 단계는 일반적인 등식이 아니다.
$
 frac(1,2)hat(nabla)_perp^2
   [frac(1,B)hat(b) times nabla(Gamma_1 phi)]
 approx frac(1,B)hat(b) times nabla(Gamma_2 phi), \
 hat(hat(nabla))_perp^2
   [frac(1,B)hat(b) times nabla(Gamma_1 phi)]
 approx frac(1,B)hat(b) times nabla[(Gamma_2+Gamma_3)phi].
$ <flr-spatial-approximation>
여기서는 빠른 섭동 미분에 대해 $B^(-1)hat(b)$와 FLR 계수를 국소적으로 동결하고,
기하학 및 계수와의 교환으로 생기는 항을 제외했다.
이 조건에서만 오른쪽을 $arrow(V)_(delta Phi)$,
$arrow(V)_(delta Phi+delta chi)$로 쓸 수 있다.

마찬가지로 Beer 원문의 연산자 순서를 TRB 형태로 바꿀 때
$
 frac(1,2)hat(nabla)_perp^2 (upright(i)omega_* Psi)
 approx upright(i)omega_* [frac(1,2)hat(nabla)_perp^2 Psi]
$ <flr-frequency-approximation>
를 사용한다. $omega_d$ 및 두 번째 FLR 연산자에도 같은 조건이 필요하다.
두 변의 차이인
$
 frac(1,2)hat(nabla)_perp^2 (upright(i)omega_* Psi)
 -upright(i)omega_* [frac(1,2)hat(nabla)_perp^2 Psi]
$
가 전역 연산자에서 자동으로 0인 것은 아니다.

원문 p. 4051도 FLR의 평형 기울기를 명시적으로 다룬다.
*국소 $k_perp$를 고정할 때*
$
 nabla b=frac(b,T_(perp 0))nabla T_(perp 0)
          -frac(2 b,B)nabla B
$
이다. $k_perp$ 또는 그 metric이 위치에 따라 달라지면 그 미분도 추가된다.
따라서 위 교환근사를 $nabla Gamma_1=0$이라는 전역 가정으로 확대하지 않는다.
원문에 이미 남겨진 선형 FLR 평형 구동항을 다시 지우는 데 사용해서도 안 된다.

==== 주파수 연산자와 적용 범위

TRB의 정의를 그대로 쓰면
$
 upright(i)omega_* =frac(T_(i 0),e B)
   hat(b) times nabla ln n_0 dot nabla, \
 upright(i)omega_d =frac(T_(i 0),2 e B)
   (hat(b) times arrow(chi)+hat(b) times nabla ln B) dot nabla, \
 eta_i=frac(n_0,T_(i 0))frac(T_(i 0)',n_0').
$ <dimensional-drifts>
$arrow(chi)=(hat(b) dot nabla)hat(b)$는 자기장 곡률이며,
FLR 퍼텐셜 $delta chi$와 다르다.
$upright(i)omega_*$와 $upright(i)omega_d$는 이 문맥에서 공간 미분 연산자이지,
모든 함수에 대해 같은 숫자가 아니다.
원문의 국소 Fourier 닫음에서 $abs(omega_d)$는 해당 모드의 드리프트 주파수 절댓값이다.
전역 기저에서 그 연산자를 어떻게 정의할지는 별도로 정해야 하며,
미분 행렬의 원소별 절댓값으로 자동 결정되지 않는다.
이 문서에서는 기존 닫음의 정의를 바꾸지 않고 정규화 인자만 복원한다.

Beer의 $upright(i)omega_*=-(c T/(e B n_0))nabla n_0 dot (hat(b) times nabla)$는
삼중곱의 순서를 바꾸면 @dimensional-drifts 와 같은 부호이다.
Beer 식 (10)의 $upright(i)omega_d=(v_t^2/(Omega B^2))bold(B) times nabla B dot nabla$는
낮은 plasma beta에서 곡률과 $nabla B$ 드리프트를 합친 것이다.
유한 beta에서 두 드리프트를 구분해야 하는 경우까지 같은 계수가 보장되지는 않는다.

아래에서는 $n_0,T_(i 0)$를 자기면 함수로 두고 평형 평행 유동은 0으로 둔다.
또한 $T_(i parallel 0)=T_(i perp 0)=T_(i 0)$,
$eta_parallel=eta_perp=eta_i$로 두되, 두 압력 *섭동*은 아직 독립이다.
연산자 순서 변경에는 @flr-spatial-approximation, @flr-frequency-approximation 을 사용한다.
변환 계수의 곱미분 항은 @local-products 의 범위에서 처리한다.
이 조건들을 사용하지 않으면 아래 SI 식을 그대로 얻을 수 없으며,
원문 연산자 순서와 계수 미분항을 보존해야 한다.


==== 사용한 근사·가정과 적용 위치 <approximation-list>

아래 목록은 *원문이 이미 사용한 모형 근사*, *이 문서의 국소 단위 복원 및 재배열*,
*3+0 비교에서만 추가하는 조건*을 구분한다.
미분의 chain rule, @parallel-product-identities,
@flr-identity 의 스칼라 곱미분, 가중 평균 자체는 근사가 아니다.

#block(sticky: true)[*원문에서 이미 들어간 모형 근사*]

#table(
 columns: (1fr, 2.65fr, 1.15fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*가정·근사*], [*유지하거나 제외한 내용*], [*근거·적용 위치*]),
 [Gyrokinetic ordering · 정전기],
 [저주파·작은 섭동과 거시/자이로 길이의 분리. 주된 $E times B$ 비선형성을 유지하고,
  더 높은 차수의 평행 비선형성 등을 제외한다. $k_perp rho$를 항상 작다고 두지는 않는다.],
 [Beer 식 (1) 및 §III–IV; 네 모멘트 식 전체],
 [평형 Maxwellian],
 [평형 평행 유동을 0으로 두고, 모멘트의 평형값 및 온도 섭동 관계를 정한다.
  유한 진폭 상태방정식의 $tilde(n)tilde(T)$는 이 모형 차수에서 제외된다.],
 [Beer §III–IV; 온도·압력 관계],
 [낮은 plasma beta],
 [곡률과 $nabla B$ 드리프트를 하나의 $omega_d$로 합친다.
  유한 beta의 두 드리프트를 임의로 복원한 결과가 아니다.],
 [Beer 식 (3)–(4), (10); @dimensional-drifts],
 [FLR 모멘트 닫음],
 [운동론적 자이로 평균 모멘트를 $Gamma_0^(1/2)$ 및 그 $b$ 도함수로 근사한다.
  제곱근과 Padé 함수의 선택은 별개이며 원문 정의를 자동으로 바꾸지 않는다.],
 [Beer 식 (20)–(32), (48); @beer-flr],
 [3+1 열유속·토로이달 닫음],
 [식 (95)의 속도식 닫음과 식 (96)–(97)의 평행 열유속 닫음을 각각 사용한다.
  압력식의 열유속 mirror 항과 식 (43)의 $q_perp$ FLR 비선형항은 §VIII가 생략했다.],
 [Beer §VIII; 식 (95)–(101)],
)

*이 문서의 SI 복원 및 연산자 재배열에 적용한 조건*

#table(
 columns: (1fr, 2.65fr, 1.15fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*가정·근사*], [*구체적인 의미*], [*적용 위치*]),
 [기준 단위와 평형 미분의 구분],
 [고정 기준 단위의 chain rule은 정확하다.
  실제 평형 계수는 시간·평행 방향에서 정확히 소거되는 경우와,
  빠른 수직 미분에서 ordering으로 고차항을 제외하는 경우를 구분한다.
  원문에 명시된 평형 구동과 자기장 기하학은 유지한다.],
 [@derivative-normalization, @local-products; SI 모멘트 식 및 압력 평균],
 [FLR·미분·주파수의 교환],
 [$B^(-1)hat(b)$, FLR 계수 및 기하학과의 교환항을 제외한다.
  그 결과로 속도를 $arrow(V)_(delta Phi)$ 등으로 쓰고 주파수 연산자를 바깥으로 옮긴다.],
 [@flr-spatial-approximation, @flr-frequency-approximation; SI 모멘트 식],
 [평형은 자기면 함수],
 [$nabla_parallel n_0=nabla_parallel T_(i 0)=0$.
  두 평형 기울기의 방향이 같고 $eta_i$로 연결된다.
  $nabla_parallel B=0$은 가정하지 않는다.],
 [@background-advection; 평행 압력 미분과 열유속],
 [등방 평형],
 [$T_(i parallel 0)=T_(i perp 0)=T_(i 0)$,
  $eta_parallel=eta_perp=eta_i$.
  두 압력 섭동은 아직 같게 두지 않는다.],
 [Redimensionalized Equations 전체],
)

*지정한 비교·닫음 절에서만 적용하는 조건*

#table(
 columns: (1fr, 2.65fr, 1.15fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*조건*], [*적용 범위와 제외 내용*], [*위치*]),
 [등방 섭동],
 [두 압력·온도 섭동을 같게 둔다. $1:2$ 평균은 정확한 대수 연산이지만,
  등방성을 계속 부과하는 것은 별도 모델 축약이다.],
 [@isotropic-pressure 이후의 3+0 비교],
 [비충돌 극한],
 [$nu_(i i)=0$. 유한 충돌률을 가진 @dimensional-heat-flux 와 구분한다.],
 [@collisionless-heat-flux 및 압력의 선형 차이],
 [국소 Fourier 표현],
 [$nabla_parallel$를 $upright(i)k_parallel$로 대체할 때만 적용한다.
  계수가 변하는 전역 미분을 단일 파수로 치환한다는 뜻이 아니다.
  $k_parallel=0$에서 열유속을 0으로 두는 것은 이 닫음의 영모드 규약이다.],
 [열유속의 $k_parallel$ 표현, 국소 $abs(k_parallel)$ 환산],
 [선형화],
 [섭동끼리의 곱을 제외하되, 평형 기울기와 섭동의 곱은 유지한다.
  역정규화된 비선형 식 전체에 미리 적용하지 않는다.],
 [선형 일치 판정, 마지막 재정규화 식],
 [같은 연산자·닫음의 비교],
 [같은 자이로 평균과 주파수 연산자, 같은 $nu_5$를 쓸 때 식을 비교한다.
  $nu$의 일치, 열유속 FLR 생략, $nabla_parallel ln B=0$은
  압력식을 같게 만들기 위한 추가 선택이며 기본 비교에는 적용하지 않는다.],
 [방정식별 비교 및 @pressure-linear-difference],
 [준중성 · 단열 전자],
 [작은 Debye 길이와 선형 단열 전자 응답으로 퍼텐셜을 닫는다.
  자기면 평균을 유지하며 zonal 성분을 임의로 제외하지 않는다.],
 [준중성 식에서만 적용],
)

따라서 아래 SI 식은 *위 근사 범위를 명시한 국소 재표현*이다.
Beer의 무차원 식에 없어진 물리를 단위 복원으로 되살린 결과도 아니고,
임의의 전역 평형에 대한 무근사 방정식도 아니다.
특히 기존에 등호만으로 제시했던 네 SI 모멘트 식에는 이제 $approx$를 표시한다.


=== Beer 방정식의 항별 정규화 <beer-term-normalization>

이 절은 *밀도 → 평행 속도 → 평행 압력 → 수직 압력* 순서로 정리한다.
각 표의 왼쪽은 차원 있는 Gaussian 표현, 오른쪽은 Beer의 무차원 표현이다.

한 표 안에서 연산자의 의미를 바꾸어 계산하지 않고,
왼쪽 항에 식 (34)–(35)를 대입하고 지정한 공통 인자로 나눈 결과를 오른쪽에 쓴다.
같은 기호를 양쪽에서 쓰는 것은 원문의 관례이다.

원문의 유도 순서는 다음과 같다.

- 식 (14)–(19): 차원 있는 모멘트 식.
- 식 (1)의 차수 정리와 식 (20)–(33)의 FLR 근사 후,
  식 (34)–(35)로 정규화하여 선형 식 (36)–(41)을 얻는다.
- 식 (42)–(47): 유지하는 $E times B$·FLR 비선형항을 추가한다.
- 식 (79)–(80), (95)–(97)의 닫음과 §VIII의 생략을 적용하여
  네 모멘트 식 (98)–(101)을 얻는다.

따라서 *닫음 대입이나 고차항 생략으로 생긴 계수를 정규화의 결과로 설명해서는 안 된다.*
아래 차원식은 원문이 모든 중간 계산을 제시한 것을 옮긴 것이 아니라,
식 (34)–(39)와 (98)–(101)에 근거해 이 문서에서 전개한 대응식이다.

*원문 인쇄식의 질량 인자에 대한 주의.*

원문 §III의 정의는
$
 p_parallel=m integral F(v_parallel-u_parallel)^2 dif^3 v, quad
 r_(parallel,parallel)=m integral F(v_parallel-u_parallel)^4 dif^3 v
$
이다. 이 정의를 쓰면 압력식의 곡률 항은 $(1/v_t^2)upright(i)omega_d r$이어야 압력/시간 단위가 된다.

그런데 인쇄된 식 (16)–(17)은 이 자리에 $(1/T)upright(i)omega_d r$를 쓴다.
$m$을 명시한 모멘트 정의와 이 항을 동시에 차원식으로 읽으면 질량 인자가 맞지 않는다.

아래 표는 $T_0=m v_t^2$와 식 (35)에 일관되게 *$1/v_t^2=m/T_0$*를 쓴다.
이는 근사가 아니며, 원문의 인쇄식을 그대로 복사한 것이라고 주장하지 않는다.

==== 공통 척도와 평형 미분의 처리

다음 표의 화살표 방향은 *차원 있는 양에 무차원 변수를 대입하는 방향*이다.
오른쪽의 $n_0,T_0,v_t,L_n,rho$는 단위 인자이다.
압력·열유속·고차 모멘트의 첨자 $1$은 원문 식 (35)와 같이 차원 있는 섭동을 뜻한다.

#table(
 columns: (1fr, 1.7fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*차원 있는 양*], [*대입할 표현*]),
 $n_1$, $(rho/L_n)n_0 n$,
 $u_(parallel 1)$, $(rho/L_n)v_t u_parallel$,
 $(p_(parallel 1),p_(perp 1))$, $(rho/L_n)n_0 T_0 (p_parallel,p_perp)$,
 $(T_(parallel 1),T_(perp 1))$, $(rho/L_n)T_0 (T_parallel,T_perp)$,
 $(q_(parallel 1),q_(perp 1))$, $(rho/L_n)n_0 T_0 v_t (q_parallel,q_perp)$,
 [각 $r_1$], $(rho/L_n)n_0 m v_t^4 r$,
 $Psi$, $(rho/L_n)(T_0/e)Psi$,
 $bold(v)_Psi$, $(rho/L_n)v_t bold(v)_Psi$,
 $partial_t$, $(v_t/L_n)partial_t$,
 $nabla_parallel$, $(1/L_n)nabla_parallel$,
 $nabla_perp$, $(1/rho)nabla_perp$,
 $(upright(i)omega_*,upright(i)omega_d,abs(omega_d),nu_(i i))$,
   $(v_t/L_n)(upright(i)omega_*,upright(i)omega_d,abs(omega_d),nu_(i i))$,
)

$r$는 원문의 4차 속도 모멘트이며, 아래에서는
$r_(parallel,parallel)$, $r_(parallel,perp)$, $r_(perp,perp)$를 각각 쓴다.
$T_parallel=p_parallel-n$, $T_perp=p_perp-n$이다.
$Gamma_0$, $b$, 두 modified Laplacian, $eta_parallel$, $eta_perp$는 무차원이다.
따라서 FLR 연산자에 보통 라플라시안의 $rho^(-2)$를 다시 곱하지 않는다.
$bold(v)_Psi$의 왼쪽 정의는 $(c/B)hat(b) times nabla Psi$이며,
오른쪽은 그 속도를 $(rho/L_n)v_t$로 나눈 것이다. $B$의 공간 의존성은 이 정의 안에 유지한다.

식 전체에서 나누는 인자는
$
 "밀도:" quad frac(rho,L_n)frac(n_0 v_t,L_n), \
 "평행 속도:" quad frac(rho,L_n)frac(v_t^2,L_n), \
 "두 압력:" quad frac(rho,L_n)frac(n_0 T_0 v_t,L_n)
$ <beer-equation-divisors>
이다. 속도식은 먼저 원문 운동량식 (15)을 $n_0$로 나누어 가속도 형태로 쓴다.
수직 압력식 (17)은 먼저 $B$를 곱하여 $partial_t p_(perp 1)$ 형태로 쓴다.
정지 평형을 사용하므로 이때 $partial_t n_0=partial_t B=0$이다.

*미분 밖으로 꺼내는 조건은 항마다 판정한다.*

고정 기준 단위의 변환은 정확하지만, 실제 평형 함수까지 상수인 것은 아니다.
예를 들어 정확한 곱미분은
$
 frac(1,n_0)nabla_perp n_1
 =nabla_perp frac(n_1,n_0)+frac(n_1,n_0)nabla_perp ln n_0
$
이다. 빠른 수직 섭동에서 두 번째 항은 첫 번째 항보다
$1/(k_perp L_n)$만큼 작으며, $k_perp rho tilde.op 1$이면 $rho/L_n$ 차이이다.
Beer는 p. 4051, 식 (34) 직전에 이와 같은 평형 계수 미분을 고차항으로 제외한다고 명시한다.
선형항이라는 사실과 gyrokinetic 차수에서 고차라는 사실은 양립한다.

반면 정지 평형의 $partial_t n_0=0$,
자기면 함수 평형의 $nabla_parallel n_0=nabla_parallel T_0=0$,
밀도 기울기로 정의한 $upright(i)omega_* n_0=0$은 해당 방향의 정확한 소거이다.
$upright(i)omega_d n_0$는 일반적으로 0이 아니다.
$B$와 $b$의 평행 의존성, 원문에 남은 mirror·FLR 기하학 항은 지우지 않는다.
또한 실제 평형 함수로 읽은 $rho/L_n$의 미분도 별도로 점검해야 한다.
이하 표의 대응은 이 차수 정리와 @approximation-list 의 조건 아래에서 적용한다.

==== 밀도: 식 (36)에서 식 (98)로 <beer-density-normalization>

다음 각 항을 @beer-equation-divisors 의 *밀도 인자*로 나눈다.
왼쪽의 퍼텐셜·FLR 항은 원문 식 (33) 이후의 선형 전개를 합친 형태이다.
$n_0$ 자체에 작용하는 평형 구동을 먼저 전개한 다음 정규화한다.

#table(
 columns: (1fr, 1fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*차원 있는 항*], [*정규화된 항*]),
 [시간 변화 \ $partial_t n_1$],
   $partial_t n$,
 [주된 대류 \ $bold(v)_Psi dot nabla n_1$],
   $bold(v)_Psi dot nabla n$,
 [FLR 비선형항 \
  $frac(n_0,T_0)[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla T_(perp 1)$],
   $[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla T_perp$,
 [평행 입자 유속 \ $n_0 B nabla_parallel frac(u_(parallel 1),B)$],
   $B nabla_parallel frac(u_parallel,B)$,
 [평형 기울기 구동 \
  $-frac(e n_0,T_0)(1+frac(eta_perp,2)hat(nabla)_perp^2)
     upright(i)omega_* Psi$],
   $-(1+frac(eta_perp,2)hat(nabla)_perp^2)upright(i)omega_* Psi$,
 [퍼텐셜 곡률 항 \
  $frac(e n_0,T_0)(2+frac(1,2)hat(nabla)_perp^2)
     upright(i)omega_d Psi$],
   $(2+frac(1,2)hat(nabla)_perp^2)upright(i)omega_d Psi$,
 [압력 곡률 항 \ $frac(1,T_0)upright(i)omega_d (p_(parallel 1)+p_(perp 1))$],
   $upright(i)omega_d (p_parallel+p_perp)$,
)

예를 들어 시간·대류·압력 곡률 항의 인자 소거는 각각
$
 frac((rho/L_n)n_0 (v_t/L_n),(rho/L_n)n_0 v_t/L_n)=1, \
 frac([(rho/L_n)v_t](1/rho)[(rho/L_n)n_0],
      (rho/L_n)n_0 v_t/L_n)=1, \
 frac((1/T_0)(v_t/L_n)[(rho/L_n)n_0 T_0],
      (rho/L_n)n_0 v_t/L_n)=1
$
이다. 대류는 섭동 두 개의 곱이지만, 수직 미분의 $1/rho$ 때문에 시간 변화와 같은 차수로 남는다.

퍼텐셜 곡률 계수 $2+hat(nabla)_perp^2/2$는 단위 소거 전에 이미 정해진다.
원문 식 (14)의 평형 대류, $E times B$ 압축, $J_1$ 항에서 오는
곡률 부분은 정규화 뒤 각각
$
 hat(nabla)_perp^2 upright(i)omega_d Psi, quad
 2 upright(i)omega_d Psi, quad
 -frac(1,2)hat(nabla)_perp^2 upright(i)omega_d Psi
$
이며, 세 항의 합이 표의 계수이다.
이때 $J_1$은 1차 제1종 Bessel 함수이고,
원문 식 (29)의 FLR 평균 근사를 사용한다.
평형 대류의 나머지 부분은 표의 $omega_*$ 구동항이다.
따라서 곡률 계수와 평형 구동은 FLR 전개에서 유래하며 정규화만의 산물이 아니다.

마지막 단계에서 첫 두 항을 $frac(d n,d t)$로 묶으면 식 (98)이 된다.
밀도식에는 3+1 열유속 닫음 대입이 필요하지 않다.

==== 평행 속도: 식 (37)에서 식 (99)로 <beer-velocity-normalization>

원문 식 (15)의 운동량을 $n_0$로 나눈 뒤,
다음 각 항을 @beer-equation-divisors 의 *평행 속도 인자*로 나눈다.

#table(
 columns: (1fr, 1fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*차원 있는 가속도 항*], [*정규화된 항*]),
 $partial_t u_(parallel 1)+bold(v)_Psi dot nabla u_(parallel 1)$,
   $frac(d u_parallel,d t)$,
 $frac(1,m n_0)B nabla_parallel frac(p_(parallel 1),B)$,
   $B nabla_parallel frac(p_parallel,B)$,
 $frac(e,m)nabla_parallel Psi$, $nabla_parallel Psi$,
 $(frac(p_(perp 1),m n_0)+frac(e,2m)hat(nabla)_perp^2 Psi)nabla_parallel ln B$,
   $(p_perp+frac(1,2)hat(nabla)_perp^2 Psi)nabla_parallel ln B$,
 $4 upright(i)omega_d u_(parallel 1)$,
   $4 upright(i)omega_d u_parallel$,
 $frac(1,n_0 T_0)upright(i)omega_d (q_(parallel 1)+q_(perp 1))$,
   $upright(i)omega_d (q_parallel+q_perp)$,
 [4+2에만 있는 FLR 비선형항 \
  $frac(1,n_0 T_0)[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla q_(perp 1)$],
   $[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla q_perp$,
)

압력력과 전기력의 계수가 1이 되는 이유는 $T_0/m=v_t^2$이기 때문이다.
전기력의 경우
$
 frac((e/m)(1/L_n)[(rho/L_n)(T_0/e)],
      (rho/L_n)v_t^2/L_n)=1
$
이다. 이는 단위 소거이며 압력이나 자기장 기울기를 버린 결과가 아니다.

*3+1 축약에서 추가하는 단계.*

아래 닫음의 비율 $abs(omega_d)/omega_d$는 원문의 국소 Fourier 기호로 계산한다.
공간에 의존하는 미분 연산자를 보통 숫자처럼 나누는 조작이 아니다.
$omega_d=0$에서는 이 비율을 직접 계산하지 않고 최종 닫음 항을 0으로 둔다.

식 (95)를 *토로이달 열유속 항에만* 대입하면
$
 upright(i)omega_d (q_parallel+q_perp)
 =upright(i)omega_d [-2 upright(i)frac(abs(omega_d),omega_d)nu_5 u_parallel]
 =2 abs(omega_d)nu_5 u_parallel
$
이다. $2$와 $nu_5$는 정규화가 아니라 닫음에서 나온다.
또한 §VIII는 식 (43)의 $q_perp$ FLR 비선형항을 제외한다고 명시한다.
따라서 표의 마지막 행은 식 (99)에 남지 않는다. 이를 단위 인자가 소거된 것처럼 처리하지 않는다.

==== 평행 압력: 식 (38)에서 식 (100)으로 <beer-parallel-pressure-normalization>

다음 각 항을 @beer-equation-divisors 의 *압력 인자*로 나눈다.
열유속의 mirror 부분과 유체 속도의 mirror 부분을 구분하여 적는다.

#table(
 columns: (1fr, 1fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*차원 있는 항*], [*정규화된 항*]),
 $partial_t p_(parallel 1)+bold(v)_Psi dot nabla p_(parallel 1)$,
   $frac(d p_parallel,d t)$,
 $n_0 [frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla T_(perp 1)$,
   $[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla T_perp$,
 $nabla_parallel q_(parallel 1)
    +(2q_(perp 1)-q_(parallel 1))nabla_parallel ln B$,
   $nabla_parallel q_parallel+(2q_perp-q_parallel)nabla_parallel ln B$,
 $n_0 T_0 (3 nabla_parallel u_(parallel 1)
    -u_(parallel 1)nabla_parallel ln B)$,
   $3 nabla_parallel u_parallel-u_parallel nabla_parallel ln B$,
 $-e n_0 (1+eta_parallel+frac(eta_perp,2)hat(nabla)_perp^2)
     upright(i)omega_* Psi$,
   $-(1+eta_parallel+frac(eta_perp,2)hat(nabla)_perp^2)upright(i)omega_* Psi$,
 $e n_0 (4+frac(1,2)hat(nabla)_perp^2)upright(i)omega_d Psi$,
   $(4+frac(1,2)hat(nabla)_perp^2)upright(i)omega_d Psi$,
 $frac(1,v_t^2)upright(i)omega_d
     (r_(parallel,parallel 1)+r_(parallel,perp 1))$,
   $upright(i)omega_d (r_(parallel,parallel)+r_(parallel,perp))$,
 [충돌항: 우변 \
  $-frac(2,3)nu_(i i)(p_(parallel 1)-p_(perp 1))$],
   $-frac(2,3)nu_(i i)(p_parallel-p_perp)$,
)

열유속 미분과 고차 모멘트의 곡률 항에서도 같은 인자가 소거된다.
$
 frac((1/L_n)[(rho/L_n)n_0 T_0 v_t],
      (rho/L_n)n_0 T_0 v_t/L_n)=1, \
 frac((1/v_t^2)(v_t/L_n)[(rho/L_n)n_0 m v_t^4],
      (rho/L_n)n_0 T_0 v_t/L_n)=1.
$
두 번째 등식은 $m v_t^2=T_0$를 사용한다.

*평행 열유속 닫음과 mirror 생략.*

3+1 모델은 $(2q_perp-q_parallel)nabla_parallel ln B$를 제외한다.
이것은 정규화나 등방 압력 평균에서 사라지는 항이 아니다.

남은 $nabla_parallel q_parallel$에 식 (96)을 대입하고,
국소 Fourier 표현 $nabla_parallel=upright(i)k_parallel$를 사용하면
$
 nabla_parallel q_parallel
 =frac((3+beta_parallel)k_parallel^2 T_parallel,
        sqrt(2)D_parallel abs(k_parallel)+nu_(i i)).
$
이 결과가 식 (100)의 분수항이다.
차원 있는 닫음에서 출발해도 같은 결과를 얻는다.
$
 q_(parallel 1)
 =-frac(n_0 v_t^2(3+beta_parallel),
         sqrt(2)D_parallel v_t abs(k_parallel)+nu_(i i))
       upright(i)k_parallel T_(parallel 1).
$
여기서는 $k_parallel$, $nu_(i i)$가 차원 있는 양이다.

분모의 두 항은 모두 시간의 역수이며,
분모 전체에서 $v_t/L_n$을 꺼내야 한다.

$nu_(i i)$만 그대로 남겨서는 안 된다.

*토로이달 닫음.*

Maxwellian 부분을 선형화하고 식 (35)로 정규화하면
$
 r_(parallel,parallel)=6p_parallel-3n, quad
 r_(parallel,perp)=p_parallel+p_perp-n, \
 r_(perp,perp)=4p_perp-2n
$
이다. 두 모멘트씩 합친 뒤 토로이달 위상 혼합 닫음을 더한다.
식 (79)의 정규화된 닫음은
$
 r_(parallel,parallel)+r_(parallel,perp)
 =7p_parallel+p_perp-4n
  -2 upright(i)frac(abs(omega_d),omega_d)
      (nu_1 T_parallel+nu_2 T_perp).
$
이에 $upright(i)omega_d$를 작용시키면 식 (100)의
$
 upright(i)omega_d (7p_parallel+p_perp-4n)
 +2 abs(omega_d)(nu_1 T_parallel+nu_2 T_perp)
$
가 된다.

이 닫음에서 $7,1,-4$는 Maxwellian 모멘트를 선형화한 계수이고,
$nu_1$, $nu_2$는 토로이달 닫음 계수이다. 정규화 자체가 이 수치를 만들지 않는다.

$|omega_d|$가 포함된 식은 원문 닫음의 연산자/Fourier 해석을 따른다.

==== 수직 압력: 식 (39)에서 식 (101)로 <beer-perpendicular-pressure-normalization>

원문 식 (17)에 $B$를 곱한 뒤,
다음 각 항을 @beer-equation-divisors 의 *압력 인자*로 나눈다.

#table(
 columns: (1fr, 1fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*차원 있는 항*], [*정규화된 항*]),
 $partial_t p_(perp 1)+bold(v)_Psi dot nabla p_(perp 1)$,
   $frac(d p_perp,d t)$,
 $[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla p_(perp 1)$,
   $[frac(1,2)hat(nabla)_perp^2 bold(v)_Psi] dot nabla p_perp$,
 $n_0 [hat(hat(nabla))_perp^2 bold(v)_Psi] dot nabla T_(perp 1)$,
   $[hat(hat(nabla))_perp^2 bold(v)_Psi] dot nabla T_perp$,
 $nabla_parallel q_(perp 1)-2q_(perp 1)nabla_parallel ln B$,
   $nabla_parallel q_perp-2q_perp nabla_parallel ln B$,
 $n_0 T_0 B^2 nabla_parallel frac(u_(parallel 1),B^2)$,
   $B^2 nabla_parallel frac(u_parallel,B^2)$,
 [평형 구동 \
  $-e n_0 [1+frac(1,2)hat(nabla)_perp^2 \
    +eta_perp (1+frac(1,2)hat(nabla)_perp^2+hat(hat(nabla))_perp^2)]
       upright(i)omega_* Psi$],
   $-[1+frac(1,2)hat(nabla)_perp^2 \
    +eta_perp (1+frac(1,2)hat(nabla)_perp^2+hat(hat(nabla))_perp^2)]
       upright(i)omega_* Psi$,
 $e n_0 (3+frac(3,2)hat(nabla)_perp^2+hat(hat(nabla))_perp^2)
       upright(i)omega_d Psi$,
   $(3+frac(3,2)hat(nabla)_perp^2+hat(hat(nabla))_perp^2)
       upright(i)omega_d Psi$,
 $frac(1,v_t^2)upright(i)omega_d
       (r_(parallel,perp 1)+r_(perp,perp 1))$,
   $upright(i)omega_d (r_(parallel,perp)+r_(perp,perp))$,
 [충돌항: 우변 \
  $frac(1,3)nu_(i i)(p_(parallel 1)-p_(perp 1))$],
   $frac(1,3)nu_(i i)(p_parallel-p_perp)$,
)

수직 압력의 열유속 항은
$
 B^2 nabla_parallel (q_perp/B^2)
 =nabla_parallel q_perp-2q_perp nabla_parallel ln B
$
이다. 3+1에서는 두 번째 항을 명시적으로 제외한다.

유체 속도의 $B^2 nabla_parallel (u_parallel/B^2)$는 그대로 남는다.

식 (97)을 남은 $nabla_parallel q_perp$에 대입하면
$
 nabla_parallel q_perp
 =frac(k_parallel^2,sqrt(2)D_perp abs(k_parallel)+nu_(i i))
       (T_perp+frac(1,2)hat(nabla)_perp^2 Psi).
$
차원 있는 표현은
$
 q_(perp 1)
 =-frac(n_0 v_t^2,
         sqrt(2)D_perp v_t abs(k_parallel)+nu_(i i))
       upright(i)k_parallel
       (T_(perp 1)+frac(e,2)hat(nabla)_perp^2 Psi)
$
이다. 괄호의 두 항은 모두 에너지 단위이다. 정규화하면 각각
$
 (rho/L_n)T_0 T_perp, quad
 (rho/L_n)T_0 (hat(nabla)_perp^2 Psi/2)
$
가 된다. 따라서 열유속의 FLR 퍼텐셜 항은 정규화 뒤에도 남으며,
온도 항에 임의로 흡수하거나 비선형항으로 분류할 수 없다.

토로이달 항에는 식 (80)
$
 r_(parallel,perp)+r_(perp,perp)
 =p_parallel+5p_perp-3n
  -2 upright(i)frac(abs(omega_d),omega_d)
       (nu_3 T_parallel+nu_4 T_perp)
$
를 대입한다. 그 결과는
$
 upright(i)omega_d (p_parallel+5p_perp-3n)
 +2 abs(omega_d)(nu_3 T_parallel+nu_4 T_perp)
$
이다. 위 대응과 두 닫음을 합치면 식 (101)이 된다.

*닫음 계수와 충돌률의 구분.*

$beta_parallel,D_parallel,D_perp$는 @beer-heat-flux 아래에 정의한 무차원 상수이다.
$nu_1$–$nu_5$도 무차원 닫음 계수이며, 시간의 역수인 $nu_(i i)$와 다르다.

3+1 모델은 §VIII의 새 계수를 사용한다.
원문 관례 $nu_j=nu_(j r)+upright(i)nu_(j i)abs(omega_d)/omega_d$에서
$(nu_(j r),nu_(j i))$는 차례로
$(1.232,0.437)$, $(-0.912,0.362)$, $(-1.164,0.294)$,
$(0.478,-1.926)$, $(0.515,-0.958)$이다.
이 계수들을 4+2 모델의 계수로 대체하는 것은 정규화 변경이 아니라 닫음 변경이다.

==== 준중성과 전자 응답: 식 (93)–(94)

준중성 식은 밀도 변화율이 아니라 밀도이므로,
공통 인자 $(rho/L_n)n_0$로 나눈다.
식 (93)의 Padé 모멘트 닫음을 선택했을 때 각 항은 다음과 같다.

#table(
 columns: (1fr, 1fr), inset: 5pt, stroke: 0.4pt + luma(75%),
 table.header([*차원 있는 항*], [*정규화된 항*]),
 $n_(e 1)$, $n_e$,
 $frac(n_1,1+b/2)$, $frac(n,1+b/2)$,
 $-frac(n_0,T_0)frac(b T_(perp 1),2(1+b/2)^2)$,
   $-frac(b T_perp,2(1+b/2)^2)$,
 $n_0 (Gamma_0-1)frac(e Phi,T_0)$, $(Gamma_0-1)Phi$,
 $frac(n_0 e,T_(e 0))(Phi-chevron.l Phi chevron.r)$,
   $tau (Phi-chevron.l Phi chevron.r)$,
)
여기서 $tau=T_0/T_(e 0)$이고, 이 표의 꺾쇠는 속도 평균이 아니라 *자기면 평균*이다.

앞의 네 행을 합치면 식 (93), 마지막 행은 단열 전자를 가정한 식 (94)이다.

Padé 모멘트 닫음과 단열 전자 응답은 별도 모형 선택이며,
단위 소거만으로 얻어지는 식이 아니다.

이 절은 식 (93)의 함수 선택을 그대로 사용했고,
다른 절의 제곱근 FLR 정의와 자동으로 동일시하지 않았다.


=== Redimensionalized Equations

이 절의 모든 양은 SI 단위를 가지며 TRB의 표기를 사용한다.
@approximation-list 의 계수 동결·연산자 교환·평형 조건을 적용한다.
아래 $approx$는 원문 연산자 순서를 TRB 형태로 재배열한 근사를 표시한다.
이미 선택된 모형 안의 단위 변환과 정확한 항등식에는 등호를 유지한다.
$
 frac(d,d t)=frac(partial,partial t)+arrow(V)_Phi dot nabla, quad
 arrow(V)_f=frac(1,B)hat(b) times nabla f, \
 n_i=n_0+tilde(n)_i, quad
 P_(i parallel)=n_0 T_(i 0)+tilde(P)_(i parallel), quad
 P_(i perp)=n_0 T_(i 0)+tilde(P)_(i perp).
$

TRB처럼 좌변에 전체량 $n_i$, $P_(i parallel)$, $P_(i perp)$를 쓰면
평형 기울기에 의한 구동의 일부가 물질 미분에 포함된다.
$
 arrow(V)_Phi dot nabla n_0
 =-frac(e n_0,T_(i 0))upright(i)omega_* Phi, \
 arrow(V)_Phi dot nabla(n_0 T_(i 0))
 =-e n_0 (1+eta_i)upright(i)omega_* Phi,
$
$
 frac(d n_i,d t)
 =frac(d tilde(n)_i,d t)-frac(e n_0,T_(i 0))upright(i)omega_* Phi, \
 frac(d P_(i parallel),d t)
 =frac(d tilde(P)_(i parallel),d t)-e n_0 (1+eta_i)upright(i)omega_* Phi.
$ <background-advection>
수직 압력도 같은 관계를 만족한다.
정규화 식의 $upright(i)omega_* Psi$ 항이 아래에서 일부 보이지 않는 이유는
이 평형 구동이 좌변에 포함되었기 때문이다.

#block(sticky: true)[*밀도*]
$
 frac(d n_i,d t)
 &approx -n_0 B nabla_parallel frac(tilde(V)_(i parallel),B)
   -frac(2 e n_0,T_(i 0))upright(i)omega_d Phi \
 &-frac(1,T_(i 0))upright(i)omega_d
      (tilde(P)_(i parallel)+tilde(P)_(i perp))
   +frac(e n_0,T_(i 0))eta_i upright(i)omega_* delta Phi \
 &-frac(e n_0,T_(i 0))upright(i)omega_d delta Phi
   -frac(n_0,T_(i 0))arrow(V)_(delta Phi) dot nabla tilde(T)_(i perp).
$ <dimensional-density>

#block(sticky: true)[*평행 속도*]
$
 frac(d tilde(V)_(i parallel),d t)
 &approx -frac(e,m_i)nabla_parallel Phi
   -frac(1,m_i n_0)nabla_parallel tilde(P)_(i parallel) \
 &-frac(tilde(P)_(i perp)-tilde(P)_(i parallel),m_i n_0)nabla_parallel ln B
   -frac(e,m_i)delta Phi nabla_parallel ln B \
 &-4 upright(i)omega_d tilde(V)_(i parallel)
   -2 abs(omega_d)nu_5 tilde(V)_(i parallel).
$ <dimensional-velocity>

압력 mirror 항은
$
 B nabla_parallel frac(tilde(P)_(i parallel),B)
 +tilde(P)_(i perp)nabla_parallel ln B
 =nabla_parallel tilde(P)_(i parallel)
  +(tilde(P)_(i perp)-tilde(P)_(i parallel))nabla_parallel ln B
$
로 정리했다.

#block(sticky: true)[*평행 압력*]
$
 frac(d P_(i parallel),d t)
 &approx -nabla_parallel tilde(Q)_(i parallel)
   -n_0 T_(i 0)(3 nabla_parallel tilde(V)_(i parallel)
                 -tilde(V)_(i parallel)nabla_parallel ln B) \
 &+e n_0 eta_i upright(i)omega_* delta Phi
   -e n_0 upright(i)omega_d (4 Phi+delta Phi) \
 &-upright(i)omega_d
   (7 tilde(P)_(i parallel)+tilde(P)_(i perp)-4 T_(i 0)tilde(n)_i) \
 &-2 n_0 abs(omega_d)(nu_1 tilde(T)_(i parallel)+nu_2 tilde(T)_(i perp))
   -frac(2,3)nu_(i i)(tilde(P)_(i parallel)-tilde(P)_(i perp)) \
 &-n_0 arrow(V)_(delta Phi) dot nabla tilde(T)_(i perp).
$ <dimensional-parallel-pressure>

#block(sticky: true)[*수직 압력*]
$
 frac(d P_(i perp),d t)
 &approx -nabla_parallel tilde(Q)_(i perp)
   -n_0 T_(i 0)B^2 nabla_parallel frac(tilde(V)_(i parallel),B^2) \
 &+e n_0 upright(i)omega_* [(1+2 eta_i)delta Phi+eta_i delta chi]
   -e n_0 upright(i)omega_d (3 Phi+4 delta Phi+delta chi) \
 &-upright(i)omega_d
    (5 tilde(P)_(i perp)+tilde(P)_(i parallel)-3 T_(i 0)tilde(n)_i) \
 &-2 n_0 abs(omega_d)(nu_3 tilde(T)_(i parallel)+nu_4 tilde(T)_(i perp))
   +frac(1,3)nu_(i i)(tilde(P)_(i parallel)-tilde(P)_(i perp)) \
 &-arrow(V)_(delta Phi) dot nabla tilde(P)_(i perp)
   -n_0 arrow(V)_(delta Phi+delta chi) dot nabla tilde(T)_(i perp).
$ <dimensional-perpendicular-pressure>

$arrow(V)_(delta Phi)$와 $arrow(V)_(delta Phi+delta chi)$는 TRB의
$arrow(V)_f=(1/B)hat(b) times nabla f$에 해당 퍼텐셜을 넣은 표현이다.
이들은 각각 Beer의 $[(1/2)hat(nabla)_perp^2 bold(v)_Psi]$,
$[hat(hat(nabla))_perp^2 bold(v)_Psi]$를 @flr-spatial-approximation 의
계수 동결·교환근사로 재표현한 것이다. 이 교환을 하지 않은 원문 벡터 연산자와
전역적으로 동일하다고 놓지 않는다.

평행 열유속 닫음도 차원을 복원하면
$
 tilde(Q)_(i parallel)
 =-frac(n_0 V_"th"^2(3+beta_parallel),
    sqrt(2)D_parallel V_"th" abs(k_parallel)+nu_(i i))
      upright(i)k_parallel tilde(T)_(i parallel), \
 tilde(Q)_(i perp)
 =-frac(n_0 V_"th"^2,
    sqrt(2)D_perp V_"th" abs(k_parallel)+nu_(i i))
      upright(i)k_parallel (tilde(T)_(i perp)+e delta Phi).
$ <dimensional-heat-flux>
이다. 비충돌 극한에서는
$
 tilde(Q)_(i parallel)
 =-2 n_0 sqrt(2/pi)V_"th"
     frac(upright(i)k_parallel tilde(T)_(i parallel),abs(k_parallel)), \
 tilde(Q)_(i perp)
 =-n_0 sqrt(2/pi)V_"th"
     frac(upright(i)k_parallel (tilde(T)_(i perp)+e delta Phi),abs(k_parallel)).
$ <collisionless-heat-flux>
$k_parallel=0$ 모드는 이 닫음의 열유속을 0으로 두어 처리한다.
$tilde(Q)$의 단위는 $upright(J) upright(m)^(-2) upright(s)^(-1)$이다.

#pagebreak()
=== Comparison with TRB 3+0

==== 등방 압력 평균

TRB 자료의 등방 압력은
$
 P_i=frac(P_(i parallel)+2 P_(i perp),3), quad
 tilde(P)_i=frac(tilde(P)_(i parallel)+2 tilde(P)_(i perp),3)
$
로 얻는다. 압력식을 이 가중치로 합친 뒤
$
 tilde(P)_(i parallel)=tilde(P)_(i perp)=tilde(P)_i, quad
 tilde(T)_(i parallel)=tilde(T)_(i perp)=tilde(T)_i, \
 tilde(P)_i=T_(i 0)tilde(n)_i+n_0 tilde(T)_i
$ <isotropic-pressure>
를 적용한다. 두 압력식의 평행 압축항은 서로 다르므로,
같은 초기 압력을 넣어도 등방성이 자동으로 유지되지는 않는다.
3+0은 두 압력을 같게 두는 조건을 계속 부과하는 모델 축약이다.

평행·수직 압축항을 평균하면
$
 frac(1,3)[3 nabla_parallel tilde(V)_(i parallel)
  -tilde(V)_(i parallel)nabla_parallel ln B
  +2 B^2 nabla_parallel frac(tilde(V)_(i parallel),B^2)]
 =frac(5,3)B nabla_parallel frac(tilde(V)_(i parallel),B).
$
여기에 @dimensional-density 를 대입하면 압력식의
$(5/3)T_(i 0)d n_i/d t$가 생긴다.
곡률에 의한 압력항도
$
 -frac(1,3)upright(i)omega_d
   [(8 tilde(P)_i-4 T_(i 0)tilde(n)_i)
      +2(6 tilde(P)_i-3 T_(i 0)tilde(n)_i)]
 +frac(10,3)upright(i)omega_d tilde(P)_i \
 =-frac(10,3)n_0 upright(i)omega_d tilde(T)_i
$
로 정리된다. 충돌에 의한 압력 교환항은 $1:2$ 평균에서 정확히 상쇄된다.

FLR 구동항의 계수는 다음 두 계산으로 확인할 수 있다.
$
 e n_0 upright(i)omega_*
  [frac(2+5 eta_i,3)delta Phi+frac(2 eta_i,3)delta chi
      -frac(5 eta_i,3)delta Phi]
 =frac(2,3)e n_0 upright(i)omega_* (delta Phi+eta_i delta chi),
$
$
 -e n_0 upright(i)omega_d
  [frac(10,3)Phi+3 delta Phi+frac(2,3)delta chi
       -frac(5,3)(2 Phi+delta Phi)]
 =-frac(2,3)e n_0 upright(i)omega_d (2 delta Phi+delta chi).
$ <isotropic-flr>

@approximation-list 에서 이미 명시한 국소 근사 안에서,
이 등방 평균 단계에서 추가로 항을 생략하지 않고 모으면
$
 frac(d P_i,d t)
 &=frac(5,3)T_(i 0)frac(d n_i,d t)
   -frac(10,3)n_0 upright(i)omega_d tilde(T)_i \
 &+frac(2,3)e n_0 upright(i)omega_* (delta Phi+eta_i delta chi)
   -frac(2,3)e n_0 upright(i)omega_d (2 delta Phi+delta chi) \
 &-frac(1,3)nabla_parallel (tilde(Q)_(i parallel)+2 tilde(Q)_(i perp))
   -2 n_0 abs(omega_d)frac(nu_1+nu_2+2 nu_3+2 nu_4,3)tilde(T)_i \
 &+frac(4,3)n_0 arrow(V)_(delta Phi) dot nabla tilde(T)_i
   -frac(2,3)arrow(V)_(delta Phi) dot nabla tilde(P)_i \
 &-frac(2,3)n_0 arrow(V)_(delta Phi+delta chi) dot nabla tilde(T)_i.
$ <isotropic-full-pressure>

==== TRB 자료의 세 방정식

TRB 자료 p. 1의 식을 같은 표기로 옮기면
$
 frac(d n_i,d t)
 &=-n_0 B nabla_parallel frac(tilde(V)_(i parallel),B)
   -frac(2 e n_0,T_(i 0))upright(i)omega_d Phi
   -frac(2,T_(i 0))upright(i)omega_d tilde(P)_i \
 &+frac(e n_0,T_(i 0))eta_i upright(i)omega_* delta Phi
   -frac(e n_0,T_(i 0))upright(i)omega_d delta Phi,
$ <trb-density>
$
 frac(d tilde(V)_(i parallel),d t)
 &=-frac(e,m_i)nabla_parallel Phi
   -frac(1,m_i n_0)nabla_parallel tilde(P)_i
   -frac(e,m_i)delta Phi nabla_parallel ln B \
 &-4 upright(i)omega_d tilde(V)_(i parallel)
   -2 abs(omega_d)nu_5 tilde(V)_(i parallel),
$ <trb-velocity>
$
 frac(d P_i,d t)
 &=-frac(2,3)B nabla_parallel frac(tilde(Q)_(i parallel)^"LD",B)
   -frac(10,3)n_0 upright(i)omega_d tilde(T)_i
   +frac(5,3)T_(i 0)frac(d n_i,d t) \
 &+frac(2,3)e n_0 upright(i)omega_* (delta Phi+eta_i delta chi)
   -frac(2,3)e n_0 upright(i)omega_d (2 delta Phi+delta chi)
   -2 n_0 abs(omega_d)nu tilde(T)_i,
$ <trb-pressure>
$
 tilde(Q)_(i parallel)^"LD"
 =-2 n_0 sqrt(2/pi)V_"th"frac(upright(i)k_parallel tilde(T)_i,abs(k_parallel)).
$ <trb-heat-flux>
이다. 이때 $n_i=n_0+tilde(n)_i$, $P_i=n_0 T_(i 0)+tilde(P)_i$이며,
$frac(d,d t)$와 $arrow(V)_f$는 역정규화 절의 정의와 같다.

==== 방정식별 비교

비교 대상은 *@approximation-list 의 국소 전개를 거쳐 등방화한 Beer 식*과
TRB의 세 방정식이다. 여기서의 일치 판정은 버린 곱미분·교환항까지 포함한
임의의 전역 평형에 대한 판정이 아니다.
같은 평형, 같은 자이로 평균·주파수 연산자, 같은 $nu_5$를 사용한다고 둔다.
자이로 평균 근사 자체의 차이는 다음 절에서 다룬다.
열유속 비교는 TRB 자료에 맞추어 비충돌 극한 $nu_(i i)=0$에서 수행한다.

#table(
 columns: (1fr, 3.5fr), inset: 6pt, stroke: 0.4pt + luma(75%),
 table.header([*방정식*], [*등방화 후 비교 결과*]),
 [밀도], [Beer에 비선형항 하나가 더 있다. 선형화하면 일치한다.],
 [평행 속도], [위의 공통 조건에서 식 전체가 일치한다.],
 [압력], [표시된 세 비선형항 외에 열유속의 선형 차이가 남는다.
   토로이달 닫음 계수도 맞추어야 하므로, 일반적으로 선형화해도 일치하지 않는다.],
)

===== 밀도 방정식

@dimensional-density 에 @isotropic-pressure 를 적용하고
@trb-density 와 비교하면, Beer 쪽에만 남는 항은
$
 -frac(n_0,T_(i 0))arrow(V)_(delta Phi) dot nabla tilde(T)_i
$ <density-nonlinear-difference>
하나이다. $arrow(V)_(delta Phi)$와 $tilde(T)_i$가 모두 섭동이므로 이 항은
섭동의 이차항이다. *밀도식은 비선형에서는 다르지만 선형화하면 일치한다.*

===== 평행 속도 방정식

@dimensional-velocity 에서 등방성을 적용하면
$
 -frac(tilde(P)_(i perp)-tilde(P)_(i parallel),m_i n_0)nabla_parallel ln B=0.
$
나머지는 @trb-velocity 와 모두 같다.
특히 $-(e/m_i)delta Phi nabla_parallel ln B$는 양쪽에 그대로 남는다.
*평행 속도식 자체는 비선형 물질 미분까지 포함하여 일치한다.*

다만 밀도·평행 속도식의 일치가 전체 연립계의 해나 성장률까지 같다는 뜻은 아니다.
이 두 식에 결합되는 압력식은 아래와 같이 다르다.

===== 압력 방정식

*압력식 전체는 일반적으로 선형화해도 일치하지 않는다.*
@isotropic-full-pressure 와 @trb-pressure 에서 공통인 부분은
$(5/3)T_(i 0)d n_i/d t$, $-(10/3)n_0 upright(i)omega_d tilde(T)_i$,
그리고 @isotropic-flr 의 두 선형 FLR 구동항이다.
그 밖의 차이는 모두 이 압력식 안에서 비교한다.

#block(sticky: true)[*비선형 차이*]

@isotropic-full-pressure 에 명시적으로 더 들어 있는 세 항은
$
 frac(4,3)n_0 arrow(V)_(delta Phi) dot nabla tilde(T)_i
 -frac(2,3)arrow(V)_(delta Phi) dot nabla tilde(P)_i \
 -frac(2,3)n_0 arrow(V)_(delta Phi+delta chi) dot nabla tilde(T)_i
$
이다. 모두 선형화하면 사라진다.
이 세 항의 비교는 $(5/3)T_(i 0)d n_i/d t$를 남겨 둔 표시식 기준이다.
그 미분에 밀도식을 다시 대입하면 밀도식의 비선형 차이도 함께 반영해야 한다.

#block(sticky: true)[*선형 차이 1: 열유속의 FLR 보정*]

Beer의 @collisionless-heat-flux 에 등방성을 적용하면
$
 tilde(Q)_(i parallel)=tilde(Q)_(i parallel)^"LD", \
 tilde(Q)_(i perp)
 =frac(1,2)tilde(Q)_(i parallel)^"LD"
   -e n_0 sqrt(2/pi)V_"th"
      frac(upright(i)k_parallel delta Phi,abs(k_parallel)).
$
따라서 Beer 등방 압력식의 열유속항은
$
 -frac(1,3)nabla_parallel
   (tilde(Q)_(i parallel)+2 tilde(Q)_(i perp))
 &=-frac(2,3)nabla_parallel tilde(Q)_(i parallel)^"LD" \
 &+frac(2,3)nabla_parallel
   [e n_0 sqrt(2/pi)V_"th"
       frac(upright(i)k_parallel delta Phi,abs(k_parallel))].
$ <heat-flux-difference>
오른쪽 두 번째 항은 TRB에 없다.
여기에는 섭동 $delta Phi$가 한 번만 들어가므로 *선형항*이다.
평형 계수가 일정한 국소 Fourier 표현에서는
$
 -frac(2,3)e n_0 sqrt(2/pi)V_"th" abs(k_parallel)delta Phi
$
가 된다. 등방화나 선형화만으로 없어지지 않는다.

#block(sticky: true)[*선형 차이 2: 열유속 발산의 자기장 기하학*]

TRB 압력식은
$
 -frac(2,3)B nabla_parallel frac(tilde(Q)_(i parallel)^"LD",B)
 =-frac(2,3)nabla_parallel tilde(Q)_(i parallel)^"LD"
   +frac(2,3)tilde(Q)_(i parallel)^"LD" nabla_parallel ln B
$
를 쓴다. 마지막 항은 TRB에 있고, 열유속 mirror 항을 생략한
Beer 식 (100)–(101)에는 없다.
$B$는 평형 자기장이므로 이 항도 *선형항*이다.
따라서 열유속의 FLR 보정만 생략해도 두 압력식은 아직 같지 않다.

#block(sticky: true)[*추가 일치 조건: 토로이달 닫음 계수*]

Beer의 등방 평균과 TRB의 압력 닫음은 각각
$
 -2 n_0 abs(omega_d)frac(nu_1+nu_2+2 nu_3+2 nu_4,3)tilde(T)_i,
 quad
 -2 n_0 abs(omega_d)nu tilde(T)_i
$
이다. 같은 닫음 연산자를 사용하면서
$
 nu=frac(nu_1+nu_2+2 nu_3+2 nu_4,3)
$ <pressure-closure-matching>
로 정할 때에만 이 항들이 일치한다. TRB 자료는 $nu$의 수치를 지정하지 않으므로
이 조건을 자동으로 만족한다고 판단할 수 없다.

Beer §VIII의 규약과 계수는
$
 nu_j=a_j+upright(i)b_j frac(abs(omega_d),omega_d), \
 nu_1=(1.232,0.437), quad nu_2=(-0.912,0.362), \
 nu_3=(-1.164,0.294), quad nu_4=(0.478,-1.926), quad
 nu_5=(0.515,-0.958)
$
이며, 괄호는 $(a_j,b_j)$를 뜻한다.
이를 단순 평균하면
$
 frac(nu_1+nu_2+2 nu_3+2 nu_4,3)
 =-0.3506666667-0.8216666667 upright(i)frac(abs(omega_d),omega_d).
$ <averaged-closure>
실수부가 음수인 이 값은 3+1 계수를 대수적으로 평균한 결과이며,
검증된 3+0의 감쇠 계수가 아니다.
@pressure-closure-matching 은 두 식을 같게 만드는 조건일 뿐,
3+0 모델의 운동론적 정확도나 안정성을 보장하지 않는다.
$omega_d=0$에서는
$abs(omega_d)nu_j=a_j abs(omega_d)+upright(i)b_j omega_d$로 계산한다.

#block(breakable: false)[
*압력식의 선형 차이를 한 식으로 정리*

같은 섭동을 넣고 *Beer 등방 압력식 우변에서 TRB 압력식 우변을 빼면*,
비충돌 선형 극한에서 남는 차이는
$
 &frac(2,3)nabla_parallel
   [e n_0 sqrt(2/pi)V_"th"
       frac(upright(i)k_parallel delta Phi,abs(k_parallel))] \
 &-frac(2,3)tilde(Q)_(i parallel)^"LD" nabla_parallel ln B \
 &-2 n_0 abs(omega_d)
    [frac(nu_1+nu_2+2 nu_3+2 nu_4,3)-nu]tilde(T)_i
$ <pressure-linear-difference>
]
이다. 세 줄은 순서대로 열유속 FLR 보정, 열유속 mirror 항, 닫음 계수의 차이이다.
이 비교에서는 선형 밀도식이 같으므로
$(5/3)T_(i 0)d n_i/d t$를 밀도식으로 치환하더라도 같은 결과를 얻는다.

따라서 “압력식에 세 비선형항이 더 있으므로 선형에서는 같다”는 결론은 성립하지 않는다.
*선형 압력식까지 같게 만들려면 @pressure-linear-difference 를 추가로 0으로 만들어야 한다.*
예를 들어 열유속 FLR 보정을 생략하고,
$nabla_parallel ln B=0$으로 두며,
@pressure-closure-matching 을 적용하면 위 선형 차이가 사라진다.
또는 Beer의 열유속 닫음을 TRB의 닫음으로 바꾸고 토로이달 계수를 맞출 수 있지만,
이는 원래 Beer 식을 그대로 비교하는 것과 다른 모델 선택이다.
유한 $nu_(i i)$까지 유지하면 @dimensional-heat-flux 의 충돌률 의존성도 별도로 맞춰야 한다.

==== 자이로 평균 근사의 차이

TRB 자료의 정의부에는
$
 Gamma_0=frac(1,1+b), quad Gamma_1=Gamma_0^(1/2)=frac(1,sqrt(1+b))
$
가 적혀 있다. 이 경우
$
 Gamma_2=-frac(b,2(1+b)^(3/2)), quad
 Gamma_3=frac(b(b-2),4(1+b)^(5/2)).
$
반면 구현 설명의 $(1+b/2)Phi=phi$는
$
 Gamma_1=frac(1,1+b/2), quad
 Gamma_2=Gamma_1^2-Gamma_1, quad
 Gamma_3=Gamma_1-3 Gamma_1^2+2 Gamma_1^3
$
에 해당한다. 두 $Gamma_1$은 $O(b)$까지만 같고,
$b^2$ 계수는 각각 $3/8$, $1/4$이다.
Beer 식 (93)의 자이로 평균 항은 후자의 유리함수 근사를 사용한다.
따라서 정의부의 제곱근 근사와 구현부의 Padé 근사를 정확히 같은 것으로 취급하면 안 된다.

선택한 $Gamma_1$에 대해 $Gamma_2=b frac(partial Gamma_1,partial b)$,
$Gamma_3=(b frac(partial,partial b))^2 Gamma_1$을 일관되게 계산해야 한다.
분극항의 $Gamma_0$ 근사도 별도로 명시해야 한다.

TRB의 준중성 식은
$
 tilde(n)_e+n_0 (1-Gamma_0)frac(e phi,T_(i 0))
 =macron(n)_i=Gamma_1 tilde(n)_i+frac(n_0,T_(i 0))Gamma_2 tilde(T)_i.
$
3+1에서는 온도에 $tilde(T)_(i perp)$를 사용한다.
단열 전자는
$
 tilde(n)_e=frac(e n_0,T_(e 0))(phi-chevron.l phi chevron.r)
$
로 닫으며, zonal 성분이 있으면 자기면 평균 $chevron.l phi chevron.r$를 유지한다.

==== 저장소의 정규화와 연결

이 절에서는 기존 equations.typ의 표기를 그대로 따른다.
앞 절들에서 차원 있는 섭동을 뜻하던 물결표가
*이 절에서는 저장소의 무차원 섭동*을 뜻한다.
차원 있는 섭동은 equations.typ과 같이 $f_1$로 쓴다.
$
 f=f_0+f_1=f_"ref" (hat(f)+rho_* tilde(f)), quad
 hat(f)=f_0/f_"ref", quad tilde(f)=f_1/(rho_* f_"ref"), \
 rho_*=rho_(s,"ref")/a, quad
 rho_(s,"ref")=c_(s,"ref")/omega_(c,"ref"), quad
 c_(s,"ref")=sqrt(T_"ref"/m_i), \
 omega_(c,"ref")=frac(e_i B_"ref",m_i), quad
 t_"ref"=a/c_(s,"ref"), quad macron(t)=t/t_"ref", \
 phi_"ref"=T_"ref"/e_i, quad
 P_"ref"=n_"ref" T_"ref", quad V_"ref"=c_(s,"ref").
$ <repository-normalization>
여기서 $n_"ref",T_"ref",B_"ref",a$는 상수이다.
평행 미분과 주파수도 기존 문서대로
$
 hat(nabla)_parallel=a nabla_parallel, quad
 hat(omega)_*=t_"ref"omega_*, quad
 hat(omega)_d=t_"ref"omega_d, quad
 hat(abs(omega_d))=t_"ref"abs(omega_d)
$

로 쓴다. 시간 미분과 수직 미분도 함께 변환해야 한다.
기존 equations.typ의 표기로
$
 frac(partial,partial t)=frac(1,t_"ref")frac(partial,partial macron(t)), quad
 hat(nabla)=a nabla, \
 tilde(nabla)_perp=rho_(s,"ref")nabla_perp
                =rho_* hat(nabla)_perp, quad
 nabla_perp^2=frac(1,rho_(s,"ref")^2)tilde(nabla)_perp^2.
$
평형 기울기는 $hat(nabla)$, 빠른 섭동 기울기는 $tilde(nabla)_perp$로 표현한 것이다.
전역 좌표 $r/a$의 미분만 사용할 경우에는
$tilde(nabla)_perp=rho_* hat(nabla)_perp$를 대입해 $rho_*$를 남겨야 한다.

이 절에서 $hat(B)=B/B_"ref"$이고 $e_i=e$인 이온을 비교한다.
퍼텐셜의 진폭·길이 단위를 $arrow(V)_Phi$ 정의에 직접 대입하면
$
 arrow(V)_Phi
 &=frac(1,B_"ref"hat(B))hat(b) times
    frac(1,rho_(s,"ref"))tilde(nabla)_perp
       [rho_* frac(T_"ref",e_i)tilde(Phi)] \
 &=frac(rho_* c_(s,"ref"),hat(B))
       hat(b) times tilde(nabla)_perp tilde(Phi).
$ <repository-drift-velocity>
여기서는 고정 기준상수만 미분 밖으로 꺼냈으므로 단위 변환 자체는 정확하다.
$hat(B)$를 1로 놓거나 $Gamma_1$과 공간 미분을 교환하지 않았다.
따라서
$
 t_"ref"frac(d,d t)=frac(partial,partial macron(t))
 +frac(hat(b) times tilde(nabla)_perp tilde(Phi),hat(B))
       dot tilde(nabla)_perp
$
이다. 평형에 작용하는 대류는 남기고 섭동끼리의 대류만 제외해야
뒤의 선형 식을 얻는다.

주파수 연산자도 두 종류의 미분 척도를 구분해 쓰면
$
 upright(i)hat(omega)_*
 =frac(hat(T),hat(B))
    (hat(b) times hat(nabla)ln hat(n)) dot tilde(nabla)_perp, \
 upright(i)hat(omega)_d
 =frac(hat(T),2 hat(B))
    [hat(b) times (a arrow(chi))+hat(b) times hat(nabla)ln hat(B)]
       dot tilde(nabla)_perp.
$ <repository-drift-operators>
이 식은 @dimensional-drifts 의 정의를 고정 기준값으로 다시 쓴 것이다.

이를 $hat(nabla)_perp$만으로 쓰면 두 식에 $rho_*$가 곱해진다.

평형과 섭동 양쪽 미분에 같은 길이 척도를 넣어 그 인자를 지우면 안 된다.

물리량의 복원은
$
 n_1=rho_* n_"ref" tilde(n), quad
 V_(parallel 1)=rho_* c_(s,"ref")tilde(V)_parallel, \
 P_1=rho_* P_"ref" tilde(P), quad
 T_1=rho_* T_"ref" tilde(T), quad
 phi=rho_* (T_"ref"/e_i)tilde(phi)
$
이며,
$
 tilde(P)=hat(T)tilde(n)+hat(n)tilde(T), quad
 tilde(T)=frac(tilde(P)-hat(T)tilde(n),hat(n)).
$
따라서 $tilde(T)=tilde(P)-tilde(n)$는 $hat(n)=hat(T)=1$일 때만 성립한다.

Beer와 저장소의 정규화는 차원 있는 양을 거쳐 연결한다.

예를 들어 밀도는 Beer의 $n$에 $(rho_i/L_n)n_0$를 곱해 차원을 복원한 뒤,
저장소의 $rho_* n_"ref"$로 나눈다.

주파수는 Beer의 무차원 주파수에 $V_"th"/L_n$을 곱하고
저장소의 $t_"ref"$를 곱한다. 두 기준의 시간 척도를 혼용하면 안 된다.

TRB의 세 식에 고정 기준값 정규화를 적용하고,
@approximation-list 의 선형화와 비충돌·국소 Fourier 열유속 닫음을 적용하면
$
 frac(partial tilde(n),partial macron(t))
 &=frac(hat(n),hat(T))upright(i)hat(omega)_* tilde(Phi)
   -hat(n)hat(B)hat(nabla)_parallel frac(tilde(V)_parallel,hat(B)) \
 &-frac(2 hat(n),hat(T))upright(i)hat(omega)_d tilde(Phi)
   -frac(2,hat(T))upright(i)hat(omega)_d tilde(P) \
 &+eta_i frac(hat(n),hat(T))upright(i)hat(omega)_* tilde(delta Phi)
   -frac(hat(n),hat(T))upright(i)hat(omega)_d tilde(delta Phi),
$ <repository-density>
$
 frac(partial tilde(V)_parallel,partial macron(t))
 &=-hat(nabla)_parallel tilde(Phi)
   -frac(1,hat(n))hat(nabla)_parallel tilde(P)
   -tilde(delta Phi)hat(nabla)_parallel ln hat(B) \
 &-4 upright(i)hat(omega)_d tilde(V)_parallel
   -2 nu_5 hat(abs(omega_d))tilde(V)_parallel,
$ <repository-velocity>
$
 frac(partial tilde(P),partial macron(t))
 &=(1+eta_i)hat(n)upright(i)hat(omega)_* tilde(Phi) \
 &+frac(4,3)upright(i)sqrt(2/pi)hat(B)hat(nabla)_parallel
    [frac(hat(n)sqrt(hat(T)),hat(B))
       frac(k_parallel,abs(k_parallel))tilde(T)] \
 &-frac(10,3)hat(n)upright(i)hat(omega)_d tilde(T)
   +frac(5,3)[hat(T)frac(partial tilde(n),partial macron(t))
              -hat(n)upright(i)hat(omega)_* tilde(Phi)] \
 &+frac(2,3)hat(n)upright(i)hat(omega)_*
      (tilde(delta Phi)+eta_i tilde(delta chi)) \
 &-frac(2,3)hat(n)upright(i)hat(omega)_d
      (2 tilde(delta Phi)+tilde(delta chi))
   -2 nu hat(n)hat(abs(omega_d))tilde(T).
$ <repository-pressure>
여기서 $tilde(Phi)=Gamma_1 tilde(phi)$,
$tilde(delta Phi)=Gamma_2 tilde(phi)$,
$tilde(delta chi)=Gamma_3 tilde(phi)$이다.

압력식의 열유속항은 @trb-heat-flux 를 직접 대입한 것이다.

$k_parallel/abs(k_parallel)$는 같은 길이 척도로 정규화하면 변하지 않는다.

위 식은 TRB 3+0 모델의 재정규화이다.
Beer 3+1을 구현할 때는 두 압력과 두 온도를 유지하고,
@dimensional-parallel-pressure 와 @dimensional-perpendicular-pressure 를 각각 정규화해야 한다.
등방 압력 평균만으로 없어진 항과 별도 모델 가정으로 생략한 항을 구분해야 한다.
