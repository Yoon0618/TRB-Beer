// S. S. Kim, Gyrofluid Simulation, SNU Seminar.pdf, slide 37.
// 독립 문서. equations.typ의 물리 기호와 normalization.typ의 고정 기준값을 따른다.
#set document(title: "Beer 3+1 | 선형 방정식에서 행렬까지", author: "TRB-Beer")
#let ink = rgb("#183344")
#let teal = rgb("#006c71")
#let pale = rgb("#eef6f5")
#let gray = rgb("#456071")
#set page(
  paper: "a4", margin: (x: 18mm, top: 23mm, bottom: 20mm),
  header-ascent: 4mm, footer-descent: 4mm,
  header: context [
    #set text(size: 8.2pt, font: "Noto Sans KR", fill: gray)
    *TRB–Beer* #h(1em) 3+1 gyrofluid model #h(1fr) SNU Seminar  /  37
    #v(3pt)
    #line(length: 100%, stroke: .55pt + teal)
  ],
  footer: context [
    #set text(size: 8.2pt, font: "Noto Sans KR", fill: gray)
    선형 정전기 모형  ·  고정 기준값 정규화 #h(1fr)
    #counter(page).display("1 / 1", both: true)
  ],
)
#set text(font: ("Libertinus Serif", "Noto Sans KR"), size: 10.7pt, lang: "ko")
#set par(leading: .71em)
#set math.equation(numbering: none)
#show math.equation.where(block: true): set block(above: .94em, below: .94em)
#show math.equation.where(block: true): set text(size: 11.4pt)
#show heading: set text(font: "Noto Sans KR", fill: ink)
#show heading.where(level: 1): set text(size: 17pt)
#show heading.where(level: 2): set text(size: 14pt)
#show heading.where(level: 3): set text(size: 11.5pt)
#show raw: set text(size: 9pt, fill: ink)
#let part(title) = block(above: 1.38em, below: .68em, sticky: true)[
  #text(font: "Noto Sans KR", size: 10.9pt, weight: "bold", fill: teal)[#title]
]
#let note(body) = block(
  width: 100%, fill: pale, stroke: (left: 1.4pt + teal),
  inset: (x: 8pt, y: 6pt), above: .85em, below: .7em, breakable: false,
)[#set text(size: 10pt)
  #body]
#let ii = $upright(i)$
#let sgn = math.op("sgn")
#let nF = $tilde(n)$
#let vF = $tilde(V)_parallel$
#let pPar = $tilde(P)_parallel$
#let pPer = $tilde(P)_perp$
#let tPar = $tilde(T)_parallel$
#let tPer = $tilde(T)_perp$
#let qPar = $tilde(Q)_parallel$
#let qPer = $tilde(Q)_perp$
#let pot = $tilde(phi)$
#let gyro = $tilde(Phi)$
#let flr = $tilde(delta Phi)$
#let flrr = $tilde(delta chi)$
#let gradp = $hat(nabla)_parallel$
#let deriv = $partial_(macron(t))$

= Beer 3+1 선형 자이로유체 방정식

S. S. Kim, _Gyrofluid Simulation_ (`SNU Seminar.pdf`, 37쪽)의 네 모멘트 식을
`equations.typ`의 단위계로 옮긴다. 녹색 상자 안의 섭동 간 곱은 선형화에서 제외한다.
파란색 열유속 항과 빨간색 토로이달 닫힘 항은 유지한다.
한 번에 하나의 토로이달 모드 $n != 0$을 다룬다.

#part[1　평형과 섭동의 기준값]
슬라이드의 물결표는 차원이 있는 섭동 $f_1$로 읽는다. 이 문서에서는 모자와 물결표를
각각 *무차원 평형*과 *무차원 섭동*에 쓴다. 이온 전하는 $+e$이다.
$
  f = f_0 + f_1 = f_"ref" (hat(f) + rho_* tilde(f)), quad
  rho = r/a, quad rho_* = rho_(s,"ref")/a, quad macron(t) = t/t_"ref", \
  c_(s,"ref") = sqrt(T_"ref"/m_i), quad
  rho_(s,"ref") = frac(m_i c_(s,"ref"), e B_"ref"), quad
  t_"ref" = frac(a,c_(s,"ref")), quad gradp = a nabla_parallel.
$
$n_"ref", T_"ref", B_"ref", a$는 상수이다. 열유속 $Q$의 기준값에는 속력이 한 번 들어간다.
$
  V_"ref" = c_(s,"ref"), quad P_"ref" = n_"ref" T_"ref", quad
  Q_"ref" = P_"ref" c_(s,"ref"), quad phi_"ref" = T_"ref"/e.
$
평형 유동과 평형 전위는 0이다. 평형 밀도와 온도는 자기면 함수이고 평형 온도는 등방이다.
이하 $hat(T)=hat(T)_i$이다.
$
  hat(P)=hat(n) hat(T), quad tau=T_(i 0)/T_(e 0), quad
  eta_i = frac(partial_rho ln hat(T), partial_rho ln hat(n)).
$
#note[
  *진화 변수와 보조장*　`F = (n, V, P_par, P_perp)` 순서를 고정한다.
  $P_(s 1)=n_0 T_(s 1)+T_(i 0)n_1$이므로 두 압력에 같은 온도 복원식을 쓴다.
  $
    bold(F)=(nF, vF, pPar, pPer)^upright(T), quad
    tilde(T)_s=frac(tilde(P)_s-hat(T) nF,hat(n)), quad s in {parallel, perp}.
  $
]

#part[2　슬라이드의 FLR 항을 $Gamma_1, Gamma_2, Gamma_3$로 쓰기]
전기 퍼텐셜 $pot$와 자이로 평균 퍼텐셜 $gyro$를 구분한다. `equations.typ`과 같이
$b=-rho_i^2 nabla_perp^2$, $rho_i=rho_(s,"ref")sqrt(hat(T))/hat(B)$로 둔다.
$
  gyro &= Gamma_1 pot, quad Gamma_1 approx (I+b/2)^(-1), \
  flr &= Gamma_2 pot, quad Gamma_2=b partial_b Gamma_1=Gamma_1^2-Gamma_1, \
  flrr &= Gamma_3 pot, quad Gamma_3=(b partial_b)^2 Gamma_1
         =2 Gamma_1^3-3 Gamma_1^2+Gamma_1.
$
37쪽 하단의 첫 번째 기호는 $flr$에 해당한다. 두 번째 기호는
$b(b Gamma_1)''=2b Gamma_1'+b^2 Gamma_1''$이므로 두 보정의 합이다.
$
  frac(1,2) hat(nabla)_perp^2 gyro
    &= Gamma_2 pot = (Gamma_1-I) gyro, \
  hat(hat(nabla))_perp^2 gyro
    &= (Gamma_2+Gamma_3)pot = 2 Gamma_2 gyro.
$
위 두 식의 마지막 등호에는 Padé 근사를 썼다. 공간 라플라시안은
$tilde(nabla)_perp^2=rho_(s,"ref")^2 nabla_perp^2$이다.
$hat(B) approx 1$과 3+0의 국소 근사를 쓰면 각 $(n,m)$ 블록에서
$b approx -hat(T)(rho_(m n)) L$이다. $L$은 이 라플라시안의 행렬이다.

#pagebreak()
== 37쪽의 정규화된 선형 PDE

각 행을 $rho_* f_"ref"/t_"ref"$로 나눈다. $hat(omega)_j=t_"ref" omega_j$, $hat(abs(omega_d))=t_"ref" abs(omega_d)$이다.
$gradp hat(n)=gradp hat(T)=0$이므로 평행 압력식의 두 발산은 다음과 같이 바뀐다.
$
  frac(t_"ref",rho_* P_"ref") B nabla_parallel (frac(Q_(parallel 1), B))
    &= hat(B) gradp (frac(qPar,hat(B))), \
  frac(t_"ref",rho_* P_"ref") B nabla_parallel (frac(3 P_0 V_(parallel 1), B))
    &= 3 hat(P) hat(B) gradp (frac(vF,hat(B))).
$
37쪽의 괄호가 $ii hat(omega)_j gyro$에 작용할 때에도 1쪽의 Padé 식을 적용한다.
곱은 오른쪽부터 계산한다. 예를 들어 평행 압력식의 반자성 항은
$[I+eta_i I+eta_i (Gamma_1-I)] ii hat(omega)_* gyro=(I+eta_i Gamma_1) ii hat(omega)_* gyro$이다.

#part[밀도　$nF$]
$
  deriv nF
    &= -hat(n) hat(B) gradp (frac(vF,hat(B)))
       - frac(1,hat(T)) ii hat(omega)_d (pPar+pPer) \
    & quad + frac(hat(n),hat(T)) [ (I+eta_i (Gamma_1-I)) ii hat(omega)_*
                        -(I+Gamma_1) ii hat(omega)_d ] gyro.
$
#part[평행 속도　$vF$]
$
  deriv vF
    &= -gradp gyro - frac(hat(B),hat(n)) gradp (frac(pPar,hat(B)))
          - (tPer+flr) gradp ln hat(B) \
    & quad -4 ii hat(omega)_d vF -2 nu_5 hat(abs(omega_d)) vF.
$
#part[평행 압력　$pPar$]
$
  deriv pPar
    &= -hat(B) gradp (frac(qPar,hat(B))) - 2 qPer gradp ln hat(B)
       - 3 hat(P) hat(B) gradp (frac(vF,hat(B))) \
    & quad + hat(n) [(I+eta_i Gamma_1) ii hat(omega)_* - (3I+Gamma_1) ii hat(omega)_d] gyro \
    & quad - ii hat(omega)_d (7 pPar+pPer-4 hat(T) nF)
           - 2 hat(n) hat(abs(omega_d)) (nu_1 tPar + nu_2 tPer).
$
#part[수직 압력　$pPer$]
$
  deriv pPer
    &= -hat(B)^2 gradp (frac(qPer,hat(B)^2))
       - hat(P) hat(B)^2 gradp (frac(vF,hat(B)^2)) \
    & quad + hat(n) [ (Gamma_1+eta_i (Gamma_1+2 Gamma_2)) ii hat(omega)_*
                 - (3 Gamma_1+2 Gamma_2) ii hat(omega)_d ] gyro \
    & quad - ii hat(omega)_d (pPar+5 pPer-3 hat(T) nF)
           - 2 hat(n) hat(abs(omega_d)) (nu_3 tPar + nu_4 tPer).
$
#note[
  *미러 항의 부호*　$hat(B)^s gradp (f/hat(B)^s)=gradp f-s f gradp ln hat(B)$이다.
  속도식에 나타나는 $tPer$를 압력으로 풀면
  $
    -frac(hat(B),hat(n)) gradp (frac(pPar,hat(B))) - tPer gradp ln hat(B)
    = -frac(gradp pPar,hat(n)) + frac(pPar-pPer+hat(T) nF,hat(n)) gradp ln hat(B).
  $
  따라서 밀도 결합이 남고, 수직 압력의 계수는 음의 부호를 갖는다.
]

#pagebreak()
== 두 열유속과 준중성 조건

#part[3　평행·수직 열유속]
37쪽에는 열유속의 발산이 주어져 있다. 열유속 자체는 `normalization.typ`의 비충돌
3+1 닫힘을 사용한다. $V_"th"/c_(s,"ref")=sqrt(hat(T))$이므로
$
  qPar &= -2 ii sqrt(2/pi) hat(n) sqrt(hat(T)) sgn(hat(k)_parallel) tPar, \
  qPer &= -ii sqrt(2/pi) hat(n) sqrt(hat(T)) sgn(hat(k)_parallel) (tPer+flr).
$
$sgn(0)=0$이다. 온도는 투영 전에 $tilde(T)_s=(tilde(P)_s-hat(T)nF)/hat(n)$로 전개한다.
평형 밀도와 온도는 평행 미분과 교환된다. 수직 열유속을 예로 들면
$
  hat(n) sqrt(hat(T)) (tPer+flr)
  = sqrt(hat(T)) pPer - hat(T) sqrt(hat(T)) nF + hat(n) sqrt(hat(T)) flr.
$
따라서 압력, 밀도, 전위에 붙는 가중치는 각각 $sqrt(hat(T))$, $hat(T) sqrt(hat(T))$,
$hat(n) sqrt(hat(T))$이다. 밀도 항의 음의 부호는 식에 따로 쓴다.
$hat(k)_parallel=epsilon(m'/q-n)$의 절댓값과 부호는 입력 모드 $m'$의 반경 격자에서 구한다.
$
  w abs(hat(k)_parallel) arrow.r.long K_(parallel || w), quad
  w (gradp ln hat(B)) sgn(hat(k)_parallel) arrow.r.long G_(w sgn).
$

#part[4　토로이달 닫힘]
$nu_j=a_j+ii b_j abs(omega_d)/omega_d$를 다음 곱으로 계산하면 $omega_d=0$에서도 나눌 필요가 없다.
$
  nu_j hat(abs(omega_d)) = a_j hat(abs(omega_d)) + b_j ii hat(omega)_d.
$
$a_j$ 항에는 `equations.typ`처럼 입력 기저 $W_(k')$에서 구한 국소 파수를 고정한다.
$hat(n) tilde(T)_s=tilde(P)_s-hat(T)nF$를 포락선 적분에 넣으면
$
  hat(n) hat(abs(omega_d)) tilde(T)_s
    arrow.r.long Omega_(d "abs") tilde(P)_s - Omega_(d "abs" T) nF.
$
$b_j$ 항의 반경 미분은 4쪽에서 전개한다. 속도식의 $j=5$에는 온도 복원이 없다.
#table(
  columns: (1fr, 1fr, 1fr, 1fr, 1fr, 1fr), align: center, inset: 4pt,
  stroke: none, fill: (x,y) => if y == 0 { pale },
  table.hline(stroke: .6pt + teal),
  $j$, $1$, $2$, $3$, $4$, $5$,
  $a_j$, $1.232$, $-0.912$, $-1.164$, $0.478$, $0.515$,
  $b_j$, $0.437$, $0.362$, $0.294$, $-1.926$, $-0.958$,
  table.hline(stroke: .45pt + gray),
)

#part[5　전기 퍼텐셜 복원]
37쪽의 준중성식에서 차원이 있는 전위 항은 $e phi_1=rho_* T_"ref" pot$로 읽는다.
마지막 항의 $T_i$에는 자이로 평균에 들어가는 수직 온도를 쓴다.
단열 전자, 상수 $tau$, $n != 0$을 가정하면 자기면 평균 전위가 0이므로
$
  frac(hat(n),hat(T)_e) pot + frac(hat(n),hat(T)) (I-Gamma_0) pot
       = Gamma_1 nF + frac(hat(n),hat(T)) Gamma_2 tPer.
$
$hat(T)/hat(n)$을 곱하고 투영한다. 분극에는 3+0의 $Gamma_0 approx (I+b)^(-1)$를 쓴다.
#note[
  $
    [(1+tau) I-Gamma_0] pot &= M_(T\/n) Gamma_1 nF + Gamma_2 tPer, \
    [tau I+(1+tau)b] pot &= (I+b) (M_(T\/n) Gamma_1 nF + Gamma_2 tPer).
  $
]
두 번째 식은 첫 식에 왼쪽에서 $I+b$를 곱한 것이다.
$Gamma_0$와 $Gamma_1$에 Padé 근사를 각각 적용했으므로 $Gamma_0=Gamma_1^2$는 $b^2$ 차수부터 성립하지 않는다.

#pagebreak()
== Spectral method
=== Basis representation of operators

$k=(n,m,p)$는 출력 행, $k'=(n,m',p')$는 입력 열이다.
기저 $W_k (rho) exp(ii(m theta-n zeta))$와 $rho dif rho dif theta dif zeta/(2pi)^2$를 쓴다.
$epsilon=a/R_0$이며 `equations.typ`과 같이 기저의 직교 오차를 무시한다.

#part[6　가중치를 기저와 함께 적분하기]
아래첨자 $w$는 반경 격자에서 곱하는 `weight`이다. 예를 들어 $n T$는 $hat(n) hat(T)$,
$1\/n$은 $1/hat(n)$이다. $w=1$이면 생략한다.

$W=W_(k')$, $Delta m=m-m'$로 두면 행렬 원소는 다음과 같다.
$
  (K_(parallel w))_(k k') &= delta_(m m') integral_0^1 W_k^* w hat(k)_parallel W rho dif rho, \
  (Omega_(* w))_(k k') &= ii m' rho_* delta_(m m') integral_0^1 W_k^* w hat(T) (partial_rho ln hat(n)) W dif rho, \
  (G_w)_(k k') &= -frac(ii,2) epsilon^2 Delta m
    integral_0^1 W_k^* w frac(rho,q) W rho dif rho, \
  (Omega_(d w))_(k k') &= -frac(ii,2) rho_* epsilon
    integral_0^1 W_k^* w hat(T) (frac(m',rho) W - Delta m W') rho dif rho.
$
마지막 두 식은 $abs(Delta m)=1$에서만 쓰며 나머지 원소는 0이다.
$G_(1\/n)$은 $G_w$ 식에 $w=1/hat(n)$을 넣어 한 번에 적분한다.
$K_(parallel n T)$, $G_(n T)$도 같은 방식이다. $Omega_(* eta n)$처럼 $eta_i$가 붙은 항은
$eta_i partial_rho ln hat(n)=partial_rho ln hat(T)$를 써서 밀도 기울기로 나누지 않는다.
$G_(w sgn)$은 입력 모드별로 $w$에 $sgn(hat(k)_parallel)$을 곱한 뒤 적분한다.

#part[7　미분 안의 평형 인자]
$u(rho)$가 미분 안에 있으면 위 드리프트 적분의 $W$를 $u W$로,
$W'$를 $u W'+u' W$로 바꾼다. $u' W$ 항은 $G$와 같은 $Delta m$ 의존성을 가지므로
기존 `build_G`에 가중치를 주어 계산할 수 있다.
$
  w ii hat(omega)_d (u tilde(f)) arrow.r.long
  (Omega_(d w u) - G_v) tilde(f), quad
  v=frac(rho_* q,epsilon rho) hat(T) w u'.
$
$Omega_d$의 계수는 `src_new/operators.py`의 $-ii/2$를 썼다.
`equations.typ`의 $+ii/2$를 택하면 위 식에서 $G$ 앞의 부호도 뒤집힌다.

#note[
  *두 가중치*　아래 $w_n,w_T$는 격자에서 계산한 실수 배열이다.
  $
    w_n=frac(rho_* q,epsilon rho) hat(T) partial_rho ln hat(n), quad
    w_T=frac(rho_* q,epsilon rho) hat(T) partial_rho ln hat(T).
  $
  $
    ii hat(omega)_d (hat(T) nF)
      &arrow.r.long (Omega_(d T)-G_(T w_T)) nF, \
    hat(n) ii hat(omega)_d tilde(T)_s
      &arrow.r.long (Omega_d+G_(w_n)) tilde(P)_s
          - (Omega_(d T)+G_(T (w_n-w_T))) nF.
  $
  첫 줄의 $G$ 항은 $hat(T)'$에서, 둘째 줄의 두 $G$ 항은 $(1/hat(n))'$와
  $(hat(T)/hat(n))'$에서 온다. 모두 드리프트의 곱미분 항이다.
]
`build_Od(weight=Ti_eq)`만 쓰면 첫 줄의 $hat(T)' W$가 빠진다.
위 두 로그 기울기는 `profiles.py`의 `dln_eq_profile_dr`로 구한다.
현재 반경 격자는 $rho>0$이다. `normalization.typ`의 국소 근사로 곱미분을 생략할 때에는
$w_n=w_T=0$으로 두되, $Omega_*$의 평형 기울기는 유지한다.
#pagebreak()
=== PDE to Matrix equation

열유속과 토로이달 닫힘의 온도 항은 3–4쪽처럼 기저 적분 전에 전개했다.
$A_(phi -> n)$은 전위가 밀도 변화율에 기여하는 블록이다. 네 전위 블록은 6–7쪽에 모았다.
$pot$는 3쪽의 준중성식으로 구한다.

#part[밀도]
$
  deriv nF
    &= (-ii K_(parallel n)+G_n)vF - Omega_(d 1\/T) (pPar+pPer) + A_(phi -> n) pot.
$

#part[평행 속도]
$
  deriv vF
    &= -[(4+2b_5) Omega_d + 2a_5 Omega_(d "abs")] vF
          - ii K_(parallel 1\/n) pPar \
    & quad + G_(1\/n) (pPar-pPer) + G_(T\/n) nF + A_(phi -> V) pot.
$

#part[평행 압력]
$
  deriv pPar
    &= 3 (-ii K_(parallel n T)+G_(n T)) vF
       - Omega_d (7 pPar+pPer) + 4 (Omega_(d T)-G_(T w_T)) nF \
    & quad -2 sqrt(2/pi) [K_(parallel || sqrt(T)) pPar - K_(parallel || T sqrt(T)) nF
           + ii G_(sqrt(T) sgn) (pPar-pPer)] \
    & quad -2 Omega_(d "abs") (a_1 pPar+a_2 pPer)
           +2 (a_1+a_2) Omega_(d "abs" T) nF \
    & quad -2 (Omega_d+G_(w_n)) (b_1 pPar+b_2 pPer)
           +2 (b_1+b_2) (Omega_(d T)+G_(T (w_n-w_T))) nF \
    & quad + A_(phi -> P_parallel) pot.
$

#part[수직 압력]
$
  deriv pPer
    &= (-ii K_(parallel n T)+2 G_(n T)) vF
       - Omega_d (pPar+5 pPer) + 3 (Omega_(d T)-G_(T w_T)) nF \
    & quad -sqrt(2/pi) (K_(parallel || sqrt(T))+2 ii G_(sqrt(T) sgn)) pPer
           +sqrt(2/pi) (K_(parallel || T sqrt(T))+2 ii G_(T sqrt(T) sgn)) nF \
    & quad -2 Omega_(d "abs") (a_3 pPar+a_4 pPer)
           +2 (a_3+a_4) Omega_(d "abs" T) nF \
    & quad -2 (Omega_d+G_(w_n)) (b_3 pPar+b_4 pPer)
           +2 (b_3+b_4) (Omega_(d T)+G_(T (w_n-w_T))) nF \
    & quad + A_(phi -> P_perp) pot.
$

#note[
  *전위 항의 계산 순서*　6–7쪽은 `equations.typ`처럼 FLR 보정을 전위에 먼저 적용한다.
  예를 들어 밀도식의 $eta_i$ 항은 다음 근사를 쓴다.
  $
    frac(eta_i hat(n),hat(T)) (Gamma_1-I) ii hat(omega)_* gyro
    approx frac(eta_i hat(n),hat(T)) ii hat(omega)_* flr
    arrow.r.long Omega_(* eta n\/T) Gamma_2 pot.
  $
  이 교환 근사는 직접 적분과 별개다. 특히 $Omega_d$는 $m$을 바꾸므로 일반적으로
  $Omega_d Gamma_1 != Gamma_1 Omega_d$이다. 37쪽의 순서를 유지하려면 2쪽처럼
  $gyro$에 주파수를 먼저 작용시키고 FLR 보정 뒤에 평형 인자를 곱해 투영한다.
]
#pagebreak()
=== 입력 장과 출력 행으로 읽는 행렬

블록의 아래첨자는 *입력 장 $arrow.r$ 변화율을 구할 장* 순서로 읽는다.
$V$는 $V_parallel$이고 $phi$는 자이로 평균 전의 전위이다.
예를 들어 $A_(n -> V) nF$는 밀도가 평행 속도 변화율에 기여하는 항이다.

`beer4.py`에서는 $A_(n -> V)$가 `V_from_n`, $A_(V -> n)$이 `n_from_V`에 해당한다.

#note[
  $
    deriv vec(nF, vF, pPar, pPer) =
    mat(A_(n -> n),A_(V -> n),A_(P_parallel -> n),A_(P_perp -> n),A_(phi -> n);
        A_(n -> V),A_(V -> V),A_(P_parallel -> V),A_(P_perp -> V),A_(phi -> V);
        A_(n -> P_parallel),A_(V -> P_parallel),A_(P_parallel -> P_parallel),A_(P_perp -> P_parallel),A_(phi -> P_parallel);
        A_(n -> P_perp),A_(V -> P_perp),A_(P_parallel -> P_perp),A_(P_perp -> P_perp),A_(phi -> P_perp))
    vec(nF, vF, pPar, pPer, pot).
  $
]
장마다 기저 계수가 $N_b$개이면 각 블록의 크기는 $N_b times N_b$이다.
첫 네 열이 `F`의 네 행에 대응한다. 마지막 열에는 3쪽의 준중성식에서 구한 $pot$를 넣는다.

#part[밀도 변화율에 기여하는 항]
$
  A_(n -> n) &= 0, quad A_(V -> n) = -ii K_(parallel n)+G_n, \
  A_(P_parallel -> n) &= A_(P_perp -> n) = -Omega_(d 1\/T), \
  A_(phi -> n) &= (Omega_(* n\/T)-2Omega_(d n\/T)) Gamma_1
             +(Omega_(* eta n\/T)-Omega_(d n\/T)) Gamma_2.
$
$pPar=pPer$이면 두 압력 항의 합은 3+0 밀도식의 $-2 Omega_(d 1\/T) pPar$가 된다.

#part[평행 속도 변화율에 기여하는 항]
2쪽의 미러 항에 $tPer=(pPer-hat(T)nF)/hat(n)$을 대입하고 직접 적분한다.
$
  frac(pPar-pPer+hat(T) nF,hat(n)) gradp ln hat(B)
  arrow.r.long G_(1\/n) (pPar-pPer)+G_(T\/n) nF.
$
따라서 평행 속도 행의 블록은 다음과 같다.
$
  A_(n -> V) &= G_(T\/n), \
  A_(V -> V) &= -(4+2 b_5) Omega_d -2 a_5 Omega_(d "abs"), \
  A_(P_parallel -> V) &= -ii K_(parallel 1\/n)+G_(1\/n), \
  A_(P_perp -> V) &= -G_(1\/n), \
  A_(phi -> V) &= -ii K_parallel Gamma_1 - G Gamma_2.
$
#note[
  *온도를 복원할 때 쓰는 $M$*　`sub_fields`에서 온도 자체가 필요할 때에는
  $
    tPar=M_(1\/n) pPar-M_(T\/n) nF, quad tPer=M_(1\/n) pPer-M_(T\/n) nF
  $
  로 복원한다. 3쪽에서 $Gamma_2 tPer$는 이렇게 복원한 온도에 작용한다.
  $M_(T\/n) Gamma_1 nF$도 자이로 평균을 먼저 구한 다음 $hat(T)/hat(n)$을 곱해 투영한다.
  $Gamma_1, Gamma_2$는 반경 기저를 섞으므로 이 두 곱의 순서는 유지한다.
]
#pagebreak()
=== 두 압력의 변화율에 기여하는 항

$w_n,w_T$는 4쪽의 곱미분 가중치이다. 두 압력식의 열유속에서
$Gamma_2 pot$에 곱하는 가중치만 $hat(n) sqrt(hat(T))$를 유지한다.

#part[평행 압력]
$
  A_(n -> P_parallel)
    &= 4 (Omega_(d T)-G_(T w_T)) + 2 sqrt(2/pi) K_(parallel || T sqrt(T)) \
    & quad + 2 (a_1+a_2) Omega_(d "abs" T) + 2 (b_1+b_2) (Omega_(d T)+G_(T (w_n-w_T))), \
  A_(V -> P_parallel) &= 3 (-ii K_(parallel n T)+G_(n T)), \
  A_(P_parallel -> P_parallel) &= -7 Omega_d
    -2 sqrt(2/pi) (K_(parallel || sqrt(T))+ii G_(sqrt(T) sgn))
        -2 a_1 Omega_(d "abs") -2 b_1 (Omega_d+G_(w_n)), \
  A_(P_perp -> P_parallel) &= -Omega_d
    +2 ii sqrt(2/pi) G_(sqrt(T) sgn) -2 a_2 Omega_(d "abs") -2 b_2 (Omega_d+G_(w_n)), \
  A_(phi -> P_parallel) &= (Omega_(* n)+Omega_(* eta n)-4 Omega_(d n)) Gamma_1
      + (Omega_(* eta n)-Omega_(d n)+2 ii sqrt(2/pi) G_(n sqrt(T) sgn)) Gamma_2.
$
$A_(n -> P_parallel)$에서 두 열유속의 $G_(T sqrt(T) sgn)$ 항은 부호가 반대여서 상쇄된다.
$A_(phi -> P_parallel)$의 반자성 항에는 $eta_i Gamma_1 gyro=eta_i (Gamma_1+Gamma_2) pot$가
들어가므로 $Omega_(* eta n) Gamma_1$의 계수는 1이다.

#part[수직 압력]
$
  A_(n -> P_perp) &= 3 (Omega_(d T)-G_(T w_T))
       + sqrt(2/pi) (K_(parallel || T sqrt(T))+2 ii G_(T sqrt(T) sgn)) \
    & quad + 2 (a_3+a_4) Omega_(d "abs" T) + 2 (b_3+b_4) (Omega_(d T)+G_(T (w_n-w_T))), \
  A_(V -> P_perp) &= -ii K_(parallel n T)+2 G_(n T), \
  A_(P_parallel -> P_perp) &= -Omega_d -2 a_3 Omega_(d "abs")-2 b_3 (Omega_d+G_(w_n)), \
  A_(P_perp -> P_perp) &= -5 Omega_d - sqrt(2/pi) (K_(parallel || sqrt(T))+2 ii G_(sqrt(T) sgn))
    -2 a_4 Omega_(d "abs")-2 b_4 (Omega_d+G_(w_n)), \
  A_(phi -> P_perp) &= Omega_(* n)(Gamma_1+Gamma_2)
              + Omega_(* eta n)(Gamma_1+2 Gamma_2+Gamma_3) \
      & quad - Omega_(d n)(3 Gamma_1+4 Gamma_2+Gamma_3)
         - sqrt(2/pi) (K_(parallel || n sqrt(T))+2 ii G_(n sqrt(T) sgn)) Gamma_2.
$

수직 압력식에서 $(3 Gamma_1+2 Gamma_2) gyro=3(gyro+flr)+flr+flrr$이므로
$A_(phi -> P_perp)$의 드리프트 항에는 $4 Gamma_2$가 들어간다.

#note[
  *확인할 극한*　$b=0$이면 $Gamma_1=I$, $Gamma_2=Gamma_3=0$이고 $tau pot=M_(T\/n) nF$이다.
  이때 수직 열유속에서 전위에 비례하는 항은 두 압력식에서 모두 사라진다.
]
3+0의 $(5/3) M_T deriv nF$ 항은 37쪽의 두 압력식에 추가하지 않는다.
