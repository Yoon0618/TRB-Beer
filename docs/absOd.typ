// Standalone Typst note. No package imports or external assets.
#set document(title: "absOd의 두 적분 | 해석적 푸리에 계수와 영점 분할 구적법",
              author: "TRB-Beer")
#let ink = rgb("#183344")
#let muted = rgb("#435e70")
#let teal = rgb("#006c71")
#let pale = rgb("#eef7f6")
#let warm = rgb("#b44724")
#let peach = rgb("#fbe8df")
#let rule = rgb("#b3c8ce")
#let sans = ("Noto Sans KR", "Libertinus Serif")
#set page(paper: "a4", margin: (x: 19mm, top: 22mm, bottom: 20mm),
  header-ascent: 4mm, footer-descent: 4mm,
  header: context [
    #set text(font: sans, fill: muted, size: 8.4pt)
    *TRB–Beer*  #h(0.8em) 수치 해석 노트 #h(1fr) FOURIER–HERMITE  /  absOd
    #v(3pt)
    #line(length: 100%, stroke: 0.65pt + teal)
  ],
  footer: context [
    #line(length: 100%, stroke: 0.45pt + rule)
    #v(2pt)
    #set text(font: sans, fill: muted, size: 8.4pt)
    토로이달 닫힘  ·  각도와 반경의 분리 #h(1fr)
    #counter(page).display("1 / 1", both: true)
  ])
#set text(font: ("Libertinus Serif", "Noto Sans KR"), size: 11pt, lang: "ko", fill: ink)
#set par(leading: 0.78em, justify: false)
#set math.equation(numbering: none)
#show math.equation.where(block: true): set text(size: 11.7pt)
#show math.equation.where(block: true): set block(above: 0.95em, below: 0.95em)
#show heading: set text(font: sans, size: 17.4pt, fill: ink)
#show raw: set text(font: ("DejaVu Sans Mono", "Noto Sans KR"), size: 9.1pt)
#show raw.where(block: true): it => block(
  width: 100%, inset: (x: 10pt, y: 8.5pt), radius: 2pt,
  above: 0.8em, below: 0.8em, fill: rgb("#f2f5f8"), breakable: false,
)[#set par(leading: 0.42em)
  #it]
#let part(t) = block(above: 1.23em, below: 0.58em, sticky: true)[
  #text(font: sans, size: 11.3pt, weight: "bold", fill: teal, t)
]
#let note(body, color: teal, bg: pale) = block(
  width: 100%, inset: (x: 11pt, y: 9pt), fill: bg,
  stroke: (left: 1.65pt + color), breakable: false, above: 1em, below: 0.8em,
)[#set text(size: 10.2pt)
  #set par(leading: 0.64em)
  #body]
#let small(body) = text(font: sans, size: 9pt, fill: muted, body)
#let ii = $upright(i)$
#let sgn = math.op("sgn")
#let hyp = $attach(F, bl: 2, br: 1)$
#let HH = $hat(H)$
#let dm = $Delta m$
#let C = $cal(C)$
#let absD = $cal(A)$
#let angular(body) = text(fill: teal, body)
#let radial(body) = text(fill: warm, body)

= absOd의 두 적분
#text(font: sans, size: 12pt, fill: teal)[해석적 푸리에 계수와 영점 분할 구적법]

#v(5pt)
한 입력 기저를 골라 보자. 각도 방향으로는 어느 출력 모드까지 연결될까?
반경 방향으로는 기저가 0을 지날 때 적분값이 어떻게 달라질까?
두 질문에 순서대로 답하면 `build_absOd`의 한 블록이 완성된다.

#part[어떤 양을 투영할까]
무차원 반경 $r$에서 기저를 $u_j=W_j (r) exp(ii(m_j theta-n_j zeta))$로 쓴다.
$i$는 출력 행, $j$는 입력 열이고 각각 $(n,m,p)$를 담는다.
이 노트는 실수 Hermite 기저와 저장소의 국소 파수 근사 $k_r=-ii W'_j/W_j$를 따른다.
$W_j != 0$인 곳에서 절댓값 안으로 기저의 크기를 옮기면
$
  abs(frac(m_j,r) cos theta - ii frac(W'_j,W_j) sin theta) W_j
   = sgn(W_j) underbrace(sqrt((A cos theta)^2+(B sin theta)^2), H_j (r,theta)),
  quad A=frac(m_j,r)W_j, quad B=W'_j .
$
$H_j$는 크기를, $sgn(W_j)$는 입력 기저의 부호를 담는다. 이 표현은 영점에서
$W_j$로 나누는 연산을 피한다. 영점 양옆의 부호는 적분할 때 따로 다룬다.

#part[어떤 푸리에 차수를 꺼낼까]
입력 기저의 위상에 출력 기저의 켤레 위상을 곱하면
$exp(-ii(m_i-m_j)theta) exp(ii(n_i-n_j)zeta)$가 남는다. $H_j$에는 $zeta$가 없으므로
토로이달 각도 평균은 $delta_(n_i n_j)$이다. 폴로이달 각도 평균은 다음 한 계수다.
$
  HH_j (r,dm)=frac(1,2pi) integral_0^(2pi)
     H_j (r,theta) exp(-ii dm theta) dif theta, quad dm=m_i-m_j .
$

#note[
  *행렬 원소 하나*　출력에 곱하는 반경 함수 $w(r)$를 `weight`로 두고
  $C(r)=w(r) rho_* epsilon hat(T)_i (r)$라 쓰자. $hat(T)_i$는 평형 이온 온도다.
  $
    (absD_w)_(i j) = delta_(n_i n_j) integral_0^1
       W_i^* (r) C(r) angular(HH_j (r,dm)) radial(sgn(W_j (r))) r dif r .
  $
  #text(fill: teal)[*각도 적분*]은 $HH_j$를 준다. #text(fill: warm)[*반경 적분*]은 부호가 바뀌는 위치를 반영한다.
]

#part[입력 모드 하나가 만드는 열]
$n=4$, $m_j=6$으로 두고 출력 $m_i$를 바꿔 보자. 청록색 칸마다 $N_p times N_p$ 블록 한 개를 계산한다.
#v(3pt)
#grid(columns: (1fr,)*7, gutter: 4pt, ..range(4,11).map(m => {
  let d = calc.abs(m - 6)
  let on = calc.even(d)
  block(width: 100%, inset: 5pt, fill: if on { pale } else { rgb("#f3f4f5") })[
    #align(center)[
      #small[$m_i=#m$] \
      #text(fill: if on {teal} else {muted}, size: 12pt)[#if on { $HH_(#d)$ } else { $0$ }]
    ]
  ]
}))
#v(4pt)
$4$와 $8$은 $HH_2$를 공유한다. 출력 기저 $W_i$는 각각 다르므로 두 투영 블록의 값은 달라질 수 있다.
`absOd`는 이러한 열을 조립한 행렬이다. 이미 투영한 `Od`의 원소에 `abs`를 씌우면 이 결합 구조를 잃는다.

#v(6pt)
#small[읽는 순서　2–3쪽에서 각도 계수를 구하고, 4–5쪽에서 반경 가중치를 만든다.
6쪽에서 두 결과를 조립하고 7쪽의 예제로 각각 검증한다.]

#pagebreak()
= 1　각도 적분을 계수로 바꾸기

반경 격자 한 점과 입력 차수 한 개를 고정하면 $A,B$는 실수 상수다. 아래에서는
입력 첨자 $j$를 생략하고 푸리에 급수의 복소 계수를 사용한다.
$
  HH_(ell) = frac(1,2 pi) integral_0^(2 pi)
     H(theta) exp(-ii ell theta) dif theta, quad ell=dm .
$
$H(theta+pi)=H(theta)$이므로 두 반주기의 기여가 $1+(-1)^ell$에 비례한다.
홀수 계수는 0이다. 또한 $H(-theta)=H(theta)$이고 실수이므로
$HH_(-ell)=HH_(ell) in RR$이다. 실수 코사인 급수의 양의 차수 계수는 여기서 쓰는 값의 두 배다.

#part[두 제곱근으로 분리한다]
$a=abs(A)$, $b=abs(B)$, $s=(a+b)/2$, $x=(a-b)/(a+b)$로 둔다.
$a+b=0$이면 모든 계수가 0이다. 나머지 경우 $-1 <= x <= 1$이며
$
  H(theta)^2 &= frac(a^2+b^2,2)+frac(a^2-b^2,2)cos(2theta) \
             &= s^2 (1+2x cos(2theta)+x^2), \
  H(theta)   &= s (1+x exp(2ii theta))^(1/2)(1+x exp(-2ii theta))^(1/2).
$
두 인수는 서로 켤레이다. 일반화된 이항계수는 $binom(1/2,0)=1$,
$binom(1/2,u+1)=binom(1/2,u)(1/2-u)/(u+1)$로 구한다. 각각을
$(1+z)^(1/2)=1+z/2-z^2/8+dots$로 전개하면 양과 음의 차수가 짝을 이룬다.
$
  H(theta)=s sum_(u,v >= 0)
  binom(1/2,u) binom(1/2,v) x^(u+v) exp(2ii(u-v)theta).
$

#part[같은 차수의 항만 모은다]
예를 들어 $ell=4$에 남는 쌍은 $(u,v)=(2,0),(3,1),(4,2),dots$이다.
일반적으로 $ell=2k$, $k>=0$이면 $u=v+k$만 남는다.
$
  HH_(2k)=s x^k sum_(v=0)^infinity binom(1/2,k+v) binom(1/2,v) (x^2)^v .
$
상승 계승 $(a)_v=a(a+1) dots (a+v-1)$, $(a)_0=1$을 쓰면 두 이항계수의 곱은
$
  binom(1/2,k) frac((k-1/2)_v (-1/2)_v,(k+1)_v v!)
$
이다. 이를 다음 가우스 초기하함수의 정의에 맞춰 읽으면 된다.
$
  hyp(alpha,beta;gamma;z)=sum_(v=0)^infinity
    frac((alpha)_v (beta)_v,(gamma)_v) frac(z^v,v!) .
$
#note[
  *직접 계산할 식*　$k=abs(dm)/2$가 정수일 때
  $
    HH_(2k) = s binom(1/2,k) x^k hyp(k-1/2,-1/2; k+1; x^2).
  $
  $abs(x)=1$에서도 초기하함수의 $gamma-alpha-beta=2>0$이므로 급수가 수렴한다.
  $x$의 부호는 $x^k$에 남겨 두어야 한다.
]

#pagebreak()
= 2　계수의 크기와 부호 읽기

$H(theta)$는 타원 위 점 $(a cos theta,b sin theta)$에서 원점까지의 거리다.
$a=b$이면 원이므로 이 거리가 일정하다. 두 축의 길이를 서로 바꾸면
곡선이 $pi/2$만큼 이동해 $HH_(2k)$에 $(-1)^k$가 곱해진다.

#let wave(a,b,cap,col) = [
  #align(center)[#small[$a=#a, quad b=#b$]]
  #align(center, box(width: 126pt, height: 69pt, {
    let xy(t) = (4pt + t * 118pt, 52pt - 45pt * calc.sqrt(
      calc.pow(a*calc.cos(360deg*t),2) + calc.pow(b*calc.sin(360deg*t),2)))
    place(top+left, line(start: (4pt, 52pt), end: (122pt,52pt), stroke: 0.6pt+rule))
    place(top+left, line(start: (4pt, 4pt), end: (4pt,52pt), stroke: 0.6pt+rule))
    for h in range(80) {
      place(top+left, line(start: xy(h/80), end: xy((h+1)/80),
        stroke: (paint: col, thickness: 1.45pt, cap: "round")))
    }
    for (x,lab) in ((1pt,$0$),(60pt,$pi$),(114pt,$2pi$)) {
      place(top+left, dx: x, dy: 56pt, text(size: 8pt, fill: muted, lab))
    }
  }))
  #align(center)[#text(fill: col, size: 10pt, cap)]
]
#v(4pt)
#grid(columns: (1fr,1fr,1fr), gutter: 6pt,
  wave(1,1,[$HH_2=0$], muted),
  wave(1,0.5,[$HH_2 approx +0.12324$], teal),
  wave(0.5,1,[$HH_2 approx -0.12324$], warm))
#v(4pt)
#small[그림 1　가로축은 $theta$, 세로축은 $H$이다. 세 그림 모두 세로 범위가 0에서 1이다.]

#part[반경 격자 전체를 한 번에 계산한다]
`A`와 `B`는 각각 `(N_p, N_r)` 배열이다. `dm`은 정수 하나다. `x`는 기저와 격자점마다 달라지며,
`hyp2f1`은 이 배열의 각 원소에 같은 식을 적용한다.
```python
import numpy as np
from scipy import sparse
from scipy.special import binom, hyp2f1


def H_fourier(A, B, dm):
    a, b = np.abs(A), np.abs(B)
    total = a + b
    if dm % 2:
        return np.zeros_like(total, dtype=float)

    k = abs(dm) // 2
    x = np.divide(a - b, total, where=total != 0,
                  out=np.zeros_like(total, dtype=float))

    return (0.5 * total * binom(0.5, k) * x**k
            * hyp2f1(k - 0.5, -0.5, k + 1, x**2))
```
`where`가 거짓인 자리에서는 `out`에 준비한 0을 유지한다. $k=0$에서는 $x^0=1$로 계산해도
앞의 계수 $s$가 0이라 전체 결과가 0이다. `abs(dm)`은 허용되지만 `abs(x)`로 바꾸면 오른쪽 그림의 부호가 틀린다.

#note[
  *경계값으로 확인하기*　$a=b$에서는 $HH_0=a$이고 나머지는 0이다. $a=0$이면
  $H=b abs(sin theta)$이므로 $HH_(2k)=2b/(pi(1-4k^2))$이다.
  $b=0$이면 이 식에서 $b$를 $a$로 바꾸고 $(-1)^k$를 곱한다.
  각도 격자에 따른 오차는 사라져도 특수함수 평가의 반올림 오차는 남는다.
]

#part[여러 차수가 필요할 때의 선택지]
위 식에서 초기하함수 부분만 $F_k$라 두자. $z=x^2$로 놓으면 $k>=1$에서
$
  F_(k-1)=(1+z) F_k - frac((2k-1)(2k+3),4k(k+1)) z F_(k+1) .
$
이는 $g(phi)=sqrt(1+2x cos phi+x^2)$의 식 $g^2 g'=-x sin(phi)g$에서 $g^2$를 먼저 대입하고
푸리에 급수의 같은 차수를 모아 얻는다. 가장 높은 두 차수에서 시작해 아래로 계산할 수 있다.
6쪽 예제는 필요한 차수가 적어 각각 직접 평가한다.

#pagebreak()
= 3　영점을 가로지르는 한 구간

$W_j$가 0이 되는 지점에서도 $B=W'_j$는 보통 0이 아니다.
따라서 $H_j=abs(B sin theta)$가 남고 $sgn(W_j) HH_j$는 불연속일 수 있다.
반경 적분에서 부호를 떼어 내고 나머지 인자를 $f$라고 쓰자.
$
  integral_(r_0)^(r_1) f(r) sgn(W(r)) dif r,
  quad f=W_i^* C HH_j r .
$

#part[왼쪽에서 1/4 지점에 영점이 있다면]
구간을 $u=(r-r_0)/h in [0,1]$, $h=r_1-r_0$로 옮긴다. 먼저 $h=1$,
$W=u-1/4$, $f=1+u$를 택한다. 부호가 바뀌면서 적분할 함수가 아래와 같이 뛴다.
#align(center, box(width: 410pt, height: 143pt, {
  let seg(a,b,c) = place(top+left, line(start: a, end: b, stroke: c))
  let lab(x,y,t,col: ink) = place(top+left, dx: x, dy: y, text(size: 9pt, fill: col, t))
  place(top+left, polygon((39pt,79pt),(39pt,109pt),(122pt,116.5pt),(122pt,79pt),fill: peach))
  place(top+left, polygon((122pt,79pt),(122pt,41.5pt),(371pt,19pt),(371pt,79pt),fill: pale))
  seg((30pt,79pt),(385pt,79pt),0.65pt+muted)
  seg((39pt,8pt),(39pt,123pt),0.65pt+muted)
  seg((122pt,26pt),(122pt,119pt),(paint: muted, thickness: 0.7pt, dash: "dashed"))
  seg((39pt,109pt),(371pt,19pt),(paint: muted, thickness: 1pt, dash: "dashed"))
  seg((39pt,109pt),(122pt,116.5pt),1.9pt+warm)
  seg((122pt,41.5pt),(371pt,19pt),1.9pt+teal)
  lab(20pt,14pt,[$2$])
  lab(20pt,73pt,[$0$])
  lab(14pt,104pt,[$-1$])
  lab(36pt,126pt,[$0$])
  lab(108pt,126pt,[$t=1/4$])
  lab(368pt,84pt,[$1$])
  lab(390pt,74pt,[$u$])
  lab(55pt,90pt,[$-9/32$], col: warm)
  lab(157pt,47pt,[$+39/32$], col: teal)
  lab(98pt,9pt,[영점], col: muted)
  lab(260pt,55pt,[양 끝값을 잇는 직선], col: muted)
  seg((253pt,60pt),(235pt,56pt),0.6pt+muted)
}))
#small[그림 2　빨간 구간에서는 $-f$, 초록 구간에서는 $+f$를 적분한다. 회색 사선은 일반 사다리꼴 근사다.]
$
  I_"trap" &= frac(-1+2,2)=frac(1,2), \
  I_"split" &= -integral_0^(1/4) (1+u) dif u + integral_(1/4)^1 (1+u) dif u
     = -frac(9,32)+frac(39,32)=frac(15,16).
$
이 예에서는 $f$와 $W$가 모두 일차식이므로 분할한 값이 정확하다.
영점 자체에 어떤 값을 넣느냐보다 영점 양쪽의 길이를 얼마나 정확히 구하느냐가 중요하다.

#part[일반적인 구간에서는 영점 위치를 추정한다]
구간 양 끝값 $W_0$과 $W_1$의 부호가 다르면 두 값을 직선으로 잇고 그 직선이 0이 되는 위치를 쓴다.
$
  (1-t)W_0+t W_1=0
  quad ==> quad t=frac(abs(W_0),abs(W_0)+abs(W_1)), quad r_* = r_0+t h .
$
$t$는 구간 길이 중 왼쪽이 차지하는 비율이다. 원래 기저의 실제 영점과 보간한 영점은 다를 수 있다.

#note[
  *왜 격자를 늘려도 오차가 남을까?*　$f=1$이고 부호가 $-1$에서 $+1$로 바뀌면
  일반 사다리꼴 값은 언제나 0이다. 실제 영점이 구간의 $t$ 위치라면 적분값은 $h(1-2t)$다.
  $t$가 $1/2$에서 멀수록 양쪽 부호를 섞어 버린 오차가 크다. 격자를 바꾸면 $t$도 바뀌므로
  개별 행렬 원소의 오차가 매번 일정한 비율로 작아진다고 기대하기 어렵다.
]

#pagebreak()
= 4　분할 적분을 두 가중치로 표현하기

`project`를 그대로 사용하려면 각 구간의 적분을 양 끝의 함수값에 대한 가중합으로 쓴다.
$s_0=sgn(W_0)$, $s_1=sgn(W_1)$이고, 부호를 제외한 곱 전체를
$f(u) approx (1-u) f_0+u f_1$로 선형 보간한다.
$
  I &approx h s_0 integral_0^t ((1-u) f_0+u f_1) dif u
       + h s_1 integral_t^1 ((1-u) f_0+u f_1) dif u \
    &= h [s_0(t-t^2/2)+s_1 (1-t)^2/2] f_0
       + h [s_0 t^2/2+s_1 (1-t^2)/2] f_1 .
$
#note[
  *구간의 왼쪽과 오른쪽 가중치*　$I approx d_0 f_0 + d_1 f_1$로 정리하면
  $
    d_0 = frac(h,2)[s_0+(s_1-s_0)(1-t)^2], quad
    d_1 = frac(h,2)[s_1+(s_0-s_1)t^2].
  $
  그림 2에서는 $d_0=1/16$, $d_1=7/16$이다. $f_0=1$, $f_1=2$를 넣으면 $15/16$이 된다.
]

#part[인접 구간의 기여를 같은 격자점에 더한다]
내부 격자점에는 왼쪽 구간의 $d_1$과 오른쪽 구간의 $d_0$이 함께 쌓인다.
`+=`를 두 번 쓰면 이 합산이 모든 $p$에 동시에 적용된다. `rs`는 오름차순이며
`W`의 마지막 축이 반경이다.
$
  (D_0,D_1,D_2) =
     (d_0^((0)), d_1^((0)), 0) + (0, d_0^((1)), d_1^((1))) .
$
격자점이 3개인 예에서 위첨자 $(0),(1)$은 두 구간을 뜻한다.
```python
def signed_drs(W, rs):
    left, right = W[:, :-1], W[:, 1:]
    s0, s1 = np.sign(left), np.sign(right)
    denom = np.abs(left) + np.abs(right)
    t = np.divide(np.abs(left), denom, where=denom != 0,
                  out=np.zeros_like(left, dtype=float))

    half = np.diff(rs) / 2
    weights = np.zeros_like(W, dtype=float)
    weights[:, :-1] += half * (s0 + (s1 - s0) * (1 - t)**2)
    weights[:, 1:]  += half * (s1 + (s0 - s1) * t**2)
    return weights
```
#part[부호가 바뀌지 않거나 끝점이 0인 경우]
- $s_0=s_1=s$이면 $t$와 관계없이 $d_0=d_1=s h/2$이다. 일반 사다리꼴 가중치에 부호가 붙는다.
- 끝점 하나만 0이면 $t=0$ 또는 $1$이다. 열린 구간의 부호를 두 가중치에 똑같이 적용한다.
- 두 끝값이 모두 0이면 코드는 0을 배정한다. 구간 내부도 0이라는 보장은 없다.

#note(color: warm, bg: peach)[
  *해상도 한계*　한 구간에 영점이 여럿이면 양 끝의 부호만으로는 감지할 수 없다.
  좁은 기저와 높은 $p$에서는 반경 격자를 늘리거나 Hermite 다항식의 영점을 직접 활용해 검증한다.
]

#pagebreak()
= 5　입력 블록 하나씩 행렬에 넣기

앞의 `H_fourier`와 `signed_drs`를 `src_new/operators.py`의 `project`와 연결한다.
`weight`는 스칼라 또는 길이 $N_r$의 평형 함수다. 앞의 두 함수와 이 페이지의 코드를 순서대로 두면
현재 `OperatorContext`를 인자로 받을 수 있다.
```python
def project(Wi, AWj, measure):
    return (Wi.conj() * measure) @ AWj.T


def build_absOd(ctx, weight=1.0):
    bss, grid, pf = ctx.basis, ctx.grid, ctx.pf
    phys = ctx.config.physics
    coeff = weight * phys.rho_star * phys.epsilon * pf.Ti_eq
    shape = (bss.N_basis, bss.N_basis)
    absOd = sparse.lil_matrix(shape, dtype=complex)

    for mode_j, sj in zip(bss.modes, bss.blocks, strict=True):
        Wj = bss.W[sj]
        A = (mode_j.m / grid.rs) * Wj
        B = bss.dWdr[sj]
        sgn_dr = signed_drs(Wj, grid.rs)
        H_cache = {}

        for mode_i, si in zip(bss.modes, bss.blocks, strict=True):
            dm = abs(mode_i.m - mode_j.m)
            if mode_i.n != mode_j.n or dm % 2:
                continue

            if dm not in H_cache:
                H_cache[dm] = H_fourier(A, B, dm)

            Wi = bss.W[si]
            absOdWj = coeff * H_cache[dm] * sgn_dr
            absOd[si, sj] = project(Wi, absOdWj, measure=grid.rs)

    return absOd.tocsr()
```
#part[어느 축에 무엇을 곱하는가]
`Wi`의 행은 출력 차수 $p_i$이고 `sgn_dr`의 행은 입력 차수 $p_j$이다.
$D_(p_j,l)$을 `signed_drs`가 만든 격자점 $l$의 가중치라고 쓰면
$
  (absD_w)_(p_i p_j) approx sum_l
  underbrace(W_(p_i)^* (r_l) r_l, "Wi.conj() * grid.rs")
  underbrace(C(r_l) HH_(p_j) (r_l,dm) D_(p_j,l), "absOdWj") .
$
`Wi`와 `absOdWj`가 각각 `(N_p, N_r)`이면 후자를 전치하여 곱한 결과는 `(N_p, N_p)`이다.
`H_cache`는 입력 블록마다 비운다. 같은 $abs(dm)$이라도 입력 $m_j$가 달라지면 $A,B$가 달라진다.

#note[
  *두 번 곱하지 않기*　`sgn_dr`에 부호와 $dif r$가 들어 있으므로 `measure=grid.rs`만 남는다.
  `measure=grid.rdrs`는 $dif r$를 중복 적용한다. `sgn_dr`를 `measure`에 넣으면
  영점 가중치가 출력 차수에 붙는다. 두 차수의 개수가 같으면 배열 크기 검사만으로는 이 실수를 찾기 어렵다.
]

#pagebreak()
= 6　두 적분을 독립적으로 검증하기

#part[각도　대칭성과 직접 적분]
$a=1$, $b=0.5$에서 $HH_0 approx 0.77098221$, $HH_2 approx 0.12323890$이다.
음의 차수와 홀수 차수까지 독립적인 적분값으로 비교할 수 있다.
```python
from scipy.integrate import quad

def reference(dm):
    def integrand(t):
        H = np.hypot(np.cos(t), 0.5 * np.sin(t))
        return H * np.cos(dm * t)
    val, _ = quad(integrand, 0, 2*np.pi, epsabs=1e-12, epsrel=1e-12)
    return val / (2*np.pi)

for dm in (-4, -2, 0, 1, 2, 4):
    np.testing.assert_allclose(H_fourier(1., 0.5, dm),
                               reference(dm), atol=1e-12, rtol=0)
```

#part[반경　기울기가 있는 함수로 가중치 두 개를 모두 검사한다]
```python
rs = np.array([0., 1.])
W = np.array([[-0.25, 0.75]])
d = signed_drs(W, rs)
np.testing.assert_allclose(d, [[1/16, 7/16]])
np.testing.assert_allclose(d @ (1 + rs), [15/16])
```

#part[행렬　반경 격자 수만 두 배로 바꾼다]
`src_new/config.yaml`의 $N_p=5$, `turning_point`, `weight=1`을 사용했다.
두 방법 모두 `H_fourier`로 계산했고, 기존 방식에서는 `sgn_dr`만 `np.sign(Wj) * grid.drs`로 바꿨다.
`grid.rs`는 $1/N_r$에서 시작하므로 각 계산에서 가장 안쪽의 구간 $0 <= r < 1/N_r$은 빠진다.
아래 값은 이 효과까지 포함한 두 행렬의 상대 변화다. $norm(dot.op)_F$는 프로베니우스 노름이다.
$
  E_N=frac(norm(absD_N-absD_(2N))_F,norm(absD_(2N))_F) times 100 % .
$
#align(center, table(
  columns: (1fr, 1.2fr, 1.3fr, 1.3fr), align: (center, center, right, right),
  inset: (x: 9pt, y: 4pt), stroke: none,
  fill: (x,y) => if y == 0 { pale } else if x == 3 { rgb("#f5fafa") },
  table.hline(stroke: 0.6pt+teal),
  [$n$], [$N_r$], [일반 사다리꼴], [*영점 분할*],
  [4], [$256 -> 512$], [8.332%], [0.707%],
  [4], [$512 -> 1024$], [3.891%], [0.157%],
  [4], [$1024 -> 2048$], [1.956%], [0.044%],
  table.hline(stroke: 0.4pt+rule),
  [12], [$256 -> 512$], [4.683%], [0.339%],
  [12], [$512 -> 1024$], [2.263%], [0.083%],
  [12], [$1024 -> 2048$], [1.125%], [0.021%],
  table.hline(stroke: 0.6pt+teal),
))
격자를 세분할 때 행렬의 변화가 줄어든다. 이 비교는 특정 기저에서의 적분 민감도를 측정한다.
국소 파수 근사의 타당성과 최종 성장률의 수렴은 별도로 확인해야 한다.

#v(3pt)
#small[
  *근거와 관련 식*　`docs/equations.typ`의 Toroidal closure, `docs/3+1.typ`의 가중 투영. \
  #link("https://dlmf.nist.gov/15.2#E1")[NIST DLMF 15.2.1 · 가우스 급수]　/　
  #link("https://dlmf.nist.gov/15.4#E20")[15.4.20 · 단위 인수]　/　
  #link("https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.hyp2f1.html")[SciPy · hyp2f1]
]
