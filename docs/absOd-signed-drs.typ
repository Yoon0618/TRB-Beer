// Standalone Typst note. No package imports or external assets.
#set document(title: "영점 양쪽의 사다리꼴 | absOd와 signed_drs",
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
    *TRB–Beer*  #h(0.8em) 수치 해석 노트　/　실습 #h(1fr) absOd  /  signed_drs
    #v(3pt)
    #line(length: 100%, stroke: 0.65pt + teal)
  ],
  footer: context [
    #line(length: 100%, stroke: 0.45pt + rule)
    #v(2pt)
    #set text(font: sans, fill: muted, size: 8.4pt)
    A안　·　영점을 넣은 격자에서 직접 평가하기 #h(1fr)
    #counter(page).display("1 / 1", both: true)
  ])
#set text(font: ("Libertinus Serif", "Noto Sans KR"), size: 11.4pt, lang: "ko", fill: ink)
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

#let neg(body) = text(fill: warm, body)
#let pos(body) = text(fill: teal, body)
#let seg(a,b,c) = place(top+left, line(start: a, end: b, stroke: c))
#let lab(x,y,t,col: ink,sz: 10pt) = place(top+left, dx: x, dy: y, text(size: sz, fill: col, t))
#let mark(x,y,col,open: false) = place(top+left,dx: x - 2.8pt, dy: y - 2.8pt,
  circle(radius: 2.8pt, fill: if open { white } else { col }, stroke: 1.2pt + col))
#let sheet(body) = align(center,body)
#let cell(body, bg: pale, col: ink) = block(width:100%,fill:bg,inset:6pt,radius:2pt)[
#align(center)[#text(fill:col,body)]]
#let neutral = rgb("#f1f4f7")

= 영점 하나에 높이가 두 개?
#text(font: sans, size: 12pt, fill: teal)[`absOd`의 반경 적분을 손으로 계산하기　·　A안]

#v(6pt)
사다리꼴 하나의 넓이는 *폭 × 양 끝 높이의 평균*이다.
여기서는 높이가 음수일 수도 있다. 아래 예제를 계산하고 나면 `signed_drs`에 있는
두 줄의 `+=`가 왜 필요한지 알 수 있다.

#part[먼저 부호와 높이를 분리한다]
$u$를 예제의 가로 좌표로 두자. 높이는 $f(u)=1+u/2$이다. 부호를 정하는 함수는
$W(u)=u-2$라서 $u=2$가 영점이다. 구하려는 적분은
$
  I=integral_0^6 f(u) sgn(W(u)) dif u
   = neg(-integral_0^2 f(u) dif u) + pos(integral_2^6 f(u) dif u) .
$
영점에서 $f(2)=2$이다. 부호까지 곱한 함수는 왼쪽에서 $-2$, 오른쪽에서 $+2$에 접근한다.

#sheet(box(width: 440pt, height: 218pt, {
  place(top+left, polygon((34pt,133pt),(34pt,158pt),(154pt,183pt),(154pt,133pt),fill:peach))
  place(top+left, polygon((154pt,133pt),(154pt,83pt),(394pt,33pt),(394pt,133pt),fill:pale))
  seg((25pt,133pt),(417pt,133pt),0.8pt+muted)
  seg((34pt,24pt),(34pt,191pt),0.6pt+rule)
  seg((154pt,21pt),(154pt,190pt),(paint:muted,dash:"dashed",thickness:0.65pt))
  seg((394pt,33pt),(394pt,133pt),0.6pt+rule)
  seg((34pt,158pt),(154pt,133pt),(paint:muted,dash:"dashed",thickness:1pt))
  seg((154pt,133pt),(394pt,33pt),(paint:muted,dash:"dashed",thickness:1pt))
  seg((34pt,158pt),(154pt,183pt),2pt+warm)
  seg((154pt,83pt),(394pt,33pt),2pt+teal)
  mark(34pt,158pt,warm)
  mark(154pt,183pt,warm,open:true)
  mark(154pt,83pt,teal,open:true)
  mark(154pt,133pt,muted)
  mark(394pt,33pt,teal)
  lab(3pt,152pt,[$-1$],col:warm)
  lab(164pt,177pt,[$-2$　왼쪽 높이],col:warm)
  lab(66pt,75pt,[오른쪽 높이　$+2$],col:teal)
  lab(400pt,24pt,[$+4$],col:teal)
  lab(123pt,2pt,[영점 $u=2$])
  lab(316pt,98pt,[넓이 $+12$],col:teal,sz:11.5pt)
  lab(43pt,103pt,[넓이 $-3$],col:warm,sz:11.5pt)
  seg((69pt,117pt),(85pt,149pt),0.65pt+warm)
  lab(31pt,200pt,[$0$])
  lab(151pt,200pt,[$2$])
  lab(391pt,200pt,[$6$])
  lab(421pt,127pt,[$u$])
  lab(72pt,199pt,[폭 $2$],col:muted)
  lab(259pt,199pt,[폭 $4$],col:muted)
}))
#small[실선은 각 구간에서 쓸 높이다. 점선은 영점에 0을 넣어 연결한 경우다. 빈 원은 양쪽에서 접근하는 높이이고, 가운데 점은 $sgn(0)=0$으로 정했을 때 그 점의 함수값이다.]

#part[같은 세 점으로 계산해도 결과가 달라진다]
$
  I_"A" &= neg(2 times frac(-1-2,2)) + pos(4 times frac(2+4,2)) = -3 + 12 = 9, \
  I_"0" &= 2 times frac(-1+0,2) + 4 times frac(0+4,2) = -1+8 = 7 .
$
#note[
  *사다리꼴의 어느 쪽 끝인가?*　왼쪽 구간에는 $-2$를 쓰고 오른쪽에는 $+2$를 쓴다.
  한 점의 함수값을 바꿔도 실제 적분값은 같다. 그러나 그 점을 양쪽 사다리꼴의 꼭짓점으로 쓰면
  두 구간의 모양이 모두 달라진다. 이 예제는 양쪽이 직선이라 A안의 값 $9$가 정확하다.
]

#pagebreak()
= 두 사다리꼴을 세 숫자로 저장하기
영점에서 $f(2)=2$를 한 번 계산한 뒤, 왼쪽과 오른쪽에서 각각 다른 부호를 붙이면 된다.
부호를 *폭의 절반*에 미리 붙여 두면 $f$ 자체는 그대로 쓸 수 있다.

#part[한 구간은 양 끝점에 똑같이 나눠 준다]
$
  I &= neg(-frac(2,2) (f(0)+f(2))) + pos(frac(4,2) (f(2)+f(6))) \
    &= neg(-1) f(0) + (neg(-1)+pos(2)) f(2) + pos(2) f(6).
$
아래 표를 가로로 읽으면 구간 하나가 양 끝점에 주는 몫이 보인다.
세로로 더하면 함수값 하나에 최종적으로 얼마를 곱할지 알 수 있다.
#v(6pt)
#grid(
  columns:(1.45fr,1fr,1fr,1fr),gutter:4pt,align:horizon,
  [#small[격자점]], cell([$u=0$],bg:neutral),cell([영점 $u=2$],bg:neutral),cell([$u=6$],bg:neutral),
  [#neg[*왼쪽*　폭 $2$]], cell([$-1$],bg:peach,col:warm),cell([$-1$],bg:peach,col:warm),cell([—],bg:neutral,col:muted),
  [#pos[*오른쪽*　폭 $4$]],cell([—],bg:neutral,col:muted),cell([$+2$],col:teal),cell([$+2$],col:teal),
  [*합계*　`signed_drs`],cell([$-1$],bg:ink,col:white),cell([$+1$],bg:ink,col:white),cell([$+2$],bg:ink,col:white),
  [*함수값*　$f$],cell([$1$],bg:neutral),cell([$2$],bg:neutral),cell([$4$],bg:neutral),
  [*곱한 값*],cell([$-1$],bg:peach,col:warm),cell([$+2$],col:teal),cell([$+8$],col:teal),
)
#v(8pt)
#sheet[세 열의 기여를 더하면　$-1+2+8=9$]
#note[
  *왜 영점에 $+1$이 남을까?*　왼쪽에서 $-1$, 오른쪽에서 $+2$를 보탰다.
  오른쪽이 두 배 길어서 $+1$이 남는다. 두 구간의 길이가 같을 때만 이 예제의 영점 가중치가 0이 된다.
]

#part[손계산에서 배열로]
```python
import numpy as np

rs = np.array([0., 2., 6.])
f = 1 + rs / 2
D = np.array([-1., 1., 2.])

I = D @ f                  # -1*1 + 1*2 + 2*4
assert I == 9.0
```
여기서 `D`는 높이 $f$를 모르고도 만들 수 있다. 격자점과 각 구간의 부호만 있으면 된다.
그러므로 같은 입력 기저에 여러 출력 기저를 곱할 때도 `D`를 재사용한다.
#v(5pt)
#small[이 예제에서 0은 계산을 쉽게 하려고 고른 좌표다. 실제 Hermite 기저의 반경 격자에서는
$1/sqrt(r)$가 들어가므로 저장소와 같이 $r>0$을 사용한다.]

#pagebreak()
= 같은 배열을 한 칸 옮겨 더하는 이유

`signed_drs`는 A안에서 *영점을 이미 넣은 격자*를 받는다. 구간마다 부호가 하나씩 주어지면
몇 칸이든 같은 방식으로 계산한다. 함수값은 아직 필요 없다.
```python
def signed_drs(rs, signs):
    half = signs * np.diff(rs) / 2
    D = np.zeros_like(rs, dtype=float)
    D[:-1] += half
    D[1:]  += half
    return D
```
#part[세 점이면 구간은 두 개다]
예제의 `np.diff(rs)`는 `[2, 4]`이고 부호는 `[-1, +1]`이다.
폭의 절반에 부호를 곱하면 `half`는 `[-1, +2]`가 된다. 이 배열을 한 번은 왼쪽에, 한 번은 오른쪽에 맞춘다.
#v(5pt)
#sheet(box(width:440pt, height:152pt, {
  let entry(x,y,body,bg,col) = place(top+left,dx:x,dy:y,block(width:77pt,fill:bg,radius:2pt,inset:5pt)[
    #align(center)[#text(fill:col,size:11pt,body)]
  ])
  for (i,v) in (0,2,6).enumerate(){
    lab((199+i*86)*1pt,0pt,[$u=#v$],col:muted)
  }
  lab(0pt,28pt,[`D[:-1]`　왼쪽 끝],col:muted)
  lab(0pt,66pt,[`D[1:]`　오른쪽 끝],col:muted)
  lab(0pt,116pt,[*누적된 가중치*])
  for i in range(2) {
    let dx = (171+86*i)*1pt
    let dy = (23+38*i)*1pt
    entry(dx,dy,[$-1$],peach,warm)
    entry(dx+86pt,dy,[$+2$],pale,teal)
    entry(if i==0 {343pt} else {171pt},dy,[·],neutral,muted)
  }
  lab(146pt,66pt,[$+$])
  seg((143pt,97pt),(421pt,97pt),0.8pt+rule)
  entry(171pt,110pt,[$-1$],ink,white)
  entry(257pt,110pt,[$+1$],ink,white)
  entry(343pt,110pt,[$+2$],ink,white)
}))
#small[첫 줄은 각 구간의 왼쪽 끝에 준다. 둘째 줄은 같은 수들을 한 칸 오른쪽으로 옮겨 더한다.
가운데 칸에는 양쪽 구간이 모두 닿는다.]

#part[직접 더한 넓이와 비교해 보자]
아래 두 계산은 덧셈 순서만 다르다. 첫 계산은 사다리꼴별로, 둘째 계산은 격자점별로 더한다.
```python
signs = np.array([-1., 1.])
areas = signs * np.diff(rs) * (f[:-1] + f[1:]) / 2
np.testing.assert_allclose(areas, [-3., 12.])
np.testing.assert_allclose(areas.sum(), signed_drs(rs, signs) @ f)
```

#part[곡선에서는 어디가 달라질까?]
이번에는 구간 $[0,1]$에서 $f(u)=1+u+4u(1-u)$이고 영점은 $z=0.42$이다.
부호는 앞과 같이 왼쪽이 음수다. A안에서는 $f(z)=2.3944$를 직접 구한다.
```python
u = np.array([0., 0.42, 1.])
D = signed_drs(u, np.array([-1., 1.]))
f = 1 + u + 4*u*(1-u)
np.testing.assert_allclose(D, [-0.21, 0.08, 0.29])
np.testing.assert_allclose(D @ f, 0.561552)
```
#note[
  *이전 방법과 달라진 점*　원래 두 점만으로 보간하면 가운데 높이는 $1.42$가 된다.
  A안은 새 점에서 높이를 평가하므로 `D`와 `f` 모두 길이가 3이다.
  곡선에서는 분할한 사다리꼴에도 오차가 남는다. 격자를 세분해 수렴을 확인하자.
]

#pagebreak()
= Hermite 기저에서 부호 찾기

한 입력 모드 $(n,m_j)$ 안에서 차수 $p$마다 영점의 위치가 다르다. 먼저 이 영점들을 전부 모아
*공통 격자*를 만들고, 각 행의 부호만 따로 구하면 블록 행렬곱을 그대로 쓸 수 있다.

#part[어느 차수의 영점이든 일단 한 줄에 모은다]
$x=(r-r_c)/w$일 때 $W_p$의 부호는 물리학자 Hermite 다항식 $H_p(x)$가 결정한다.
$H_p$의 영점 $x_z$가 주어지면 $r_z=r_c+w x_z$이다.
아래는 $p=0,1,2$이고 원래 격자점이 $x=-1,1$인 예다. 검은 점은 해당 행의 영점을 뜻한다.
#v(7pt)
#sheet(box(width:440pt, height:135pt, {
  let xs=(86pt,136pt,256pt,376pt,426pt)
  for (j,x) in xs.enumerate() {
    seg((x,22pt),(x,129pt),0.55pt+rule)
    let name=($-1$, $-1/sqrt(2)$, $0$, $1/sqrt(2)$, $1$).at(j)
    place(top+left,dx:x - 24pt,dy:0pt,box(width:48pt)[#align(center)[#text(size:9pt,fill:muted,name)]])
  }
  for (p,ss) in ((1,1,1,1),(-1,-1,1,1),(1,-1,-1,1)).enumerate() {
    let y=(25+36*p)*1pt
    lab(5pt,y+6pt,[$p=#p$])
    for (j,s) in ss.enumerate() {
      let dx=xs.at(j)
      let len=xs.at(j+1)-dx
      place(top+left,dx:dx+1pt,dy:y,block(width:len - 2pt,height:27pt,fill:if s>0 {pale} else {peach})[
        #align(center+horizon)[#if s>0 { pos[$+$] } else { neg[$-$] }]
      ])
    }
    if p==1 {mark(xs.at(2),y+13.5pt,ink)}
    if p==2 {for j in (1,3) {mark(xs.at(j),y+13.5pt,ink)}}
  }
}))
#small[예를 들어 $p=2$의 원래 두 끝값은 모두 양수다. 영점을 넣으면 중간의 음수 구간을 놓치지 않는다.
$x=0$은 다른 행의 영점이므로 $p=2$ 행의 부호는 그곳에서 유지된다.]

#part[오른쪽 영점의 개수로 부호를 정한다]
Hermite 다항식은 가장 오른쪽에서 양수이고 단순근을 지날 때마다 부호가 뒤집힌다.
따라서 한 구간 오른쪽에 영점이 홀수 개면 음수다. `side="right"`는 왼쪽 끝에 있는 영점을
이미 지난 것으로 센다. 부호를 셀 때는 적분 영역 바깥의 영점도 포함한다.
```python
from scipy.special import roots_hermite

def augmented_grid(rs, center, width, x_zeros):
    roots = [center + width * z for z in x_zeros]
    z = np.concatenate(roots)
    inside = z[(rs[0] < z) & (z < rs[-1])]
    r = np.union1d(rs, inside)

    rows = []
    for zp in roots:
        passed = np.searchsorted(zp, r[:-1], side="right")
        n_right = len(zp) - passed
        signs = (-1.0)**n_right
        rows.append(signed_drs(r, signs))

    return r, np.stack(rows)
```
#note[
  *배열 크기*　증강 격자점이 $Q$개이면 `signs`는 길이 $Q-1$, `signed_drs`의 결과는 길이 $Q$다.
  모든 차수를 쌓은 `np.stack(rows)`는 `(N_p, Q)`가 된다. $p=0$은 영점이 없어 모든 구간이 양수다.
]

#pagebreak()
= absOd에 가중치를 곱하는 순서

앞에서 계산한 `D`에 $sgn(W_j) dif r$가 들어 있다. 나머지 인자를 모아 1쪽의 $f$로 쓴다.
여기서 $dm=m_i-m_j$이고 $hat(H)_j$는 `absOd.typ` 2–3쪽의 각도 계수다.
$
  f_(i j) (r) =
     underbrace(W_i^* (r) r, "Wi와 measure")
     underbrace(rho_* epsilon hat(T)_i (r) hat(H)_j (r,dm), "coeff와 H_hat") .
$
$W_j=0$인 곳에서도 $W'_j$가 남아 $hat(H)_j$는 0이 아닐 수 있다.
그래서 영점에서도 $f$를 계산한다.
`weight=1.0`인 기본 행렬에도 온도가 한 번 들어간다.
`pf.Ti_eq`는 원래 격자의 값이므로 증강 격자에서는 `pf.Ti_func(r)`를 쓴다.

```python
from scipy import sparse
from scipy.special import binom, hyp2f1
from src_new.basis import hermite_block
from src_new.operators import project

def H_fourier(A, B, dm):
    a, b = np.abs(A), np.abs(B)
    s = a + b
    x = np.divide(a-b, s, out=np.zeros_like(s), where=s != 0)
    k = dm // 2  # dm is even and nonnegative below
    return (0.5 * s * binom(0.5, k) * x**k
            * hyp2f1(k - 0.5, -0.5, k + 1, x*x))

def build_absOd(ctx, weight=1.0):
    b, pf = ctx.basis, ctx.pf
    phys = ctx.config.physics
    P = ctx.config.basis.N_p
    x_zeros = [np.empty(0)] + [roots_hermite(p)[0]
                               for p in range(1, P)]
    out = sparse.lil_matrix((b.N_basis, b.N_basis), dtype=complex)
    blocks = list(zip(b.modes, b.blocks, b.widths, strict=True))

    for mj, sj, wj in blocks:
        r, D = augmented_grid(ctx.grid.rs, mj.r, wj, x_zeros)
        Wj, dWj = hermite_block(r, mj.r, wj, P)
        coeff = weight * phys.rho_star * phys.epsilon * pf.Ti_func(r)
        cache = {}

        for mi, si, wi in blocks:
            dm = abs(mi.m - mj.m)
            if mi.n != mj.n or dm % 2:
                continue
            if dm not in cache:
                cache[dm] = H_fourier(mj.m / r * Wj, dWj, dm)
            Wi = Wj if si == sj else hermite_block(r, mi.r, wi, P)[0]
            AWj = coeff * cache[dm] * D
            out[si, sj] = project(Wi, AWj, measure=r)

    return out.tocsr()
```
#note[
  *마지막 두 줄*　영점은 입력 기저에 속하므로 `D`는 `AWj`에 곱한다. `measure=r`로 반경 $r$만
  한 번 더 곱한다. `grid.rdrs`에는 이미 $dif r$가 있고 길이도 원래 격자에 맞춰져 있다.
  이 예제의 `weight`는 상수다. 2–5쪽 코드는 저장소 루트에서 순서대로 실행할 수 있다.
  `operators.py` 안에 옮길 때는 이미 정의된 `project`의 import를 생략한다.
]
