#import "@preview/physica:0.9.8": *
#import "@preview/mannot:0.4.0": markrect, markul, markhl
#import "@local/physics-document:0.1.0": physics-document, document-info, problem, solution, qed, eqrow, appendix, appref
#import "@preview/lilaq:0.6.0" as lq

#set document(
  title: [Origin of $L_T$],
  author: ("Yoonhyeong Lee",),
  date: datetime.today(),
)
#show: physics-document.with()

#title()
#document-info()
#outline(target: selector(heading).or(figure.where(kind: "appendix")))

== 소개

토카막 방정식에서 $L_n, L_T$ 등의 기호를 자주 볼 수 있다. 이름으로부터 각각 밀도와 온도에 관련된 길이임을 추정할 수 있다. 정확한 의미를 알아보자.

== ITG 난류의 소스는 장의 기울기이다.

ITG 난류를 다루기 위해서, 우리가 관심을 가지는 양은 온도 자체가 아니라, 그 기울기이다. 기울기가 큰 곳에서 ITG가 성장한다.

따라서 ITG를 위한 온도장을 설정할 때, 미분으로 정의하는 것이 자연스럽다:

$
  "define" dv(T, r) "then calculate" T
$


그러나 변화율 자체만으로는 부족하다. 가령, 온도가 1에서 2로 변하는 것과, 100에서 101로 변하는 것은 변화율이 같지만, 전자는 상대적으로 큰 변화이고, 후자는 상대적으로 작은 변화이다. 따라서 우리는 상대적인 변화율을 정의해야 한다.

$
  dv(T,r) -> 1/T dv(T, r) = dv(ln T, r)
$

즉 $ln$ 미분은 상대적인 변화율을 의미한다. 

== 정의

이제 $L_T$를 정의해보자:

$
  1/L_T = - 1/T dv(T, r)
$

우변의 차원은 $L^(-1)$ 이므로, 어떤 길이의 역수로 정의할 수 있다. 프로파일의 미분값은 보통 음수이므로, 이 길이를 양수로 두기 위해 부호를 뒤집는다. 

이 정의는 다음과 같이 해석된다.

만약 $L_T$가 상수라면, 온도는 지수적으로 감소하고 $L_T$ 떨어진 곳에서 온도가 $1\/e$로 줄어든다. 즉, $L_T$는 온도 감소의 길이 척도이다. $L_T$가 작을수록 빠르게 감소하여 온도 기울기가 크다.

== 무차원화

이 값에 $R$을 곱하여 무차원화하는데, $a$가 아님에 유의하자. 

$
  R/L_T = - R dv(ln T, r)
$

이는 
+ ITG 난류는 곡률 효과와 경쟁하고, 곡률 효과는 $1\/R$ 스케일이다. 따라서 $R/L_T$는 ITG 효과와 곡률 효과의 비로 해석할 수 있다.
+ 같은 $L_T$라도 장치 크기에 따라 의미가 달라질 수 있다.

로 설명된다.[공부 필요]

우리 코드에서는 $rho=r/a$를 변수로 사용하므로, $L_T$를 $rho$의 함수로 다시 써보자. 종횡비(aspect ratio)를 $A equiv R\/a$, 역종횡비(inverse aspect ratio)를 $epsilon.alt equiv a\/R = 1\/A$로 정의한다.

$
  dv(, r) = dv(, a rho) = 1/a dv(, rho) \
  R/L_T = - R/a dv(ln T, rho) = - 1/epsilon.alt dv(ln T, rho) \
$

== $L_T$로 정의된 온도 프로파일의 모습

$L_T$로 정의한 온도 프로파일의 모습은 어떠할까?

적분을 통해 T에 대해서 정리할 수 있다.

$
  dv(ln T, rho) = - epsilon.alt R/L_T \
  ln T(rho) - ln T(rho_0) = - epsilon.alt integral_(rho_0)^rho R/L_T d rho' \
  T(rho) = T(rho_0) exp(- epsilon.alt integral_(rho_0)^rho R/L_T d rho') \
$

기울기로 정의되므로 어떤 기준점에서의 값이 주어져야 온도가 결정된다.

=== $L_T$가 상수일 경우

적분이 $-epsilon.alt R/L_T rho$ 이므로,
즉시 $T prop exp(-r\/L_T)$ 임을 알 수 있다.

=== $L_T$가 상수가 아닐 경우

우리의 목적은 온도 기울기가 큰 곳에서 ITG 난류의 성장을 관찰하는 것이다. 따라서, 원하는 곳의 온도 기울기를 "크게" 만드는 것이다. 이 조건과 적분 편의성을 모두 만족하는 함수 $sech^2$를 사용할 수 있다.

$
  R/L_T &= R/( L_T (rho_0) ) sech^2( (rho-rho_"center")/w ) \
  &= R/( L_T (rho_0) ) sech^2 x quad "where" x = (rho-rho_"center")/w \
$

$L_T (rho_0), rho_"center", w$는 각각 $rho_0$에서의 $L_T$, 변화율이 최대가 되는 위치, 퍼지는 정도를 나타낸다.

#let xs = lq.linspace(-4, 4, num: 201)
#let f(x) = 1 / calc.pow(calc.cosh(x), 2)

#align(center)[
  #lq.diagram(
    width: 6cm, height: 4cm,

    xaxis: (tick-distance: 2),      // −4, −2, 0, 2, 4
    yaxis: (tick-distance: 0.25),   // 0, 0.25, 0.5, 0.75, 1
    grid: (stroke: 0.5pt + luma(85%)),

    xlabel: $rho$, ylabel: $sech^2 rho$,
    xlim: (-4, 4), ylim: (0, 1.05),
    lq.plot(xs, f, mark: none),
  )
]

$integral sech^2 rho d rho = tanh rho$이므로 온도 프로파일이 해석적으로 구해진다.

$
  d x = 1/w d rho \
  integral_(rho_0)^rho sech^2 x d rho' = w integral_(x_0)^x sech^2 x' d x' = w (tanh x - tanh x_0) \
  T(rho) = T(rho_0) exp[- w epsilon.alt R/( L_T (rho_0) ) (tanh x - tanh x_0) ] \
$

정리하면

$
  T(rho) = T(rho_0) exp[- w epsilon.alt R/( L_T (rho_0) ) {tanh((rho-rho_"center")/w) - tanh((rho_0-rho_"center")/w)}] \
$

==== Cyclon Base Case & Our code

CBC에서는 $r/a = 0.5$ 지점에서

$
  R/L_T_i &= R/L_T_e = 6.92 \
  R/L_n &= 2.22 \
  a/R &= 0.36 = 0.18/0.5 \
  q &= 1.4 \
  hat(s) &= 0.8  \
  T_i / T_e &= 1.0 \
$

으로 둔다. 

우리 코드에서는 $rho_0 = rho_"center" = 0.5, hat(T)(0.5) = 1, w = 0.3$으로 설정했다.