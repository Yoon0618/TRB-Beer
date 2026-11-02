#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/quill:0.7.3": *

// preamble의 템플릿과 사용자 정의 markrect를 실제로 가져옴
#import "preamble.typ": setup, markrect, markul, markhl

// preamble의 set/show 규칙을 이 문서 전체에 적용
#show: setup

#outline()

관련 공부 모음

= Origin of $B grad_parallel F/B$

다음 식은 자기장 방향 열유속의 발산이다.

$div (Q_parallel hat(vb(b)))$

$Q_parallel$는 스칼라장, $hat(vb(b)) = vb(B)/B$는 자기장 방향 단위 벡터이다.

$
  div (Q_parallel hat(vb(b))) = div ( Q_parallel vb(B)/B )
$

Using divergence identity:
$
  div(f vb(A)) = partial_i (f A_i) = f partial_i A_i + A_i partial_i f = f div vb(A) + vb(A) dot grad f
$

$
  div (Q_parallel hat(vb(b))) &= Q_parallel/B div vb(B) + vb(B) dot grad (Q_parallel/B) \
  &= Q_parallel/B dot 0 + B nabla_parallel Q_parallel/B quad <- div vb(B) = 0, quad hat(vb(b)) dot grad = nabla_parallel \
  &= B nabla_parallel Q_parallel/B
$

즉 $B nabla_parallel F/B$ 항은 벡터장의 자기장 방향 발산을 계산한 결과이다.

식을 더 정리하면 미러링 항도 얻게 된다.

$
  B nabla_parallel Q_parallel/B &= nabla_parallel Q_parallel - Q_parallel (nabla_parallel B) / B \
  &= nabla_parallel Q_parallel - Q_parallel nabla_parallel ln B
$

= Origin of $B^2 grad_parallel (F/B^2)$

