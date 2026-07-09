#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.8": *
#import "@preview/mannot:0.3.1": markrect, markul, markhl
#import "@preview/quill:0.7.3": *
#import "@preview/equate:0.3.3": equate

#let setup(doc) = [
  // 수식 줄바꿈 패키지 적용
  #show: equate.with(breakable: true)

  // 수식 번호
  #set math.equation(numbering: "(1)")

  // label 없는 block equation은 번호 제거
  #show math.equation: it => {
    if it.block and not it.has("label") and it.numbering != none [
      #counter(math.equation).update(v => v - 1)
      #math.equation(it.body, block: true, numbering: none)
    ] else {
      it
    }
  }

  // equation reference를 eq. 형식으로
  #show ref: it => {
    if it.element != none and it.element.func() == math.equation {
      link(it.target)[eq.~#it.element.numbering]
    } else {
      it
    }
  }

  // heading numbering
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

  // 반드시 마지막에 본문을 넣어야 함
  #doc
]