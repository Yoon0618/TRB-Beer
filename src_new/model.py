from dataclasses import dataclass
from collections.abc import Callable
from numpy.typing import NDArray

@dataclass(frozen=True)
class Model():
    """
    F.shape = (N_fields, N_basis)

    fields: 
        모델이 직접 시간진화시키는 상태 변수들의 이름

    rhs(state) -> state:
        시간 미분 dF/dt = rhs(F) 를 계산한다.
    
    sub_fields(state) -> [field1, field2, ...]:
        상태에서 보조장을 추출한다.
    """
    name: str
    fields: tuple[str, ...]
    rhs: Callable[[NDArray], NDArray]
    sub_fields: Callable[[NDArray], tuple[NDArray, ...]] # 고유 모드 시각화에 보조장인 Phi를 사용하므로, 나중에 꺼내 쓸 수 있게 노출하기 

    @property
    def N_fields(self) -> int:
        return len(self.fields)