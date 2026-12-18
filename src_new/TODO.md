# 나중에 검토할 설정 작업

- [ ] 다음에 설정 섹션을 추가할 때 YAML 로더 중복 줄이기

현재 [config.yaml](config.yaml)과 [load_config()](config.py#L70)는 그대로 유지한다.
설정이 늘어나면 기존 dataclass를 유지하면서 Pydantic의
`TypeAdapter(Config).validate_python(raw, extra="forbid")`로 각 섹션의 수동 생성을 대체할지 검토한다.

- YAML의 `profiles`와 Python의 `profile`을 통일하거나 기존 YAML 키를 별칭으로 지원한다.
- 기존 설정을 읽은 결과와 `grid.dr`, `physics.epsilon`이 동일한지 확인한다.
- 알 수 없는 키와 잘못된 자료형, 지수 표기 값이 의도대로 처리되는지 검사한다.
