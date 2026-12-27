import json
import numpy as np

from pathlib import Path
from dataclasses import asdict
from datetime import datetime

from .solver import EigenResult, TimeResult

FORMAT_VERSION = 1

# ============================================================
# Run directory
# ============================================================

def start_run(config, path=None, *, note="") -> Path:
    """
    새로운 계산 결과 디렉터리를 생성하고
    계산에 사용한 설정을 기록한다.

    사용 예시
    folder = start_run("results/scan-001", config, note="scan of n=1..10")
    를 쓰면,

    results/
    └── scan-001/
        └── run.json
    이 생성된다.

    """

    # path가 None이면 자동으로 timestamp 기반 폴더를 생성하고,
    # path가 주어지면 해당 경로를 사용한다.
    if path is None:
        timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")

        method = config.solver.method

        root = Path(__file__).resolve().parents[1]
        """
        TRB-Beer/                ← parents[1]
        ├── results/
        ├── run_new.py
        └── src_new/             ← parents[0]
            └── result_io.py     ← __file__
        """

        folder = root / "results" / f"{timestamp}-{method}"

    else:
        folder = Path(path)

    folder.mkdir(
        parents=True,
        exist_ok=False, # 이미 존재하면 섞임 방지를 위해 에러 발생
    )

    metadata = {
        "config": asdict(config),
        "note": note,
    }

    with (folder / "run.json").open(
        "w", encoding="utf-8"
    ) as f:
        json.dump(
            metadata,
            f,
            ensure_ascii=False,
            indent=2,
        )

    return folder


# ============================================================
# Auxiliary fields
# ============================================================

def potential(model, state):
    """
    주어진 상태에서 전위의 기저 계수를 계산한다.

    Input
        state.shape = (N_fields, N_basis)
    
    Output
        phi.shape = (N_basis,)
    """

    _, _, phi = model.sub_fields(state)

    return phi


def collect_phi(model, states):
    """
    여러 상태의 전위 계수를 계산한다.

    k: 보존한 고유모드의 개수
    j: 고유모드 인덱스 (0, ..., k-1)

    Input
        states.shape = (N_fields, N_basis, k)

    Output
        phi_mp.shape = (N_basis, k)
    """

    columns = []

    for j in range(states.shape[-1]):
        state = states[..., j]
        phi = potential(model, state)
        columns.append(phi)

    return np.column_stack(columns)


# ============================================================
# Save
# ============================================================

def result_arrays(result, model):
    """
    솔버의 계산 결과를 저장용 딕셔너리로 변환한다.

    EigenResult
        고유값, 고유벡터, 각 고유모드의 전위 계수

    TimeResult
        최종 상태, 시간, 상태의 노름, 최종 전위 계수
    """

    if isinstance(result, EigenResult):

        return {
            "kind": "eigenvalue",

            "eigenvalues": result.eigenvalues,
            "states": result.states,

            "phi_mp": collect_phi(
                model, result.states
            ),
        }

    elif isinstance(result, TimeResult):

        return {
            "kind": "time",

            "final_state": result.final_state,
            "times": result.times,
            "norms": result.norms,

            "phi_final": potential(
                model, result.final_state
            ),
        }

    else:
        raise TypeError(
            f"Unknown result type: {type(result)}"
        )
    
def save_result(
    folder,
    n,
    result,
    model,
    ctx,
) -> Path:
    """
    한 토로이달 모드 n의 고유값 계산 결과를 저장한다.
    """

    grid = ctx.grid
    basis = ctx.basis
    cfg = ctx.config

    arrays = result_arrays(result, model)
    # 전위 계수

    # 저장 경로
    path = Path(folder) / f"n{n:04d}.npz"

    if path.exists(): # 이미 존재하면 덮어쓰지 않고 에러 발생
        raise FileExistsError(path)

    temp = path.with_suffix(".part") # 저장 중간 파일


    with temp.open("xb") as f:

        np.savez_compressed(
            f,

            version=FORMAT_VERSION,

            n=n,
            fields=model.fields,

            ms=[mode.m for mode in basis.modes],
            centers=[mode.r for mode in basis.modes],
            widths=basis.widths,

            blocks=[
                (s.start, s.stop)
                for s in basis.blocks
            ],

            W=basis.W,

            r=grid.rs,
            rdrs=grid.rdrs,
            theta=grid.thetas - np.pi,

            **arrays, # 고윳값 결과면 고윳값의 것들을, 
                      # 시간 적분 결과면 시간 적분의 것들을 저장
        )

    temp.rename(path)

    return path

# ============================================================
# Load
# ============================================================

def load_result(path, keys=None):
    """
    저장된 계산 결과를 딕셔너리로 반환한다.

    keys가 None이면 모든 배열을 읽는다.

    사용 예시
    result = load_result("results/scan-001/n0001.npz")
    eigenvalues = result["eigenvalues"]

    """

    with np.load(path, allow_pickle=False) as data:

        # 저장 형식 버전 체크
        if int(data["version"]) != FORMAT_VERSION: # data는 기본적으로 array로 읽히므로 int로 변환
            raise ValueError(
                f"Unsupported result format: {path}"
            )

        if keys is None:
            keys = data.files

        result = {
            key: data[key]
            for key in keys
        }
    
    # 저장용 정수 배열을 원래 slice 구조로 복원
    if "blocks" in result:
        result["blocks"] = tuple(
            slice(int(start), int(stop))
            for start, stop in result["blocks"]
        )

    return result


def load_metadata(path):
    """
    저장된 계산 결과의 메타데이터를 읽는다.
    """

    with Path(path).open("r", encoding="utf-8") as f:
        metadata = json.load(f)

    return metadata