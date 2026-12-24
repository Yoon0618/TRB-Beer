"""대조 실험. 동일한 W, W', q와 구적 가중치를 원 TRB와 Python에 공급한다.

실행 예: python -B benchmarks/check_trb_overlap.py --n 5 15 24
로컬에 복원한 ainit.f 432~489행만 빌드한다. TRB의 모드 선택, 평형 생성,
단위계 전체, 물리 방정식이나 시간 진화까지 검증하지는 않는다.
"""

import argparse
from dataclasses import replace
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src_new import operators as ops
from src_new.basis import build_basis
from src_new.config import load_config
from src_new.grid import build_grid
from src_new.modes import build_modes
from src_new.profiles import build_profiles


SOURCE_SHA = "4f8d58dd9f7bd635d8f644f8d0d3944b2e2fe802c77a2f8ea1e36e443c26e4f3"
DRIVER = """
      program compare_overlap
      implicit none
      integer kmaxbm,nwaverad,jmaxp1,ikparcor
      integer k,j,jx,iwaveradp,iwaverad,ktestoverlap
      integer, allocatable :: mf(:),nfb(:),jss(:),kw(:,:),kpw(:,:),kmw(:,:)
      real(8) an,amm1,auxp,auxpp,auxm,auxmm,ghat,rmajor
      real(8), allocatable :: ar(:),fac(:),drm(:),q(:),wave(:,:),dwavedr(:,:)
      real(8), allocatable :: overlappw(:,:),overlapmw(:,:),akpar(:,:),akpar2(:,:)
      open(10,file='input.bin',access='stream',form='unformatted',status='old')
      read(10) kmaxbm,nwaverad,jmaxp1,rmajor
      allocate(mf(kmaxbm),nfb(kmaxbm),jss(kmaxbm),kw(kmaxbm,nwaverad))
      allocate(kpw(kmaxbm,nwaverad),kmw(kmaxbm,nwaverad))
      allocate(ar(jmaxp1),fac(jmaxp1),drm(jmaxp1),q(jmaxp1))
      allocate(wave(jmaxp1,0:kmaxbm),dwavedr(jmaxp1,0:kmaxbm))
      allocate(overlappw(kmaxbm,nwaverad),overlapmw(kmaxbm,nwaverad))
      allocate(akpar(kmaxbm,nwaverad),akpar2(kmaxbm,nwaverad))
      wave(:,0)=0
      dwavedr(:,0)=0
      read(10) mf,nfb,jss,kw,kpw,kmw,ar,drm,q,wave(:,1:),dwavedr(:,1:)
      close(10)
      fac=1.d0
      ghat=1.d0
      ikparcor=1
{loops}
      open(11,file='overlap.bin',access='stream',form='unformatted',status='replace')
      write(11) akpar,overlappw,overlapmw
      close(11)
      end program
"""


def compile_loops(source, folder):
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA:
        raise ValueError("ainit.f 판본이 달라 추출할 소스 범위를 재확인해야 합니다.")
    loops = "\n".join(raw.decode("ascii").splitlines()[431:489])
    (folder / "driver.f").write_text(DRIVER.format(loops=loops), encoding="ascii")
    exe = folder / "overlap.exe"
    subprocess.run(["gfortran", "-ffixed-line-length-none", "-fcheck=all",
                    "driver.f", "-o", str(exe)], cwd=folder, check=True)
    return exe


def check(exe, cfg, n):
    grid = build_grid(cfg)
    pf = build_profiles(cfg, grid)
    modes = build_modes(cfg, pf)[n]
    b = build_basis(cfg, grid, modes)
    ctx = ops.OperatorContext(cfg, grid, pf, b)
    p = cfg.basis.N_p
    size = b.N_basis
    if len(modes) < 3:
        raise ValueError("비교하려면 적어도 3개의 인접 m이 필요합니다.")
    m = np.repeat([mode.m for mode in modes], p)
    j = np.repeat([np.argmin(abs(grid.rs - mode.r)) for mode in modes], p)
    table = {mode.m: np.arange(s.start + 1, s.stop + 1)
             for mode, s in zip(modes, b.blocks, strict=True)}
    # Fortran의 0번 열은 존재하지 않는 이웃에 대응한다.
    empty = np.zeros(p, dtype=int)
    maps = [np.array([table.get(mm + dm, empty) for mm in m]) for dm in (0, 1, -1)]
    with (exe.parent / "input.bin").open("wb") as stream:
        np.array([size, p, len(grid.rs)], dtype=np.int32).tofile(stream)
        np.array([cfg.physics.R_over_a], dtype=np.float64).tofile(stream)
        for a in (m, np.full(size, n), j+1, *maps):
            np.asarray(a, dtype=np.int32).T.tofile(stream)
        # Python의 drs에 이미 사다리꼴 가중치가 포함되어 있다.
        for a in (grid.rs, grid.drs, pf.q, b.W, b.dWdr):
            np.asarray(a, dtype=np.float64).tofile(stream)
    subprocess.run([str(exe)], cwd=exe.parent, check=True)
    values = np.fromfile(exe.parent / "overlap.bin").reshape(3, p, size)
    # TRB의 ar(j)/m을 제거하고 D = i Od/T에 맞춰 rho* epsilon/2를 곱한다.
    scale = .5 * cfg.physics.rho_star * cfg.physics.epsilon * m / grid.rs[j]
    K = ops.build_K(ctx).toarray()
    D = (1j * ops.build_Od(ctx, weight=1/pf.Ti_eq)).toarray()
    ref_k = np.zeros_like(K)
    ref_d = np.zeros_like(D)
    for ix, indices in enumerate(maps):
        rows, col = np.nonzero(indices)
        target = ref_d if ix else ref_k
        factor = scale[rows] if ix else 1.
        target[rows, indices[rows, col] - 1] = factor * values[ix, col, rows]
    edge = (maps[1][:, 0] == 0) | (maps[2][:, 0] == 0)
    if not edge.any() or edge.all():
        raise ValueError("내부와 경계 행을 모두 포함한 모드 구성이 필요합니다.")
    np.testing.assert_allclose(ref_k, K, rtol=2e-12, atol=2e-13)
    np.testing.assert_allclose(ref_d[~edge], D[~edge], rtol=2e-12, atol=2e-13)
    np.testing.assert_array_equal(ref_d[edge], 0.)
    norm = np.linalg.norm
    print(f"n={n} m={m.min()}..{m.max()} p={p} Nr={len(grid.rs)} "
          f"K_rel={norm(K-ref_k)/norm(K):.3g} "
          f"D_interior_rel={norm((D-ref_d)[~edge])/norm(D[~edge]):.3g} "
          f"D_all_rel={norm(D-ref_d)/norm(D):.3g} "
          f"TRB_asym={norm(ref_d-ref_d.T.conj())/norm(ref_d):.3g} "
          f"Python_asym={norm(D-D.T.conj())/norm(D):.3g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("C:/fusion/TRB/All_Files_code/ainit.f"))
    parser.add_argument("--n", type=int, nargs="+", default=[5, 15, 24])
    parser.add_argument("--p", type=int, default=11)
    parser.add_argument("--nr", type=int, default=256)
    args = parser.parse_args()
    if not shutil.which("gfortran"):
        parser.error("gfortran과 런타임 DLL이 있는 디렉터리를 PATH에 추가하세요.")
    cfg = load_config()
    with TemporaryDirectory(prefix="trb-overlap-") as tmp:
        exe = compile_loops(args.source, Path(tmp))
        for n in args.n:
            case = replace(cfg, mode=replace(cfg.mode, n_min=n, n_max=n, m_max=150),
                           basis=replace(cfg.basis, N_p=args.p), grid=replace(cfg.grid, N_r=args.nr))
            check(exe, case, n)


if __name__ == "__main__":
    main()
