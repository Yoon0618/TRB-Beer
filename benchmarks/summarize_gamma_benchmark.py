"""Generate the Markdown report, flat CSV, and scientific figure from checkpoints."""
from pathlib import Path
import csv
import json
import math
import os

os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/gamma-benchmark-2026-11-12'
RUNS = {t: json.loads((OUT / f'threads-{t}.json').read_text(encoding='utf-8')) for t in [1, 4]}
assert all(run['complete'] for run in RUNS.values())
CASES = {t: {c['name']: c for c in run['cases']} for t, run in RUNS.items()}
METHODS = ['sparse_lu', 'inverse_csr', 'inverse_blocks']
LABELS = {'sparse_lu': 'Sparse LU', 'inverse_csr': 'Block inverse / CSR',
          'inverse_blocks': 'Block inverse / batched matmul', 'dense_inverse': 'Dense inverse',
          'dense_lu': 'Dense LU', 'solve_each_call': 'Solve each call'}


def median(value, scale=1):
    return value['median_s'] * scale


def formatted(value, scale=1e6):
    return f'{median(value, scale):.2f}'


def table(headers, rows):
    assert all('|' not in str(cell) for row in [headers, *rows] for cell in row)
    return '\n'.join(['| ' + ' | '.join(map(str, headers)) + ' |',
                      '| ' + ' | '.join(['---']*len(headers)) + ' |'] +
                     ['| ' + ' | '.join(map(str, row)) + ' |' for row in rows])


lines = []
def add(text=''):
    lines.append(text)


default = CASES[1]['default-p11']
ratio = median(default['apply']['1']['sparse_lu']) / median(default['apply']['1']['inverse_csr'])
add('# Baseline Gamma 직접 역행렬 / LU 벤치마크')
add('\n측정일: 2026-11-12 (Asia/Seoul). 기준: `baseline/beer-3moment`, '
    '`994a4f87c1b40ff516b4529058be6e4384dd367e`.')
add(f'\n**기본 설정에서 Gamma를 반복 적용할 때는 블록별 역행렬을 미리 만들어 CSR로 저장하는 방식이 '
    f'유리했다.** BLAS 1스레드, N={default["N"]:,}, p=11, 복소 벡터 1개에 대해 '
    f'LU {formatted(default["apply"]["1"]["sparse_lu"])} µs, '
    f'CSR 역행렬 {formatted(default["apply"]["1"]["inverse_csr"])} µs로 {ratio:.2f}배 차이였다. '
    '준비 비용까지 포함한 단발 계산은 LU가 유리하며, 전체 밀집 역행렬은 별개의 결과다.')
add('\n## 비교 대상과 범위')
add('\n`A = invGamma_1 = I + b/2`, `Gamma_1(x) = A⁻¹x`. '
    'baseline의 `solve_inverse`는 실제로 `np.linalg.solve(A, x)`이며 역행렬을 저장하지 않는다. '
    '실제로 선택된 기본 구현은 복소 CSC에 대한 `splu`를 한 번 계산하고 `factor.solve(x)`를 재사용한다.')
add('\n' + table(['이름', '준비', '적용'], [
    ['sparse_lu', 'baseline과 같은 complex128 CSC + scipy.sparse.linalg.splu', 'SuperLU.solve'],
    ['inverse_csr', '(n,m)별 p×p 블록 추출 + np.linalg.inv + CSR 조립', 'CSR @ x'],
    ['inverse_blocks', '블록 추출 + np.linalg.inv; dense 블록 배열 유지', 'batched np.matmul'],
    ['dense_inverse', '전체 A를 밀집화 + np.linalg.inv', 'dense @ x'],
    ['dense_lu', '전체 A를 밀집화 + scipy.linalg.lu_factor', 'lu_solve'],
    ['solve_each_call', '밀집 A만 저장', '매번 np.linalg.solve; 분해 재사용 없음'],
]))
add('\nA는 (n,m) 블록 사이 결합이 없고 각 블록 내부에서 p와 p±2만 연결된다. '
    '따라서 블록 역행렬 조립은 원래 A의 **정확한 전체 역행렬**이며 근사나 원소 절단을 사용하지 않는다. '
    'CSR 변환 시 정확히 0인 원소만 제거한다. 준비 시간에 dtype 변환, 블록 추출, 저장 형식 변환을 포함한다.')
meta = RUNS[1]['metadata']
add('\n## 환경과 측정 방법')
add(f'\n{meta["cpu"]}, 물리 {meta["physical_cores"]}코어 / 논리 {meta["logical_cores"]}코어, '
    f'Windows, Python {meta["python"].split()[0]}, NumPy {meta["numpy"]}, SciPy {meta["scipy"]}. '
    'NumPy·SciPy OpenBLAS의 실제 스레드 수를 DLL getter로 확인했다. 1·4스레드는 별도 프로세스로 순차 실행했다. '
    'BLAS 스레드 설정은 SuperLU와 CSR 곱셈이 같은 수의 스레드로 병렬화된다는 뜻이 아니다.')
add('\n각 항목은 워밍업 및 반복 횟수 보정 후 7라운드의 중앙값이다. 라운드마다 방법 순서를 무작위로 '
    '섞었고 측정 중 Python GC를 껐다. 적용 시간에는 결과 할당을 포함하고 연산자 생성·준비 비용은 제외한다. '
    '단일 우변은 연속 complex128 벡터, 다중 우변은 C-order complex128 행렬이다. '
    '각 라운드 원본과 25·75백분위는 JSON·CSV에 보존했다.')
add('\n전용 유휴 장비가 아닌 현재 PC에서 측정했으므로 부하·전력·열·스케줄링에 따른 편차가 있다. '
    '작은 시간 차이와 서로 다른 스레드 실행 사이 절대 시간 차이를 일반적인 병렬 성능 향상으로 해석하지 않는다. '
    '실제 프로그램의 complex128 경로만 측정했으며 다른 BLAS·CPU·dtype에 대한 보장은 아니다.')
lu_range = default['apply']['1']['sparse_lu']
inv_range = default['apply']['1']['inverse_csr']
add(f'\n기본 설정 1스레드 단일 우변의 25–75백분위는 LU '
    f'{lu_range["q25_s"]*1e6:.1f}–{lu_range["q75_s"]*1e6:.1f} µs, '
    f'CSR 역행렬 {inv_range["q25_s"]*1e6:.1f}–{inv_range["q75_s"]*1e6:.1f} µs다. '
    '그림의 오차 막대는 이 사분위 범위이며 신뢰구간은 아니다. '
    '서로 다른 사례의 절대 시간을 정밀한 크기별 확장 법칙으로 해석하는 것은 피한다.')
add('\n## 행렬 크기와 단일 우변 적용')
add('\n아래는 1스레드, 단위 µs. `range12/24`는 n=4부터 각각 12/24까지 4 간격, '
    '`default`는 n=4…48, m≤150이다. `small`은 n=4만 사용한다. '
    '`narrow-width`는 hermite_width를 5에서 0.5로 바꿨다. 나머지는 baseline default와 같다.')
rows = []
for c in RUNS[1]['cases']:
    a = c['apply']['1']
    rows.append([c['name'], c['N'], c['blocks'], c['p'],
                 *[formatted(a[m]) for m in METHODS],
                 f'{median(a["sparse_lu"])/median(a["inverse_csr"]):.2f}×'])
add('\n' + table(['상황', 'N', '블록 수', 'p', 'LU', '역행렬 CSR', '역행렬 batched', 'LU/CSR'], rows))
add('\n## 준비 비용과 재사용')
rows = []
for c in RUNS[1]['cases']:
    a, s = c['apply']['1'], c['setup']
    saving = median(a['sparse_lu'])-median(a['inverse_csr'])
    crossing = max(1, math.ceil((median(s['inverse_csr'])-median(s['sparse_lu']))/saving)) if saving > 0 else None
    rows.append([c['name'], *[formatted(s[m], 1e3) for m in METHODS], crossing or '없음'])
add('\n준비 시간 단위 ms. 손익분기 횟수는 `setup + K × apply`의 중앙값으로부터 얻은 **추정치**이며 '
    '측정 편차 때문에 정확한 경계로 해석하면 안 된다.\n\n' +
    table(['상황', 'LU 준비', 'CSR 역행렬 준비', 'batched 역행렬 준비', 'CSR 손익분기 추정 K'], rows))
rows = []
for threads in [1, 4]:
    for count, values in CASES[threads]['default-p11']['setup_plus_repeated'].items():
        rows.append([threads, count, *[formatted(values[m], 1e3) for m in METHODS]])
add('\n기본 설정에서 **준비 + K회 연속 적용을 통째로 실측**한 시간(ms):\n\n' +
    table(['BLAS 스레드', 'K', 'LU', '역행렬 CSR', '역행렬 batched'], rows))
add('\n연속 적용은 이전 출력을 다음 입력으로 쓰며 준비 작업부터 다시 시작한다. '
    'baseline은 RHS 한 번에 Gamma₁을 6회, RK2 스텝에 12회 적용한다. '
    '기본 N_steps=5000의 실제 루프는 4999스텝이므로 Gamma 적용은 총 59,988회다. '
    '이 재사용 횟수는 기본 설정의 준비 비용을 상쇄하기에 충분하다. '
    '전체 실행 시간에는 Poisson, 다른 희소 곱셈, 상태 기록 등이 들어가므로 Gamma 속도 비율을 전체 실행에 그대로 적용하지 않는다.')
add('\n## 다중 우변과 4스레드 확인')
rows = []
for threads in [1, 4]:
    for name in ['default-p11', 'default-p41']:
        for rhs in ['1', '8', '32']:
            a = CASES[threads][name]['apply'][rhs]
            rows.append([threads, name, rhs, *[formatted(a[m]) for m in METHODS]])
add('\n우변을 묶어 한 번 호출한 전체 시간, µs. 개별 우변당 시간이 아니다.\n\n' +
    table(['BLAS 스레드', '상황', '우변 수', 'LU', '역행렬 CSR', '역행렬 batched'], rows))
add('\n## 전체 밀집 역행렬과 매번 다시 풀기')
rows = []
for threads in [1, 4]:
    for c in RUNS[threads]['cases']:
        if c['dense_skipped']:
            continue
        a = c['apply']['1']
        rows.append([threads, c['N'], formatted(c['setup']['dense_inverse'], 1e3),
                     formatted(a['dense_inverse']), formatted(a['dense_lu']), formatted(a['solve_each_call']),
                     formatted(a['sparse_lu'])])
add('\n밀집 역행렬 준비는 ms, 적용은 µs. 작은 경우에는 밀집 역행렬 곱셈이 빠를 수 있으나 '
    'N=440에서는 구조를 활용한 CSR 방식보다 느리다.\n\n' +
    table(['스레드', 'N', '밀집 역행렬 준비 ms', '밀집 역행렬 적용', '밀집 LU 적용', '매번 solve', '희소 LU 적용'], rows))
add(f'\n밀집 비교는 메모리 사용을 제한하기 위해 N≤1100만 수행했다. 기본 N={default["N"]}의 '
    f'complex128 밀집 행렬 하나만 {default["N"]**2*16/2**20:.1f} MiB이며 입력·출력·분해 작업 공간은 별도다. '
    '기본 크기의 전역 밀집 역행렬 시간을 실측했다고 해석하면 안 된다.')
add('\n## 실제 baseline RK2 검증')
rows = []
for threads in [1, 4]:
    for r in RUNS[threads]['rk2']:
        t = r['step']
        rows.append([threads, r['N'], formatted(t['baseline_native'], 1e3), formatted(t['sparse_lu'], 1e3),
                     formatted(t['inverse_csr'], 1e3), formatted(t['inverse_blocks'], 1e3),
                     f'{median(t["sparse_lu"])/median(t["inverse_csr"]):.2f}×'])
add('\n원본 연산자를 모두 생성하고 `advance_micro_step`을 실행했다. **Poisson은 모든 경우 baseline LU로 고정**했다. '
    '`LU 공통 경로`와 inverse는 동일한 분기 함수를 사용하고 `원본 LU`는 원래 함수를 그대로 사용한다. '
    '시간은 준비 제외, 1스텝당 ms이며 시뮬레이션 전체 시간은 아니다.\n\n' +
    table(['스레드', 'N', '원본 LU', 'LU 공통 경로', 'CSR 역행렬', 'batched 역행렬', '공통 LU/CSR'], rows))
maxres = max(e['relative_residual'] for run in RUNS.values() for c in run['cases']
             for group in c['accuracy'].values() for e in group.values())
maxdiff = max(e['relative_difference_vs_lu'] for run in RUNS.values() for c in run['cases']
              for group in c['accuracy'].values() for e in group.values())
maxtraj = max(e for run in RUNS.values() for r in run['rk2'] for e in r['trajectory_relative_error'].values())
add(f'\n전체 측정의 최대 상대 잔차는 {maxres:.3e}, LU 대비 해의 최대 상대 차이는 {maxdiff:.3e}였다. '
    f'두 실제 RK2 사례에서 100스텝 후 상태의 최대 상대 차이는 {maxtraj:.3e}였다. '
    '작은 행렬은 전체, 큰 행렬은 첫·중간·마지막 블록을 원본 `build_p_operators`와 비교했고 '
    '원소별 최대 차이는 모두 0이었다. 별도로 재구성한 Gamma 생성에서는 원본의 index/profile/width 계산을 그대로 사용했다. '
    '시간 전진의 정확도 검증은 이 100스텝 사례에 한정하며, 기본 크기 전체 장시간 시뮬레이션을 실행한 것은 아니다.')
add('\n## 저장 공간')
rows = [[m, f'{default["stored_bytes"][m]/1024:.2f}'] for m in METHODS]
add('\n기본 설정에서 계산 후 저장된 배열 크기(KiB):\n\n' + table(['방법', '배열 크기'], rows))
add('\nLU는 노출된 L/U 배열과 순열만 합산했으며 SuperLU 내부 객체·작업 공간·최대 RSS를 포함하지 않는다. '
    '역행렬도 Python 객체 오버헤드는 제외한다. CSR 역행렬은 대각 블록과 짝수·홀수 분리를 유지하므로 '
    '전체 N×N 밀집 저장이 필요하지 않다.')
add('\n## 재현 및 산출물')
add('\n```powershell\npython benchmarks/gamma_inverse_lu.py --thread-counts 1 4\n'
    'python benchmarks/summarize_gamma_benchmark.py\n```')
add('\n각 스레드 실행의 제한 시간은 1800초이며 사례마다 JSON 체크포인트를 갱신한다. '
    '현재 작업 트리의 수정은 사용하지 않았고 baseline 소스는 결과 폴더에 별도로 보관했다. '
    '실제 solver 소스는 변경하지 않았다.')
add('\n- [벤치마크 코드](../benchmarks/gamma_inverse_lu.py)\n'
    '- [1스레드 원자료](../results/gamma-benchmark-2026-11-12/threads-1.json)\n'
    '- [4스레드 원자료](../results/gamma-benchmark-2026-11-12/threads-4.json)\n'
    '- [평탄화된 측정표 CSV](../results/gamma-benchmark-2026-11-12/timings.csv)\n'
    '- [요약 그림 PNG](../results/gamma-benchmark-2026-11-12/summary.png)')
add('\n![Gamma benchmark](../results/gamma-benchmark-2026-11-12/summary.png)')
report = ROOT / 'docs/gamma-inverse-lu-benchmark-2026-11-12.md'
report.write_text('\n'.join(lines)+'\n', encoding='utf-8')

with (OUT/'timings.csv').open('w', newline='', encoding='utf-8') as file:
    writer = csv.writer(file)
    writer.writerow(['threads', 'case', 'N', 'p', 'stage', 'count', 'method', 'median_s', 'q25_s', 'q75_s'])
    for threads, run in RUNS.items():
        for c in run['cases']:
            stages = [('setup', 1, c['setup']), ('gamma_six_call_chain', 6, c['gamma_six_call_chain'])]
            stages += [('apply', k, v) for k, v in c['apply'].items()]
            stages += [('setup_plus_repeated', k, v) for k, v in c['setup_plus_repeated'].items()]
            for stage, count, group in stages:
                for method, value in group.items():
                    writer.writerow([threads, c['name'], c['N'], c['p'], stage, count, method,
                                     value['median_s'], value['q25_s'], value['q75_s']])

plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
colors = ['#155f87', '#bc562f', '#2e8768']
series = [CASES[1][n] for n in ['small-p11', 'range12-p11', 'range24-p11', 'default-p11']]
def errorbars(ax, xs, measurements, color):
    ys = np.asarray([v['median_s']*1e6 for v in measurements])
    low = np.asarray([v['q25_s']*1e6 for v in measurements])
    high = np.asarray([v['q75_s']*1e6 for v in measurements])
    ax.errorbar(xs, ys, yerr=[ys-low, high-ys], fmt='none', capsize=3, color=color, alpha=.65)

for method, color in zip(METHODS, colors):
    axes[0, 0].plot([c['N'] for c in series], [median(c['apply']['1'][method], 1e6) for c in series],
                    'o-', label=LABELS[method], color=color)
    errorbars(axes[0, 0], [c['N'] for c in series], [c['apply']['1'][method] for c in series], color)
axes[0, 0].set(xscale='log', yscale='log', xlabel='N, with p = 11', ylabel='Application time (us)', title='Single complex vector')
axes[0, 0].legend(fontsize=8)
series = [CASES[1][n] for n in ['default-p3', 'default-p11', 'default-p21', 'default-p41']]
for method, color in zip(METHODS, colors):
    axes[0, 1].plot([c['p'] for c in series], [median(c['apply']['1'][method], 1e6) for c in series], 'o-', color=color)
    errorbars(axes[0, 1], [c['p'] for c in series], [c['apply']['1'][method] for c in series], color)
axes[0, 1].set(yscale='log', xlabel='p (518 blocks, N = 518p)', ylabel='Application time (us)', title='Increasing block size')
for method, color in zip(METHODS, colors):
    axes[1, 0].plot([1, 8, 32], [median(default['apply'][str(k)][method], 1e6) for k in [1, 8, 32]], 'o-', color=color)
    errorbars(axes[1, 0], [1, 8, 32], [default['apply'][str(k)][method] for k in [1, 8, 32]], color)
axes[1, 0].set(xscale='log', yscale='log', xlabel='Right-hand sides per call', ylabel='Total application time (us)', title='Default N = 5698, p = 11')
for method, color in zip(METHODS, colors):
    k = np.geomspace(1, 60000, 200)
    total = median(default['setup'][method])+k*median(default['apply']['1'][method])
    axes[1, 1].plot(k, total*1e3, color=color)
    measured = default['setup_plus_repeated']
    axes[1, 1].scatter([int(n) for n in measured], [median(v[method], 1e3) for v in measured.values()], color=color, s=25)
axes[1, 1].set(xscale='log', yscale='log', xlabel='Gamma applications K', ylabel='Setup + applications (ms)', title='Lines: estimates; dots: measured totals')
for ax in axes.flat:
    ax.grid(alpha=.18)
fig.suptitle('Baseline 994a4f8 | Ryzen 7 5825U | complex128 | BLAS 1 thread', fontsize=14)
fig.savefig(OUT/'summary.png', dpi=180)
fig.savefig(OUT/'summary.svg')
print(report)
print(f'max residual={maxres:.3e}; max solution difference={maxdiff:.3e}; max trajectory difference={maxtraj:.3e}')
