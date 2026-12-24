"""Benchmark Gamma application against an immutable baseline Git snapshot.

Run: python benchmarks/gamma_inverse_lu.py --thread-counts 1 4
No project source is changed. Results/checkpoints go under results/.
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import random
import subprocess
import sys
import time
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--baseline', default='994a4f87c1b40ff516b4529058be6e4384dd367e')
parser.add_argument('--output', type=Path, default=ROOT / 'results/gamma-benchmark-2026-11-12')
parser.add_argument('--threads', type=int, default=1)
parser.add_argument('--thread-counts', type=int, nargs='+')
parser.add_argument('--rounds', type=int, default=7)
parser.add_argument('--target-seconds', type=float, default=0.018)
parser.add_argument('--dense-limit', type=int, default=1100)
parser.add_argument('--smoke', action='store_true')
args = parser.parse_args()
args.output = args.output.resolve()
args.output.mkdir(parents=True, exist_ok=True)

if args.thread_counts:
    for threads in args.thread_counts:
        command = [sys.executable, str(Path(__file__).resolve()), '--threads', str(threads),
                   '--output', str(args.output), '--baseline', args.baseline,
                   '--rounds', str(args.rounds), '--target-seconds', str(args.target_seconds),
                   '--dense-limit', str(args.dense_limit)]
        if args.smoke:
            command.append('--smoke')
        subprocess.run(command, cwd=ROOT, check=True, timeout=1800)
    sys.exit(0)

# Set before importing either NumPy or SciPy; each thread count has its own process.
for key in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS']:
    os.environ[key] = str(args.threads)
os.environ['PYTHONHASHSEED'] = '0'

import numpy as np
import scipy
from scipy import sparse
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import splu
import yaml
import psutil


def snapshot():
    sha = subprocess.check_output(['git', 'rev-parse', args.baseline], cwd=ROOT, text=True).strip()
    folder = args.output / ('baseline-' + sha[:12])
    paths = subprocess.check_output(['git', 'ls-tree', '-r', '--name-only', sha, 'src',
                                     'configs/default.yaml'], cwd=ROOT, text=True).splitlines()
    hashes = {}
    for relative in paths:
        data = subprocess.check_output(['git', 'show', f'{sha}:{relative}'], cwd=ROOT)
        destination = folder / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        if not destination.exists() or destination.read_bytes() != data:
            destination.write_bytes(data)
        hashes[relative] = hashlib.sha256(data).hexdigest()
    sys.path.insert(0, str(folder))
    return sha, folder, hashes


SHA, SNAPSHOT, HASHES = snapshot()
from src.parameters import Parameters
from src.profiles import build_profiles
from src.indices import build_indices
from src.basis import build_basis
from src.operators import build_p_operators, build_operators
from src import solvers

CONFIG = yaml.safe_load((SNAPSHOT / 'configs/default.yaml').read_text(encoding='utf-8'))
DEFAULTS = {key: value for section in CONFIG.values() for key, value in section.items()}
# Match baseline src/io.py:load_yaml numeric conversions.
for key in ['dt', 'T', 'F0', 'w_mn']:
    if key in DEFAULTS:
        DEFAULTS[key] = float(DEFAULTS[key])
ORDER_RNG = random.Random(10291)


def parameters(overrides):
    return Parameters(**(DEFAULTS | overrides))


def gamma_matrix(param, profiles, indices):
    """Exact baseline L,b,A formulas, assembled without unrelated dense operators.

    This intentionally retains the baseline's upper off-diagonal coefficient.
    Do not replace this with a symmetry/SPD assumption.
    """
    p = param.p
    blocks = np.zeros((len(indices.nm_block_slices), p, p))
    for k, ((n, m), info) in enumerate(indices.surface_info.items()):
        coefficient = param.rho_star**2 / info.width**2
        L = np.zeros((p, p))
        for p1 in range(p):
            L[p1, p1] = -coefficient * (m**2 * info.width**2 / info.rho**2 + p1 + 0.5)
            if p1 >= 2:
                L[p1, p1-2] = coefficient * np.sqrt(p1*(p1-1))/2
            if p1+2 < p:
                L[p1, p1+2] = coefficient * np.sqrt((p1+1)*(p1+2))/2
        b = -profiles.T_np(info.rho) * L
        blocks[k] = np.eye(p) + b/2
    A = sparse.bsr_matrix((blocks, np.arange(len(blocks)), np.arange(len(blocks)+1)),
                          shape=(indices.N_k, indices.N_k)).tocsr()
    A.eliminate_zeros()
    return A, blocks


def extracted_blocks(A, p):
    # Charge extracting dense blocks from the common real CSR input to inverse setup.
    rows = np.arange(A.shape[0])[:, None]
    columns = (np.arange(A.shape[0]) // p * p)[:, None] + np.arange(p)[None, :]
    values = A[rows, columns]
    if sparse.issparse(values):
        values = values.toarray()
    return np.asarray(values).reshape(-1, p, p).astype(np.complex128)


def inverse_blocks(A, p):
    return np.linalg.inv(extracted_blocks(A, p))


def inverse_csr(A, p):
    blocks = inverse_blocks(A, p)
    B = len(blocks)
    result = sparse.bsr_matrix((blocks, np.arange(B), np.arange(B+1)), shape=A.shape).tocsr()
    result.eliminate_zeros()
    return result


def apply_blocks(blocks, x):
    if x.ndim == 1:
        return (blocks @ x.reshape(len(blocks), blocks.shape[1], 1)).reshape(x.shape)
    return (blocks @ x.reshape(len(blocks), blocks.shape[1], x.shape[1])).reshape(x.shape)


def methods_for(A, p):
    methods = {
        'sparse_lu': (lambda: splu(A.astype(np.complex128).tocsc()), lambda f, x: f.solve(x)),
        'inverse_csr': (lambda: inverse_csr(A, p), lambda f, x: f @ x),
        'inverse_blocks': (lambda: inverse_blocks(A, p), apply_blocks),
    }
    if A.shape[0] <= args.dense_limit:
        methods |= {
            'dense_inverse': (lambda: np.linalg.inv(A.toarray().astype(np.complex128)), lambda f, x: f @ x),
            'dense_lu': (lambda: lu_factor(A.toarray().astype(np.complex128), check_finite=False),
                         lambda f, x: lu_solve(f, x, check_finite=False)),
            # Baseline solve_inverse actually calls np.linalg.solve on every application.
            'solve_each_call': (lambda: A.toarray().astype(np.complex128), lambda f, x: np.linalg.solve(f, x)),
        }
    return methods


def measure(functions, target=None):
    """Warm up, calibrate, randomize order each round, retain all batch samples."""
    target = args.target_seconds if target is None else target
    counts = {}
    for name, function in functions.items():
        function()
        begin = time.perf_counter_ns()
        for _ in range(3):
            function()
        duration = max((time.perf_counter_ns()-begin)/3e9, 1e-9)
        counts[name] = min(5000, max(1, math.ceil(target/duration)))
    samples = {name: [] for name in functions}
    enabled = gc.isenabled()
    gc.disable()
    try:
        for _ in range(args.rounds):
            names = list(functions)
            ORDER_RNG.shuffle(names)
            for name in names:
                function = functions[name]
                begin = time.perf_counter_ns()
                for _ in range(counts[name]):
                    function()
                samples[name].append((time.perf_counter_ns()-begin)/1e9/counts[name])
    finally:
        if enabled:
            gc.enable()
    return {name: {'median_s': float(np.median(v)), 'q25_s': float(np.quantile(v, .25)),
                   'q75_s': float(np.quantile(v, .75)), 'samples_s': v,
                   'calls_per_sample': counts[name]} for name, v in samples.items()}


def stored_bytes(value):
    if sparse.issparse(value):
        return sum(getattr(value, k).nbytes for k in ['data', 'indices', 'indptr'])
    if isinstance(value, np.ndarray):
        return value.nbytes
    if isinstance(value, tuple):
        return sum(stored_bytes(v) for v in value)
    # SuperLU object has additional internal allocations; report visible factors only.
    return stored_bytes(value.L) + stored_bytes(value.U) + value.perm_r.nbytes + value.perm_c.nbytes


def normrel(a, b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b), np.finfo(float).tiny))


def gamma_chain(apply, x):
    # Same number/dependency depths as a baseline RHS: Gamma(n), Gamma^2(T), Gamma^3(phi).
    # Input vectors are controlled test inputs; this is not the full physical RHS.
    n, T, phi = x[:, 0], x[:, 1], x[:, 2]
    gn = apply(n)
    gt = apply(T)
    g2t = apply(gt) - gt
    p1 = apply(phi)
    p2 = apply(p1)
    p3 = apply(p2)
    return gn, g2t, p1, p2, p3


def validate_extraction(param, profiles, indices, A):
    # Original baseline builder, all blocks for small cases. Larger cases check
    # first/middle/last blocks independently, with original surface data and basis.
    from dataclasses import replace
    if indices.N_k <= 100:
        basis = build_basis(param, profiles, indices)
        reference = build_p_operators(param, profiles, indices, basis)['invGamma_1']
        error = float(np.max(np.abs(reference-A.toarray())))
        assert error == 0, error
        return {'max_abs_error': error, 'blocks_checked': len(indices.surface_info), 'all_blocks': True}
    keys = list(indices.surface_info)
    error = 0.0
    for key in [keys[0], keys[len(keys)//2], keys[-1]]:
        original = indices.nm_block_slices[key]
        mini = replace(indices, mode_table=indices.mode_table[original], N_k=param.p,
                       surface_info={key: indices.surface_info[key]},
                       nm_block_slices={key: slice(0, param.p)},
                       n_block_slices={key[0]: slice(0, param.p)})
        basis = build_basis(param, profiles, mini)
        reference = build_p_operators(param, profiles, mini, basis)['invGamma_1']
        error = max(error, float(np.max(np.abs(reference-A[original, original].toarray()))))
    assert error == 0, error
    return {'max_abs_error': error, 'blocks_checked': 3, 'all_blocks': False}


def run_case(name, overrides):
    param = parameters(overrides)
    profiles = build_profiles(param)
    indices = build_indices(param, profiles)
    A, blocks = gamma_matrix(param, profiles, indices)
    print(f'[{args.threads} threads] {name}: N={indices.N_k}, blocks={len(blocks)}, p={param.p}', flush=True)
    validation = validate_extraction(param, profiles, indices, A)
    methods = methods_for(A, param.p)
    setup = measure({name: pair[0] for name, pair in methods.items()}, target=.01)
    factors = {name: pair[0]() for name, pair in methods.items()}
    apply = {name: (lambda x, name=name: methods[name][1](factors[name], x)) for name in methods}
    rng = np.random.default_rng(271828)
    applications, accuracy = {}, {}
    for nrhs in [1, 8, 32]:
        shape = (indices.N_k,) if nrhs == 1 else (indices.N_k, nrhs)
        x = rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
        reference = apply['sparse_lu'](x)
        accuracy[str(nrhs)] = {}
        for key, function in apply.items():
            result = function(x)
            accuracy[str(nrhs)][key] = {'relative_difference_vs_lu': normrel(result, reference),
                                       'relative_residual': normrel(A @ result, x)}
            assert accuracy[str(nrhs)][key]['relative_residual'] < 1e-10
        applications[str(nrhs)] = measure({key: (lambda fn=fn: fn(x)) for key, fn in apply.items()})
    x = rng.standard_normal((indices.N_k, 3)) + 1j*rng.standard_normal((indices.N_k, 3))
    chains = measure({key: (lambda fn=fn: gamma_chain(fn, x)) for key, fn in apply.items()})
    # Empirical setup-inclusive repetition counts; 12 Gamma applications per baseline RK2 step.
    repeated = {}
    for count in [1, 12, 120]:
        def trial(key):
            factor = methods[key][0]()
            function = methods[key][1]
            y = x[:, 0]
            for _ in range(count):
                y = function(factor, y)
            return y
        # Re-factor-every-call is represented by the application timings above;
        # avoid multiplying its deliberately cubic work by long repetition counts.
        selected = [k for k in methods if k != 'solve_each_call']
        repeated[str(count)] = measure({key: (lambda key=key: trial(key)) for key in selected}, target=.01)
    eigcond = np.linalg.cond(blocks)
    inverse = factors['inverse_csr']
    result = {'name': name, 'overrides': overrides, 'N': indices.N_k, 'p': param.p,
              'blocks': len(blocks), 'nnz_A': A.nnz, 'nnz_inverse': inverse.nnz,
              'condition_2_max_block': float(eigcond.max()),
              'matrix_sha256': hashlib.sha256(A.data.tobytes()+A.indices.tobytes()+A.indptr.tobytes()).hexdigest(),
              'baseline_validation': validation, 'setup': setup, 'apply': applications,
              'gamma_six_call_chain': chains, 'setup_plus_repeated': repeated,
              'accuracy': accuracy, 'stored_bytes': {name: stored_bytes(f) for name, f in factors.items()},
              'dense_skipped': indices.N_k > args.dense_limit}
    print('  vector us: ' + ', '.join(f'{key}={val["median_s"]*1e6:.2f}' for key, val in applications['1'].items()), flush=True)
    return result


def run_rk2(name, overrides):
    param = parameters(overrides)
    profiles = build_profiles(param)
    indices = build_indices(param, profiles)
    print(f'[{args.threads} threads] RK2 {name}, N={indices.N_k}: build full baseline operators', flush=True)
    begin = time.perf_counter()
    basis = build_basis(param, profiles, indices)
    ops = build_operators(param, profiles, indices, basis)
    build_seconds = time.perf_counter()-begin
    methods = methods_for(ops.invGamma_1, param.p)
    methods.pop('solve_each_call', None)
    poisson_factor = splu(ops.Poisson_matrix.astype(np.complex128).tocsc())
    factors = {key: {'Gamma_1': pair[0](), 'Poisson': poisson_factor} for key, pair in methods.items()}
    rng = np.random.default_rng(314159)
    state = (rng.standard_normal(3*indices.N_k) + 1j*rng.standard_normal(3*indices.N_k))*param.F0
    original_apply = solvers.apply_Gamma_1

    def step(key, state):
        # Keep the Poisson solve unchanged to isolate the Gamma choice.
        if key == 'baseline_native':
            solvers.apply_Gamma_1 = original_apply
            return solvers.advance_micro_step(state, param, profiles, indices, ops, factors['sparse_lu'])
        solvers.apply_Gamma_1 = lambda factor, x: (factor.solve(x) if factor is poisson_factor
                                                    else methods[key][1](factor, x))
        return solvers.advance_micro_step(state, param, profiles, indices, ops, factors[key])

    try:
        keys = [*methods, 'baseline_native']
        timings = measure({key: (lambda key=key: step(key, state)) for key in keys})
        finals = {}
        for key in keys:
            current = state.copy()
            for _ in range(100):
                current = step(key, current)
            assert np.all(np.isfinite(current))
            finals[key] = current
        errors = {key: normrel(value, finals['sparse_lu']) for key, value in finals.items()}
        assert max(errors.values()) < 1e-9, errors
    finally:
        solvers.apply_Gamma_1 = original_apply
    print('  RK2 us: ' + ', '.join(f'{key}={val["median_s"]*1e6:.2f}' for key, val in timings.items()), flush=True)
    return {'name': name, 'N': indices.N_k, 'overrides': overrides, 'operator_build_s': build_seconds,
            'step': timings, 'trajectory_steps': 100, 'trajectory_relative_error': errors,
            'poisson_method': 'unchanged baseline sparse LU'}


def metadata():
    config = io.StringIO()
    with contextlib.redirect_stdout(config):
        np.show_config()
        scipy.show_config()
    cpu = platform.processor()
    if sys.platform == 'win32':
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as k:
            cpu = winreg.QueryValueEx(k, 'ProcessorNameString')[0].strip()
    runtime_blas = []
    if sys.platform == 'win32':
        import ctypes
        for package in [np, scipy]:
            libdir = Path(package.__file__).parent.parent / (package.__name__ + '.libs')
            for dll in libdir.glob('*openblas*.dll'):
                library = ctypes.CDLL(str(dll))
                for symbol in ['scipy_openblas_get_num_threads64_', 'scipy_openblas_get_num_threads',
                               'scipy_openblas_get_num_threads_', 'openblas_get_num_threads']:
                    try:
                        function = getattr(library, symbol)
                    except AttributeError:
                        continue
                    function.restype = ctypes.c_int
                    actual = function()
                    assert actual == args.threads, (dll.name, actual, args.threads)
                    runtime_blas.append({'library': dll.name, 'actual_threads': actual})
                    break
    return {'commit': SHA, 'source_sha256': HASHES, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'utc_start': datetime.now(timezone.utc).isoformat(), 'python': sys.version,
            'numpy': np.__version__, 'scipy': scipy.__version__, 'platform': platform.platform(),
            'cpu': cpu, 'physical_cores': psutil.cpu_count(logical=False), 'logical_cores': psutil.cpu_count(),
            'available_memory_bytes_start': psutil.virtual_memory().available,
            'cpu_percent_start': psutil.cpu_percent(interval=.5), 'blas_threads_requested': args.threads,
            'runtime_blas': runtime_blas,
            'library_config': config.getvalue(), 'rounds': args.rounds, 'target_seconds': args.target_seconds,
            'dense_limit': args.dense_limit, 'dtype': 'complex128',
            'argv': sys.argv, 'timing': 'median of randomized warm batched trials; GC disabled while timing'}


RESULT = {'metadata': metadata(), 'cases': [], 'rk2': [], 'complete': False}
DEST = args.output / f'threads-{args.threads}{"-smoke" if args.smoke else ""}.json'


def checkpoint():
    temporary = DEST.with_suffix('.partial.json')
    temporary.write_text(json.dumps(RESULT, indent=2), encoding='utf-8')
    temporary.replace(DEST)


CASES = [
    ('small-p3', {'n_end': 4, 'p': 3}),
    ('small-p11', {'n_end': 4}),
    ('small-p41', {'n_end': 4, 'p': 41}),
    ('range12-p11', {'n_end': 12}),
    ('range24-p11', {'n_end': 24}),
    ('default-p11', {}),
    ('default-p3', {'p': 3}),
    ('default-p21', {'p': 21}),
    ('default-p41', {'p': 41}),
    ('narrow-width-p11', {'hermite_width': .5}),
]
try:
    for name, overrides in CASES[:2] if args.smoke else CASES:
        RESULT['cases'].append(run_case(name, overrides))
        checkpoint()
    for name, overrides in [('small-p11', {'n_end': 4}), ('range12-p11', {'n_end': 12})][:1 if args.smoke else 2]:
        RESULT['rk2'].append(run_rk2(name, overrides))
        checkpoint()
    RESULT['complete'] = True
finally:
    RESULT['metadata']['utc_end'] = datetime.now(timezone.utc).isoformat()
    RESULT['metadata']['available_memory_bytes_end'] = psutil.virtual_memory().available
    checkpoint()
print(f'COMPLETE {DEST}', flush=True)
