"""Build the specialized TRB executable and solve its exported operator."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy import linalg

from extract import generate

HERE = Path(__file__).resolve().parent
TEMP = HERE / "tmp"
DEFAULT_TRB = Path(os.getenv("TRB_SOURCE", "C:/fusion/TRB/All_Files_code"))
BINARY = "trb_beer31.exe" if os.name == "nt" else "trb_beer31"


@dataclass(frozen=True)
class Case:
    ntor: int = 4
    nwaverad: int = 5
    jmaxp1: int = 256
    mmax: int = 150
    delwavescale: float = 5.0
    rln: float = 2.22222222222
    rlti: float = 6.92
    dtt: float = 0.01
    steps: int = 8
    product_rule: bool = False
    trb_basis: bool = False
    beer_1996: bool = False
    split: bool = True

    def namelist(self) -> str:
        def fmt(value):
            if isinstance(value, bool):
                return ".true." if value else ".false."
            if not np.isfinite(value):
                raise ValueError("case values must be finite")
            return str(value)

        lines = [f"  {key}={fmt(value)}" for key, value in asdict(self).items()]
        return "&case31\n" + ",\n".join(lines) + "\n/\n"


def build_arguments(parser):
    parser.add_argument("--trb", type=Path, default=DEFAULT_TRB, help="TRB All_Files_code directory")
    parser.add_argument("--fc", default=os.getenv("FC", "gfortran"), help="GNU Fortran compiler path")
    parser.add_argument("--exe", type=Path, help="reuse a previously built native executable")
    parser.add_argument("--check", action="store_true", help="enable native bounds and FPE checks")


def native_env(fc):
    env = os.environ.copy()
    env.setdefault("GFORTRAN_ERROR_BACKTRACE", "0")
    compiler = shutil.which(fc)
    if compiler:
        env["PATH"] = str(Path(compiler).resolve().parent) + os.pathsep + env["PATH"]
    return env


@contextmanager
def executable(args):
    TEMP.mkdir(exist_ok=True)
    env = native_env(args.fc)
    if args.exe is not None:
        if args.check:
            raise ValueError("--check is a compile-time option, omit --exe to enable it")
        yield args.exe.resolve(strict=True), env
        return
    fc = shutil.which(args.fc)
    if not fc:
        raise FileNotFoundError(f"GNU Fortran not found: {args.fc}. Pass --fc or set FC.")
    with TemporaryDirectory(dir=TEMP) as temp:
        folder = Path(temp)
        generate(args.trb, folder / "legacy.inc")
        sources = [HERE / s for s in ("linear_algebra.f90", "trb.f90", "beer31.f90")]
        flags = ["-O2"] if not args.check else ["-O0", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow"]
        if os.name == "nt":
            flags += ["-static"]
        subprocess.run([Path(fc).resolve(), "-std=f2008", "-ffpe-summary=invalid,zero,overflow",
                        *flags, "-I.", *sources, "-o", BINARY],
                       cwd=folder, env=env, check=True)
        yield folder / BINARY, env


def run_native(binary, env, case):
    """All physical operators and both RK2 stages are evaluated in Fortran."""
    with TemporaryDirectory(dir=TEMP) as temp:
        folder = Path(temp)
        subprocess.run([binary], cwd=folder, env=env, input=case.namelist(), text=True, check=True)
        modes = np.loadtxt(folder / "modes.dat", ndmin=2)
        n = len(modes)
        with (folder / "solution.bin").open("rb") as stream:
            def read(dtype, *shape):
                return np.fromfile(stream, dtype, count=int(np.prod(shape))).reshape(shape, order="F")

            t, gram, sym, square = read("f8", 4)
            initial, state, final_phi = read("c16", 4*n), read("c16", 4*n), read("c16", n)
            phi_n, phi_perp = read("f8", n, n), read("f8", n, n)
            matrix = read("c16", 4*n, 4*n)
            if stream.read(1):
                raise ValueError("Unexpected trailing bytes in TRB output")
    np.testing.assert_allclose(t, case.dtt*case.steps, atol=1e-13, rtol=1e-10)
    return dict(modes=modes, time=t, gram=gram, symmetry=sym, square=square, initial=initial,
                state=state, final_phi=final_phi, phi_n=phi_n, phi_perp=phi_perp, A=matrix)


def spectrum(data):
    """Use a general dense eigensolver only after Fortran has exported A."""
    a = data["A"]
    values, vectors = linalg.eig(a)
    index = np.argmax(values.real)
    lam, v = values[index], vectors[:, index]
    residual = np.linalg.norm(a @ v - lam*v) / max(np.linalg.norm(a @ v), 1e-14)
    if not np.isfinite(residual) or residual > 2e-7:
        raise ArithmeticError(f"eigenvector residual {residual:.3e}")
    n = len(data["modes"])
    phi = data["phi_n"] @ v[:n] + data["phi_perp"] @ v[3*n:]
    return dict(spectrum=values, eigenvalue=lam, eigenvector=v, phi=phi, residual=residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    build_arguments(parser)
    parser.add_argument("--build-only", action="store_true", help="keep executable in build/")
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--p", type=int, default=5)
    parser.add_argument("--nr", type=int, default=256)
    parser.add_argument("--m-max", type=int, default=150)
    parser.add_argument("--width", type=float, default=5.)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--dt", type=float, default=.01)
    parser.add_argument("--r-ln", type=float, default=Case.rln)
    parser.add_argument("--r-lti", type=float, default=Case.rlti)
    parser.add_argument("--flat", action="store_true")
    parser.add_argument("--unsplit", action="store_true", help="restore the original trapezoidal rule")
    parser.add_argument("--product-rule", action="store_true")
    parser.add_argument("--trb-basis", action="store_true", help="TRB grid centres and adwq=-2 width rule")
    parser.add_argument("--beer-1996", action="store_true",
                        help="apply three Beer & Hammett (1996) mirror changes to the global SNU model")
    parser.add_argument("--output", type=Path, help="new NPZ file, including matrix and leading eigenvector")
    args = parser.parse_args()
    if args.build_only and args.exe is not None:
        parser.error("--build-only and --exe cannot be combined")
    case = Case(ntor=args.n, nwaverad=args.p, jmaxp1=args.nr, mmax=args.m_max,
                delwavescale=args.width, dtt=args.dt, steps=args.steps, product_rule=args.product_rule,
                trb_basis=args.trb_basis, beer_1996=args.beer_1996, split=not args.unsplit,
                rln=0. if args.flat else args.r_ln, rlti=0. if args.flat else args.r_lti)
    with executable(args) as (binary, env):
        if args.build_only:
            target = HERE / "build" / BINARY
            target.parent.mkdir(exist_ok=True)
            shutil.copy2(binary, target)
            print(target)
            return
        data = run_native(binary, env, case)
    data.update(spectrum(data))
    lam = data["eigenvalue"]
    modes = data["modes"]
    print(f"n={case.ntor} m={int(modes[0,2])}..{int(modes[-1,2])} P={case.nwaverad} "
          f"Nr={case.jmaxp1} dim={len(data['A'])} product_rule={case.product_rule} "
          f"trb_basis={case.trb_basis} beer_1996={case.beer_1996} split={case.split}")
    print(f"lambda a/c_s = {lam:.12g}   residual={data['residual']:.3e}")
    if case.rln > 0:
        print(f"lambda Ln/c_s = {lam * (1.3/.48)/case.rln:.12g}")
    print(f"RK2 t={data['time']:.6g} norm={np.linalg.norm(data['state']):.12g} "
          f"gram={data['gram']:.3e} symmetry={data['symmetry']:.3e} square={data['square']:.3e}")
    if args.output:
        with args.output.open("xb") as stream:
            np.savez(stream, case=json.dumps(asdict(case)), **data)
        print(args.output.resolve())


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        raise SystemExit(exc.returncode) from None
