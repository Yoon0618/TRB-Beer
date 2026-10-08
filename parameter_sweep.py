"""Run independent sweeps of the time horizon T and initial amplitude F0."""

import argparse
import csv
import json
import logging
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.basis import build_basis
from src.indices import build_indices
from src.io import load_yaml
from src.operators import build_operators
from src.parameters import Parameters
from src.plot import calculate_growth_rates
from src.profiles import build_profiles
from src.solvers import solve


LOGGER = logging.getLogger(__name__)
DEFAULT_T_VALUES = (10.0, 20.0, 30.0, 40.0, 50.0)
DEFAULT_F0_VALUES = (1e-9, 1e-6, 1e-3, 1.0)


def parse_args():
    base_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description=(
            "Compare growth-rate curves from independent T and F0 sweeps."
        )
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=base_dir / "configs" / "default.yaml",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=base_dir / "results" / "parameter-sweep",
    )
    parser.add_argument(
        "--t-values",
        type=float,
        nargs="+",
        default=DEFAULT_T_VALUES,
    )
    parser.add_argument(
        "--f0-values",
        type=float,
        nargs="+",
        default=DEFAULT_F0_VALUES,
    )
    parser.add_argument(
        "--reference-t",
        type=float,
        default=50.0,
        help="T held fixed during the F0 sweep.",
    )
    parser.add_argument(
        "--reference-f0",
        type=float,
        default=1e-9,
        help="F0 held fixed during the T sweep.",
    )
    parser.add_argument(
        "--sweep",
        choices=("both", "t", "f0"),
        default="both",
        help="Run both sweeps or only the selected independent sweep.",
    )
    return parser.parse_args()


def configure_logging(output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(
                output_dir / "parameter-sweep.log",
                mode="w",
                encoding="utf-8",
            ),
        ],
    )
    logging.getLogger("matplotlib").setLevel(logging.WARNING)


def parameter_set(base_config, *, total_time, initial_amplitude):
    config = dict(base_config)
    config["T"] = float(total_time)
    config["F0"] = float(initial_amplitude)
    return Parameters(**config)


def run_condition(
    base_config,
    profiles,
    indices,
    operators,
    *,
    total_time,
    initial_amplitude,
):
    param = parameter_set(
        base_config,
        total_time=total_time,
        initial_amplitude=initial_amplitude,
    )
    LOGGER.info("Running condition T=%g, F0=%g", param.T, param.F0)
    start = time.perf_counter()
    solution = solve(
        param,
        profiles,
        indices,
        operators,
        None,
        store_states=False,
    )
    n_values, kyrhois, gammas = calculate_growth_rates(
        param,
        solution["lnFs"],
        solution["n_values"],
    )
    elapsed_seconds = time.perf_counter() - start
    LOGGER.info(
        "Condition T=%g, F0=%g completed in %.2f seconds",
        param.T,
        param.F0,
        elapsed_seconds,
    )
    return {
        "param": param,
        "n_values": n_values,
        "kyrhois": kyrhois,
        "gammas": gammas,
        "lnFs": solution["lnFs"],
        "elapsed_seconds": elapsed_seconds,
    }


def truncate_time_result(
    base_config,
    source_result,
    *,
    total_time,
    initial_amplitude,
):
    """Fit one T value from a prefix of a longer, identical trajectory."""
    param = parameter_set(
        base_config,
        total_time=total_time,
        initial_amplitude=initial_amplitude,
    )
    if param.N_steps > source_result["lnFs"].shape[0]:
        raise ValueError(
            f"T={param.T:g} needs {param.N_steps} samples, but the shared "
            f"trajectory has only {source_result['lnFs'].shape[0]}"
        )

    lnfs = source_result["lnFs"][: param.N_steps]
    n_values, kyrhois, gammas = calculate_growth_rates(
        param,
        lnfs,
        source_result["n_values"],
    )
    LOGGER.info(
        "Derived T=%g from the shared T=%g trajectory",
        param.T,
        source_result["param"].T,
    )
    return {
        "param": param,
        "n_values": n_values,
        "kyrhois": kyrhois,
        "gammas": gammas,
        "lnFs": lnfs,
        "elapsed_seconds": (
            source_result["elapsed_seconds"]
            if param.N_steps == source_result["lnFs"].shape[0]
            else 0.0
        ),
    }


def add_mode_number_axis(ax, kyrhois, n_values):
    ax_top = ax.secondary_xaxis("top")
    ax_top.set_xticks(kyrhois)
    ax_top.set_xticklabels([str(int(n)) for n in n_values], fontsize=8)
    ax_top.set_xlabel(r"Toroidal mode number $n$")


def save_comparison_plot(curves, *, parameter_name, held_fixed, output_path):
    first_result = next(iter(curves.values()))
    fig, ax = plt.subplots(figsize=(10, 6))
    colors = plt.get_cmap("viridis")(
        np.linspace(0.05, 0.95, len(curves))
    )

    for (value, result), color in zip(curves.items(), colors):
        if parameter_name == "T":
            label = f"T = {value:g}"
        else:
            label = f"F0 = {value:.0e}" if value != 1.0 else "F0 = 1"
        ax.plot(
            result["kyrhois"],
            result["gammas"],
            "o-",
            linewidth=1.5,
            markersize=4,
            color=color,
            label=label,
        )

    if parameter_name == "T":
        title = f"Independent T sweep (F0 = {held_fixed:.0e})"
    else:
        title = f"Independent F0 sweep (T = {held_fixed:g})"

    ax.set_title(title)
    ax.set_xlabel(r"$k_y \rho_i$")
    ax.set_ylabel(r"Growth rate $\gamma L_n/v_{ti}$")
    ax.axhline(0.0, color="black", linewidth=0.8, alpha=0.5)
    ax.grid(alpha=0.3)
    ax.legend(title=parameter_name)
    add_mode_number_axis(
        ax,
        first_result["kyrhois"],
        first_result["n_values"],
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    LOGGER.info("Saved %s", output_path)


def save_csv(t_results, f0_results, output_path, reference_t, reference_f0):
    with output_path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(
            [
                "sweep",
                "parameter_value",
                "held_parameter",
                "held_value",
                "n",
                "k_y_rho_i",
                "gamma_Ln_over_vti",
            ]
        )
        for sweep_name, results, held_name, held_value in (
            ("T", t_results, "F0", reference_f0),
            ("F0", f0_results, "T", reference_t),
        ):
            for parameter_value, result in results.items():
                for n, kyrhoi, gamma in zip(
                    result["n_values"],
                    result["kyrhois"],
                    result["gammas"],
                ):
                    writer.writerow(
                        [
                            sweep_name,
                            f"{parameter_value:.16g}",
                            held_name,
                            f"{held_value:.16g}",
                            int(n),
                            f"{kyrhoi:.16g}",
                            f"{gamma:.16g}",
                        ]
                    )


def finite_max_abs(values):
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    return float(np.max(np.abs(values[finite]))) if np.any(finite) else None


def save_summary(t_results, f0_results, output_path, reference_t, reference_f0):
    if t_results and not f0_results:
        reference_t_result = t_results[max(t_results)]
    else:
        reference_t_result = t_results.get(reference_t)
    if reference_t_result is None:
        if t_results:
            reference_t_result = t_results[max(t_results)]
        else:
            reference_t_result = f0_results.get(
                reference_f0,
                next(iter(f0_results.values())),
            )
    reference_gammas = reference_t_result["gammas"]

    t_deltas = {
        f"{value:g}": finite_max_abs(result["gammas"] - reference_gammas)
        for value, result in t_results.items()
    }
    if f0_results:
        f0_matrix = np.stack(
            [result["gammas"] for result in f0_results.values()],
            axis=0,
        )
        f0_spread = np.nanmax(f0_matrix, axis=0) - np.nanmin(
            f0_matrix,
            axis=0,
        )
        f0_max_abs_spread = finite_max_abs(f0_spread)
    else:
        f0_max_abs_spread = None
    peak_index = int(np.nanargmax(reference_gammas))
    summary = {
        "reference_condition": {
            "T": reference_t_result["param"].T,
            "F0": reference_t_result["param"].F0,
        },
        "fit_interval": "last 20% of each run",
        "T_values": list(t_results),
        "F0_values": list(f0_results),
        "T_sweep_max_abs_delta_from_reference_by_T": t_deltas,
        "F0_sweep_max_abs_spread": f0_max_abs_spread,
        "reference_peak": {
            "n": int(reference_t_result["n_values"][peak_index]),
            "k_y_rho_i": float(reference_t_result["kyrhois"][peak_index]),
            "gamma_Ln_over_vti": float(reference_gammas[peak_index]),
        },
        "condition_elapsed_seconds": {
            f"T={result['param'].T:g},F0={result['param'].F0:g}": result[
                "elapsed_seconds"
            ]
            for result in {**t_results, **f0_results}.values()
        },
    }
    output_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def save_npz(t_results, f0_results, output_path):
    if t_results:
        first_result = next(iter(t_results.values()))
    else:
        first_result = next(iter(f0_results.values()))
    arrays = {
        "T_values": np.asarray(list(t_results), dtype=float),
        "F0_values": np.asarray(list(f0_results), dtype=float),
        "n_values": first_result["n_values"],
        "k_y_rho_i": first_result["kyrhois"],
    }
    if t_results:
        arrays["T_sweep_gammas"] = np.stack(
            [result["gammas"] for result in t_results.values()]
        )
    if f0_results:
        arrays["F0_sweep_gammas"] = np.stack(
            [result["gammas"] for result in f0_results.values()]
        )
    for index, result in enumerate(t_results.values()):
        arrays[f"T_sweep_lnFs_{index}"] = result["lnFs"]
    for index, result in enumerate(f0_results.values()):
        arrays[f"F0_sweep_lnFs_{index}"] = result["lnFs"]
    np.savez_compressed(output_path, **arrays)


def main():
    args = parse_args()
    configure_logging(args.output_dir)
    total_start = time.perf_counter()

    base_config = load_yaml(args.config)
    operator_param = parameter_set(
        base_config,
        total_time=args.reference_t,
        initial_amplitude=args.reference_f0,
    )
    profiles = build_profiles(operator_param)
    indices = build_indices(operator_param, profiles)
    basis = build_basis(operator_param, profiles, indices)
    operators = build_operators(operator_param, profiles, indices, basis)

    cache = {}

    def get_result(total_time, initial_amplitude):
        key = (float(total_time), float(initial_amplitude))
        if key not in cache:
            cache[key] = run_condition(
                base_config,
                profiles,
                indices,
                operators,
                total_time=total_time,
                initial_amplitude=initial_amplitude,
            )
        else:
            LOGGER.info("Reusing identical condition T=%g, F0=%g", *key)
        return cache[key]

    t_results = {}
    if args.sweep in ("both", "t"):
        max_sweep_time = max(float(total_time) for total_time in args.t_values)
        shared_t_trajectory = get_result(max_sweep_time, args.reference_f0)
        t_results = {
            float(total_time): truncate_time_result(
                base_config,
                shared_t_trajectory,
                total_time=total_time,
                initial_amplitude=args.reference_f0,
            )
            for total_time in args.t_values
        }

    f0_results = {}
    if args.sweep in ("both", "f0"):
        f0_results = {
            float(initial_amplitude): get_result(
                args.reference_t,
                initial_amplitude,
            )
            for initial_amplitude in args.f0_values
        }

    if t_results:
        save_comparison_plot(
            t_results,
            parameter_name="T",
            held_fixed=args.reference_f0,
            output_path=args.output_dir / "T-sweep-growth-rates.png",
        )
    if f0_results:
        save_comparison_plot(
            f0_results,
            parameter_name="F0",
            held_fixed=args.reference_t,
            output_path=args.output_dir / "F0-sweep-growth-rates.png",
        )
    save_csv(
        t_results,
        f0_results,
        args.output_dir / "growth-rates.csv",
        args.reference_t,
        args.reference_f0,
    )
    save_summary(
        t_results,
        f0_results,
        args.output_dir / "summary.json",
        args.reference_t,
        args.reference_f0,
    )
    save_npz(t_results, f0_results, args.output_dir / "sweep-results.npz")

    LOGGER.info(
        "Parameter sweep completed in %.2f seconds",
        time.perf_counter() - total_start,
    )


if __name__ == "__main__":
    main()
