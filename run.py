from src.io import parse_args, load_saved_data, save_solution_data, load_yaml
from src.parameters import Parameters
from src.profiles import build_profiles
from src.indices import build_indices
from src.basis import build_basis
from src.operators import build_operators
from src.solvers import solve
from src.plot import (
    visualize_eigenmodes,
    visualize_lnF,
    visualize_operator_matrix,
)
import logging
from pathlib import Path

Path("results").mkdir(parents=True, exist_ok=True)
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(
            "results/simulation.log",
            mode="a",
            encoding="utf-8",
        ),
    ],
)

logging.getLogger("matplotlib").setLevel(logging.WARNING) # matplotlib의 디버그 로그를 숨기기 위해 WARNING 레벨로 설정

logger = logging.getLogger(__name__)

def main():
    logger.info("Starting the simulation...")

    args = parse_args()

    if args.resume:
        logger.info(f"Resuming from saved data: {args.resume}")

        param, profiles, indices, operators, solution = load_saved_data(args.resume)

    else:
        logger.info("Starting new simulation.")

        config = load_yaml(args.config)

        param = Parameters(**config)
        profiles = build_profiles(param)
        indices = build_indices(param, profiles)
        basis = build_basis(param, profiles, indices)
        operators = build_operators(param, profiles, indices, basis)
        solution = None

    # visualize_operator_matrix(
    #     operators.K,
    #     title="K Parallel Operator Matrix",
    #     mode_table=indices.mode_table,
    # )
    
    # visualize_operator_matrix(
    #     operators.Omega_d,
    #     title="Omega_d Perpendicular Operator Matrix",
    #     mode_table=indices.mode_table,
    # )

    # visualize_operator_matrix(
    #         operators.absOmega_d,
    #         title="absOmega_d Perpendicular Operator Matrix",
    #         mode_table=indices.mode_table,
    #     )

    # visualize_operator_matrix(
    #     operators.M_T,
    #     title="absOmega_d Perpendicular Operator Matrix",
    #     mode_table=indices.mode_table,
    # )
    
    # save_ops(operators)

    solution = solve(param, profiles, indices, operators, solution)

    solution["gammas"] = visualize_lnF(
        param,
        solution["lnFs"],
        solution["n_values"],
    )

    visualize_eigenmodes(
        param,
        profiles,
        indices,
        basis,
        solution,
        operators,
    )

    # save_solution_data({
    #     "param": param,
    #     "profiles": profiles,
    #     "indices": indices,
    #     "basis": basis,
    #     "operators": operators,
    #     "solution": solution
    #     })

    save_solution_data(solution)


if __name__ == "__main__":
    main()
