from src.io import parse_args, load_saved_data, save_data, load_yaml
from src.parameters import Parameters
from src.profiles import build_profiles
from src.indices import build_indices
from src.basis import build_basis
from src.operators import build_operators
# from src.solvers import solve
from src.plot import visualize_operator_matrix

def main():
    args = parse_args()

    if args.resume:
        print(f"Resuming from saved data: {args.resume}")

        param, profiles, indices, operators, solution = load_saved_data(args.resume)

    else:
        print("Starting new simulation.")

        config = load_yaml(args.config)

        param = Parameters(**config)
        profiles = build_profiles(param)
        indices = build_indices(param, profiles)
        basis = build_basis(param, profiles, indices)
        operators = build_operators(param, profiles, indices, basis)
    

    visualize_operator_matrix(
        operators["K"],
        title="K Parallel Operator Matrix",
        mode_table=indices["mode_table"],
    )
    
    visualize_operator_matrix(
        operators["Omega_d"],
        title="Omega_d Perpendicular Operator Matrix",
        mode_table=indices["mode_table"],
    )

    visualize_operator_matrix(
            operators["absOmega_d"],
            title="absOmega_d Perpendicular Operator Matrix",
            mode_table=indices["mode_table"],
        )

    # solution = solve(param, profiles, indices, operators)

    # save_data(param, profiles, indices, operators, solution)

if __name__ == "__main__":
    main()
