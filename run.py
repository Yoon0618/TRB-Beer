from src.io import parse_args, load_saved_data, save_data, load_yaml
from src.parameters import Parameters
from src.profiles import build_profiles
from src.indices import build_indices
from src.basis improt build_basis
from src.operators import build_operators
from src.solvers import solve

def main():
    args = parse_args()

    if args.resume:
        print(f"Resuming from saved data: {args.resume}")

        param, profiles, indices, operators, solution = load_saved_data(args.resume)

    else:
        print("Starting new simulation with default parameters.")

        config = load_yaml(args.config)

        param = Parameters(**config)
        profiles = build_profiles(param)
        indices = build_indices(param)
        basis = build_basis(param, basis)
        operators = build_operators(param, profiles, indices, basis)
    
    solution = solve(param, profiles, indices, operators)

    save_data(param, profiles, indices, operators, solution)

if __name__ == "__main__":
    main()