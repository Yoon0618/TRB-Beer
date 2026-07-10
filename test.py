from src.io import parse_args, load_saved_data, save_data, load_yaml
from src.parameters import Parameters
# from src.profiles import build_profiles
# from src.indices import build_indices
# from src.operators import build_operators
# from src.solvers import solve

def main():
    args = parse_args()

    # print(args.config)

    config = load_yaml(args.config)
    print(f'cfg: {config}')
    param = Parameters(**config)
    print(f'parameters: {param}')
    
if __name__ == "__main__":
    main()