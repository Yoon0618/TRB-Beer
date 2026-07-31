import argparse
from pathlib import Path
import yaml
import logging

logger = logging.getLogger(__name__)

BASE_DIR = Path(__file__).resolve().parent.parent # ./src/의 부모 폴더를 작업 경로 저장

def parse_args():
    parser = argparse.ArgumentParser(
        description=""
    )

    parser.add_argument(
        "--config",
        type=Path,
        default=BASE_DIR / "configs" / "default.yaml",
        help="Path to YAML config file",
    )

    parser.add_argument(
        "--resume",
        type=Path,
        default=None,
        help="Path to saved data to resume from",
    )

    return parser.parse_args()

def load_yaml(file_path):
    logger.info(f"Loading YAML config from: {file_path}")
    file_path = Path(file_path)
    
    with file_path.open("r", encoding="utf-8") as f:
        config = yaml.safe_load(f)

    if not isinstance(config, dict):
        raise TypeError(f"YAML top-level must be a mapping/dict: {file_path}")

    def flatten_dict(dict):
        # 이중 딕셔너리를 평탄화하여 단일 딕셔너리로 변환
        flat_dict = {}

        for outer_key, inner_dict in dict.items():
            for inner_key, value in inner_dict.items():
                flat_dict[inner_key] = value
                
        return flat_dict
    
    def key_process(config):
        # yaml은 1e-3을 '1e-3'로 읽어오기 때문에 float으로 변환
        # 어떤걸 float으로 변환할지 판단하기 위해 key를 확인

        float_keys = [
            "dt", "T", "F0", "w_mn"] 
        
        for key in float_keys:
            if key in config:
                config[key] = float(config[key])

        return config
    
    config = flatten_dict(config) # 이중 딕셔너리를 평탄화
    config = key_process(config) # float으로 변환할 key를 확인하고 변환

    return config

def save_data():
    logger.info("Saving data...")
    pass

def load_saved_data(file_path):
    logger.info(f"Loading saved data from: {file_path}")
    pass

