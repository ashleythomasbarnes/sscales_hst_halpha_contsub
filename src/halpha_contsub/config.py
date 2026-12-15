"""Load local paths and galaxy parameters from config/."""
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config"


def load_paths() -> dict:
    path = CONFIG / "paths.yaml"
    if not path.exists():
        raise FileNotFoundError(f"{path} missing: copy paths.example.yaml and edit it")
    return yaml.safe_load(path.read_text())


def load_galaxies() -> dict:
    return yaml.safe_load((CONFIG / "galaxies.yaml").read_text())


def data_path(galaxy: str, instrument: str, key: str) -> Path:
    """Absolute path to a data file, e.g. data_path("ngc0253", "hst", "narrow")."""
    p = load_paths()
    g = p[galaxy]
    return Path(p["data_root"]) / g["dir"] / g[instrument][key]
