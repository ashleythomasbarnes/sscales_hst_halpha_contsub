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


def _resolve(p: str) -> Path:
    path = Path(p).expanduser()
    return path if path.is_absolute() else ROOT / path


def galaxy_dir(galaxy: str) -> Path:
    """<data_root>/<galaxy>/, e.g. galaxy_dir("ngc0253")."""
    return _resolve(load_paths().get("data_root", "data")) / galaxy


def products_dir(galaxy: str) -> Path:
    """Output folder for a galaxy: <data_root>/<galaxy>/products/."""
    return galaxy_dir(galaxy) / "products"


def data_path(galaxy: str, instrument: str, key: str) -> Path:
    """Absolute path to an input file, e.g. data_path("ngc0253", "muse", "cube")."""
    return galaxy_dir(galaxy) / load_paths()[galaxy][instrument][key]


def hst_filters_dir() -> Path:
    """Folder of HST filter throughput curves (default: the repo's data/hst_filters)."""
    try:
        p = load_paths().get("hst_filters", "data/hst_filters")
    except FileNotFoundError:
        p = "data/hst_filters"
    return _resolve(p)
