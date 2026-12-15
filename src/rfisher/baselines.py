"""CHIME's baseline densities in meters: the inter-cylinder table RFIsher ships, the all-baseline table of the
backend, and how both are rebuilt.

The array geometry and the density calculation are RadioFisher's
(radiofisher/baselines.py).
"""
from importlib import resources
from pathlib import Path

from .radiofisher import baselines as _baselines

CYLINDERS = _baselines.CYLINDERS
CYLINDER_SPACING_M = _baselines.CYLINDER_SPACING_M
FEEDS = _baselines.FEEDS
FEED_SPACING_M = _baselines.FEED_SPACING_M
INTER_FILE = _baselines.INTER_FILE

density = _baselines.density
bin_centers_m = _baselines.bin_centers_m


def inter_file() -> Path:
    """The inter-cylinder table, the default forecast's."""
    return Path(str(resources.files("rfisher.data").joinpath(INTER_FILE)))


def all_file() -> Path:
    """The all-baseline table (every feed pair), CHIME's in the backend."""
    return _baselines.ALL_FILE


def build(inter_path=None, all_path=None) -> tuple[Path, Path]:
    """Regenerate both shipped tables from the array layout (by default over the packaged files)."""
    inter_path = Path(inter_path) if inter_path is not None else Path(__file__).parent / "data" / INTER_FILE
    all_path = Path(all_path) if all_path is not None else all_file()
    return _baselines.build(inter_path, inter_only=True), _baselines.build(all_path, inter_only=False)


if __name__ == "__main__":  # pragma: no cover
    print(*build())
