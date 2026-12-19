"""Interference tolerances from science forecasts: first-order bias and tolerance for additive residual power."""

__version__ = "1.1.0"

from .bands import Band, channels
from .science.bao import tolerance
from .science.bao.forecast import channel_fisher
from .science.bao.table import build_table, read_table
from .science.bao.tolerance import target_tolerance

__all__ = ["Band", "build_table", "channel_fisher", "channels", "read_table", "target_tolerance", "tolerance"]
