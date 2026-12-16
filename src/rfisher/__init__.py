"""First-order BAO bias and tolerance for additive residual power."""

__version__ = "3.0.0"

from .bands import Band, channels
from .science.bao import tolerance
from .science.bao.forecast import channel_fisher
from .science.bao.table import build_table, read_table

__all__ = ["Band", "build_table", "channel_fisher", "channels", "read_table", "tolerance"]
