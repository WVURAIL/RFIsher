"""The frequency channels and the redshift range each one covers, and bands given by their redshift edges.

A forecast takes either kind (forecast.prepare): a Band, set by its frequency edges (a DTV channel or any
other band), or a RedshiftBin, set by its redshift edges (a survey bin such as the CHIME Overview's).
"""

import csv
from dataclasses import dataclass
from pathlib import Path

from .science.bao.radiofisher import NU21_MHZ

COLUMNS = ("channel", "low_mhz", "high_mhz")


@dataclass(frozen=True)
class Band:
    """One channel: a frequency band and the 21 cm redshifts it observes."""

    channel: int
    low_mhz: float
    high_mhz: float
    role: str = "dtv"

    @property
    def z_min(self) -> float:
        return NU21_MHZ / self.high_mhz - 1

    @property
    def z_max(self) -> float:
        return NU21_MHZ / self.low_mhz - 1

    @property
    def z_center(self) -> float:
        """The redshift RadioFisher evaluates the bin at."""
        return 0.5 * (self.z_min + self.z_max)

    @property
    def label(self) -> str:
        return f"channel {self.channel}"


@dataclass(frozen=True)
class RedshiftBin:
    """A band given by its redshift edges, such as a survey bin, and the 21 cm frequencies it covers."""

    z_min: float
    z_max: float

    def __post_init__(self):
        if not 0 <= self.z_min < self.z_max:
            raise ValueError(f"a redshift bin needs 0 <= z_min < z_max, not {self.z_min:g} to {self.z_max:g}")

    @property
    def low_mhz(self) -> float:
        return NU21_MHZ / (1 + self.z_max)

    @property
    def high_mhz(self) -> float:
        return NU21_MHZ / (1 + self.z_min)

    @property
    def z_center(self) -> float:
        """The redshift RadioFisher evaluates the bin at."""
        return 0.5 * (self.z_min + self.z_max)

    @property
    def label(self) -> str:
        return f"the bin z = {self.z_min:g} to {self.z_max:g}"


def channels(path=None, role: str = "dtv") -> list[Band]:
    """The channels of a band file, by default the DTV allocations 14 to 36 and the control channel 37 (rfi/dtv.csv).

    A band file is a CSV with the columns channel, low_mhz and high_mhz and an
    optional role, ``role`` where it is not given. Every band must lie below the 21 cm rest frequency.
    """
    if path is None:
        from . import rfi

        return rfi.bands()
    source = Path(path)
    reader = csv.DictReader(source.read_text().splitlines())
    missing = set(COLUMNS) - set(reader.fieldnames or ())
    if missing:
        raise ValueError(f"{source} lacks the columns {sorted(missing)}")
    bands = [Band(int(r["channel"]), float(r["low_mhz"]), float(r["high_mhz"]), r.get("role") or role) for r in reader]
    if not bands:
        raise ValueError(f"{source} holds no channels")
    numbers = [b.channel for b in bands]
    if len(set(numbers)) != len(numbers):
        raise ValueError(f"{source} repeats a channel number")
    for b in bands:
        if not 0 < b.low_mhz < b.high_mhz <= NU21_MHZ:
            raise ValueError(f"channel {b.channel} needs 0 < low_mhz < high_mhz <= {NU21_MHZ} MHz")
    return bands


def channel(number: int, path=None) -> Band:
    for band in channels(path):
        if band.channel == number:
            return band
    raise KeyError(f"no channel {number}")
