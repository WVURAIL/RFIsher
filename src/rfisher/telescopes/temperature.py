"""The total system temperature a telescope gives the forecast, as plain data.

The forecast reads T_sys as a function of redshift in mK, expt["Tsys_tot(z)"]
(radiofisher.system_temperature). A SystemTemperature is that function held
as data: one temperature at every frequency, or a table in frequency that is
interpolated linearly. It compares by value and can be pickled, so a telescope
that holds one reaches worker processes whatever their start method.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike
from scipy.constants import kilo

from ..bands import NU21_MHZ


@dataclass(frozen=True)
class SystemTemperature:
    """T_sys [K]: ``kelvin`` at every frequency, or ``kelvin[i]`` at ``frequency_mhz[i]`` interpolated linearly.

    Called with a redshift z, it returns T_sys [mK] at the 21 cm frequency NU21_MHZ / (1 + z); a table refuses a
    frequency outside its rows.
    """

    kelvin: float | tuple[float, ...]
    frequency_mhz: tuple[float, ...] | None = None

    def __post_init__(self):
        if self.frequency_mhz is None:
            if not _positive(self.kelvin):
                raise ValueError("T_sys must be a finite, positive number of kelvin")
            return
        object.__setattr__(self, "kelvin", tuple(float(t) for t in np.ravel(self.kelvin)))
        object.__setattr__(self, "frequency_mhz", tuple(float(f) for f in np.ravel(self.frequency_mhz)))
        nu, t = np.array(self.frequency_mhz), np.array(self.kelvin)
        if nu.size < 2 or nu.size != t.size:
            raise ValueError("a T_sys table needs at least two rows, one temperature per frequency")
        if not (np.isfinite(nu).all() and np.all(np.diff(nu) > 0) and nu[0] > 0):
            raise ValueError("the frequencies of a T_sys table must be finite, positive and increasing")
        if not (np.isfinite(t).all() and np.all(t > 0)):
            raise ValueError("the temperatures of a T_sys table must be finite and positive")

    @property
    def range_mhz(self) -> tuple[float, float] | None:
        """The frequencies a table covers, or None for one temperature at every frequency."""
        return None if self.frequency_mhz is None else (self.frequency_mhz[0], self.frequency_mhz[-1])

    def __call__(self, z: ArrayLike):
        if self.frequency_mhz is None:
            return self.kelvin * kilo
        nu = NU21_MHZ / (1 + np.asarray(z, dtype=float))
        low, high = self.range_mhz
        outside = nu[(nu < low) | (nu > high)]
        if outside.size:
            raise ValueError(f"the T_sys table covers {low:g} to {high:g} MHz, not {outside.flat[0]:.6g} MHz")
        return np.interp(nu, self.frequency_mhz, self.kelvin) * kilo


def _positive(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and np.isfinite(value) and value > 0
