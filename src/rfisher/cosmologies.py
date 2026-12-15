"""The fiducial cosmologies, by name, each with its linear P(k) table. A new cosmology or anchor means a new table.

    cmbspa2026  the default: SPT-3G + ACT + Planck CMB, lensing and DESI DR2 BAO
                (Omori et al. 2026, arXiv:2608.31136v1, Table 8, posterior means, flat LambdaCDM)
    planck2018  the CHIME Overview's (Planck 2018 CMB only), used to reproduce the Overview forecast

A cosmology is one entry in COSMOLOGIES: its description, its parameters (completed by the BAO model's
fiducials, radiofisher.FIDUCIAL_MODEL), its P(k) table (built with pk_cache.build_pk_cache) and, where one is
kept, the saved split of that table. Every parameter a fiducial does not set (N_eff) is Planck 2018's.
Everything but the cosmological parameters (HI models, s_NL, the experiment) is the CHIME Overview's in every
cosmology.
"""

from importlib import resources
from pathlib import Path
from typing import NamedTuple

from . import pk_cache
from . import radiofisher as rf

DEFAULT_COSMOLOGY = "cmbspa2026"
# Planck 2018 (CMB only) best fit, CHIME Collaboration 2022 Equation (A8)
PLANCK2018 = {
    "omega_M_0": 0.3158,
    "omega_lambda_0": 1 - 0.3158,
    "omega_b_0": 0.022383 / 0.6732**2,
    "N_eff": 3.046,
    "h": 0.6732,
    "ns": 0.96605,
    "sigma_8": 0.8120,
    "w0": -1.0,
    "wa": 0.0,
    "mnu": 0.06,  # eV
}
CMBSPA2026 = {"h": 0.6832, "ombh2": 0.022506, "omch2": 0.11755, "sigma_8": 0.8117, "ns": 0.9742, "mnu": 0.06}


def _from_physical(c: dict) -> dict:
    """A flat LambdaCDM fiducial given by h and the physical densities, completed with Planck 2018's other values."""
    c = dict(c)
    c["omnuh2"] = c["mnu"] / pk_cache.NEUTRINO_MASS_DENSITY_EV
    h2 = c["h"] ** 2
    c["omega_b_0"], c["omega_cdm_0"], c["omega_nu_0"] = c["ombh2"] / h2, c["omch2"] / h2, c["omnuh2"] / h2
    c["omega_M_0"] = c["omega_b_0"] + c["omega_cdm_0"] + c["omega_nu_0"]
    c["omega_lambda_0"] = 1 - c["omega_M_0"]
    return {**PLANCK2018, **c, "w0": -1.0, "wa": 0.0}


class Cosmology(NamedTuple):
    """One fiducial cosmology. A table is a file name in rfisher/data or an absolute path."""

    description: str
    parameters: dict  # the fiducial's parameters (radiofisher's keys)
    pk_table: str  # its linear P(k) table (pk_cache.build_pk_cache)
    fit_table: str | None = None  # the saved split of that table, where one is kept (pk_cache.write_fit)


COSMOLOGIES = {
    "cmbspa2026": Cosmology(
        "SPT-3G + ACT + Planck CMB with DESI DR2 BAO (Omori et al. 2026)",
        _from_physical(CMBSPA2026),
        "pk_cmbspa2026.dat",
        "pk_cmbspa2026_fit.dat",
    ),
    "planck2018": Cosmology("Planck 2018, as in the CHIME Overview", PLANCK2018, "pk_planck2018.dat"),
}


def entry(name: str = DEFAULT_COSMOLOGY) -> Cosmology:
    """The named cosmology's entry in COSMOLOGIES; an unknown name is refused."""
    if name not in COSMOLOGIES:
        raise ValueError(f"unknown cosmology {name!r}; choose one of {sorted(COSMOLOGIES)}")
    return COSMOLOGIES[name]


def _table(file: str):
    return Path(file) if Path(file).is_absolute() else resources.files("rfisher.data").joinpath(file)


def pk_table_path(name: str = DEFAULT_COSMOLOGY):
    return _table(entry(name).pk_table)


def parameters(name: str = DEFAULT_COSMOLOGY) -> dict:
    """The named fiducial's parameters and the BAO model's fiducials, without its power spectrum."""
    return pk_cache.with_explicit_physical_densities({**entry(name).parameters, **rf.FIDUCIAL_MODEL})


def fit_table_path(name: str = DEFAULT_COSMOLOGY):
    if entry(name).fit_table is None:
        kept = sorted(n for n, c in COSMOLOGIES.items() if c.fit_table is not None)
        raise ValueError(f"no saved P(k) split for {name!r}; one exists for {kept}")
    return _table(entry(name).fit_table)


def cosmology(name: str = DEFAULT_COSMOLOGY, *, frozen: bool = False) -> dict:
    """The named fiducial with its power spectrum attached.

    The P(k) table must have been built for exactly this cosmology
    (pk_cache.build_pk_cache); a mismatch stops the forecast. RadioFisher
    splits it into smooth power and BAO template here; frozen=True attaches
    the saved split of record instead (pk_cache.attach_fit).
    """
    cosmo = parameters(name)
    path = pk_table_path(name)
    if not pk_cache.cache_matches(path, cosmo):
        raise ValueError(
            f"{path} was not built for this cosmology; rebuild it with "
            "rfisher.pk_cache.build_pk_cache (needs the optional camb)"
        )
    if frozen:
        return pk_cache.attach_fit(cosmo, fit_table_path(name), path)
    return rf.load_power_spectrum(cosmo, str(path))


def background(cosmo: dict):
    """H(z), r(z), D(z), f(z) for the forecast (radiofisher.background)."""
    return rf.background(cosmo)
