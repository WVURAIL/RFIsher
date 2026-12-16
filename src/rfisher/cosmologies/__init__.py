"""The fiducial cosmologies, by name: one JSON file each in this folder, with its source and its linear P(k) table.

    cmbspa2026  the default: SPT-3G + ACT + Planck CMB, lensing and DESI DR2 BAO
                (Omori et al. 2026, arXiv:2608.31136v1, Table 8, posterior means, flat LambdaCDM)
    planck2018  the CHIME Overview's (Planck 2018 CMB only), used to reproduce the Overview forecast

To add one, add its file: every NAME.json here is a cosmology (COSMOLOGIES). A file holds

    description  as a table records it
    source       the paper, its table or equation, and which values they are
    parameters   h, ombh2, ns, sigma_8, N_eff, mnu [eV] and the matter density, either omch2 (the neutrinos are then
                 added) or omega_M_0 (all matter)
    pk_table     its P(k) table, a file in rfisher/data or an absolute path, built with pk_cache.build_pk_cache
    fit_table    the saved split of that table, where one is kept (pk_cache.write_fit)

parameters() completes them with the BAO model's fiducials, radiofisher.FIDUCIAL_MODEL. The model is flat LambdaCDM.
Everything but the cosmological parameters (HI models, s_NL, the experiment) is the CHIME Overview's in every
cosmology.
"""

import json
from importlib import resources
from pathlib import Path
from typing import NamedTuple

from .. import pk_cache
from ..science.bao import radiofisher as rf

DEFAULT_COSMOLOGY = "cmbspa2026"
PARAMETERS = {"h", "ombh2", "ns", "sigma_8", "N_eff", "mnu"}  # and one of MATTER
MATTER = {"omch2", "omega_M_0"}


class Cosmology(NamedTuple):
    """One fiducial cosmology. A table is a file name in rfisher/data or an absolute path."""

    description: str
    parameters: dict  # the fiducial's parameters (radiofisher's keys)
    pk_table: str  # its linear P(k) table (pk_cache.build_pk_cache)
    fit_table: str | None = None  # the saved split of that table, where one is kept (pk_cache.write_fit)


def complete(given: dict) -> dict:
    """radiofisher's keys for a flat LambdaCDM cosmology, from the parameters of a cosmology file."""
    missing = sorted(PARAMETERS - set(given))
    if missing or len(MATTER & set(given)) != 1:
        raise ValueError(f"a cosmology needs {sorted(PARAMETERS)} and one of {sorted(MATTER)}; missing {missing}")
    if unknown := sorted(set(given) - PARAMETERS - MATTER):
        raise ValueError(f"unknown cosmological parameters {unknown}")
    h2 = given["h"] ** 2
    densities = {"omega_b_0": given["ombh2"] / h2}
    if "omega_M_0" in given:
        matter = given["omega_M_0"]
    else:
        omnuh2 = given["mnu"] / pk_cache.NEUTRINO_MASS_DENSITY_EV
        densities.update(omega_cdm_0=given["omch2"] / h2, omega_nu_0=omnuh2 / h2)
        matter = densities["omega_b_0"] + densities["omega_cdm_0"] + densities["omega_nu_0"]
        densities.update(ombh2=given["ombh2"], omch2=given["omch2"], omnuh2=omnuh2)
    kept = {k: given[k] for k in ("h", "ns", "sigma_8", "N_eff", "mnu")}
    return {"omega_M_0": matter, "omega_lambda_0": 1 - matter, **densities, **kept, "w0": -1.0, "wa": 0.0}


def read(path) -> Cosmology:
    """The cosmology of one file."""
    given = json.loads(path.read_text())
    try:
        return Cosmology(given["description"], complete(given["parameters"]), given["pk_table"], given.get("fit_table"))
    except (KeyError, ValueError) as error:
        raise ValueError(f"{path.name}: {error}") from error


COSMOLOGIES = {
    path.name.removesuffix(".json"): read(path)
    for path in sorted(resources.files(__name__).iterdir(), key=lambda path: path.name)
    if path.name.endswith(".json")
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
