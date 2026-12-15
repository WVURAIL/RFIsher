"""The fixed forecast inputs. A new cosmology, telescope or anchor means a new table.

    cosmology   a named fiducial with its linear P(k) table:
                cmbspa2026  the default: SPT-3G + ACT + Planck CMB,
                            lensing and DESI DR2 BAO (Omori et al. 2026,
                            arXiv:2608.31136v1, Table 8, posterior means, flat LambdaCDM)
                planck2018  the CHIME Overview's (Planck 2018 CMB only), used to
                            reproduce the Overview forecast
    experiment  CHIME as in the CHIME Overview, for one retained year, on the
                inter-cylinder baselines CHIME's analyses use (the default) or on
                all baselines, as the Overview's forecast does (baselines.py)

A telescope is plain data: a dict of the keys radiofisher/chime.py documents
(the geometry, T_sys(z), the survey band, area and channel width, and the n(x)
baseline-density file). TELESCOPES names each one and EXPERIMENTS holds it;
another telescope is one more entry in both.

Everything but the cosmological parameters (HI models, s_NL, the growth
index, the experiment) is the CHIME Overview's in every cosmology.
"""
import copy
import math
from importlib import resources

from scipy.constants import Julian_year, hour, mega

from . import baselines as _baselines
from . import pk_cache
from . import radiofisher as rf

RETAINED_HOURS = Julian_year / hour  # one retained (Julian) year of kept data, 8766 h
DEFAULT_COSMOLOGY = "cmbspa2026"
COSMOLOGY_NAMES = {"cmbspa2026": "SPT-3G + ACT + Planck CMB with DESI DR2 BAO (Omori et al. 2026)",
                   "planck2018": "Planck 2018, as in the CHIME Overview"}
CMBSPA2026 = {"h": 0.6832, "ombh2": 0.022506, "omch2": 0.11755, "sigma_8": 0.8117, "ns": 0.9742, "mnu": 0.06}
PK_TABLES = {"planck2018": "pk_planck2018.dat", "cmbspa2026": "pk_cmbspa2026.dat"}
FIT_TABLES = {"cmbspa2026": "pk_cmbspa2026_fit.dat"}   # the split of record (pk_cache.write_fit)
PK_TABLE = PK_TABLES[DEFAULT_COSMOLOGY]
BASELINES = ("inter-cylinder", "all")
DEFAULT_BASELINES = "inter-cylinder"
TELESCOPES = {"chime": "CHIME (CHIME Overview)"}
EXPERIMENTS = {"chime": rf.chime.CHIME}   # the telescope descriptions, before the retained hours are set
DEFAULT_TELESCOPE = "chime"


def pk_table_path(name: str = DEFAULT_COSMOLOGY):
    return resources.files("rfisher.data").joinpath(PK_TABLES[name])


def parameters(name: str = DEFAULT_COSMOLOGY) -> dict:
    """The named fiducial's parameters, without its power spectrum."""
    cosmo = copy.deepcopy(rf.chime.cosmo)
    if name == "cmbspa2026":
        c = dict(CMBSPA2026)
        c["omnuh2"] = c["mnu"] / pk_cache.NEUTRINO_MASS_DENSITY_EV
        h2 = c["h"] ** 2
        c["omega_b_0"], c["omega_cdm_0"], c["omega_nu_0"] = c["ombh2"] / h2, c["omch2"] / h2, c["omnuh2"] / h2
        c["omega_M_0"] = c["omega_b_0"] + c["omega_cdm_0"] + c["omega_nu_0"]
        c["omega_lambda_0"] = 1 - c["omega_M_0"]
        cosmo.update(c, w0=-1.0, wa=0.0)
    elif name != "planck2018":
        raise ValueError(f"unknown cosmology {name!r}; choose one of {sorted(PK_TABLES)}")
    return pk_cache.with_explicit_physical_densities(cosmo)


def fit_table_path(name: str = DEFAULT_COSMOLOGY):
    if name not in FIT_TABLES:
        raise ValueError(f"no saved P(k) split for {name!r}; one exists for {sorted(FIT_TABLES)}")
    return resources.files("rfisher.data").joinpath(FIT_TABLES[name])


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
        raise ValueError(f"{path} was not built for this cosmology; rebuild it with "
                         "rfisher.pk_cache.build_pk_cache (needs the optional camb)")
    if frozen:
        return pk_cache.attach_fit(cosmo, fit_table_path(name), path)
    return rf.load_power_spectrum(cosmo, str(path))


def experiment(hours: float = RETAINED_HOURS, baselines: str = DEFAULT_BASELINES,
               telescope: str = DEFAULT_TELESCOPE) -> dict:
    """The telescope, by default CHIME as in the CHIME Overview, observing for ``hours`` of retained data.

    ``baselines`` is "inter-cylinder" (the default, since CHIME's analyses drop the
    intra-cylinder pairs) or "all" (every pair of the as-built array, as the Overview's
    forecast uses). Both are tables in meters (rfisher.baselines).
    """
    if telescope not in TELESCOPES:
        raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)}")
    if baselines not in BASELINES:
        raise ValueError(f"unknown baselines {baselines!r}; choose one of {BASELINES}")
    if not math.isfinite(hours) or hours <= 0:
        raise ValueError("retained hours must be finite and positive")
    expt = copy.deepcopy(EXPERIMENTS[telescope])
    expt["ttot"] = hours * hour * mega
    if telescope == "chime" and baselines == "inter-cylinder":
        expt["n(d)"] = str(_baselines.inter_file())
    return expt


def baselines_used(telescope: str = DEFAULT_TELESCOPE, baselines: str = DEFAULT_BASELINES) -> str:
    """The baseline selection experiment() gives a telescope: only CHIME has an inter-cylinder one."""
    return baselines if telescope == "chime" else "all"


def describe(telescope: str = DEFAULT_TELESCOPE, baselines: str = DEFAULT_BASELINES) -> str:
    """The experiment as a table records it."""
    if telescope not in TELESCOPES:
        raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)}")
    if baselines_used(telescope, baselines) == "all":
        return TELESCOPES[telescope] + ", all baselines"
    return TELESCOPES[telescope] + ", inter-cylinder baselines only"


def background(cosmo: dict):
    """H(z), r(z), D(z), f(z) for the forecast."""
    return rf.background_evolution_splines(cosmo)
