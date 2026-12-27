"""Check that the linear P(k) table belongs to the cosmology, or rebuild it.

The table's header binds it to the physical densities, the CAMB settings and a
SHA-256 digest of its numbers. Rebuilding needs the optional ``camb`` package
(pip install -e '.[pk]'). A committed table only needs checking.

RadioFisher splits the table into a smooth power P_nobao and a BAO template
f_BAO (radiofisher.spline_pk_nobao). The split smooths a second derivative, so its
last digits move between NumPy and SciPy builds, and with them the last printed
digits of the weakest responses. write_fit saves the split of record beside
the table, with a SHA-256 of each array and the versions that made it;
attach_fit puts those arrays in a cosmology in place of a new split.
"""

import copy
import hashlib
import importlib.metadata
import io
import json
from pathlib import Path

import numpy as np

CACHE_FORMAT = "baonoise-pk-v2"  # the format name the committed table carries
DEFAULT_KMAX_H = 20.0
DEFAULT_NPOINTS = 1400
DEFAULT_AS = 2.1e-9
DEFAULT_TAU = 0.06
NEUTRINO_MASS_DENSITY_EV = 93.04  # Omega_nu h^2 = sum m_nu / 93.04 eV, Planck 2013 XVI Sec. 2.1 (A&A 571, A16)


def physical_densities(cosmo: dict) -> dict:
    """Baryon, cold dark matter and neutrino densities (omega h^2).

    ``omega_M_0`` is the total matter density and covers the massive neutrinos. When
    the explicit ``ombh2``/``omch2``/``omnuh2`` triplet is given, it is used in place of
    the densities derived from ``omega_b_0``, ``omega_M_0``, and ``mnu``.
    """
    explicit = ("ombh2", "omch2", "omnuh2")
    present = [key for key in explicit if key in cosmo]
    if present and len(present) != 3:
        raise ValueError("explicit physical densities are all-or-none")
    if present:
        out = {key: float(cosmo[key]) for key in explicit}
        # the background (RadioFisher) reads omega_M_0, and omega_b_0 is given beside it: both forms must
        # describe one cosmology
        h2 = float(cosmo["h"]) ** 2
        for given, value in (("omega_b_0", out["ombh2"]), ("omega_M_0", sum(out.values()))):
            if given in cosmo and not np.isclose(float(cosmo[given]) * h2, value, rtol=1e-9, atol=0):
                raise ValueError(f"{given} disagrees with the explicit physical densities")
    else:
        h = float(cosmo["h"])
        ombh2 = float(cosmo["omega_b_0"]) * h**2
        omnuh2 = float(cosmo.get("mnu", 0.0)) / NEUTRINO_MASS_DENSITY_EV
        omch2 = float(cosmo["omega_M_0"]) * h**2 - ombh2 - omnuh2
        out = {"ombh2": ombh2, "omch2": omch2, "omnuh2": omnuh2}
    if any(not np.isfinite(v) or v < 0 for v in out.values()):
        raise ValueError(f"unphysical densities: {out}")
    return out


def with_explicit_physical_densities(cosmo: dict) -> dict:
    """Copy a cosmology and attach its density triplet."""
    out = copy.deepcopy(cosmo)
    densities = physical_densities(out)
    out.update(densities)
    out["mnu"] = densities["omnuh2"] * NEUTRINO_MASS_DENSITY_EV
    h2 = float(out["h"]) ** 2
    out["omega_cdm_0"] = densities["omch2"] / h2
    out["omega_nu_0"] = densities["omnuh2"] / h2
    return out


def _canonical_json(value: dict) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def file_sha256(path) -> str:
    return _sha256(Path(path).read_bytes())


def check_supported(cosmo: dict) -> None:
    """The tables are flat LambdaCDM with the fields _request records; refuse any other active field.

    CAMB is run with omk = 0 and its default dark energy (w = -1), so a cosmology with other values would
    get a spectrum that is not its own while its key matched.
    """
    if float(cosmo.get("w0", -1.0)) != -1.0 or float(cosmo.get("wa", 0.0)) != 0.0:
        raise ValueError("the P(k) tables are for a cosmological constant (w0 = -1, wa = 0)")
    if float(cosmo.get("omega_k_0", 0.0)) != 0.0:
        raise ValueError("the P(k) tables are for a flat universe (omega_k_0 = 0)")
    if (
        "omega_lambda_0" in cosmo
        and "omega_M_0" in cosmo
        and not np.isclose(float(cosmo["omega_M_0"]) + float(cosmo["omega_lambda_0"]), 1.0, rtol=0, atol=1e-12)
    ):
        raise ValueError("the P(k) tables are for a flat universe (omega_M_0 + omega_lambda_0 = 1)")


def _request(cosmo: dict, kmax_h: float, npoints: int) -> dict:
    check_supported(cosmo)
    densities = physical_densities(cosmo)
    return {
        "format": CACHE_FORMAT,
        "cosmology": {
            "h": float(cosmo["h"]),
            "ns": float(cosmo["ns"]),
            "sigma_8": float(cosmo["sigma_8"]),
            "N_eff": float(cosmo.get("N_eff", 3.046)),
            "mnu": densities["omnuh2"] * NEUTRINO_MASS_DENSITY_EV,
            **densities,
        },
        "settings": {
            "As": DEFAULT_AS,
            "tau": DEFAULT_TAU,
            "kmax_h_mpc": float(kmax_h),
            "minkh_h_mpc": 1e-4,
            "npoints": int(npoints),
            "redshift": 0.0,
            "nonlinear": False,
            "accurate_massive_neutrino_transfers": False,
            "neutrino_input": "omnuh2_active",
        },
    }


def inspect_pk_cache(path) -> dict:
    """The table's header, after checking both digests."""
    raw = Path(path).read_bytes().split(b"\n", 2)
    if len(raw) != 3:
        raise ValueError(f"{path} has no versioned P(k) header")
    first, second, body = raw[0].decode().strip(), raw[1].decode().strip(), raw[2]
    prefix = "# baonoise-meta "
    if not (first.startswith("# ") and first.endswith("#") and second.startswith(prefix)):
        raise ValueError(f"{path} has no versioned P(k) header")
    meta = json.loads(second[len(prefix) :])
    if meta.get("format") != CACHE_FORMAT:
        raise ValueError(f"unsupported P(k) table format {meta.get('format')!r}")
    if _sha256(body) != meta.get("data_sha256"):
        raise ValueError(f"{path}: the numbers do not match their digest")
    if first[2:-1] != _sha256(_canonical_json(meta).encode()):
        raise ValueError(f"{path}: the header does not match its digest")
    return meta


def cache_matches(path, cosmo: dict, kmax_h: float = DEFAULT_KMAX_H, npoints: int = DEFAULT_NPOINTS) -> bool:
    """True when the table is intact and was built for this cosmology (a cosmology no table supports is refused)."""
    request = _request(cosmo, kmax_h, npoints)
    try:
        meta = inspect_pk_cache(path)
    except (OSError, ValueError, IndexError, UnicodeDecodeError, json.JSONDecodeError):
        return False
    return all(meta.get(key) == value for key, value in request.items())


def build_pk_cache(
    cosmo: dict, path, kmax_h: float = DEFAULT_KMAX_H, npoints: int = DEFAULT_NPOINTS
) -> Path:  # pragma: no cover - needs camb
    """Run CAMB for ``cosmo`` and write a verified table to ``path``."""
    import camb

    cosmo = with_explicit_physical_densities(cosmo)
    densities = physical_densities(cosmo)
    h = cosmo["h"]
    pars = camb.CAMBparams()
    pars.set_cosmology(
        H0=100.0 * h,
        ombh2=densities["ombh2"],
        omch2=densities["omch2"],
        omk=0.0,
        mnu=None,
        omnuh2_active=densities["omnuh2"],
        nnu=cosmo.get("N_eff", 3.046),
        tau=DEFAULT_TAU,
    )
    pars.InitPower.set_params(As=DEFAULT_AS, ns=cosmo["ns"])
    pars.set_matter_power(redshifts=[0.0], kmax=kmax_h, accurate_massive_neutrino_transfers=False)
    pars.NonLinear = camb.model.NonLinear_none
    results = camb.get_results(pars)
    kh, _z, pk = results.get_matter_power_spectrum(minkh=1e-4, maxkh=kmax_h, npoints=npoints)
    renorm = (cosmo["sigma_8"] / results.get_sigma8_0()) ** 2
    stream = io.StringIO(newline="\n")
    np.savetxt(stream, np.column_stack([kh * h, pk[0] * renorm / h**3]))
    body = stream.getvalue().encode()
    meta = {
        **_request(cosmo, kmax_h, npoints),
        "generator": {
            "package": "camb",
            "version": getattr(camb, "__version__", None) or importlib.metadata.version("camb"),
        },
        "data_sha256": _sha256(body),
    }
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(
        f"# {_sha256(_canonical_json(meta).encode())}#\n".encode()
        + f"# baonoise-meta {_canonical_json(meta)}\n".encode()
        + body
    )
    return path


FIT_FORMAT = "rfisher-pk-fit-v1"
FIT_COLUMNS = ("k", "pk", "pk_nobao", "fbao")


def array_sha256(values) -> str:
    """SHA-256 of an array as little-endian float64 bytes."""
    return _sha256(np.ascontiguousarray(values, dtype="<f8").tobytes())


def fit_components(path) -> dict:
    """RadioFisher's split of the P(k) table at path: k, P, P_nobao and f_BAO at the table's k."""
    from .science.bao import radiofisher as rf

    k, pk = np.genfromtxt(path).T
    pk_nobao, fbao = rf.spline_pk_nobao(k, pk)
    return {"k": k, "pk": pk, "pk_nobao": np.asarray(pk_nobao.y), "fbao": np.asarray(fbao.y)}


def write_fit(path, out) -> Path:
    """Save the split of the P(k) table at path (fit_components) to out, with its digests and versions."""
    import platform

    import scipy

    from . import __version__
    from .science.bao.table import _git_commit, _radiofisher_source

    parts = fit_components(path)
    meta = {
        "format": FIT_FORMAT,
        "table": Path(path).name,
        "table_sha256": file_sha256(path),
        "split": "radiofisher.spline_pk_nobao, kref = (0.024, 0.45) Mpc^-1",
        "interpolation": "linear in k, zero outside the table",
        "columns": list(FIT_COLUMNS),
        "sha256": {c: array_sha256(parts[c]) for c in FIT_COLUMNS},
        "made_with": {
            "rfisher": {"version": __version__, "commit": _git_commit(Path(__file__).parent)},
            "radiofisher": _radiofisher_source(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
    }
    stream = io.StringIO(newline="\n")
    np.savetxt(stream, np.column_stack([parts[c] for c in FIT_COLUMNS]), fmt="%.17g")
    out = Path(out)
    out.write_text(f"# {_canonical_json(meta)}\n" + stream.getvalue(), newline="\n")
    return out


def read_fit(path, table) -> dict:
    """The saved split, after checking that it belongs to the P(k) table and that each array matches its digest."""
    lines = Path(path).read_text().split("\n", 1)
    if len(lines) != 2 or not lines[0].startswith("# {"):
        raise ValueError(f"{path} is not a saved P(k) split")
    meta = json.loads(lines[0][2:])
    if meta.get("format") != FIT_FORMAT:
        raise ValueError(f"unsupported P(k) split format {meta.get('format')!r}")
    if meta.get("table_sha256") != file_sha256(table):
        raise ValueError(f"{path} was not made from {table}")
    values = np.loadtxt(io.StringIO(lines[1]))
    parts = {c: np.ascontiguousarray(values[:, i]) for i, c in enumerate(meta["columns"])}
    for c in FIT_COLUMNS:
        if array_sha256(parts[c]) != meta["sha256"][c]:
            raise ValueError(f"{path}: {c} does not match its digest")
    k, pk = np.genfromtxt(table).T
    if not (np.array_equal(parts["k"], k) and np.array_equal(parts["pk"], pk)):
        raise ValueError(f"{path}: k and P differ from the table")
    return dict(parts, meta=meta)


def attach_fit(cosmo: dict, path, table) -> dict:
    """Attach the saved split to cosmo exactly as RadioFisher's load_power_spectrum attaches a new one."""
    from scipy.interpolate import interp1d

    parts = read_fit(path, table)
    cosmo["pk_nobao"] = interp1d(parts["k"], parts["pk_nobao"], kind="linear", bounds_error=False, fill_value=0.0)
    cosmo["fbao"] = interp1d(parts["k"], parts["fbao"], kind="linear", bounds_error=False, fill_value=0.0)
    cosmo["k_in_max"] = np.max(parts["k"])
    cosmo["k_in_min"] = np.min(parts["k"])
    return cosmo
