"""A rough Fisher forecast of fast radio burst (FRB) dispersion measures, written for an FRB expert to tune.

The 21 cm forecast asks how much residual interference a distance measurement tolerates. This module asks the
same question of FRBs: what does interference cost a map of their dispersion measures (DM)? It is a starting
point and has not been reviewed by an FRB expert. Nothing in the 21 cm forecast uses it.

Signal. Bursts behind more electrons have larger DMs, so the DMs of neighboring bursts are correlated. The
angular power spectrum of the DM field is the Limber integral of Sharma et al. (2025, arXiv:2509.05866, Eq. 16),

    C(ell) = integral dchi W(chi)^2 / chi^2 P_ee((ell + 1/2) / chi, z),    W = n_e0 f_d (1 + z) S(z),

with S(z) the fraction of bursts beyond z and P_ee the electron power spectrum. Without redshifts there is a second
term: bursts cluster, and neighbors at one redshift share its mean DM. It adds b_f p(chi) (DM(z) - mean) to W, with p
the burst distribution and b_f the burst bias (compare Raikman et al. 2026, arXiv:2607.26135, Eq. 7). Nearer than the
mean it is negative and partly cancels the electrons: a clump raises the DM behind it but also holds low-DM bursts.

Noise. Each burst also carries scatter that its neighbors do not share, so the noise is white in ell:

    N = (sigma_field^2 + sigma_host^2 / (1 + zbar)^2 + sigma_z^2) / n,    n bursts per steradian.

The first two terms are Sharma et al.'s Eq. 22. The last is the spread of the mean DM over the burst redshifts.
It counts only when the redshifts are unknown (Raikman et al., Eq. 23), and then it dominates.

Fisher matrix. F_ij = sum over ell of (2 ell + 1) f_sky / 2 dC/dtheta_i dC/dtheta_j / (C + N)^2 (their Eqs. 24 and
33). The parameters are lnA, the log amplitude of C(ell), which measures (Omega_b h f_d)^2; lnk, the log of the
feedback cutoff k_cut; and lnN, the log of the noise level.

Interference enters in two places:

    lost bursts    A search sums the band, so masking a share x of it lowers the signal-to-noise ratio of every
                   burst by (1 - x)^(1/2) and the number above threshold by (1 - x)^(slope / 2) (burst_fraction).
    residual       Interference left in the data adds scatter to the DMs, a power in C(ell) (pc^2 cm^-6 sr).
                   Scatter of s pc/cm^3 per burst, independent between bursts, is the flat template s^2 / n.

What an expert should check first:

    1. The burst counts, sky fractions and redshift distributions in SURVEYS.
    2. The feedback model, one exponential cutoff k_cut in place of a halo model with gas, and the burst bias.
    3. The host scatter, one Gaussian width for every burst; hosts are closer to log-normal.
    4. The loss model: a flat burst spectrum, one slope of the counts, no threshold change with DM or width.
    5. The residual model: how interference left in the data moves a fitted DM, and whether it is white in ell.
    6. ell below about 10, where the Limber integral and the survey window both fail.
    7. The CHIME case. Without burst clustering, feedback or localization error the standard signal is about 1.2
       standard deviations here, and the noise matches catalogs whose DMs are shuffled among the positions. Wang et al.
       (arXiv:2607.04106) report about 2.8, for a best-fit curve about 1.9 times the standard signal plus a white term.
"""

from typing import NamedTuple

import numpy as np
from scipy import constants
from scipy.integrate import trapezoid
from scipy.optimize import brentq

from . import cosmologies
from .science.bao import tolerance

UNITS = "pc^2 cm^-6 sr"
PARAMETERS = ("lnA", "lnk", "lnN")
REDSHIFTS = np.linspace(1e-3, 6.0, 1500)  # the line-of-sight grid


class Model(NamedTuple):
    """The electrons. Every value is an assumption to tune."""

    f_d: float = 0.9  # fraction of the baryons that is diffuse and ionized
    k_cut: float = 1.6  # feedback cutoff [h/Mpc], electrons follow matter times exp(-k / k_cut) (arXiv:2607.26135)
    b_f: float = 2.4  # bias of the bursts, the value arXiv:2607.26135 takes from CHIME
    chi_e: float = 0.877  # electrons per nucleon, 1 - Y_He / 2


class Survey(NamedTuple):
    """One burst sample. Every value is an assumption to tune."""

    description: str
    bursts: float  # number of bursts in the sample
    f_sky: float  # fraction of the sky it covers; for uneven coverage the effective one, f_sky <n>^2 / <n^2>
    redshifts_known: bool  # True if every burst has a host redshift
    ell: tuple[int, int] = (10, 1000)
    alpha: float = 3.5  # redshift distribution z^2 exp(-alpha z)
    sigma_host: float = 90.0  # scatter of the host DM in the host frame [pc/cm^3]
    ell_localization: float = np.inf  # C(ell) falls as exp(-ell^2 / ell_localization^2)
    slope: float = 1.5  # counts N(> S) ~ S^-slope
    scatter: float | None = None  # measured rms of the DMs [pc/cm^3], in place of the modeled one


# fmt: off
SURVEYS = {
    # arXiv:2509.05866, Table 1: the published case this module is checked against
    "sharma": Survey("Sharma et al. 2025, 10^4 bursts", 1e4, 0.35, True, ell=(1, 500)),
    # arXiv:2607.04106: 3455 non-repeating bursts of CHIME/FRB Catalog 2, ell 10 to 1000. The scatter is printed in
    # arXiv:2604.05093. Declinations above -10 deg cover 0.59 of the sky, and close pairs of these bursts are 2.6 times
    # as common as on an evenly covered sky. The localization, about 0.2 deg, is a guess
    "chime": Survey(
        "CHIME/FRB Catalog 2, no redshifts", 3455, 0.59 / 2.6, False, ell_localization=300.0, scatter=419.0
    ),
    # arXiv:2607.26135, Table 1: 20,000 bursts over the sky shared with Euclid
    "chord": Survey("CHORD, all redshifts known", 2e4, 0.3, True),
    "chord-no-z": Survey("CHORD, no redshifts", 2e4, 0.3, False),
}
# fmt: on


def halofit(k: np.ndarray, linear: np.ndarray, omega_m: float) -> np.ndarray:
    """The nonlinear matter power of Takahashi et al. (2012, arXiv:1208.2701, Appendix) from the linear one.

    ``linear`` is P(k) [Mpc^3] on the increasing grid ``k`` [Mpc^-1] at one redshift, and ``omega_m`` the matter
    fraction there (a cosmological constant is assumed). Where the field is linear on every scale of the grid, the
    linear power is returned.
    """
    lnk = np.log(k)
    delta = k**3 * linear / (2 * np.pi**2)

    def moments(ln_r):
        y2 = (k * np.exp(ln_r)) ** 2
        w = delta * np.exp(-y2)
        s = trapezoid(w, lnk)
        d1 = trapezoid(-2 * y2 * w, lnk) / s
        d2 = trapezoid((4 * y2**2 - 4 * y2) * w, lnk) / s - d1**2
        return s, d1, d2  # sigma^2, d ln sigma^2 / d ln R and its derivative

    low, high = -np.log(k[-1]) + 1.0, -np.log(k[0]) - 1.0
    if moments(low)[0] <= 1:
        return linear.copy()
    ln_r = brentq(lambda x: np.log(moments(x)[0]), low, high)
    _, d1, d2 = moments(ln_r)
    n, c = -3 - d1, -d2
    a_n = 10 ** (1.5222 + 2.8553 * n + 2.3706 * n**2 + 0.9903 * n**3 + 0.2250 * n**4 - 0.6038 * c)
    b_n = 10 ** (-0.5642 + 0.5864 * n + 0.5716 * n**2 - 1.5474 * c)
    c_n = 10 ** (0.3698 + 2.0404 * n + 0.8161 * n**2 + 0.5869 * c)
    gamma = 0.1971 - 0.0843 * n + 0.8460 * c
    alpha = abs(6.0835 + 1.3373 * n - 0.1959 * n**2 - 5.5274 * c)
    beta = 2.0379 - 0.7354 * n + 0.3157 * n**2 + 1.2490 * n**3 + 0.3980 * n**4 - 0.1682 * c
    nu = 10 ** (5.2105 + 3.6902 * n)
    y = k * np.exp(ln_r)
    quasi = delta * (1 + delta) ** beta / (1 + alpha * delta) * np.exp(-(y / 4 + y**2 / 8))
    halo = a_n * y ** (3 * omega_m**-0.0307)
    halo /= 1 + b_n * y ** (omega_m**-0.0585) + (c_n * omega_m**0.0743 * y) ** (3 - gamma)
    halo /= 1 + nu / y**2
    return (quasi + halo) * 2 * np.pi**2 / k**3


class Field(NamedTuple):
    """The line-of-sight integrals that do not depend on the number of bursts."""

    ell: np.ndarray
    signal: np.ndarray  # C(ell)
    dlnk: np.ndarray  # dC / d ln k_cut
    sigma_field: float  # rms of the DM field [pc/cm^3]
    sigma_z: float  # spread of the mean DM over the burst redshifts [pc/cm^3]
    z_mean: float


def field(survey: Survey, model: Model = Model(), cosmo: dict | None = None) -> Field:  # noqa: B008 an immutable default
    """The DM field of ``survey``: its power spectrum, the derivative in the cutoff and its variances."""
    cosmo = cosmologies.cosmology(frozen=True) if cosmo is None else cosmo
    hubble, distance, growth, _ = cosmologies.background(cosmo)
    z, h = REDSHIFTS, cosmo["h"]
    chi = distance(z)
    # electrons per cm^3 today, then the mean DM per comoving Mpc
    critical = 3 * (100 * h * constants.kilo / (constants.mega * constants.parsec)) ** 2 / (8 * np.pi * constants.G)
    electrons = cosmo["omega_b_0"] * critical / constants.m_p * model.chi_e * constants.centi**3
    per_mpc = electrons * model.f_d * (1 + z) * constants.mega
    counts = z**2 * np.exp(-survey.alpha * z)
    counts /= trapezoid(counts, z)
    cumulative = np.r_[0, np.cumsum((counts[1:] + counts[:-1]) / 2 * np.diff(z))]
    window = per_mpc * (1 - cumulative / cumulative[-1])

    k = cosmo["pk_nobao"].x
    k = k[(k > 0) & (cosmo["pk_nobao"](k) > 0)]
    today = cosmo["pk_nobao"](k) * (1 + cosmo["fbao"](k))
    omega_m = cosmo["omega_M_0"] * (1 + z) ** 3 * (100 * h / hubble(z)) ** 2
    power = np.array([halofit(k, today * g**2, om) for g, om in zip(growth(z), omega_m, strict=True)])

    mean_dm = np.r_[0, np.cumsum((per_mpc[1:] + per_mpc[:-1]) / 2 * np.diff(chi))]
    average = trapezoid(counts * mean_dm, z)
    clustered = np.zeros_like(z)
    if not survey.redshifts_known:
        clustered = model.b_f * counts * np.gradient(z, chi) * (mean_dm - average)

    ell = np.arange(survey.ell[0], survey.ell[1] + 1)
    wide = np.unique(np.geomspace(1, 3e4, 120).astype(int))

    def limber(multipoles, sources, derivative=False):
        """C(ell), or its derivative in ln k_cut, of the electrons plus the clustered ``sources``."""
        out = np.empty(len(multipoles))
        for i, multipole in enumerate(multipoles):
            kz = (multipole + 0.5) / chi
            matter = np.array([np.interp(q, k, row, left=0.0, right=0.0) for q, row in zip(kz, power, strict=True)])
            cut = kz / (model.k_cut * h)
            electron = window * np.exp(-cut)
            kernel = electron + sources
            kernel = 2 * kernel * electron * cut if derivative else kernel**2
            out[i] = trapezoid(kernel / chi**2 * matter, chi)
        return out

    blur = np.exp(-((ell / survey.ell_localization) ** 2))
    return Field(
        ell=ell,
        signal=limber(ell, clustered) * blur,
        dlnk=limber(ell, clustered, derivative=True) * blur,
        sigma_field=float(np.sqrt(trapezoid(wide * limber(wide, 0.0), wide) / (2 * np.pi))),
        sigma_z=float(np.sqrt(trapezoid(counts * (mean_dm - average) ** 2, z))),
        z_mean=float(trapezoid(counts * z, z)),
    )


def burst_fraction(lost_band: float, slope: float = 1.5) -> float:
    """The share of the bursts a search still finds with the share ``lost_band`` of its band masked."""
    if not 0 <= lost_band < 1:
        raise ValueError("the lost share of the band must be at least 0 and below 1")
    return float((1 - lost_band) ** (slope / 2))


def lost_band(channels, receiver_mhz: tuple[float, float] = (400.0, 800.0), kept=None) -> float:
    """The share of the receiver's band that masking ``channels`` (rfisher.bands.Band) removes.

    ``kept`` gives the kept fraction of each channel's time, zero by default. The average over time stands in for the
    band at the time of each burst.
    """
    low, high = receiver_mhz
    kept = [0.0] * len(channels) if kept is None else list(kept)
    overlap = [max(0.0, min(b.high_mhz, high) - max(b.low_mhz, low)) for b in channels]
    return float(sum(w * (1 - f) for w, f in zip(overlap, kept, strict=True)) / (high - low))


def density(survey: Survey, lost: float = 0.0) -> float:
    """Bursts per steradian with the share ``lost`` of the band masked."""
    return survey.bursts * burst_fraction(lost, survey.slope) / (4 * np.pi * survey.f_sky)


def noise(survey: Survey, dm: Field, lost: float = 0.0) -> float:
    """The white noise N of the DM field [pc^2 cm^-6 sr]."""
    variance = dm.sigma_field**2 + (survey.sigma_host / (1 + dm.z_mean)) ** 2
    if not survey.redshifts_known:
        variance += dm.sigma_z**2
    if survey.scatter is not None:
        variance = survey.scatter**2
    return variance / density(survey, lost)


def flat(ell: np.ndarray) -> np.ndarray:
    """A residual that scatters each burst independently: one at every ell."""
    return np.ones(np.shape(ell))


def forecast(
    survey: Survey,
    dm: Field,
    *,
    lost: float = 0.0,
    residual=flat,
    fitted: tuple[str, ...] = ("lnA",),
    noise_level: float | None = None,
) -> dict:
    """The errors of the fitted parameters and the residual power that shifts lnA by one of its errors.

    ``dm`` is field(survey). ``residual`` is the residual's shape in ell. ``noise_level`` replaces noise().
    """
    unknown = set(fitted) - set(PARAMETERS)
    if unknown or "lnA" not in fitted:
        raise ValueError(f"fit lnA and any of {PARAMETERS[1:]}, not {tuple(fitted)}")
    n = noise(survey, dm, lost) if noise_level is None else float(noise_level)
    weight = (2 * dm.ell + 1) * survey.f_sky / 2 / (dm.signal + n) ** 2
    rows = {"lnA": dm.signal, "lnk": dm.dlnk, "lnN": np.full(dm.ell.shape, n)}
    d = np.array([rows[p] for p in fitted])
    F = (d * weight) @ d.T
    B = (d * weight) @ residual(dm.ell)
    t = tolerance.target_tolerance(F, list(fitted), {"lnA": 1.0}, fitted=fitted, bias_projection=B)
    per_sr = density(survey, lost)
    return {
        "fisher": F,
        "names": tuple(fitted),
        "noise": n,
        "bursts": survey.bursts * burst_fraction(lost, survey.slope),
        "detection": float(np.sqrt(np.sum(weight * dm.signal**2))),
        "sigma_lnA": t["sigma"],
        "a_tol": t["a_tol"],
        "scatter_tol": float(np.sqrt(t["a_tol"] * per_sr)),  # the same limit as DM scatter per burst [pc/cm^3]
    }


def main() -> None:
    """Print the forecast of every survey with no channel masked and with all 23 DTV channels masked."""
    from .bands import channel

    dtv = lost_band([channel(c) for c in range(14, 37)])
    print("A rough forecast, not reviewed by an FRB expert (see the docstring of rfisher.frb).")
    print(f"{'survey':12s} {'band lost':>9s} {'bursts':>7s} {'S/N':>6s} {'error on A':>10s} {'DM scatter limit':>17s}")
    for name, survey in SURVEYS.items():
        dm = field(survey)
        for lost in (0.0, dtv):
            r = forecast(survey, dm, lost=lost)
            print(
                f"{name:12s} {100 * lost:8.1f}% {r['bursts']:7.0f} {r['detection']:6.2f} "
                f"{100 * r['sigma_lnA']:9.1f}% {r['scatter_tol']:10.0f} pc/cm^3"
            )


if __name__ == "__main__":
    main()
