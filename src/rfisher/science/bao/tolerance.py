"""Convert a channel's clean Fisher matrix and residual response into a tolerance.

The fitted parameters are the BAO amplitude A, the damping variance
s_NL = sigma_nl**2 (Mpc squared), the dilations alpha_perp and alpha_par,
f sigma_8, and b sigma_8. The other parameters are held at their fiducial
values. The fitted block is inverted to obtain the clean covariance C.
The extra '_Pres' column B gives the residual's projection onto each
parameter, so C B is the first-order bias for unit additive power in mK^2.

Next, the two dilations give the volume-averaged distance used by the
CHIME Overview:

    ln alpha_V = 2/3 ln alpha_perp + 1/3 ln alpha_par
    sigma_dv = sqrt(w C w), where w = (2/3, 1/3) on the dilations
    response_dv = (w . bias) / sigma_dv, per unit additive power
    a_tol = zeta / |response_dv|

At a_tol, the modeled bias equals zeta clean standard deviations (by
default zeta = 1, one). Since alpha_V = D_V_fid / D_V, the physical
distance shift has the opposite sign,
delta ln D_V / sigma_dv = -a * response_dv. Schema v3 stores the
ln(alpha_V) projection in bias_dv_per_unit_a.

target_tolerance gives the same tolerance for any linear combination of
fitted parameters. It also accepts the projection B from another Fisher
code in place of the '_Pres' column. tolerance also gives each fitted
parameter's clean error, its first-order shift per unit power and their
ratio ("parameters").

Both take damping_information, a Gaussian prior on s_NL (Mpc^-4) that stands
for the rest of the survey, which shares s_NL with the channel (damping.py).
Zero fits s_NL on the channel alone.
"""

import numpy as np

from .results import summarize_fisher

FITTED = ("A", "s_NL", "aperp", "apar", "fs8", "bs8")
DILATIONS = ("aperp", "apar")
DV_WEIGHTS = np.array([2 / 3, 1 / 3])
RESIDUAL = "_Pres"
TARGETS = {"dv": {"aperp": 2 / 3, "apar": 1 / 3}, "aperp": {"aperp": 1.0}, "apar": {"apar": 1.0}, "fs8": {"fs8": 1.0}}


def check_zeta(zeta) -> float:
    """The error budget zeta, refused unless it is a finite, positive number."""
    if isinstance(zeta, bool) or not isinstance(zeta, (int, float)) or not np.isfinite(zeta) or zeta <= 0:
        raise ValueError(f"zeta must be a finite, positive number, not {zeta!r}")
    return zeta


def target_weights(target) -> dict:
    """The weights of a target: a name in TARGETS or a mapping of fitted parameter to coefficient."""
    if isinstance(target, str):
        if target not in TARGETS:
            raise ValueError(f"unknown target {target!r}; choose one of {', '.join(TARGETS)} or give the weights")
        return dict(TARGETS[target])
    return dict(target)


def real_array(values, label: str) -> np.ndarray:
    """values as floats, refused when the raw input is masked, complex, not numeric or not finite.

    The checks look at the input as given, before any conversion could drop an
    imaginary part or a mask.
    """
    if isinstance(values, np.ma.MaskedArray):
        raise TypeError(f"{label} is a masked array; fill or remove the masked entries first")
    raw = np.asarray(values)
    if np.iscomplexobj(raw):
        raise ValueError(f"{label} must be real")
    if not (np.issubdtype(raw.dtype, np.integer) or np.issubdtype(raw.dtype, np.floating)):
        raise ValueError(f"{label} must be numeric")
    out = np.asarray(raw, dtype=float)
    if not np.isfinite(out).all():
        raise ValueError(f"{label} must be finite")
    return out


def real_matrix(F, names, label: str = "Fisher matrix") -> np.ndarray:
    """F as a float matrix, square in the unique names (real_array checks the entries)."""
    names = list(names)
    if len(set(names)) != len(names):
        raise ValueError(f"the names of the {label} repeat")
    out = real_array(F, label)
    if out.shape != (len(names), len(names)):
        raise ValueError(f"the {label} has shape {out.shape}, not {len(names)} x {len(names)} as its names")
    return out


def with_damping_prior(F: np.ndarray, names, information: float) -> np.ndarray:
    """A copy of F with a Gaussian prior of the given information (Mpc^-4) on s_NL.

    Zero information returns the copy unchanged, so a matrix from another
    Fisher code needs no parameter named s_NL.
    """
    if not np.isfinite(information) or information < 0:
        raise ValueError("damping prior information must be finite and nonnegative")
    out = np.array(real_matrix(F, names), dtype=float, copy=True)
    if information == 0:
        return out
    names = list(names)
    if "s_NL" not in names:
        raise ValueError("a damping prior needs the parameter s_NL among the matrix names")
    i = names.index("s_NL")
    out[i, i] += information
    return out


def target_tolerance(
    F: np.ndarray,
    names: list,
    weights,
    fitted=FITTED,
    *,
    residual=RESIDUAL,
    bias_projection=None,
    damping_information: float = 0.0,
    zeta: float = 1.0,
) -> dict:
    """Clean error, bias, response and tolerance of sum(weights[p] * p) over fitted parameters.

    weights is a name in TARGETS or a mapping of fitted parameter to
    coefficient. B comes from the residual column of F or, for another
    Fisher code, from bias_projection in the order of names. The tolerance
    is the power that shifts the target by zeta clean errors.
    """
    fitted = tuple(fitted)
    check_zeta(zeta)
    weights = target_weights(weights)
    if not weights:
        raise ValueError("the target needs at least one weighted parameter")
    unknown = set(weights) - set(fitted)
    if unknown:
        raise ValueError(f"target parameters {sorted(unknown)} are not fitted")
    F = with_damping_prior(F, names, damping_information)
    if bias_projection is not None:
        bias_projection = real_array(bias_projection, "bias_projection")
    result = summarize_fisher(F, names, fitted, residual=residual, bias_projection=bias_projection)
    if result.bias is None:
        raise ValueError("the tolerance requires a residual bias projection")
    vector = np.array([float(weights.get(p, 0.0)) for p in fitted])
    if not np.isfinite(vector).all():
        raise ValueError("target weights must be finite")
    peak = float(np.max(np.abs(vector)))
    if peak == 0:
        raise ValueError("the target needs at least one nonzero weight")
    # Project the weights scaled by a power of two into [0.5, 1), then undo the scale: exact in floating
    # point, so weights of any size give the same response and no overflow.
    scale = float(np.ldexp(1.0, -int(np.frexp(peak)[1])))
    target = result.project(vector * scale, ("target",))
    sigma, bias = float(target.sigma[0]) / scale, float(target.bias[0]) / scale
    response = bias / sigma
    return {
        "weights": {p: float(w) for p, w in weights.items()},
        "sigma": sigma,
        "bias_per_unit_a": bias,
        "response": response,
        "a_tol": float(zeta / abs(response)) if response else float("inf"),
        "condition": result.condition,
    }


def tolerance(F: np.ndarray, names: list, damping_information: float = 0.0, zeta: float = 1.0) -> dict:
    """Clean D_V uncertainty, signed dilation projection, response and tolerance (zeta errors), and each fitted
    parameter's clean error, first-order shift per unit power and response ("parameters")."""
    check_zeta(zeta)
    F = with_damping_prior(F, names, damping_information)
    result = summarize_fisher(F, names, FITTED, residual=RESIDUAL)
    if result.bias is None:
        raise ValueError("the DTV tolerance requires a residual bias projection")
    dilation_indices = [FITTED.index(p) for p in DILATIONS]
    dilation_projection = np.eye(len(FITTED))[dilation_indices]
    dilations = result.project(dilation_projection, DILATIONS)
    distance = result.project(DV_WEIGHTS @ dilation_projection, ("ln_alpha_V",))
    sigma_dv = float(distance.sigma[0])
    bias_ln_alpha_v = float(distance.bias[0])
    response_dv = bias_ln_alpha_v / sigma_dv
    return {
        "sigma_dv": sigma_dv,
        "bias_dv_per_unit_a": bias_ln_alpha_v,
        "response_dv": response_dv,
        "a_tol": float(zeta / abs(response_dv)) if response_dv else float("inf"),
        "dilations": {
            "sigma": dilations.sigma.tolist(),
            "bias_per_unit_a": dilations.bias.tolist(),
            "response": (dilations.bias / dilations.sigma).tolist(),
            "covariance": dilations.covariance.tolist(),
            "correlation": float(dilations.covariance[0, 1] / np.prod(dilations.sigma)),
        },
        "parameters": {
            p: {"sigma": float(s), "bias_per_unit_a": float(b), "response": float(b / s)}
            for p, s, b in zip(FITTED, result.sigma, result.bias, strict=True)
        },
        "condition": result.condition,
    }
