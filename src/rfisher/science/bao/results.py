"""The seam between a backend and the studies: what a backend returns, and how a Fisher matrix is reduced.

A backend turns a channel and a residual into a Fisher matrix. The seam is
plain functions and plain data, with no framework:

    backend(band, template, telescope) -> BackendResult
        band       an rfisher.bands.Band, the channel's frequency range
        template   the interferer: f(k, mu, cn, cs) -> residual power at each mode (rfisher.residual)
        telescope  a name in rfisher.telescopes.TELESCOPES or an rfisher.telescopes.Telescope (a
                   telescope file, read); telescopes.experiment(telescope=telescope) gives its plain
                   description (a dict)

A table in another cosmology than the default also passes cosmology=, a name in
rfisher.cosmologies.COSMOLOGIES or an rfisher.cosmologies.Cosmology (a cosmology file, read);
cosmologies.cosmology(cosmology) gives the fiducial. A backend that takes no cosmology keyword
forecasts in its own cosmology only, and the table refuses another for it.

A backend is a module-level function (importable by name, so worker
processes started by spawn or forkserver can load it). It returns a dict
with the keys of BackendResult:

    F              the Fisher matrix with a '_Pres' row and column, the residual's projection
    names          the parameter names of F
    z_center       the redshift the bin is evaluated at
    normalization  the amplitude normalization of the template, or None
    declaration    a dict with the keys DECLARED: what the backend computes (model), the units of the
                   template amplitude (power_units), where the forecast is valid (support) and how it
                   integrates (quadrature, or None); a table records these

rfisher.science.bao.forecast registers the backends; rfisher.science.bao.forecast.radiofisher is the
default. summarize_fisher below reduces any backend's matrix to a clean
covariance and a first-order bias, and rfisher.science.bao.tolerance turns that into the
residual limit of the channel.
"""

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from typing import Any, TypedDict

import numpy as np
from numpy.typing import ArrayLike

DECLARED = ("model", "power_units", "support", "quadrature")


class BackendResult(TypedDict):
    """What a backend returns for one channel (the module docstring describes each key)."""

    F: np.ndarray
    names: list[str]
    z_center: float
    normalization: dict | None
    declaration: dict


# backend(band, template, telescope): band is an rfisher.bands.Band, template a residual template
# (rfisher.residual.Template) and telescope a name in rfisher.telescopes.TELESCOPES or an rfisher.telescopes.Telescope
type Backend = Callable[[Any, Callable[..., np.ndarray], Any], BackendResult]


def _names(values: Iterable[str], label: str) -> tuple[str, ...]:
    if isinstance(values, str):
        raise TypeError(f"{label} must be a sequence of names")
    values = tuple(values)
    if not values or any(not isinstance(v, str) or not v for v in values):
        raise ValueError(f"{label} must contain nonempty string names")
    if len(set(values)) != len(values):
        raise ValueError(f"{label} must be unique")
    return values


SYMMETRY_TOLERANCE = 1e-10  # largest asymmetry accepted after diagonal normalization


def _real_array(values, label):
    if np.ma.is_masked(values):
        raise ValueError(f"{label} has masked entries")
    raw = np.asarray(values)
    if np.iscomplexobj(raw):
        raise ValueError(f"{label} must be real")
    try:
        array = np.asarray(raw, dtype=float)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{label} must be numeric and real") from error
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{label} must be finite")
    return array


@dataclass(frozen=True)
class ProjectedResult:
    """Bias and covariance of derived quantities in the supplied order."""

    names: tuple[str, ...]
    covariance: np.ndarray
    bias: np.ndarray | None

    @property
    def sigma(self) -> np.ndarray:
        """Marginal standard deviation of each quantity, in the units of its parameter."""
        return np.sqrt(np.diag(self.covariance))


@dataclass(frozen=True)
class FisherResult:
    """A fitted block, its clean covariance, and its first-order residual bias.

    bias_projection is B; bias is the solved shift F^-1 B. Both are None
    when no residual was supplied. sigma describes statistical uncertainty,
    not uncertainty on the residual model.
    """

    names: tuple[str, ...]
    fisher: np.ndarray
    covariance: np.ndarray
    bias_projection: np.ndarray | None
    bias: np.ndarray | None
    condition: float

    @property
    def sigma(self) -> np.ndarray:
        """Marginal standard deviation of each quantity, in the units of its parameter."""
        return np.sqrt(np.diag(self.covariance))

    def project(self, jacobian: ArrayLike, names: Iterable[str]) -> ProjectedResult:
        """Propagate covariance and bias through a caller-supplied Jacobian.

        Columns follow self.names; rows follow the output names. A 1-D
        Jacobian represents one derived quantity, evaluated at the fiducial.
        """
        names = _names(names, "projected names")
        jacobian = _real_array(jacobian, "jacobian")
        if jacobian.ndim == 1:
            jacobian = jacobian[None, :]
        if jacobian.shape != (len(names), len(self.names)):
            raise ValueError("jacobian shape must match output and fitted names")
        covariance = jacobian @ self.covariance @ jacobian.T
        bias = None if self.bias is None else jacobian @ self.bias
        if not np.isfinite(covariance).all() or (bias is not None and not np.isfinite(bias).all()):
            raise ValueError("the projected covariance or bias is not finite")
        return ProjectedResult(names, covariance, bias)


def summarize_fisher(
    F: ArrayLike,
    names: Iterable[str],
    parameters: Iterable[str],
    *,
    residual: str | None = "_Pres",
    bias_projection: ArrayLike | None = None,
    max_condition: float = 1e8,
) -> FisherResult:
    """Return clean covariance and first-order bias for selected parameters.

    Omitted parameters are held fixed. Included nuisance parameters are
    marginalized when reading the relevant covariance submatrix or projection.
    B is read from the residual column, or supplied as bias_projection in the
    complete input names order. These two forms are mutually exclusive.
    The residual is never fitted. The condition limit applies after diagonal
    normalization, independently of positive changes of parameter units.
    Symmetry is checked on the same scale: the normalized fitted block, and
    the residual row against its column, must agree to SYMMETRY_TOLERANCE.
    The matrix is not symmetrized: the condition check and the solve read the
    supplied block, whose two triangles then agree to that tolerance.
    """
    names = _names(names, "matrix names")
    parameters = _names(parameters, "fitted parameters")
    matrix = _real_array(F, "Fisher matrix")
    if matrix.shape != (len(names), len(names)):
        raise ValueError("Fisher matrix shape must match matrix names")
    if residual is not None and (not isinstance(residual, str) or not residual):
        raise ValueError("residual must be a nonempty name or None")
    if residual is not None and residual in parameters:
        raise ValueError("the residual projection is not a fitted parameter")
    missing = set(parameters) - set(names)
    if missing:
        raise ValueError(f"unknown fitted parameters: {sorted(missing)}")
    if not np.isfinite(max_condition) or max_condition < 1:
        raise ValueError("max_condition must be finite and at least one")
    indices = [names.index(name) for name in parameters]
    fitted = matrix[np.ix_(indices, indices)]
    diagonal = np.diag(fitted)
    if np.any(diagonal <= 0):
        raise ValueError("a fitted parameter has no positive information")
    scale = np.sqrt(diagonal)
    scaled = fitted / np.outer(scale, scale)
    if not np.all(np.abs(scaled - scaled.T) <= SYMMETRY_TOLERANCE):
        raise ValueError("Fisher matrix must be symmetric")
    embedded = residual is not None and residual in names
    if embedded and bias_projection is not None:
        raise ValueError("supply either a residual column or bias_projection, not both")
    if embedded:
        projection = matrix[indices, names.index(residual)].copy()
        column, row = projection / scale, matrix[names.index(residual), indices] / scale
        if np.max(np.abs(column - row)) > SYMMETRY_TOLERANCE * max(np.max(np.abs(column)), np.max(np.abs(row))):
            raise ValueError("Fisher matrix must be symmetric in the residual row and column")
    elif bias_projection is not None:
        vector = _real_array(bias_projection, "bias_projection")
        if vector.shape != (len(names),):
            raise ValueError("bias_projection shape must match matrix names")
        projection = vector[indices].copy()
    else:
        projection = None
    eigenvalues = np.linalg.eigvalsh(scaled)
    if eigenvalues[0] <= 0:
        raise ValueError("invalid or ill-conditioned fitted Fisher matrix")
    condition = float(eigenvalues[-1] / eigenvalues[0])
    if not np.isfinite(condition) or condition > max_condition:
        raise ValueError("invalid or ill-conditioned fitted Fisher matrix")
    covariance = np.linalg.solve(scaled, np.eye(len(parameters))) / np.outer(scale, scale)
    bias = None if projection is None else np.linalg.solve(scaled, projection / scale) / scale
    if not np.isfinite(covariance).all() or (bias is not None and not np.isfinite(bias).all()):
        raise ValueError("the solve did not give a finite covariance and bias")
    return FisherResult(parameters, fitted, covariance, projection, bias, condition)
