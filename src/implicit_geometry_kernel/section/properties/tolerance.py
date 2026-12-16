"""Tolerance propagation: covariance of section properties from covariance of the parameters.

A section is built from parameters :math:`\\mathbf p` (thicknesses, web
positions, twist, outline parameters). Given their covariance
:math:`\\boldsymbol\\Sigma_p` (stated manufacturing tolerances), the first-order
covariance of every label's area, centroid and second moments is

.. math:: \\boldsymbol\\Sigma_q = \\mathbf J\\,\\boldsymbol\\Sigma_p\\,\\mathbf J^\\mathsf T,

with :math:`\\mathbf J = \\partial\\mathbf q/\\partial\\mathbf p` from the
section-property sensitivities of the green backend (R7.21, R7.22). Nothing is
sampled: one section is built at the nominal point and two per parameter.

Geometry only: the result is the spread of geometric quantities. Carrying it
into stiffness or mass is the consumer's chain rule on top.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Iterable, Sequence

import numpy as np

from implicit_geometry_kernel.section.boundary.labels import classify_property_labels
from implicit_geometry_kernel.section.properties.green import (
    _label_derivatives,
    _label_key,
    _props,
    _raw,
    label_boundary_paths,
)

#: Quantities per label, in the order of the rows of a Jacobian.
QUANTITIES: tuple[str, ...] = ("area", "cx", "cy", "Ixx", "Iyy", "Ixy")


def tolerance_std(half_width: Any, distribution: str = "normal", *, k: float = 3.0) -> np.ndarray:
    """Standard deviation of a parameter stated as a symmetric tolerance ``±half_width``.

    ``distribution="normal"`` reads the band as ``k`` standard deviations
    (``k = 3`` by default, so 99.7 % of parts lie inside it); ``"uniform"``
    takes every value in the band as equally likely (``half_width / sqrt(3)``).
    Accepts a scalar or an array and returns an array of the same shape.
    """
    hw = np.asarray(half_width, float)
    if np.any(hw < 0.0) or not np.all(np.isfinite(hw)):
        raise ValueError("half_width must be finite and non-negative")
    if distribution == "normal":
        if not k > 0.0:
            raise ValueError("k must be positive")
        return hw / float(k)
    if distribution == "uniform":
        return hw / np.sqrt(3.0)
    raise ValueError(f"distribution must be 'normal' or 'uniform', not {distribution!r}")


def parameter_covariance(std: Sequence[float], correlation: Any = None) -> np.ndarray:
    """Covariance matrix ``D R D`` from standard deviations and a correlation matrix.

    ``correlation`` defaults to the identity (independent parameters). It must be
    symmetric, have a unit diagonal and be positive semi-definite.
    """
    s = np.asarray(std, float).reshape(-1)
    if np.any(s < 0.0) or not np.all(np.isfinite(s)):
        raise ValueError("std must be finite and non-negative")
    n = s.size
    r = np.eye(n) if correlation is None else np.asarray(correlation, float)
    if r.shape != (n, n):
        raise ValueError(f"correlation must be {n} by {n}, got {r.shape}")
    if not np.allclose(np.diag(r), 1.0):
        raise ValueError("correlation must have a unit diagonal")
    cov = s[:, None] * r * s[None, :]
    _check_covariance(cov)
    return cov


def _check_covariance(cov: np.ndarray) -> None:
    if cov.ndim != 2 or cov.shape[0] != cov.shape[1]:
        raise ValueError(f"covariance must be square, got shape {cov.shape}")
    if not np.all(np.isfinite(cov)):
        raise ValueError("covariance must be finite")
    scale = max(float(np.max(np.abs(cov))), 1e-300)
    if not np.allclose(cov, cov.T, rtol=1e-10, atol=1e-12 * scale):
        raise ValueError("covariance must be symmetric")
    if cov.size and float(np.min(np.linalg.eigvalsh(0.5 * (cov + cov.T)))) < -1e-10 * scale:
        raise ValueError("covariance must be positive semi-definite")


def propagate_covariance(jacobian: Any, cov: Any) -> np.ndarray:
    """First-order covariance ``J cov J^T`` of quantities with Jacobian ``J`` (``(m, n)``).

    ``cov`` is the ``(n, n)`` covariance of the parameters (symmetric, positive
    semi-definite), or a length-``n`` vector of variances for independent ones.
    Returns the ``(m, m)`` covariance, symmetrised.
    """
    j = np.atleast_2d(np.asarray(jacobian, float))
    c = np.asarray(cov, float)
    if c.ndim == 1:
        if np.any(c < 0.0):
            raise ValueError("variances must be non-negative")
        c = np.diag(c)
    _check_covariance(c)
    if j.shape[1] != c.shape[0]:
        raise ValueError(f"jacobian has {j.shape[1]} columns but covariance is {c.shape[0]} by {c.shape[0]}")
    out = j @ c @ j.T
    return 0.5 * (out + out.T)


@dataclass(frozen=True)
class SectionPropertyJacobian:
    """Derivatives of every label's properties with respect to a vector of parameters.

    Attributes
    ----------
    labels:
        Constructive labels, in row order.
    quantities:
        :data:`QUANTITIES`; each label has one row per quantity.
    parameters:
        Parameter names, in column order.
    point:
        The nominal parameter vector.
    values:
        ``(len(labels) * len(quantities),)`` properties at ``point`` (green backend).
    matrix:
        ``(len(labels) * len(quantities), len(parameters))`` derivatives (R7.21).
    """

    labels: tuple[str, ...]
    quantities: tuple[str, ...]
    parameters: tuple[str, ...]
    point: np.ndarray
    values: np.ndarray
    matrix: np.ndarray

    def index(self, label: Any, quantity: str) -> int:
        """Row of ``quantity`` of ``label``."""
        key = _label_key(label)
        try:
            return self.labels.index(key) * len(self.quantities) + self.quantities.index(quantity)
        except ValueError:
            raise KeyError((key, quantity)) from None

    def row(self, label: Any, quantity: str) -> np.ndarray:
        """Gradient of one quantity of one label, ``(len(parameters),)``."""
        return self.matrix[self.index(label, quantity)]

    def linearised(self, point: Any) -> np.ndarray:
        """First-order prediction of :attr:`values` at another parameter vector."""
        dp = np.asarray(point, float).reshape(-1) - self.point
        return self.values + self.matrix @ dp


def _names(n: int, names: Sequence[str] | None) -> tuple[str, ...]:
    if names is None:
        return tuple(f"p{i}" for i in range(n))
    out = tuple(str(v) for v in names)
    if len(out) != n:
        raise ValueError(f"{len(out)} names for {n} parameters")
    if len(set(out)) != n:
        raise ValueError("parameter names must be distinct")
    return out


def section_property_jacobian(
    section_at: Callable[[np.ndarray], Any],
    p: Sequence[float],
    labels: Iterable[str] | None = None,
    *,
    names: Sequence[str] | None = None,
    dp: Sequence[float] | float | None = None,
    corner_deg: float = 75.0,
) -> SectionPropertyJacobian:
    """Jacobian of each label's area, centroid and second moments in a vector of parameters.

    ``section_at`` maps a parameter vector (``(n,)`` array) to a built section,
    for example
    ``lambda v: SectionGeometry(spec(*v), options).execute().get_results().section``.
    Each column is
    :func:`~implicit_geometry_kernel.section.properties.green.section_property_sensitivity`
    in one parameter, with the boundary tagged once at ``p`` and shared by every
    column; the section is built at ``p`` and at ``p ± dp_i e_i``. ``dp`` is a
    step per parameter or one for all (default ``1e-6 * max(1, |p_i|)``).
    """
    p0 = np.asarray(p, float).reshape(-1)
    n = p0.size
    if n == 0:
        raise ValueError("p needs at least one parameter")
    pnames = _names(n, names)
    if dp is None:
        steps = 1e-6 * np.maximum(1.0, np.abs(p0))
    else:
        steps = np.broadcast_to(np.asarray(dp, float), (n,)).copy()
    if np.any(steps <= 0.0):
        raise ValueError("dp must be positive")

    cache: dict[bytes, Any] = {}

    def build(v: np.ndarray) -> Any:
        key = np.asarray(v, float).tobytes()
        if key not in cache:
            cache[key] = section_at(np.array(v, float))
        return cache[key]

    here = build(p0)
    constructive, _ = classify_property_labels([_label_key(k) for k in getattr(here, "labels", ())])
    want = list(constructive) if labels is None else [_label_key(k) for k in labels]
    paths = label_boundary_paths(here, want, corner_deg=corner_deg)
    keys = tuple(paths)
    nq = len(QUANTITIES)
    values = np.empty(len(keys) * nq)
    for i, key in enumerate(keys):
        props = _props(_raw(paths[key]), key)
        values[i * nq:(i + 1) * nq] = [props[q] for q in QUANTITIES]
    matrix = np.zeros((len(keys) * nq, n))
    for j in range(n):

        def along(q: float, _j: int = j) -> Any:
            if q == p0[_j]:
                return here
            v = p0.copy()
            v[_j] = q
            return build(v)

        d = _label_derivatives(here, paths, along, float(p0[j]), float(steps[j]))
        for i, key in enumerate(keys):
            matrix[i * nq:(i + 1) * nq, j] = [d[key][q] for q in QUANTITIES]
    return SectionPropertyJacobian(keys, QUANTITIES, pnames, p0.copy(), values, matrix)


@dataclass(frozen=True)
class SectionPropertyCovariance:
    """First-order covariance of every label's properties (R7.22).

    Attributes
    ----------
    jacobian:
        The :class:`SectionPropertyJacobian` it was propagated through.
    parameter_covariance:
        ``(n, n)`` covariance of the parameters.
    covariance:
        ``(m, m)`` covariance of the properties, rows as in :attr:`jacobian`, so
        labels are correlated with each other as well as within themselves.
    """

    jacobian: SectionPropertyJacobian
    parameter_covariance: np.ndarray
    covariance: np.ndarray

    @property
    def labels(self) -> tuple[str, ...]:
        """Labels, in row order."""
        return self.jacobian.labels

    def value(self, label: Any, quantity: str) -> float:
        """Nominal value (the first-order mean)."""
        return float(self.jacobian.values[self.jacobian.index(label, quantity)])

    def variance(self, label: Any, quantity: str) -> float:
        """Variance of one quantity of one label."""
        i = self.jacobian.index(label, quantity)
        return float(max(self.covariance[i, i], 0.0))

    def std(self, label: Any, quantity: str) -> float:
        """Standard deviation of one quantity of one label."""
        return float(np.sqrt(self.variance(label, quantity)))

    def cov(self, label_a: Any, quantity_a: str, label_b: Any, quantity_b: str) -> float:
        """Covariance of two quantities, of the same label or of two labels."""
        i = self.jacobian.index(label_a, quantity_a)
        j = self.jacobian.index(label_b, quantity_b)
        return float(self.covariance[i, j])

    def correlation(self, label_a: Any, quantity_a: str, label_b: Any, quantity_b: str) -> float:
        """Correlation coefficient of two quantities (``nan`` if either is exact)."""
        sa, sb = self.std(label_a, quantity_a), self.std(label_b, quantity_b)
        if sa == 0.0 or sb == 0.0:
            return float("nan")
        return self.cov(label_a, quantity_a, label_b, quantity_b) / (sa * sb)

    def block(self, label: Any) -> np.ndarray:
        """``(6, 6)`` covariance of one label's quantities, in :data:`QUANTITIES` order."""
        i = self.jacobian.index(label, QUANTITIES[0])
        nq = len(self.jacobian.quantities)
        return self.covariance[i:i + nq, i:i + nq].copy()

    def band(self, label: Any, quantity: str, k: float = 2.0) -> tuple[float, float]:
        """``value ± k std``."""
        v, s = self.value(label, quantity), self.std(label, quantity)
        return v - k * s, v + k * s

    def variance_shares(self, label: Any, quantity: str) -> dict[str, float]:
        """Share of one quantity's variance owed to each parameter.

        ``J_i (cov J^T)_i / var``: they sum to one; with independent parameters
        each is non-negative, while correlated ones can give a negative share.
        """
        g = self.jacobian.row(label, quantity)
        var = float(g @ self.parameter_covariance @ g)
        contrib = g * (self.parameter_covariance @ g)
        names = self.jacobian.parameters
        if var <= 0.0:
            return {nm: 0.0 for nm in names}
        return {nm: float(c / var) for nm, c in zip(names, contrib)}

    def summary(self) -> dict[str, dict[str, dict[str, float]]]:
        """``{label: {quantity: {"value", "std"}}}``."""
        return {
            lab: {q: {"value": self.value(lab, q), "std": self.std(lab, q)} for q in self.jacobian.quantities}
            for lab in self.labels
        }


def section_property_covariance(
    section_at: Callable[[np.ndarray], Any],
    p: Sequence[float],
    cov: Any,
    labels: Iterable[str] | None = None,
    *,
    names: Sequence[str] | None = None,
    dp: Sequence[float] | float | None = None,
    corner_deg: float = 75.0,
) -> SectionPropertyCovariance:
    """First-order covariance of each label's area, centroid and second moments (R7.22).

    ``cov`` is the parameters' ``(n, n)`` covariance, or a length-``n`` vector of
    variances for independent parameters (see :func:`parameter_covariance` and
    :func:`tolerance_std`). The Jacobian comes from
    :func:`section_property_jacobian` with the same ``section_at``, ``p``,
    ``labels``, ``names``, ``dp`` and ``corner_deg``. Valid while the properties
    are close to linear over the tolerance band, which holds for manufacturing
    tolerances that do not change the section's topology.
    """
    c = np.asarray(cov, float)
    n = np.asarray(p, float).size
    if c.ndim == 1:
        if c.size != n:
            raise ValueError(f"{c.size} variances for {n} parameters")
        if np.any(c < 0.0):
            raise ValueError("variances must be non-negative")
        c = np.diag(c)
    if c.shape != (n, n):
        raise ValueError(f"covariance must be {n} by {n}, got {c.shape}")
    _check_covariance(c)
    jac = section_property_jacobian(section_at, p, labels, names=names, dp=dp, corner_deg=corner_deg)
    return SectionPropertyCovariance(jac, c.copy(), propagate_covariance(jac.matrix, c))


__all__ = [
    "QUANTITIES",
    "SectionPropertyCovariance",
    "SectionPropertyJacobian",
    "parameter_covariance",
    "propagate_covariance",
    "section_property_covariance",
    "section_property_jacobian",
    "tolerance_std",
]
