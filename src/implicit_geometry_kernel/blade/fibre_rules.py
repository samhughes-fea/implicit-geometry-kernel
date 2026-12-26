"""Fibre rules evaluated on the blade's surface (decision 0051): one evaluator for the mesh and the section cuts.

A layer extent may carry a fibre rule (``LayerExtent.fibre``). :func:`fibre_rule_angles`
evaluates it at places on the extent's host, each with the ``e1`` and ``e3`` of its
laminate frame E, and gives the angle in radians, counter-clockwise about ``e3`` from
``e1``, in ``(-pi/2, pi/2]``. The shell mesh asks at its element centroids
(``ShellMesh.layer_angles``) and a section cut at its wall segments
(``CutLayerAssignment.layer_angles``), so the two read one rule the same way.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.blade.patch import PartitionPatch
from implicit_geometry_kernel.blade.reference_axis import reference_axis
from implicit_geometry_kernel.blade.tows import tow_angles
from implicit_geometry_kernel.structure import wrap_fibre_angle
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


def _turn(e1: np.ndarray, e3: np.ndarray, direction: np.ndarray) -> np.ndarray:
    """Angle (rad) about ``e3`` from ``e1`` to ``direction`` projected onto each place's tangent plane."""
    p = direction - (e3 @ direction)[:, None] * e3
    return np.arctan2(np.einsum("ij,ij->i", np.cross(e1, p), e3), np.einsum("ij,ij->i", e1, p))


def _along_direction(extent: Any, e1: np.ndarray, e3: np.ndarray, what: Sequence[str]) -> np.ndarray:
    d = np.asarray(extent.fibre.direction, float)
    flat = np.linalg.norm(d - (e3 @ d)[:, None] * e3, axis=1) <= _TOL.solve * float(np.linalg.norm(d))
    if flat.any():
        raise ValueError(f"layer extent {extent.name!r}: the fibre direction {tuple(d)} is normal to "
                         f"{what[int(np.argmax(flat))]}")
    return _turn(e1, e3, d) + extent.fibre.offset


def _geodesic_from(geo: Any, extent: Any, t: np.ndarray, z: np.ndarray, e1: np.ndarray, e3: np.ndarray,
                   stations: np.ndarray, what: Sequence[str]) -> np.ndarray:
    rule, name, host = extent.fibre, extent.name, extent.host
    if stations.size < 2:
        raise ValueError(f"layer extent {name!r}: host {host!r} spans fewer than two stations")
    if rule.z0 is not None:
        z0 = rule.z0
    elif extent.z_range is not None:
        z0 = float(extent.z_range[0])
    else:
        z0 = float(stations[0])
    lo, hi = float(stations[0]), float(stations[-1])
    if not lo - _TOL.coincident <= z0 <= hi + _TOL.coincident:
        raise ValueError(f"layer extent {name!r}: start station z0={z0:g} is outside host {host!r} ({lo:g} to {hi:g})")
    z0 = float(np.clip(z0, lo, hi))  # round-off at an end station
    # the patch's normal x_t x x_z against e3: angles about e3 are angles about +-n
    j = int(np.clip(np.searchsorted(stations, z[0], side="right") - 1, 0, stations.size - 2))
    d = PartitionPatch(geo, host, [float(v) for v in stations[j:j + 2]], sampling="flag").derivatives(t[0], z[0])
    sense = 1.0 if float(np.cross(d["x_t"], d["x_z"]) @ e3[0]) >= 0.0 else -1.0
    # the tows start at the rule's angle from E's e1 at z0, the axis tangent there (decision 0044); a tow's
    # angle is then measured from that one direction, and each place turns it to its own e1
    d3 = np.asarray(reference_axis(geo).tangent([z0]), float).reshape(3)
    try:
        a = tow_angles(geo, host, stations, z0, sense * rule.angle, d3, rule.n_tows, rule.max_fold, t, z)
    except ValueError as err:
        raise ValueError(f"layer extent {name!r}: {err}") from err
    missed = np.isnan(a)
    if missed.any():
        raise ValueError(f"layer extent {name!r}: {what[int(np.argmax(missed))]} ({int(missed.sum())} of {t.size} "
                         f"places) lies outside the band its geodesic tows sweep on host {host!r} from z0={z0:g}; tows "
                         "end at a fold of the skin such as a sharp trailing edge, at a web's foot and where the "
                         "partitions beside the host change, so keep the extent inside the band (decision 0051)")
    return sense * a + _turn(e1, e3, d3)


def fibre_rule_angles(geo: Any, extent: Any, t: Any, z: Any, e1: Any, e3: Any, stations: Any,
                      what: str = "place", ids: Sequence[int] | None = None) -> np.ndarray:
    """The fibre angle of ``extent``'s rule at places on its host (decision 0051).

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    extent : LayerExtent
        A layer extent with a fibre rule (``extent.fibre``).
    t, z : array_like
        ``(n,)`` each place's ``t`` on the extent's host and its span position (m).
    e1, e3 : array_like
        ``(n, 3)`` the first axis and the normal of the laminate frame E at each place, in
        the blade's ``xyz``.
    stations : array_like
        Increasing span stations with a run of the host at each. Geodesic tows run on
        patches through these stations.
    what : str, optional
        What a place is, for messages.
    ids : collections.abc.Sequence of int, optional
        Each place's number, for messages (default its position).

    Returns
    -------
    numpy.ndarray
        ``(n,)`` angles in radians about ``e3`` from ``e1``, in ``(-pi/2, pi/2]``.

    Raises
    ------
    ValueError
        The rule has no answer at a place: the direction is normal to it, no tow passes
        it, or E has no ``e1`` there.
    TypeError
        The rule is of an unknown kind.
    """
    tq, zq = np.asarray(t, float).ravel(), np.asarray(z, float).ravel()
    a1, a3 = np.asarray(e1, float).reshape(-1, 3), np.asarray(e3, float).reshape(-1, 3)
    names = [f"{what} {i}" for i in (range(tq.size) if ids is None else ids)]
    bad = ~np.isfinite(a1).all(axis=1)
    if bad.any():
        raise ValueError(f"layer extent {extent.name!r}: {names[int(np.argmax(bad))]} is normal to the reference axis, "
                         "so E has no e1")
    if not tq.size:
        return np.zeros(0)
    kind = getattr(extent.fibre, "kind", None)
    if kind == "along_direction":
        out = _along_direction(extent, a1, a3, names)
    elif kind == "geodesic_from":
        out = _geodesic_from(geo, extent, tq, zq, a1, a3, np.asarray(stations, float), names)
    else:
        raise TypeError(f"layer extent {extent.name!r}: unknown fibre rule {type(extent.fibre).__name__}")
    return np.atleast_1d(wrap_fibre_angle(out))


__all__ = ["fibre_rule_angles"]
