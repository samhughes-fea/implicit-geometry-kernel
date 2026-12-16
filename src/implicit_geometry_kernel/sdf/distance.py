"""What a field's value means: an exact signed distance, or a bound (decision 0048, plan RB4).

A signed distance field ``phi`` is *exact* on a side (inside, ``phi < 0``, or outside,
``phi > 0``) when ``|phi|`` there equals the in-plane distance to the zero set. Most CSG
operations keep exactness on one side only (R4 Limits 1 to 3): a union (``min``) of
exact fields is exact outside the union and a lower bound inside; an intersection
(``max``) is exact inside and a bound outside; an offset of a non-convex shape is exact
on the side it grows into. Wherever ``phi`` is not exact it is still a *bound*: ``|phi|``
never exceeds the true distance as long as the field is ``L``-Lipschitz with ``L <= 1``,
so it is safe for culling and sphere stepping but must not be read as a thickness or a
clearance.

:func:`distance_record` walks a node tree and returns a :class:`DistanceRecord` with the
sides on which the root is exact and its Lipschitz constant in ``(x, y)`` (``None``
when unknown, as for an opaque callable that does not declare one). An opaque leaf can
declare what it is with :func:`declare_distance`.

Imports nothing from ``section`` or ``blade`` (decision 0002).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from implicit_geometry_kernel.sdf.nodes.base import SDFNode
from implicit_geometry_kernel.sdf.nodes.csg import Intersect, Offset, Rotate, Shell, Slab, Subtract, Union
from implicit_geometry_kernel.sdf.nodes.lofted import LoftedPolygonSDF
from implicit_geometry_kernel.sdf.nodes.primitives import (
    Box,
    CallableField,
    Capsule,
    Circle,
    HalfPlane,
    OrientedBox,
    Polygon,
    RoundedBox,
)
from implicit_geometry_kernel.sdf.nodes.span import ComplementNode, LawOffsetNode, MaxNode, SpanIntervalNode
from implicit_geometry_kernel.sdf.nodes.tagged import (
    CallableSDF,
    FieldOffsetNode,
    MidSurfaceNode,
    PolylineBandSDF,
    PriorityUnionNode,
    TagNode,
    TrimNode,
)

#: The sides a record can name.
SIDES = ("both", "outside", "inside", "none")
_DECLARED = "_igk_distance_record"


@dataclass(frozen=True)
class DistanceRecord:
    """Where a field is an exact signed distance, and its Lipschitz constant.

    Attributes
    ----------
    sides : str
        ``"both"``, ``"outside"`` (exact where ``phi > 0``), ``"inside"`` (exact where
        ``phi < 0``) or ``"none"``. Elsewhere ``phi`` is a bound.
    lipschitz : float or None
        Lipschitz constant of ``phi`` in ``(x, y)`` at fixed ``z``; ``None`` when
        unknown. ``|phi|`` is a lower bound of the distance when it is at most 1.
    """

    sides: str
    lipschitz: float | None = 1.0

    def __post_init__(self) -> None:
        if self.sides not in SIDES:
            raise ValueError(f"sides must be one of {SIDES}, got {self.sides!r}")
        if self.lipschitz is not None and not self.lipschitz >= 0.0:
            raise ValueError(f"lipschitz must be non-negative or None, got {self.lipschitz!r}")

    @property
    def exact_outside(self) -> bool:
        """Whether ``phi`` is the distance wherever ``phi > 0``."""
        return self.sides in ("both", "outside")

    @property
    def exact_inside(self) -> bool:
        """Whether ``-phi`` is the distance wherever ``phi < 0``."""
        return self.sides in ("both", "inside")

    @property
    def is_bound(self) -> bool:
        """Whether ``|phi|`` never exceeds the distance (known Lipschitz constant at most 1)."""
        return self.lipschitz is not None and self.lipschitz <= 1.0


EXACT = DistanceRecord("both", 1.0)
UNKNOWN = DistanceRecord("none", None)


def _sides(outside: bool, inside: bool) -> str:
    if outside and inside:
        return "both"
    if outside:
        return "outside"
    if inside:
        return "inside"
    return "none"


def _lip(*records: DistanceRecord) -> float | None:
    values = [r.lipschitz for r in records]
    return None if any(v is None for v in values) else max(values)  # type: ignore[type-var]


def _union(records: list[DistanceRecord]) -> DistanceRecord:
    """``min``: exact outside when every child is exact outside."""
    return DistanceRecord(_sides(all(r.exact_outside for r in records), False), _lip(*records))


def _intersection(records: list[DistanceRecord]) -> DistanceRecord:
    """``max``: exact inside when every child is exact inside."""
    return DistanceRecord(_sides(False, all(r.exact_inside for r in records)), _lip(*records))


def _complement(r: DistanceRecord) -> DistanceRecord:
    return DistanceRecord(_sides(r.exact_inside, r.exact_outside), r.lipschitz)


def declare_distance(node: Any, sides: str, lipschitz: float | None = 1.0) -> Any:
    """Declare what an opaque leaf's field is; return the node.

    For a callable leaf (``CallableField``, ``CallableSDF``) the kernel cannot see the
    function, so :func:`distance_record` reports it as unknown until its builder
    declares it, for example an exact polygon distance wrapped in a callable.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        The leaf.
    sides : str
        Where it is exact: ``"both"``, ``"outside"``, ``"inside"`` or ``"none"``.
    lipschitz : float or None, optional
        Its Lipschitz constant in ``(x, y)`` (default 1).

    Returns
    -------
    implicit_geometry_kernel.sdf.SDFNode
        ``node``, now carrying the record.
    """
    object.__setattr__(node, _DECLARED, DistanceRecord(sides, lipschitz))
    return node


def distance_record(node: SDFNode) -> DistanceRecord:
    """Where ``node``'s field is an exact signed distance, and its Lipschitz constant.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        Root of a field tree.

    Returns
    -------
    DistanceRecord
        Exact sides and Lipschitz constant, by the rules in the module docstring.
        Unknown node types and undeclared callables give ``sides="none"``,
        ``lipschitz=None``.
    """
    declared = getattr(node, _DECLARED, None)
    if declared is not None:
        return declared
    if isinstance(node, (Circle, Box, RoundedBox, OrientedBox, Capsule, HalfPlane, Polygon, LoftedPolygonSDF)):
        return EXACT
    if isinstance(node, PolylineBandSDF):
        # Unsigned distance to a polyline less a radius: the dilation of a curve.
        return DistanceRecord("outside", 1.0)
    if isinstance(node, (CallableField, CallableSDF)):
        return UNKNOWN
    if isinstance(node, (Union, PriorityUnionNode)):
        return _union([distance_record(c) for c in node.children()])
    if isinstance(node, (Intersect, MaxNode, TrimNode)):
        return _intersection([distance_record(c) for c in node.children()])
    if isinstance(node, Subtract):
        return _intersection([distance_record(node.base), _complement(distance_record(node.cutter))])
    if isinstance(node, ComplementNode):
        return _complement(distance_record(node.node))
    if isinstance(node, Offset):
        r = distance_record(node.base)
        amount = float(node.amount)
        outside = r.exact_outside and amount >= 0.0
        inside = r.exact_inside and amount <= 0.0
        return DistanceRecord(_sides(outside, inside), r.lipschitz)
    if isinstance(node, LawOffsetNode):
        # A per-plane constant offset of unknown sign: Lipschitz kept, exactness not.
        return DistanceRecord("none", distance_record(node.node).lipschitz)
    if isinstance(node, Shell):
        r = distance_record(node.base)
        return DistanceRecord("outside" if r.sides == "both" else "none", r.lipschitz)
    if isinstance(node, Slab):
        # max(phi, -(phi + depth)): the second part is exact only outside an erosion.
        return DistanceRecord("none", distance_record(node.base).lipschitz)
    if isinstance(node, (Rotate, TagNode, SpanIntervalNode)):
        (child,) = node.children()
        return distance_record(child)
    if isinstance(node, FieldOffsetNode):
        # phi + s f(x): Lipschitz grows by |s| L_f, and L_f is not known here.
        return UNKNOWN
    if isinstance(node, MidSurfaceNode):
        lo, lc = distance_record(node.outer).lipschitz, distance_record(node.cavity).lipschitz
        return DistanceRecord("none", None if lo is None or lc is None else 0.5 * (lo + lc))
    return UNKNOWN


__all__ = ["DistanceRecord", "SIDES", "declare_distance", "distance_record"]
