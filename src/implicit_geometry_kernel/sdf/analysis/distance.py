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

A record also says what the field's *zero set* is (decision 0056). It is ``"boundary"``
when ``{phi = 0}`` is the boundary of the solid the tree describes (the regularised
set operations of its leaves) and nothing else, and ``"superset"`` when it may hold
points that are not: two solids of a union that touch along a face put ``phi = 0`` on
that face inside the solid, an erosion of that union splits it there, and a level set
of a bound away from zero can grow pieces with no solid behind them (R4 Limit 10). It
is ``"unknown"`` for an opaque leaf that has not declared it.

:func:`distance_record` walks a node tree and returns a :class:`DistanceRecord` with the
sides on which the root is exact and its Lipschitz constant in ``(x, y)`` (``None``
when unknown, as for an opaque callable that does not declare one). An opaque leaf can
declare what it is with :func:`declare_distance`.

Imports nothing from ``section`` or ``blade`` (decision 0002).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from implicit_geometry_kernel.sdf.nodes import SDFNode
from implicit_geometry_kernel.sdf.nodes import Intersect, Offset, Rotate, Shell, Slab, Subtract, Union
from implicit_geometry_kernel.sdf.nodes import LoftedPolygonSDF
from implicit_geometry_kernel.sdf.nodes import (
    Box,
    CallableField,
    Capsule,
    Circle,
    HalfPlane,
    OrientedBox,
    Polygon,
    RoundedBox,
)
from implicit_geometry_kernel.sdf.nodes import ComplementNode, LawOffsetNode, MaxNode, SpanIntervalNode
from implicit_geometry_kernel.sdf.nodes import (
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
#: The zero-set kinds a record can name.
ZERO_SETS = ("boundary", "superset", "unknown")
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
    zero_set : str
        ``"boundary"`` (``phi = 0`` exactly on the boundary of the solid the tree
        describes), ``"superset"`` (it may also hold points inside or outside that
        solid, such as a face that two members of a union share) or ``"unknown"``.
    """

    sides: str
    lipschitz: float | None = 1.0
    zero_set: str = "boundary"

    def __post_init__(self) -> None:
        if self.sides not in SIDES:
            raise ValueError(f"sides must be one of {SIDES}, got {self.sides!r}")
        if self.lipschitz is not None and not self.lipschitz >= 0.0:
            raise ValueError(f"lipschitz must be non-negative or None, got {self.lipschitz!r}")
        if self.zero_set not in ZERO_SETS:
            raise ValueError(f"zero_set must be one of {ZERO_SETS}, got {self.zero_set!r}")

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

    @property
    def zero_set_is_boundary(self) -> bool:
        """Whether ``phi = 0`` holds on the boundary of the described solid and nowhere else."""
        return self.zero_set == "boundary"


EXACT = DistanceRecord("both", 1.0)
UNKNOWN = DistanceRecord("none", None, "unknown")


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


def _zero(*records: DistanceRecord) -> str:
    """The children's zero-set kind: a superset anywhere wins, then unknown."""
    kinds = {r.zero_set for r in records}
    for kind in ("superset", "unknown"):
        if kind in kinds:
            return kind
    return "boundary"


def _apart(nodes: tuple[SDFNode, ...]) -> bool:
    """Whether every pair of children's boxes is separated by a gap on some axis."""
    boxes = []
    for n in nodes:
        bbox = getattr(n, "bbox", None)
        box = bbox() if callable(bbox) else None
        if box is None:
            return False
        boxes.append(box)
    for i, a in enumerate(boxes):
        for b in boxes[i + 1 :]:
            if not (a[1] < b[0] or b[1] < a[0] or a[3] < b[2] or b[3] < a[2]):
                return False
    return True


def _union(records: list[DistanceRecord], nodes: tuple[SDFNode, ...]) -> DistanceRecord:
    """``min``: exact outside when every child is exact outside.

    Two children that touch put ``phi = 0`` where they meet, so the zero set is a
    superset unless the children's boxes show them apart.
    """
    zero = _zero(*records)
    if zero == "boundary" and len(nodes) > 1 and not _apart(nodes):
        zero = "superset"
    return DistanceRecord(_sides(all(r.exact_outside for r in records), False), _lip(*records), zero)


def _intersection(records: list[DistanceRecord]) -> DistanceRecord:
    """``max``: exact inside when every child is exact inside."""
    return DistanceRecord(_sides(False, all(r.exact_inside for r in records)), _lip(*records), _zero(*records))


def _complement(r: DistanceRecord) -> DistanceRecord:
    return DistanceRecord(_sides(r.exact_inside, r.exact_outside), r.lipschitz, r.zero_set)


def _level(r: DistanceRecord, outside: bool, inside: bool) -> str:
    """Zero-set kind of a field whose zero set is level sets of ``r``'s field.

    A level set away from zero is a boundary only on a side where the field is an
    exact distance: elsewhere a bound can have a false minimum or maximum, whose level
    set is a point or a curve with no solid behind it. Where the field is exact on
    every side the level sets lie on, they are the boundaries of a dilation or an
    erosion whatever the base's own zero set was: a dilation buries a shared face.
    """
    exact = (not outside or r.exact_outside) and (not inside or r.exact_inside)
    if exact and (outside or inside):
        return "boundary"
    if r.zero_set != "boundary":
        return r.zero_set
    return "boundary" if exact else "superset"


def declare_distance(node: Any, sides: str, lipschitz: float | None = 1.0, zero_set: str = "boundary") -> Any:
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
    zero_set : str, optional
        ``"boundary"`` (default), ``"superset"`` or ``"unknown"``.

    Returns
    -------
    implicit_geometry_kernel.sdf.SDFNode
        ``node``, now carrying the record.
    """
    object.__setattr__(node, _DECLARED, DistanceRecord(sides, lipschitz, zero_set))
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
        Exact sides, Lipschitz constant and zero-set kind, by the rules in the
        module docstring. Unknown node types and undeclared callables give
        ``sides="none"``, ``lipschitz=None``, ``zero_set="unknown"``.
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
        children = tuple(node.children())
        return _union([distance_record(c) for c in children], children)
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
        zero = _level(r, amount > 0.0, amount < 0.0)
        return DistanceRecord(_sides(outside, inside), r.lipschitz, zero)
    if isinstance(node, LawOffsetNode):
        # A per-plane constant offset of unknown sign: Lipschitz kept, exactness not.
        r = distance_record(node.node)
        return DistanceRecord("none", r.lipschitz, _level(r, True, True))
    if isinstance(node, Shell):
        # |phi| - t/2: level sets of the base on both sides.
        r = distance_record(node.base)
        return DistanceRecord("outside" if r.sides == "both" else "none", r.lipschitz, _level(r, True, True))
    if isinstance(node, Slab):
        # max(phi, -(phi + depth)): the second part is exact only outside an erosion.
        r = distance_record(node.base)
        return DistanceRecord("none", r.lipschitz, _level(r, False, True))
    if isinstance(node, (Rotate, TagNode, SpanIntervalNode)):
        (child,) = node.children()
        return distance_record(child)
    if isinstance(node, FieldOffsetNode):
        # phi + s f(x): Lipschitz grows by |s| L_f, and L_f is not known here. Its zero
        # set is a level set of the base on the side the offset moves into.
        r = distance_record(node.base)
        return DistanceRecord("none", None, _level(r, node.scale < 0.0, node.scale > 0.0))
    if isinstance(node, MidSurfaceNode):
        ro, rc = distance_record(node.outer), distance_record(node.cavity)
        lo, lc = ro.lipschitz, rc.lipschitz
        return DistanceRecord("none", None if lo is None or lc is None else 0.5 * (lo + lc), _zero(ro, rc))
    return UNKNOWN


class ZeroSetError(ValueError):
    """A field's zero set is not what its reader needs (decision 0056)."""


def _children(node: Any) -> tuple[Any, ...]:
    kids = getattr(node, "children", None)
    return tuple(kids()) if callable(kids) else ()


def erosions_of_supersets(node: SDFNode) -> tuple[SDFNode, ...]:
    """The nodes of a tree that erode a field whose zero set has more than the boundary.

    A negative :class:`Offset`, a :class:`Shell` or a :class:`Slab` takes a level set
    of its base inside the solid. Where the base's zero set is a ``"superset"`` and the
    base is not an exact distance inside, that level set also runs along the base's
    internal faces: the result is the solid split along them.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        Root of a field tree.

    Returns
    -------
    tuple
        The offending nodes, outermost first; empty for a sound tree.
    """
    found: list[SDFNode] = []
    stack: list[Any] = [node]
    seen: set[int] = set()
    while stack:
        cur = stack.pop()
        if id(cur) in seen:
            continue
        seen.add(id(cur))
        inward = (isinstance(cur, Offset) and float(cur.amount) < 0.0) or isinstance(cur, (Shell, Slab))
        if inward:
            r = distance_record(cur.base)
            if r.zero_set == "superset" and not r.exact_inside:
                found.append(cur)
        stack.extend(_children(cur))
    return tuple(found)


def require_zero_set(node: SDFNode, reader: str) -> DistanceRecord:
    """Refuse a tree that erodes a ``"superset"`` field; return the root's record (decision 0056).

    A reader of ``phi = 0`` or of ``|phi|`` calls this before it reads. The returned
    record tells it what it has: a ``"boundary"`` zero set, or a ``"superset"`` that
    may hold faces inside the solid (a union whose members' boxes are not apart), which
    a reader of the boundary reports and a reader of the sign alone can ignore.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        Root of the field tree the reader is about to read.
    reader : str
        Who reads it, for the message.

    Returns
    -------
    DistanceRecord
        The record of ``node``.

    Raises
    ------
    ZeroSetError
        If the tree erodes a ``"superset"`` field (:func:`erosions_of_supersets`).
    """
    bad = erosions_of_supersets(node)
    if bad:
        raise ZeroSetError(
            f"{reader}: the field erodes a union whose members may share a face ({type(bad[0]).__name__} of a "
            f'"superset" zero set), which splits the result along the shared faces. Erode the members\' common '
            "outline instead, or declare the base with declare_distance if it is known to be sound."
        )
    return distance_record(node)


__all__ = [
    "DistanceRecord", "SIDES", "ZERO_SETS", "ZeroSetError", "declare_distance", "distance_record",
    "erosions_of_supersets", "require_zero_set",
]
