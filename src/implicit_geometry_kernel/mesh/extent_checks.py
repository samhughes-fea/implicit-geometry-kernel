"""Whether a set of layer extents can be placed on a mesh.

The shell mesh's layer assignment and the section solid mesh make the same checks before
they place an extent. They are those of
:func:`~implicit_geometry_kernel.structure.check_layer_extents`, kept here because
``mesh`` does not import ``structure``.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["extent_problems", "extents_at"]


def extent_problems(extents: Sequence[Any]) -> list[str]:
    """Problems with resolved ``extents``: a name used twice, or one layer key twice in one stack.

    Parameters
    ----------
    extents : collections.abc.Sequence of LayerExtent
        The extents, their :class:`~implicit_geometry_kernel.structure.Inset` ends resolved.

    Returns
    -------
    list of str
        One message per problem; empty when consistent.
    """
    problems: list[str] = []
    seen: set = set()
    for k, a in enumerate(extents):
        if a.name in seen:
            problems.append(f"duplicate layer extent name {a.name!r}")
        seen.add(a.name)
        problems += [f"layer {a.layer!r} overlaps itself on {a.host!r} ({a.name!r}, {b.name!r})"
                     for b in extents[k + 1:] if a.layer == b.layer and a.band.overlaps(b.band)]
    return problems


def extents_at(extents: Sequence[Any], z: float, beyond: Callable[[], frozenset[str]] | None = None) -> list[Any]:
    """The ``extents`` whose span window holds ``z``: the rule of the section cut (``blade.hosts.extents_at``).

    Kept here because ``mesh`` enters ``blade`` through its door. A window holds its start and
    not its end, unless its wall ends there too (BG-336).

    Parameters
    ----------
    extents : collections.abc.Sequence of LayerExtent
        The extents.
    z : float
        Span position in metres.
    beyond : callable, optional
        Gives the partitions with a wall just outboard of ``z`` (a cut's ``_beyond``); asked
        only where an extent ends at ``z``. An extent on any other host keeps the end of its
        window. Without it every wall goes on.

    Returns
    -------
    list of LayerExtent
        The extents at ``z``, in their order.
    """
    tol = DEFAULT_TOLERANCES.coincident
    here = [e for e in extents if e.z_range is None or e.z_range[0] - tol <= z <= e.z_range[1] + tol]
    ending = [e for e in here if e.z_range is not None and z >= e.z_range[1] - tol]
    if not ending:
        return here
    names = None if beyond is None else beyond()
    begun = {e.host for e in here if e.z_range is not None and z <= e.z_range[0] + tol}

    def stays(host: str) -> bool:
        """Whether the wall of ``host`` ends at ``z``, with no layer of its region beginning over it."""
        if names is None or host in names or any(name.split(":", 1)[0] == host for name in names):
            return False
        return host.split(":", 1)[0] not in begun

    gone = {id(e) for e in ending if not stays(str(e.host))}
    return [e for e in here if id(e) not in gone]
