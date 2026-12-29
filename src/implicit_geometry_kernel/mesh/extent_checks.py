"""Whether a set of layer extents can be placed on a mesh.

The shell mesh's layer assignment and the section solid mesh make the same checks before
they place an extent. They are those of
:func:`~implicit_geometry_kernel.structure.check_layer_extents`, kept here because
``mesh`` does not import ``structure``.
"""

from __future__ import annotations

from collections.abc import Sequence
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


def extents_at(extents: Sequence[Any], z: float) -> list[Any]:
    """The ``extents`` whose span window holds ``z``: the rule of the section cut (``blade.hosts.extents_at``).

    Kept here because ``mesh`` enters ``blade`` through its door. Where a layer is two extents that
    meet at ``z``, only the one that begins there is kept (BG-273).

    Parameters
    ----------
    extents : collections.abc.Sequence of LayerExtent
        The extents.
    z : float
        Span position in metres.

    Returns
    -------
    list of LayerExtent
        The extents at ``z``, in their order.
    """
    tol = DEFAULT_TOLERANCES.coincident
    here = [e for e in extents if e.z_range is None or e.z_range[0] - tol <= z <= e.z_range[1] + tol]
    begun = {(e.host, e.layer) for e in here if e.z_range is not None and z <= e.z_range[0] + tol}
    return [e for e in here if e.z_range is None or (e.host, e.layer) not in begun
            or z <= e.z_range[0] + tol or z < e.z_range[1] - tol]
