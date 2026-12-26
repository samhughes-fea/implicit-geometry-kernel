"""Whether a set of layer extents can be placed on a mesh.

The shell mesh's layer assignment and the section solid mesh make the same checks before
they place an extent. They are those of
:func:`~implicit_geometry_kernel.structure.check_layer_extents`, kept here because
``mesh`` does not import ``structure``.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

__all__ = ["extent_problems"]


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
