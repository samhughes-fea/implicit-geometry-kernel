"""Shell elements by what shapes them, and the quality of each class (R9.48).

A corner of a wall quad is off square for one of three reasons, and they do
not share a cure. A *plain* element follows the blade's own lines, so its
corners lean as the outline does. An element *in a count change* is one of
the pattern's own, and an all-quad pattern has a floor no spacing rule lifts
(R9 section 3.5). An element *beside a count change*, in the same bay of the
same partition, takes the sideways shift the change brings. One limit for all
three either refuses every mesh or passes every sheared row, so the classes
are reported apart and each is judged against a limit of its own.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["CLASSES", "ClassLimits", "ClassQuality", "class_quality", "class_failures", "element_classes",
           "lean_beyond_outline", "outline_step"]

CLASSES = ("plain", "beside_change", "in_change", "closure")
"""The classes of a shell mesh's elements. ``plain``: a wall element (skin or
web) in a bay of its partition with no count change. ``in_change``: a wall element
with a node between two mesh rows, or a wall triangle: one of a count change's
own. ``beside_change``: any other wall element in a bay of its partition that has
one. ``closure``: an element of a rib or the tip closure."""

_WALLS = ("skin", "web")


@dataclass(frozen=True)
class ClassLimits:
    """Limits for one class of elements; ``None`` leaves a measure unjudged.

    ``corner`` is the largest corner error in degrees (a corner's angle from
    the regular one: 90 for a quad, 60 for a triangle); ``edge_ratio`` the
    longest edge over the shortest; ``size_jump`` the largest volume ratio to a
    neighbour (``volume_ratio`` of :data:`QUALITY_DTYPE`); ``lean`` the largest
    lean of a plain element's columns beyond the outline's own, in degrees
    (:func:`lean_beyond_outline`); ``step`` the largest lean a partition's edges
    bring in one bay alone (:func:`outline_step`).
    """

    corner: float | None = None
    lean: float | None = None
    step: float | None = None
    edge_ratio: float | None = None
    size_jump: float | None = None


@dataclass(frozen=True)
class ClassQuality:
    """The worst measures of the elements of one class, and those past its limits.

    ``over`` holds the elements past a limit, as their places in the mesh's
    elements; it is empty where no limit was given.
    """

    name: str
    n: int
    corner_max: float
    corner_median: float
    edge_ratio_max: float
    size_jump_max: float
    over_10_degrees: int
    over_30_degrees: int
    lean_max: float = 0.0
    step_max: float = 0.0
    over: tuple[int, ...] = ()


def element_classes(mesh) -> tuple[str, ...]:
    """The class of each element of a shell mesh (:data:`CLASSES`).

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh from the partition mesher.

    Returns
    -------
    tuple
        One class name per element.
    """
    nodes = np.asarray(mesh.nodes, float)
    on_row = np.isin(np.round(nodes[:, 2], 9), np.round(np.asarray(mesh.stations, float), 9))
    bay = tuple(mesh.bay)
    out: list[str] = []
    changed: set[tuple[str, int]] = set()
    for i, element in enumerate(mesh.elements):
        if mesh.surface[i] not in _WALLS:
            out.append("closure")
        elif len(element) != 4 or not bool(np.all(on_row[list(element)])):
            out.append("in_change")
            changed.add((_member(mesh, i), bay[i]))
        else:
            out.append("plain")
    for i, name in enumerate(out):
        if name == "plain" and (_member(mesh, i), bay[i]) in changed:
            out[i] = "beside_change"
    return tuple(out)


def _member(mesh, i: int) -> str:
    """The run of columns an element belongs to: its partition, whose count changes as one."""
    return str(mesh.partition[i])


def _corner_error(table: np.ndarray, sizes: np.ndarray) -> np.ndarray:
    """Per element, the largest distance of a corner's angle from the regular one, in degrees."""
    regular = 180.0 * (sizes - 2) / sizes
    return np.maximum(regular - table["angle_min"], table["angle_max"] - regular)


def _column_runs(mesh, classes: tuple[str, ...]):
    """Per plain run of one partition in one bay: ``(partition, bay, elements, lean, share)``.

    ``lean`` is each column's lean in degrees from the normal to the root row,
    signed, first column to last; ``share`` each column's share of the root
    row's length from the first column.
    """
    nodes = np.asarray(mesh.nodes, float)
    groups: dict[tuple[str, int], list[int]] = {}
    for i, name in enumerate(classes):
        if name == "plain":
            groups.setdefault((str(mesh.partition[i]), int(mesh.bay[i])), []).append(i)
    for (part, bay), members in groups.items():
        columns: dict[tuple[int, int], list[int]] = {}
        sides: dict[int, tuple[tuple[int, int], tuple[int, int]]] = {}
        for i in members:
            e = [int(k) for k in mesh.elements[i]]
            z = nodes[e, 2]
            low = [k for k in range(4) if z[k] <= z.min() + DEFAULT_TOLERANCES.coincident_at(max(1.0, abs(z.min())))]
            if len(low) != 2 or (low[1] - low[0]) % 4 not in (1, 3):
                continue
            a, b = (low[0], low[1]) if (low[1] - low[0]) % 4 == 1 else (low[1], low[0])  # a -> b along the root row
            first, second = (e[a], e[(a - 1) % 4]), (e[b], e[(b + 1) % 4])
            sides[i] = (first, second)
            columns.setdefault(first, []).append(i)
            columns.setdefault(second, []).append(i)
        ends = [c for c, used in columns.items() if len(used) == 1]
        seen: set[int] = set()
        for start in ends:
            if columns[start][0] in seen:
                continue
            chain, at, i = [start], start, columns[start][0]
            run = [i]
            while True:
                seen.add(i)
                at = sides[i][1] if sides[i][0] == at else sides[i][0]
                chain.append(at)
                nxt = [k for k in columns[at] if k != i]
                if not nxt or nxt[0] in seen:
                    break
                i = nxt[0]
                run.append(i)
            foot = nodes[[c[0] for c in chain]]
            arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(foot, axis=0), axis=1))])
            if arc[-1] <= 0.0:
                continue
            lean = np.empty(len(chain))
            for k, (lo, hi) in enumerate(chain):
                along = foot[min(k + 1, len(chain) - 1)] - foot[max(k - 1, 0)]
                up = nodes[hi] - nodes[lo]
                cos = float(up @ along) / max(float(np.linalg.norm(up) * np.linalg.norm(along)), np.finfo(float).tiny)
                lean[k] = 90.0 - np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))
            yield part, bay, run, lean, arc / arc[-1]


def lean_beyond_outline(mesh, classes: tuple[str, ...] | None = None) -> np.ndarray:
    """Per element, how far its columns lean beyond its partition's edges, in degrees (R9.49).

    In a bay with no count change a partition's first and last columns are
    the partition's edges, which lean as the blade's lines do (a taper, a
    twist, a trailing edge that steps at a ply's end). Columns
    that keep their share of the partition's width lean by the two edges'
    leans, blended across the width. What a column leans beyond that comes
    from how the mesher spaces the columns between the edges. An edge that
    itself steps in one bay is :func:`outline_step`'s to report. Zero for an
    element that is not plain.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh from the partition mesher.
    classes : tuple, optional
        :func:`element_classes` of the mesh, where it is already known.

    Returns
    -------
    numpy.ndarray
        One value per element: the larger of its two columns' leans beyond the outline's.
    """
    classes = element_classes(mesh) if classes is None else classes
    out = np.zeros(len(mesh.elements))
    for _part, _bay, run, lean, share in _column_runs(mesh, classes):
        beyond = np.abs(lean - (lean[0] + (lean[-1] - lean[0]) * share))
        for k, i in enumerate(run):
            out[i] = max(out[i], beyond[k], beyond[k + 1])
    return out


def outline_step(mesh, classes: tuple[str, ...] | None = None) -> np.ndarray:
    """Per element, the lean its partition's edges have in its bay alone, in degrees (R9.50).

    A partition's edge leans much the same from one bay to the next. Where it
    steps in one bay, either of two things did it. The blade's definition may
    step there: a wall whose thickness drops at a ply's end moves the
    mid-surface and the point where the skins meet within one bay. Or the
    mesher may have joined the edge across the bay to a point off the edge's
    own line (BG-247). The measure does not tell the two apart: compare the
    edge with the blade's own line at the bay's two rows. The step of a partition's edge is how far its lean in the bay stands from
    its lean in the nearer of the bays before and after, so the bays beside a
    step are not blamed for it; an element takes the two edges' steps blended across the
    partition by its columns' shares. Zero for an element that is not plain, or whose partition does not have
    a plain bay on both sides: with one neighbour a step cannot be told from
    the neighbour's.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh from the partition mesher.
    classes : tuple, optional
        :func:`element_classes` of the mesh, where it is already known.

    Returns
    -------
    numpy.ndarray
        One value per element.
    """
    classes = element_classes(mesh) if classes is None else classes
    out = np.zeros(len(mesh.elements))
    runs = list(_column_runs(mesh, classes))
    edge: dict[tuple[str, int], tuple[float, float]] = {}
    for part, bay, _run, lean, _share in runs:
        edge.setdefault((part, bay), (float(lean[0]), float(lean[-1])))
    for part, bay, run, lean, share in runs:
        beside = [edge[(part, b)] for b in (bay - 1, bay + 1) if (part, b) in edge]
        if len(beside) < 2:
            continue
        step = [min(abs(float(lean[-k]) - v[k]) for v in beside) for k in (0, 1)]
        blended = step[0] + (step[1] - step[0]) * share
        for k, i in enumerate(run):
            out[i] = max(out[i], blended[k], blended[k + 1])
    return out


def class_quality(mesh, limits: dict[str, ClassLimits] | None = None) -> tuple[ClassQuality, ...]:
    """The quality of each class of a shell mesh's elements, in the order of :data:`CLASSES`.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh with its quality table (``element_quality``).
    limits : dict, optional
        Class name to :class:`ClassLimits`. A class with no entry, and a measure
        left ``None``, is reported and not judged.

    Returns
    -------
    tuple
        One :class:`ClassQuality` per class that has elements.
    """
    table = np.asarray(mesh.element_quality)
    classes = np.asarray(element_classes(mesh))
    sizes = np.array([len(e) for e in mesh.elements], float)
    corner = _corner_error(table, sizes)
    lean = lean_beyond_outline(mesh, tuple(classes.tolist()))
    step = outline_step(mesh, tuple(classes.tolist()))
    out = []
    for name in CLASSES:
        idx = np.flatnonzero(classes == name)
        if not idx.size:
            continue
        lim = (limits or {}).get(name, ClassLimits())
        over = np.zeros(idx.size, bool)
        for value, measure in ((lim.corner, corner), (lim.edge_ratio, table["aspect"]),
                               (lim.size_jump, table["volume_ratio"]), (lim.lean, lean), (lim.step, step)):
            if value is not None:
                over |= measure[idx] > float(value)
        out.append(ClassQuality(name, int(idx.size), float(corner[idx].max()), float(np.median(corner[idx])),
                                float(table["aspect"][idx].max()), float(table["volume_ratio"][idx].max()),
                                int((corner[idx] > 10.0).sum()), int((corner[idx] > 30.0).sum()),
                                float(lean[idx].max()), float(step[idx].max()), tuple(int(i) for i in idx[over])))
    return tuple(out)


def class_failures(mesh, limits: dict[str, ClassLimits]) -> tuple[str, ...]:
    """One line per class with elements past its limits; empty where the mesh is within them all.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh with its quality table.
    limits : dict
        Class name to :class:`ClassLimits`.

    Returns
    -------
    tuple
        Messages naming the class, how many elements are past a limit, and its worst measures.
    """
    return tuple(f"{q.name}: {len(q.over)} of {q.n} elements past a limit (worst corner {q.corner_max:.1f} degrees, "
                 f"edge ratio {q.edge_ratio_max:.1f}, size jump {q.size_jump_max:.1f})"
                 for q in class_quality(mesh, limits) if q.over)
