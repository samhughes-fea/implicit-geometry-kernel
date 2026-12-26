"""Element orientation, crossed-triangle repair and welding for the shell mesh.

Part of :mod:`implicit_geometry_kernel.mesh.shell.shell_mesh`, split out of it in 0.9.4.
"""
from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np

from implicit_geometry_kernel._numeric import segment_param



def _run_distances(run, pts: np.ndarray) -> np.ndarray:
    """Distance of each ``(q, 2)`` point to one shell run."""
    xy = np.asarray(run.points, float)[:, :2]
    query = np.asarray(pts, float).reshape(-1, 2)
    if len(xy) == 0:
        return np.full(len(query), np.inf)
    if len(xy) == 1:
        return np.linalg.norm(query - xy[0], axis=1)
    a = xy[:-1]
    ab = np.diff(xy, axis=0)
    offset = query[:, None, :] - a[None, :, :]
    t = segment_param(np.sum(offset * ab[None, :, :], axis=2), (ab * ab).sum(axis=1))
    proj = a[None, :, :] + t[:, :, None] * ab[None, :, :]
    return np.linalg.norm(proj - query[:, None, :], axis=2).min(axis=1)


def _nearest_runs(runs, pts: np.ndarray):
    """The run nearest each point. Earlier runs win a tie, matching the one-point scan."""
    query = np.asarray(pts, float).reshape(-1, 2)
    best = [None] * len(query)
    best_d = np.full(len(query), np.inf)
    for run in runs:
        distance = _run_distances(run, query)
        take = distance < best_d
        best_d = np.where(take, distance, best_d)
        for i in np.flatnonzero(take):
            best[int(i)] = run
    return best


def _area_vector(p: np.ndarray) -> np.ndarray:
    """Newell normal of a polygon: its area times its unit normal (right-hand rule on the node order)."""
    return 0.5 * np.sum(np.cross(p, np.roll(p, -1, axis=0)), axis=0)


def _areas_means(nodes: np.ndarray, elements: list[tuple[int, ...]],
                 indices: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Area vectors and vertex means of ``elements[indices]``, one row per index."""
    areas = np.zeros((len(indices), 3), float)
    means = np.zeros((len(indices), 3), float)
    grouped: dict[int, list[int]] = {}
    for local, element_id in enumerate(indices):
        grouped.setdefault(len(elements[element_id]), []).append(local)
    for n, locals_ in grouped.items():
        if n < 1:
            continue
        loc = np.asarray(locals_, np.int64)
        chosen = [indices[i] for i in locals_]
        block = nodes[np.asarray([list(elements[i]) for i in chosen], np.int64)]
        means[loc] = block.mean(axis=1)
        if n >= 3:
            areas[loc] = 0.5 * np.sum(np.cross(block, np.roll(block, -1, axis=1)), axis=1)
    return areas, means


def _oriented(nodes: np.ndarray, elements: list[tuple[int, ...]], surface: Sequence[str],
              zs: Sequence[float], te_at: Mapping[float, np.ndarray]
              ) -> tuple[list[tuple[int, ...]], list[int]]:
    """Elements reordered so that their normals follow one rule per surface.

    Skin: out of the section. The skin is made consistent across every edge two
    skin elements share, then each connected sheet takes the sign for which
    ``sum(A_e . (x_e - c))`` is positive (``A_e`` area vector, ``c`` any point
    of the station): for a closed section that sum is twice its area with
    outward normals, whatever the section's concavity. Webs and stringers:
    towards the trailing edge of their station. Ribs and the tip closure: along +z.
    """
    out = list(elements)
    flipped = [0] * len(out)
    z_st = np.asarray(sorted(zs), float)

    def flip(i: int) -> None:
        e = out[i]
        out[i] = (e[0],) + tuple(reversed(e[1:]))
        flipped[i] ^= 1

    def station(x: np.ndarray) -> float:
        return float(z_st[int(np.argmin(np.abs(z_st - x[2])))])

    skin = [i for i, s in enumerate(surface) if s == "skin"]
    by_edge: dict[tuple[int, int], list[int]] = {}
    for i in skin:
        e = out[i]
        for a, b in zip(e, e[1:] + e[:1]):
            by_edge.setdefault((min(a, b), max(a, b)), []).append(i)

    def directed(i: int, a: int, b: int) -> bool:
        e = out[i]
        return any(u == a and v == b for u, v in zip(e, e[1:] + e[:1]))

    seen: set[int] = set()
    for start in skin:
        if start in seen:
            continue
        seen.add(start)
        sheet, stack = [start], [start]
        while stack:
            i = stack.pop()
            e = out[i]
            for a, b in zip(e, e[1:] + e[:1]):
                users = by_edge[(min(a, b), max(a, b))]
                if len(users) != 2:
                    continue
                j = users[0] if users[1] == i else users[1]
                if j in seen:
                    continue
                if directed(j, a, b):  # a consistent neighbour runs the shared edge the other way
                    flip(j)
                seen.add(j)
                sheet.append(j)
                stack.append(j)
        centre: dict[float, np.ndarray] = {}
        for i in sheet:
            for k in out[i]:
                centre.setdefault(station(nodes[k]), nodes[k])
        areas, means = _areas_means(nodes, out, sheet)
        station_z = z_st[np.argmin(np.abs(means[:, 2:3] - z_st), axis=1)]
        # A face between two stations can sit nearer a third, so none of its
        # corners were filed under that station. Any section point fixes the
        # sign: on a closed sheet the constant cancels.
        keys = list(centre)
        key_z = np.asarray(keys, float)
        picked = []
        for z in station_z:
            key = float(z)
            point = centre.get(key)
            if point is None:
                point = centre[keys[int(np.argmin(np.abs(key_z - key)))]]
            picked.append(point)
        centres = np.asarray(picked, float)
        flux = float(np.sum(areas[:, :2] * (means[:, :2] - centres[:, :2])))
        if flux < 0.0:
            for i in sheet:
                flip(i)
    webs = [i for i, s in enumerate(surface) if s in ("web", "stringer")]
    areas, means = _areas_means(nodes, out, webs)
    if len(webs):
        station_z = z_st[np.argmin(np.abs(means[:, 2:3] - z_st), axis=1)]
        for i, area, mean, z in zip(webs, areas, means, station_z):
            te = te_at.get(float(z))
            if te is not None and float(area[:2] @ (te - mean)[:2]) < 0.0:
                flip(i)
    # The trailing-edge bond (decision 0030) runs along the chord to the
    # trailing edge, so "toward the trailing edge" lies in its plane. It is made
    # consistent across its shared edges, then each sheet takes the sign whose
    # normals point, summed over its area, to the left of its run to the
    # trailing edge.
    bond = [i for i, s in enumerate(surface) if s == "trailing_edge_bond"]
    bond_edges: dict[tuple[int, int], list[int]] = {}
    for i in bond:
        e = out[i]
        for a, b in zip(e, e[1:] + e[:1]):
            bond_edges.setdefault((min(a, b), max(a, b)), []).append(i)
    done: set[int] = set()
    for start in bond:
        if start in done:
            continue
        done.add(start)
        sheet, stack = [start], [start]
        while stack:
            i = stack.pop()
            e = out[i]
            for a, b in zip(e, e[1:] + e[:1]):
                users = bond_edges[(min(a, b), max(a, b))]
                if len(users) != 2:
                    continue
                j = users[0] if users[1] == i else users[1]
                if j in done:
                    continue
                if directed(j, a, b):
                    flip(j)
                done.add(j)
                sheet.append(j)
                stack.append(j)
        areas, means = _areas_means(nodes, out, sheet)
        score = 0.0
        for i, area, mean in zip(sheet, areas, means):
            te = te_at.get(station(mean))
            if te is None:
                continue
            d = _in_plane_direction(nodes[list(out[i])])
            if float(d @ (te - mean)[:2]) < 0.0:
                d = -d
            score += float(area[:2] @ np.array([-d[1], d[0]]))
        if score < 0.0:
            for i in sheet:
                flip(i)
    ribs = [i for i, s in enumerate(surface) if s in ("rib", "tip_closure")]
    areas, _means = _areas_means(nodes, out, ribs)
    for i, area in zip(ribs, areas):
        if area[2] < 0.0:
            flip(i)
    return out, flipped


def _in_plane_direction(pts: np.ndarray) -> np.ndarray:
    """The longest edge of an element between two corners on one station, as a 2-D vector."""
    p = np.asarray(pts, float)
    best, out = -1.0, np.array([1.0, 0.0])
    for a in range(len(p)):
        for b in range(a + 1, len(p)):
            d = p[b, :2] - p[a, :2]
            n = float(d @ d)
            if abs(p[b, 2] - p[a, 2]) <= 1e-9 * max(1.0, abs(p[a, 2])) and n > best:
                best, out = n, d
    return out


def orient_shell_elements(
    nodes: np.ndarray,
    elements: list[tuple[int, ...]],
    surface: Sequence[str],
    zs: Sequence[float],
    te_at: Mapping[float, np.ndarray],
) -> list[tuple[int, ...]]:
    """Public wrapper: reorder element corners so normals follow the shell rule.

    Skin normals point out of the section, webs toward the trailing edge of
    their station, the trailing-edge bond to the left of its run to the
    trailing edge, ribs and tip closures along +z. Used by comparison remeshers
    that build their own connectivity.

    Parameters
    ----------
    nodes : numpy.ndarray
        Node coordinates in xyz, shape ``(n, 3)``.
    elements : list
        Element corner node indices.
    surface : collections.abc.Sequence
        Surface of each element (``"skin"``, ``"web"``, ``"rib"`` ...).
    zs : collections.abc.Sequence
        Span stations of the mesh.
    te_at : collections.abc.Mapping
        Trailing-edge point at each station, keyed by ``z``.

    Returns
    -------
    list
        The elements with their corners reordered.
    """
    out, _flipped = _oriented(nodes, elements, surface, zs, te_at)
    return out


def _point_key(p: np.ndarray) -> tuple[float, float, float]:
    return (float(p[0]), float(p[1]), float(p[2]))


def _weld_triangles(faces: np.ndarray, index: dict[tuple[float, float, float], int],
                    nodes: list[np.ndarray], origins: list[str]) -> np.ndarray:
    """Map every corner of ``faces`` onto a node id.

    Coordinates already in ``index`` keep that id. New points are appended in
    the order of one exact ``(x, y, z)`` unique, the same key as :func:`_point_key`.
    A triangle that is not three distinct nodes is marked with ``-1``.
    """
    flat = np.ascontiguousarray(np.asarray(faces, float).reshape(-1, 3))
    if len(flat) == 0:
        return np.zeros((0, 3), np.int64)
    void = flat.view(np.dtype((np.void, flat.dtype.itemsize * flat.shape[1]))).ravel()
    _unique, first, inverse = np.unique(void, return_index=True, return_inverse=True)

    # Near-coincident points weld by distance, not by rounding: two points a
    # hair apart can round to different keys when they straddle a rounding
    # boundary, which left fill nodes lying on boundary nodes (an unshared seam).
    weld = 1e-8

    def _cell(p) -> tuple[int, int, int]:
        return (int(np.floor(p[0] / weld)), int(np.floor(p[1] / weld)), int(np.floor(p[2] / weld)))

    grid: dict[tuple[int, int, int], list[int]] = {}

    def _add(k: int) -> None:
        grid.setdefault(_cell(nodes[k]), []).append(k)

    def _near(p) -> int | None:
        cx, cy, cz = _cell(p)
        best, best_d = None, weld
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for k in grid.get((cx + dx, cy + dy, cz + dz), ()):
                        d = float(np.linalg.norm(np.asarray(nodes[k], float) - p))
                        if d < best_d:
                            best, best_d = k, d
        return best

    for k in range(len(nodes)):
        _add(k)
    ids = np.empty(len(first), np.int64)
    for i, p in enumerate(flat[first]):
        key = _point_key(p)
        found = index.get(key)
        if found is None:
            found = _near(p)
        if found is not None:
            k = found
        else:
            k = len(nodes)
            index[key] = k
            nodes.append(np.asarray(key, float))
            origins.append("interior")
            _add(k)
        ids[i] = k
    corners = ids[inverse].reshape(-1, 3)
    collapsed = (
        (corners[:, 0] == corners[:, 1])
        | (corners[:, 1] == corners[:, 2])
        | (corners[:, 0] == corners[:, 2])
    )
    corners[collapsed] = -1
    return corners
