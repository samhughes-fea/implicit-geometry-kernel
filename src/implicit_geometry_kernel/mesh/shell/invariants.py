"""Hard invariants of a shell mesh: the pass/fail gate under the quality report.

:func:`~implicit_geometry_kernel.mesh.quality.mesh_check` reports counts and
extrema for an engineer to judge. The checks here are different: each one
holds for every mesh the kernel means to build, so a single violation is a bug
in a mesher, never a matter of judgement.

* every per-element field has one entry per element;
* every element has at least three distinct node indices, all in range;
* nodes, thickness and eccentricity are finite, thickness is positive;
* every ``surface`` is one of :data:`~implicit_geometry_kernel.mesh.shell.SURFACES`;
* every node is used, and no two nodes coincide (nodes are shared, not duplicated);
* no two elements have the same node set, and none has zero area;
* every element has a positive scaled Jacobian at every sample point (R9.21):
  none folds or turns inside out against its own normal;
* on each surface kind, two elements that share an edge run it in opposite
  directions (consistent normals);
* an edge used by one element only lies on the root station, or on a web, a
  stringer or the trailing-edge bond (each may have a free end);
* with a trailing-edge closure or bond (decision 0030): no bay holds both,
  skin triangles lie in the closure only (its changeover bay), and every bond
  row meets the skin (a Y junction).

When the mesh carries skeleton lines (partition mesher), :func:`check_skeleton`
runs too (decision 0015): each line's node sits at its station, consecutive
stations are joined by a mesh edge (a skeleton line is a mesh line), every line
on the skin loop is on skin elements, and a junction's or free edge's node is
on its member's elements wherever the member is meshed.

Given the blade, :func:`check_junctions` adds one more (decision 0017): every
station node shared by the skin and a web or stringer lies on both mid-lines
of the section at its span.

:func:`check_quadratic_shell_mesh` is the gate for the curved 8-node / 6-node
mesh (decision 0021): its linear mesh passes :func:`check_shell_mesh`, every
mid-side node is shared by the elements on its edge, and every curved element
has a positive scaled Jacobian at its nodes, centre and Gauss points.

:func:`check_shell_mesh` returns the problems as messages;
:func:`assert_shell_mesh` raises :class:`ShellMeshInvariantError` on any.
``shell_mesh(..., strict=True)`` runs the gate on the mesh it returns.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at
from implicit_geometry_kernel.mesh.quality.jacobian import curved_jacobian_quality, linear_jacobian_quality
from implicit_geometry_kernel.mesh.shell.types import ShellMesh

#: Surface kinds a shell mesh may carry (same as ``mesh.shell.SURFACES``).
_SURFACES = ("skin", "web", "rib", "tip_closure", "stringer", "trailing_edge_bond")
_SIDES = ("suction_surface", "pressure_surface", "")
#: The trailing-edge closure partition (decision 0030).
_CLOSURE = "trailing_edge_closure"

#: Per-element fields that must have one entry per element. ``constructor`` is
#: checked only when it is set.
_PER_ELEMENT = ("name", "surface", "partition", "thickness", "eccentricity", "layers", "layer_thicknesses")


class ShellMeshInvariantError(ValueError):
    """A shell mesh broke one or more hard invariants; ``problems`` lists them."""

    def __init__(self, problems: list[str]):
        self.problems = list(problems)
        head = f"shell mesh breaks {len(problems)} invariant(s)"
        super().__init__(head + ":\n  " + "\n  ".join(problems[:20]) + ("\n  ..." if len(problems) > 20 else ""))


def _scale(nodes: np.ndarray) -> float:
    if len(nodes) == 0:
        return 1.0
    span = float(np.linalg.norm(nodes.max(axis=0) - nodes.min(axis=0)))
    return span if span > 0.0 else 1.0


def _area(p: np.ndarray) -> float:
    """Area of a (possibly non-planar) polygon from its Newell normal."""
    c = p.mean(axis=0)
    q = p - c
    return 0.5 * float(np.linalg.norm(np.cross(q, np.roll(q, -1, axis=0)).sum(axis=0)))


def _close_pairs(nodes: np.ndarray, tol: float) -> list[tuple[int, int]]:
    """Node pairs closer than ``tol``: a sweep along x, NumPy only."""
    order = np.argsort(nodes[:, 0], kind="stable")
    xs = nodes[order, 0]
    hi = np.searchsorted(xs, xs + tol, side="right")
    out = []
    for a in (int(v) for v in np.flatnonzero(hi - np.arange(len(xs)) > 1)):
        i = int(order[a])
        for b in range(a + 1, int(hi[a])):
            j = int(order[b])
            if float(np.linalg.norm(nodes[i] - nodes[j])) < tol:
                out.append((min(i, j), max(i, j)))
    return sorted(out)


def check_shell_mesh(mesh: ShellMesh, *, tol: float | None = None, limit: int = 5,
                     min_scaled_jacobian: float = 0.0) -> list[str]:
    """Problems with ``mesh`` as messages; empty when every invariant holds.

    ``tol`` is the node-coincidence distance in metres (default ``1e-9`` of
    the mesh's bounding-box diagonal); zero-area elements are those below
    ``tol**2``. An element whose scaled Jacobian
    (:func:`~implicit_geometry_kernel.mesh.quality.linear_jacobian_quality`)
    is at or below ``min_scaled_jacobian`` is reported; the default 0 reports
    folded and inverted elements only. Each check reports at most ``limit``
    offending items, then a count.
    """
    out: list[str] = []
    nodes = np.asarray(mesh.nodes, dtype=float)
    n_nodes, n_cells = len(nodes), len(mesh.elements)
    scale = _scale(nodes) if nodes.ndim == 2 and len(nodes) else 1.0
    tol = 1e-9 * scale if tol is None else float(tol)

    def report(what: str, items: list) -> None:
        if items:
            shown = ", ".join(str(i) for i in items[:limit])
            more = f" (+{len(items) - limit} more)" if len(items) > limit else ""
            out.append(f"{what}: {shown}{more}")

    if nodes.ndim != 2 or (n_nodes and nodes.shape[1] != 3):
        return [f"nodes must be an (n, 3) array, got shape {nodes.shape}"]

    # Per-element fields.
    for name in _PER_ELEMENT:
        n = len(getattr(mesh, name))
        if n != n_cells:
            out.append(f"{name} has {n} entries for {n_cells} elements")
    if len(mesh.constructor) not in (0, n_cells):
        out.append(f"constructor has {len(mesh.constructor)} entries for {n_cells} elements")
    if out:
        return out  # the checks below index these fields by element

    # Connectivity.
    bad_index, short = [], []
    for i, e in enumerate(mesh.elements):
        if any(k < 0 or k >= n_nodes for k in e):
            bad_index.append(i)
        elif len(set(e)) < 3 or len(set(e)) != len(e):
            short.append(i)
    report("elements with a node index out of range", bad_index)
    report("elements with fewer than three distinct nodes or a repeated node", short)
    if bad_index:
        return out

    # Values.
    if not np.all(np.isfinite(nodes)):
        report("non-finite nodes", [int(i) for i in np.flatnonzero(~np.isfinite(nodes).all(axis=1))])
    thickness = np.asarray(mesh.thickness, dtype=float)
    report("elements with non-finite or non-positive thickness",
           [int(i) for i in np.flatnonzero(~(np.isfinite(thickness) & (thickness > 0.0)))])
    ecc = np.asarray(mesh.eccentricity, dtype=float).reshape(n_cells, -1)
    report("elements with non-finite eccentricity", [int(i) for i in np.flatnonzero(~np.isfinite(ecc).all(axis=1))])
    report("elements with an unknown surface", [i for i, s in enumerate(mesh.surface) if s not in _SURFACES])
    owner_z = getattr(mesh, "owner_z", ())
    if len(owner_z) not in (0, n_cells):
        out.append(f"owner_z has {len(owner_z)} entries for {n_cells} elements")
    elif len(owner_z) and len(mesh.z0) == n_cells and len(mesh.z1) == n_cells:
        # BG-067: the owning station names the partition and is one end of the element's bay.
        report("elements owned by a station outside their bay", [
            i for i, (o, a, b) in enumerate(zip(owner_z, mesh.z0, mesh.z1))
            if abs(float(o) - float(a)) > tol and abs(float(o) - float(b)) > tol])
    wall_z = getattr(mesh, "wall_z", ())
    if len(wall_z) not in (0, n_cells):
        out.append(f"wall_z has {len(wall_z)} entries for {n_cells} elements")
    elif len(wall_z) and len(mesh.z0) == n_cells and len(mesh.z1) == n_cells:
        report("elements whose wall is read outside their bay", [
            i for i, (w, a, b) in enumerate(zip(wall_z, mesh.z0, mesh.z1))
            if not float(a) - tol <= float(w) <= float(b) + tol])
    side = getattr(mesh, "side", ())
    if len(side) not in (0, n_cells):
        out.append(f"side has {len(side)} entries for {n_cells} elements")
    elif len(side):
        report("elements with an unknown side", [
            i for i, v in enumerate(side) if v not in _SIDES or (v and mesh.surface[i] != "skin")])

    # Nodes: all used, none coincident.
    used = np.zeros(n_nodes, dtype=bool)
    for e in mesh.elements:
        used[list(e)] = True
    report("unused nodes", [int(i) for i in np.flatnonzero(~used)])
    if n_nodes > 1 and np.all(np.isfinite(nodes)):
        pairs = _close_pairs(nodes, tol)
        report(f"coincident node pairs (closer than {tol:.3g} m)", [tuple(int(v) for v in p) for p in pairs])

    # Elements: unique, with area.
    seen: dict[frozenset, int] = {}
    dup = []
    for i, e in enumerate(mesh.elements):
        cell = frozenset(e)
        if cell in seen:
            dup.append((seen[cell], i))
        else:
            seen[cell] = i
    report("duplicate elements", dup)
    if np.all(np.isfinite(nodes)):
        zero = [i for i, e in enumerate(mesh.elements)
                if len(set(e)) >= 3 and _area(nodes[list(e)]) <= tol * tol]
        report("zero-area elements", zero)
        scaled = linear_jacobian_quality(nodes, mesh.elements)["scaled_jacobian"]
        skip = set(zero) | set(short)
        report(f"elements with a scaled Jacobian at or below {min_scaled_jacobian:g} (folded or inverted)",
               [(int(i), round(float(scaled[i]), 4)) for i in np.flatnonzero(scaled <= min_scaled_jacobian)
                if int(i) not in skip])

        # A five-sided skin or web element is a count change by one (plan row SS8).
        out += _check_pentagons(mesh, nodes, tol, limit)

    # Edges: orientation per surface kind, and where free edges may lie.
    directed: dict[str, dict[tuple[int, int], list[bool]]] = defaultdict(lambda: defaultdict(list))
    owners: dict[tuple[int, int], list[int]] = defaultdict(list)
    for i, (e, surface) in enumerate(zip(mesh.elements, mesh.surface)):
        for a, b in zip(e, e[1:] + e[:1]):
            key = (a, b) if a < b else (b, a)
            directed[surface][key].append(a < b)
            owners[key].append(i)
    flipped = []
    for surface, edges in directed.items():
        for key, dirs in edges.items():
            if len(dirs) == 2 and dirs[0] == dirs[1]:
                flipped.append((surface, key))
    report("edges run the same way by two elements of one surface (inconsistent normals)", flipped)

    z_root = float(min(mesh.stations)) if len(mesh.stations) else (float(nodes[:, 2].min()) if n_nodes else 0.0)
    free = []
    for key, cells in owners.items():
        if len(cells) != 1:
            continue
        if mesh.surface[cells[0]] in ("web", "stringer", "trailing_edge_bond"):
            continue
        if abs(nodes[key[0], 2] - z_root) > tol or abs(nodes[key[1], 2] - z_root) > tol:
            free.append(key)
    report("free edges away from the root station", free)
    out += _check_trailing_edge(mesh, limit)
    if mesh.skeleton and not out:
        out += check_skeleton(mesh, tol=tol, limit=limit)
    return out


def _check_pentagons(mesh: ShellMesh, nodes: np.ndarray, tol: float, limit: int) -> list[str]:
    """Skin and web elements of more than four nodes: only the pentagon of a count change, well shaped.

    Such an element has three nodes on one station and two on the next, and
    the two quads it makes when the two-node side is cut at its middle both
    have their corners turning the same way.
    """
    many, rows, folded = [], [], []
    for i, (e, surface) in enumerate(zip(mesh.elements, mesh.surface)):
        if surface not in ("skin", "web") or len(e) <= 4:
            continue
        if len(e) != 5:
            many.append(i)
            continue
        halves = mesh.pentagon_rows(i, tol=tol)
        if halves is None:
            rows.append(i)
            continue
        wide, narrow = halves
        mid = 0.5 * (nodes[narrow[0]] + nodes[narrow[1]])
        quads = (np.array([nodes[wide[0]], nodes[wide[1]], mid, nodes[narrow[0]]]),
                 np.array([nodes[wide[1]], nodes[wide[2]], nodes[narrow[1]], mid]))
        normal = sum(np.cross(q[2] - q[0], q[3] - q[1]) for q in quads)
        turns = [float(np.cross(q[(c + 1) % 4] - q[c], q[(c + 3) % 4] - q[c]) @ normal) for q in quads for c in range(4)]
        if min(turns) <= 0.0:
            folded.append(i)
    out: list[str] = []
    for what, items in (("skin or web elements of more than five nodes", many),
                        ("five-sided skin or web elements that are not three nodes on one row and two on the next", rows),
                        ("five-sided skin or web elements whose two halves are not both valid quads", folded)):
        if items:
            more = f" (+{len(items) - limit} more)" if len(items) > limit else ""
            out.append(f"{what}: {', '.join(str(i) for i in items[:limit])}{more}")
    return out


def _check_trailing_edge(mesh: ShellMesh, limit: int) -> list[str]:
    """The trailing-edge rules of decision 0030, on a mesh with a closure or a bond.

    * no bay holds both the closure and the bond (they exclude each other);
    * skin triangles lie in the closure (its changeover bay) or where two
      mesh lines meet (decision 0052);
    * the bond is a Y junction: at both stations of each of its bays, one of
      its nodes is a skin node.
    """
    parts, surface, bays = mesh.partition, mesh.surface, mesh.bay
    closure = [i for i, p in enumerate(parts) if p == _CLOSURE]
    bond = [i for i, s in enumerate(surface) if s == "trailing_edge_bond"]
    if not closure and not bond:
        return []
    out: list[str] = []

    def report(what: str, items: list) -> None:
        if items:
            shown = ", ".join(str(i) for i in items[:limit])
            more = f" (+{len(items) - limit} more)" if len(items) > limit else ""
            out.append(f"{what}: {shown}{more}")

    if len(bays) == len(parts):
        both = sorted({int(bays[i]) for i in closure} & {int(bays[i]) for i in bond})
        report("bays with both a trailing-edge closure and a bond (decision 0030)", both)
    # A skin triangle belongs to the closure's changeover bay, or ends a strip
    # between two mesh lines that meet: one of its nodes is then a node two
    # skeleton lines share at a station of its bay (decision 0052, rule 1).
    lines_at: dict[tuple[int, int], int] = {}
    for line in getattr(mesh, "skeleton", ()):
        for j, n in enumerate(line.node):
            if n >= 0:
                lines_at[(j, int(n))] = lines_at.get((j, int(n)), 0) + 1

    def at_a_meeting(i: int) -> bool:
        if len(bays) != len(parts):
            return False
        j = int(bays[i])
        return any(lines_at.get((jj, int(n)), 0) >= 2 for n in mesh.elements[i] for jj in (j, j + 1))

    report("skin triangles outside the trailing-edge closure and not where two mesh lines meet "
           "(decisions 0030 and 0052)",
           [i for i, (e, s, p) in enumerate(zip(mesh.elements, surface, parts))
            if s == "skin" and len(e) == 3 and p != _CLOSURE and not at_a_meeting(i)])
    nodes = np.asarray(mesh.nodes, dtype=float)
    skin_nodes = {int(k) for e, s in zip(mesh.elements, surface) if s == "skin" for k in e}
    rows: dict[tuple[int, float], set[int]] = defaultdict(set)  # (bay, z) -> bond nodes there
    for i in bond:
        for k in mesh.elements[i]:
            rows[(int(bays[i]) if len(bays) == len(parts) else 0, round(float(nodes[k, 2]), 9))].add(int(k))
    report("trailing-edge bond rows without a skin node (no Y junction; bay, z)",
           sorted(key for key, ks in rows.items() if not ks & skin_nodes))
    return out


#: Skeleton line kinds that lie on the skin loop.
_LOOP_LINES = ("junction", "partition_boundary", "band", "ring_start")


def check_skeleton(mesh: ShellMesh, *, tol: float | None = None, limit: int = 5) -> list[str]:
    """Problems with the mesh's skeleton lines as messages (decision 0015); empty when none.

    * each line has one node entry and one held flag per station, and node ids
      are in range (``-1`` marks a station where the line has no node);
    * each node lies at its station's span, within ``tol``;
    * the nodes of consecutive stations are joined by a mesh edge, so the line
      is a mesh line along the span;
    * a line on the skin loop is on skin elements at every station;
    * a ``junction`` or ``free_edge`` node is on an element of its member at
      every station where that member has elements and the line is not held.
    """
    nodes = np.asarray(mesh.nodes, dtype=float)
    tol = 1e-9 * _scale(nodes) if tol is None else float(tol)
    n_st, n_nodes = len(mesh.stations), len(nodes)
    out: list[str] = []
    shape, out_of_range, off_station, unjoined, off_skin, off_member = [], [], [], [], [], []
    edges: set[tuple[int, int]] = set()
    on_surface: dict[str, set[int]] = defaultdict(set)
    member_at: dict[tuple[str, int], set[int]] = defaultdict(set)
    station_of = {round(float(z), 9): j for j, z in enumerate(mesh.stations)}
    for e, surface, part in zip(mesh.elements, mesh.surface, mesh.partition):
        for a, b in zip(e, e[1:] + e[:1]):
            edges.add((a, b) if a < b else (b, a))
        on_surface[surface].update(e)
        if surface in ("web", "stringer", "trailing_edge_bond"):
            for k in e:
                j = station_of.get(round(float(nodes[k, 2]), 9))
                if j is not None:
                    member_at[(str(part), j)].add(int(k))
    for line in mesh.skeleton:
        name = f"{line.kind} {line.key!r}"
        if len(line.node) != n_st or len(line.held) != n_st:
            shape.append(name)
            continue
        if any(not -1 <= k < n_nodes for k in line.node):
            out_of_range.append(name)
            continue
        for j, k in enumerate(line.node):
            if k < 0:
                continue
            if abs(nodes[k, 2] - float(mesh.stations[j])) > tol:
                off_station.append((name, j))
            if line.kind in _LOOP_LINES and k not in on_surface["skin"]:
                off_skin.append((name, j))
            if (line.kind in ("junction", "free_edge") and not line.held[j]
                    and member_at.get((line.member, j)) and k not in member_at[(line.member, j)]):
                off_member.append((name, j))
            if j + 1 < n_st and line.node[j + 1] >= 0:
                a, b = k, line.node[j + 1]
                if (min(a, b), max(a, b)) not in edges:
                    unjoined.append((name, j))

    def report(what: str, items: list) -> None:
        if items:
            shown = ", ".join(str(i) for i in items[:limit])
            more = f" (+{len(items) - limit} more)" if len(items) > limit else ""
            out.append(f"{what}: {shown}{more}")

    report("skeleton lines without one node and one held flag per station", shape)
    report("skeleton lines with a node id out of range", out_of_range)
    report("skeleton nodes off their station", off_station)
    report("skeleton lines not joined by a mesh edge between stations (line, station)", unjoined)
    report("skin skeleton nodes not on the skin (line, station)", off_skin)
    report("junction or free-edge nodes not on their member (line, station)", off_member)
    return out


def _polyline_distance(points, xy: np.ndarray) -> float:
    """Distance in the section plane from ``xy`` to a run polyline."""
    p = np.asarray(points, dtype=float)[:, :2]
    if len(p) == 1:
        return float(np.linalg.norm(p[0] - xy))
    a, d = p[:-1], np.diff(p, axis=0)
    dd = np.einsum("ij,ij->i", d, d)
    t = np.clip(np.einsum("ij,ij->i", xy - a, d) / np.where(dd > 0.0, dd, 1.0), 0.0, 1.0)
    return float(np.min(np.linalg.norm(a + t[:, None] * d - xy, axis=1)))


def junction_offsets(mesh: ShellMesh, geo) -> list[tuple[int, str, float, float, float]]:
    """``(node, member, z, d_skin, d_member)`` for every junction node at a station.

    A junction node is a station node (``node_origin == "station"``) used by a
    skin element and by a web or stringer element. ``d_skin`` is its distance
    in the section plane from the skin mid-line of ``geo.section_at(z)`` and
    ``d_member`` from that member's mid-line there (``nan`` where the member
    is not in the section, as on the end station of a web that ends there).
    On a mesh built with ``section_curve="spline"`` the mid-lines are the
    smooth curves the mesher used (the member's continued along its end
    tangent), not the polylines.
    """
    used_by_skin: set[int] = set()
    members: dict[int, set[str]] = defaultdict(set)
    for cell, surface, part in zip(mesh.elements, mesh.surface, mesh.partition):
        if surface == "skin":
            used_by_skin.update(int(n) for n in cell)
        elif surface in ("web", "stringer", "trailing_edge_bond"):
            for n in cell:
                members[int(n)].add(str(part))
    origin = tuple(mesh.node_origin)
    nodes = np.asarray(mesh.nodes, dtype=float)
    graphs: dict[float, Any] = {}
    rings: dict[float, Any] = {}
    smooth = mesh.recipe is not None and getattr(mesh.recipe, "section_curve", "polyline") == "spline"
    if smooth:
        from implicit_geometry_kernel.blade.section_curves import member_curve, ring_curve
        from implicit_geometry_kernel.mesh.shell.partition_mesh import station_ring_points
    out = []
    for n in sorted(members.keys() & used_by_skin):
        if origin and origin[n] != "station":
            continue
        x, y, z = nodes[n]
        key = round(float(z), 12)
        if key not in graphs:
            graphs[key] = shell_graph_at(geo, float(z))
        g = graphs[key]
        xy = np.array([x, y])
        runs = {r.name: r for r in (*g.webs, *g.branches)}
        if smooth:
            if key not in rings:
                rings[key] = ring_curve(station_ring_points(g))
            d_skin = abs(rings[key].distance(xy).phi)
        else:
            d_skin = min(_polyline_distance(r.points, xy) for r in g.loop)
        for name in sorted(members[n]):
            if name not in runs:
                d = float("nan")
            elif smooth:
                d = abs(member_curve(np.asarray(runs[name].points, float)).distance(xy).phi)
            else:
                d = _polyline_distance(runs[name].points, xy)
            out.append((n, name, float(z), d_skin, d))
    return out


def check_junctions(mesh: ShellMesh, geo, *, tol: float | None = None, limit: int = 5) -> list[str]:
    """Junction nodes off the skin or member mid-line, as messages (decision 0017).

    Every station node shared by the skin and a web or stringer must lie on
    both mid-lines of the section at its span, within ``tol`` metres
    (default ``1e-9`` of the mesh's bounding-box diagonal). The partition
    mesher meets this by construction: each station is a cut, and a web foot
    is the point where the web's mid-line meets the skin's. The ruled-strip
    mesher does not (its feet are off by micrometres) and is not checked by
    ``shell_mesh(strict=True)``.
    """
    nodes = np.asarray(mesh.nodes, dtype=float)
    tol = 1e-9 * _scale(nodes) if tol is None else float(tol)
    off = [(n, name, round(z, 6), max(ds, 0.0 if np.isnan(dm) else dm))
           for n, name, z, ds, dm in junction_offsets(mesh, geo)
           if ds > tol or (not np.isnan(dm) and dm > tol)]
    if not off:
        return []
    shown = ", ".join(f"node {n} on {name} at z={z:g} ({d:.2e} m)" for n, name, z, d in off[:limit])
    more = f" (+{len(off) - limit} more)" if len(off) > limit else ""
    return [f"junction nodes off a mid-line: {shown}{more}"]


def check_quadratic_shell_mesh(mesh, *, tol: float | None = None, limit: int = 5,
                               min_scaled_jacobian: float = 0.0) -> list[str]:
    """Problems with a curved :class:`~implicit_geometry_kernel.mesh.shell.QuadraticShellMesh`.

    * the linear mesh passes :func:`check_shell_mesh`;
    * each element has its linear element's corners, then one mid-side node
      per edge (8 for a quad, 6 for a triangle), each a mid-side node id;
    * each mid-side node is the one :attr:`mid_edge` gives for its edge, so
      every element on an edge shares it (the mesh is conforming);
    * mid-side nodes are finite;
    * every element's scaled Jacobian at its nodes, centre and Gauss points
      (:func:`~implicit_geometry_kernel.mesh.quality.curved_jacobian_quality`)
      is above ``min_scaled_jacobian``: no curved element folds inside while
      its corners look fine.
    """
    out = check_shell_mesh(mesh.linear, tol=tol, limit=limit, min_scaled_jacobian=min_scaled_jacobian)
    if out:
        return out
    nodes = np.asarray(mesh.nodes, dtype=float)
    n_lin = len(mesh.linear.nodes)

    def report(what: str, items: list) -> None:
        if items:
            shown = ", ".join(str(i) for i in items[:limit])
            more = f" (+{len(items) - limit} more)" if len(items) > limit else ""
            out.append(f"{what}: {shown}{more}")

    if len(mesh.elements) != len(mesh.linear.elements):
        return [f"{len(mesh.elements)} curved elements for {len(mesh.linear.elements)} linear ones"]
    mid_of = {(int(a), int(b)): n_lin + k for k, (a, b) in enumerate(np.asarray(mesh.mid_edge).reshape(-1, 2))}
    if len(nodes) != n_lin + len(mid_of):
        out.append(f"{len(nodes) - n_lin} mid-side nodes for {len(mid_of)} mid edges")
    wrong_corners, wrong_mids = [], []
    for i, (conn, lin) in enumerate(zip(mesh.elements, mesh.linear.elements)):
        k = len(lin)
        if len(conn) != 2 * k or tuple(conn[:k]) != tuple(lin):
            wrong_corners.append(i)
            continue
        for j, (a, b) in enumerate(zip(lin, lin[1:] + lin[:1])):
            if mid_of.get((a, b) if a < b else (b, a)) != conn[k + j]:
                wrong_mids.append(i)
                break
    report("curved elements whose corners are not their linear element's", wrong_corners)
    report("curved elements with a mid-side node not shared on its edge", wrong_mids)
    report("non-finite mid-side nodes", [int(i) + n_lin for i in np.flatnonzero(~np.isfinite(nodes[n_lin:]).all(axis=1))])
    if out:
        return out
    scaled = curved_jacobian_quality(nodes, mesh.elements)["scaled_jacobian"]
    report(f"curved elements with a scaled Jacobian at or below {min_scaled_jacobian:g} (folded or inverted)",
           [(int(i), round(float(scaled[i]), 4)) for i in np.flatnonzero(scaled <= min_scaled_jacobian)])
    return out


def assert_quadratic_shell_mesh(mesh, *, tol: float | None = None):
    """Return the curved ``mesh`` if :func:`check_quadratic_shell_mesh` finds nothing, else raise."""
    problems = check_quadratic_shell_mesh(mesh, tol=tol)
    if problems:
        raise ShellMeshInvariantError(problems)
    return mesh


def assert_shell_mesh(mesh: ShellMesh, *, tol: float | None = None, geo=None) -> ShellMesh:
    """Return ``mesh`` if every invariant holds, else raise :class:`ShellMeshInvariantError`.

    With ``geo``, junction nodes are checked too (:func:`check_junctions`).
    """
    problems = check_shell_mesh(mesh, tol=tol)
    if geo is not None:
        problems += check_junctions(mesh, geo, tol=tol)
    if problems:
        raise ShellMeshInvariantError(problems)
    return mesh


__all__ = [
    "ShellMeshInvariantError",
    "assert_quadratic_shell_mesh",
    "assert_shell_mesh",
    "check_junctions",
    "check_quadratic_shell_mesh",
    "check_shell_mesh",
    "check_skeleton",
    "junction_offsets",
]
