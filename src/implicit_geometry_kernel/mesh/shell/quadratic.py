"""Optional curved, second-order shell mesh: 8-node quads and 6-node triangles (plan G20).

:func:`quadratic_shell_mesh` adds one mid-side node to every element edge of a
:class:`~implicit_geometry_kernel.mesh.shell.ShellMesh`, so skin and web quads
become 8-node serendipity quads (``quad8``) and rib and tip triangles 6-node
triangles (``tri6``). The corner nodes, their ids, the element order and every
per-element field stay those of the linear mesh; mid-side nodes are appended
after its nodes.

Mid-side nodes are placed on the geometry, not on the straight edge:

* an edge of a skin, web or stringer element goes on its partition's smooth
  patch :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch` (decision
  0017) at the mean of its two corners' (t, z): ``t`` is each corner's
  normalised arc length across the partition on the cut at its own span, so an
  edge along a station stays on that station's mid-line;
* an edge across a bay goes on the patch at mid-bay, at the point closest to the
  edge's own middle (R9.40), or on the partition's end where both corners are on
  it. The mean of the corners' ``t`` is not that point where the partition's
  extent changes in the bay; where the two are more than a quarter of the edge
  apart the partition's end has jumped, and the node goes on the cut's mid-line;
* an edge shared by the skin and a web (a junction line) goes on the web's
  patch, whose end row is the junction, so skin and web share that node;
* where the patch cannot be used (a corner off the partition's mid-line, as on many nodes of
  the ruled-strip mesh, a partition present at too few stations, or one whose
  end jumps in the bay) the node goes on the cut's mid-line itself: the arc midpoint for an
  edge along a station, the closest point at mid-bay for an edge across one;
* the trailing-edge bond (decision 0030): its junction line with the skin goes
  on the skin's patch; an edge along a station goes on the bond's mid-line
  there; any other edge across a bay is moved from the straight edge as far as
  the junction's mid-side node in that bay, because the bond is a few skin
  thicknesses wide and the trailing edge's sagitta across a bay can be wider;
* an edge of rib and tip-closure triangles only lies in the station plane, so
  its mid-side node is the edge midpoint.

Each mid-side node is shared by every element on its edge, so the mesh stays
conforming. Node order per element is the S8R / Gmsh / VTK order: the corners as
in the linear element, then the mid-sides of edges 0-1, 1-2, 2-3 (and 3-0).
Nine-node quads (a centre node) are not offered.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at
from implicit_geometry_kernel.mesh.quality.shape import (
    _QUAD8_D,
    _TRI6_D,
    quad8_derivatives,
    tri6_derivatives,
)
from implicit_geometry_kernel.mesh.shell.types import ShellMesh
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: How each mid-side node was placed (``QuadraticShellMesh.mid_method``).
MID_METHODS = ("patch", "section", "plane")


class FoldedElementsWarning(UserWarning):
    """:func:`quadratic_shell_mesh` made curved elements that fold (decision 0033, rule 7).

    Carries ``elements`` (their indices), ``bays`` and ``min_scaled_jacobian``, the
    signed margin: the smallest scaled Jacobian of any curved element (at or below
    0 where one folds). ``strict=True`` refuses such a mesh instead.

    Parameters
    ----------
    message : str
        Warning text.
    elements : tuple of int
        Indices of the folded curved elements.
    bays : tuple of int
        Station bays that hold them.
    min_scaled_jacobian : float
        Smallest scaled Jacobian of any curved element.
    """

    def __init__(self, message: str, *, elements: tuple[int, ...], bays: tuple[int, ...],
                 min_scaled_jacobian: float) -> None:
        super().__init__(message)
        self.elements = elements
        self.bays = bays
        self.min_scaled_jacobian = min_scaled_jacobian

#: Parameters across a patch at which its curve at mid-bay is read to find the closest point.
_CURVE_T = np.linspace(0.0, 1.0, 257)
#: A corner this near an end of its partition's parameter is on that end.
_END_T = DEFAULT_TOLERANCES.parameter
#: The share of an edge a mid-side node may slide from its middle: at a quarter the Jacobian
#: vanishes at the corner.
_QUARTER = 0.25
#: A mid-side node this share of its edge from the edge's middle or nearer is not checked (BG-308).
_DEGENERATE = 1e-3
_SHEETS = ("skin", "web", "stringer", "trailing_edge_bond")


@dataclass(frozen=True)
class QuadraticShellMesh:
    """A shell mesh with a curved mid-side node on every element edge.

    ``nodes[:n_linear]`` are the linear mesh's nodes with the same ids; the
    mid-side nodes follow. ``elements[i]`` is element ``i`` of the linear mesh
    with its mid-side nodes appended: 8 ids for a quad (``quad8``), 6 for a
    triangle (``tri6``). Every per-element field (``name``, ``surface``,
    ``partition``, ``thickness``, ``eccentricity``, ``layers``, …) is the linear
    mesh's, read through :attr:`linear`.

    Attributes
    ----------
    linear:
        The linear mesh the corners come from.
    nodes:
        ``(n_linear + n_mid, 3)`` coordinates, metres.
    elements:
        Corner then mid-side node ids of each element.
    mid_edge:
        ``(n_mid, 2)`` corner node ids of the edge each mid-side node sits on.
    mid_method:
        How each mid-side node was placed: one of :data:`MID_METHODS`.
    mid_offset:
        Distance of each mid-side node from its straight edge's midpoint,
        metres: the curvature the linear mesh leaves out.
    """

    linear: ShellMesh
    nodes: np.ndarray
    elements: tuple[tuple[int, ...], ...]
    mid_edge: np.ndarray
    mid_method: tuple[str, ...]
    mid_offset: np.ndarray = field(default_factory=lambda: np.empty(0))

    @property
    def n_linear(self) -> int:
        """Number of corner (linear mesh) nodes; mid-side nodes start here."""
        return len(self.linear.nodes)

    @property
    def element_type(self) -> tuple[str, ...]:
        """``quad8`` or ``tri6`` for each element."""
        return tuple("quad8" if len(e) == 8 else "tri6" for e in self.elements)

    @property
    def quads(self) -> tuple[int, ...]:
        """Indices of the 8-node quads."""
        return tuple(i for i, e in enumerate(self.elements) if len(e) == 8)

    @property
    def triangles(self) -> tuple[int, ...]:
        """Indices of the 6-node triangles."""
        return tuple(i for i, e in enumerate(self.elements) if len(e) == 6)

    # Per-element and per-mesh data of the linear mesh.
    @property
    def name(self) -> tuple[str, ...]:
        """Mesh region of each element (as :attr:`ShellMesh.name`)."""
        return self.linear.name

    @property
    def surface(self) -> tuple[str, ...]:
        """``skin``, ``web``, ``stringer``, ``rib`` or ``tip_closure``."""
        return self.linear.surface

    @property
    def partition(self) -> tuple[str, ...]:
        """The cut's partition of each element."""
        return self.linear.partition

    @property
    def thickness(self) -> np.ndarray:
        """Element thickness, metres."""
        return self.linear.thickness

    @property
    def eccentricity(self) -> np.ndarray:
        """Cap eccentricity of each element, metres (see :attr:`ShellMesh.eccentricity`)."""
        return self.linear.eccentricity

    @property
    def layers(self) -> tuple[tuple[str, ...], ...]:
        """Layer labels of each element."""
        return self.linear.layers

    @property
    def layer_thicknesses(self) -> tuple[tuple[float, ...], ...]:
        """Layer thicknesses of each element, metres."""
        return self.linear.layer_thicknesses

    @property
    def layer_angles(self) -> tuple[tuple[float, ...], ...]:
        """Fibre angle of each element's layers, radians about E's ``e1`` (see :attr:`ShellMesh.layer_angles`)."""
        return self.linear.layer_angles

    @property
    def stations(self) -> tuple[float, ...]:
        """Span stations of the linear mesh."""
        return self.linear.stations

    @property
    def constructor(self) -> tuple[str, ...]:
        """How each linear element was built."""
        return self.linear.constructor

    @property
    def bay(self) -> tuple[int, ...]:
        """Span bay (or rib station) of each element."""
        return self.linear.bay

    @property
    def skeleton(self) -> tuple:
        """Skeleton lines of the linear mesh (corner node ids)."""
        return self.linear.skeleton

    @property
    def geometry_digest(self) -> str:
        """Geometry digest of the linear mesh."""
        return self.linear.geometry_digest

    def edge_use(self) -> dict[tuple[int, int], int]:
        """How many elements use each corner edge (as :meth:`ShellMesh.edge_use`).

        Returns
        -------
        dict
            Corner edge ``(i, j)``, ``i < j``, to its element count.
        """
        return self.linear.edge_use()

    def digest(self) -> str:
        """SHA-256 of the linear mesh's :meth:`~ShellMesh.digest` and the mid-side nodes.

        Returns
        -------
        str
            Hex digest.
        """
        import hashlib

        h = hashlib.sha256(self.linear.digest().encode("ascii"))
        arr = np.round(np.asarray(self.nodes[self.n_linear:], np.float64), 12) + 0.0
        h.update(np.ascontiguousarray(arr, dtype="<f8").tobytes())
        h.update(np.asarray(self.mid_edge, dtype="<i8").tobytes())
        return h.hexdigest()

    def provenance_record(self):
        """The linear mesh's :meth:`~ShellMesh.provenance_record` with ``order = 2`` and this mesh's counts and digest in ``details``."""
        record = self.linear.provenance_record()
        return record.with_details(
            order=2,
            linear_digest=record.details["digest"],
            digest=self.digest(),
            n_nodes=int(len(self.nodes)),
            mid_methods={m: int(sum(1 for v in self.mid_method if v == m)) for m in MID_METHODS},
        )

    def provenance(self) -> dict:
        """The linear mesh's :meth:`~ShellMesh.provenance` with ``order = 2`` and this mesh's counts and digest.

        Returns
        -------
        dict
            JSON-ready record.
        """
        out = self.provenance_record().to_dict()
        out.update(out["details"])
        return out


# --------------------------------------------------------------------------- shape functions
# Defined in mesh.quality.shape (the Jacobian measures need them, and mesh.quality
# must not import mesh.shell); re-exported here under their public names.

def _newell(p: np.ndarray) -> np.ndarray:
    n = np.zeros(3)
    for a, b in zip(p, np.roll(p, -1, axis=0)):
        n += np.cross(a, b)
    norm = np.linalg.norm(n)
    return n / norm if norm > 0.0 else n


def scaled_jacobians(mesh: QuadraticShellMesh) -> np.ndarray:
    """Smallest scaled Jacobian of each curved element.

    At the nodes, the centre and the Gauss points of each element,
    ``(x_xi x x_eta) . n / (|x_xi| |x_eta|)`` with ``n`` the linear element's
    unit normal: 1 for a square element, 0 where the element folds, negative
    where it turns inside out. A valid curved mesh has every value above 0.

    The sign agrees with
    :func:`~implicit_geometry_kernel.mesh.quality.curved_jacobian_quality`,
    which also gives the condition number and measures each element against its
    ideal shape (a 6-node triangle against the equilateral one, in all three
    corner frames), so its scaled Jacobian is 1 for an equilateral triangle
    where this one is ``sqrt(3) / 2``.
    """
    nodes = np.asarray(mesh.nodes, float)
    out = np.empty(len(mesh.elements))
    for i, conn in enumerate(mesh.elements):
        p = nodes[list(conn)]
        n_corner = 4 if len(conn) == 8 else 3
        ref = _newell(p[:n_corner])
        worst = np.inf
        for d in _QUAD8_D if len(conn) == 8 else _TRI6_D:
            g = d @ p
            c = np.cross(g[0], g[1])
            s = float(np.linalg.norm(g[0]) * np.linalg.norm(g[1]))
            worst = min(worst, float(c @ ref) / s if s > 0.0 else -np.inf)
        out[i] = worst
    return out


# --------------------------------------------------------------------------- placement

class _Cuts:
    """Cached section cuts: the skin loop and every run, by span position."""

    def __init__(self, geo):
        self.geo = geo
        self._graphs: dict = {}

    def graph(self, z: float):
        key = round(float(z), 12)
        g = self._graphs.get(key)
        if g is None:
            g = shell_graph_at(self.geo, float(z))
            self._graphs[key] = g
        return g

    def run(self, z: float, name: str):
        g = self.graph(z)
        for r in (*g.loop, *g.webs, *getattr(g, "branches", ())):
            if r.name == name:
                return r
        return None

    def runs(self, z: float, name: str) -> list:
        """Every run of partition ``name`` in the cut at ``z``: a partition can come in pieces."""
        g = self.graph(z)
        return [r for r in (*g.loop, *g.webs, *getattr(g, "branches", ())) if r.name == name]

    def loop(self, z: float) -> np.ndarray:
        return np.asarray(self.graph(z).loop_polygon(), float)


class _Section:
    def __init__(self, graph):
        self._graph = graph

    def shell_graph(self):
        return self._graph


class _CachedGeo:
    """The blade with its section cuts served from a :class:`_Cuts` cache (for the patches)."""

    def __init__(self, geo, cuts: _Cuts):
        self._geo = geo
        self._cuts = cuts

    def section_at(self, z: float) -> _Section:
        return _Section(self._cuts.graph(z))

    def __getattr__(self, name: str):
        return getattr(self._geo, name)


def _project(poly: np.ndarray, xy: np.ndarray) -> tuple[float, float, float]:
    """``(s, distance, length)``: arc length to the closest point of a polyline, its distance, the total length."""
    pts = np.asarray(poly, float)[:, :2]
    a, b = pts[:-1], pts[1:]
    d = b - a
    seg = np.linalg.norm(d, axis=1)
    s0 = np.concatenate([[0.0], np.cumsum(seg)])
    dd = np.einsum("ij,ij->i", d, d)
    u = np.where(dd > 0.0, np.einsum("ij,ij->i", xy[:2] - a, d) / np.where(dd > 0.0, dd, 1.0), 0.0)
    u = np.clip(u, 0.0, 1.0)
    q = a + u[:, None] * d
    dist = np.linalg.norm(q - xy[:2], axis=1)
    k = int(np.argmin(dist))
    return float(s0[k] + u[k] * seg[k]), float(dist[k]), float(s0[-1])


def _point_at(poly: np.ndarray, s: float) -> np.ndarray:
    pts = np.asarray(poly, float)[:, :2]
    s0 = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    return np.array([np.interp(s, s0, pts[:, 0]), np.interp(s, s0, pts[:, 1])])


def _section_mid(cuts: _Cuts, member: str, pa: np.ndarray, pb: np.ndarray) -> np.ndarray | None:
    """Mid-side node on the cut's mid-line (the fallback): arc midpoint on a station, closest point across a bay."""
    za, zb = float(pa[2]), float(pb[2])
    zm = 0.5 * (za + zb)
    if member == "loop":
        poly = cuts.loop(zm)
        closed = True
    else:
        run = cuts.run(zm, member)
        if run is None:
            return None
        poly = np.asarray(run.points, float)
        closed = False
    if abs(za - zb) <= 1e-12 * max(1.0, abs(za)):
        sa, _, length = _project(poly, pa)
        sb, _, _ = _project(poly, pb)
        if closed:
            gap = (sb - sa) % length
            sm = (sa + 0.5 * gap) % length if gap <= 0.5 * length else (sa - 0.5 * (length - gap)) % length
        else:
            sm = 0.5 * (sa + sb)
        xy = _point_at(poly, sm)
    else:
        mid = 0.5 * (pa + pb)
        s, _, _ = _project(poly, mid)
        xy = _point_at(poly, s)
    return np.array([xy[0], xy[1], zm])


def _explained_offset(poly: np.ndarray, pa: np.ndarray, pb: np.ndarray, eps: float) -> float:
    """The largest distance from the edge ``pa``-``pb`` at which its cut's curvature can put a mid-side node (BG-308).

    Of all curves joining two points ``L`` apart whose curvature is at most ``k``, the circular
    arc of curvature ``k`` lies furthest from the chord: ``(1 - sqrt(1 - (k L / 2)^2)) / k``
    while ``k L <= 2``. Past that the curve can turn back; it then lies within half its arc
    length ``l`` of either end. ``k`` is the largest curvature of the circle through three
    neighbouring points of the cut's own outline between the corners' projections (one point
    more each side), exact on a sampled circle; ``l`` is the outline's length between them.
    Where the outline has a corner (a pinched trailing edge) the circle through it can be
    flatter than the corner, so the limit is never less than the outline's own height over
    the edge: the furthest of its points between the projections from the edge's line.
    ``eps`` is the cut's own tolerance.
    """
    pts = np.asarray(poly, float)[:, :2]
    sa, _, _ = _project(pts, pa)
    sb, _, _ = _project(pts, pb)
    lo, hi = min(sa, sb), max(sa, sb)
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s0 = np.concatenate([[0.0], np.cumsum(seg)])
    inside = np.flatnonzero((s0 > lo) & (s0 < hi))
    first = int(np.searchsorted(s0, lo, side="right")) - 1
    last = int(np.searchsorted(s0, hi))
    kappa = 0.0
    for i in sorted({*inside.tolist(), first, first + 1, last - 1, last}):
        if 0 < i < len(pts) - 1:
            u, v, w = pts[i] - pts[i - 1], pts[i + 1] - pts[i], pts[i + 1] - pts[i - 1]
            span = float(np.linalg.norm(w))
            if span > 0.0 and seg[i - 1] > 0.0 and seg[i] > 0.0:
                sine = abs(float(u[0] * v[1] - u[1] * v[0])) / (seg[i - 1] * seg[i])
                kappa = max(kappa, 2.0 * sine / span)
    a2, b2 = np.asarray(pa, float)[:2], np.asarray(pb, float)[:2]
    chord = float(np.linalg.norm(b2 - a2))
    height = 0.0
    if chord > 0.0 and inside.size:
        e = (b2 - a2) / chord
        rel = pts[inside] - a2
        height = float(np.max(np.abs(rel[:, 0] * e[1] - rel[:, 1] * e[0])))
    if kappa * chord >= 2.0:
        bound = 0.5 * (hi - lo)
    elif kappa > 0.0:
        bound = (1.0 - np.sqrt(1.0 - (0.5 * kappa * chord) ** 2)) / kappa
    else:
        bound = 0.0
    return float(max(bound, height) + eps)


def _place_across(curve: np.ndarray, tm: float, pa: np.ndarray, pb: np.ndarray) -> float | None:
    """The patch parameter of an edge across a bay (R9.40): that of its curve's closest point to the edge's middle.

    ``curve`` is the patch at mid-bay (at :data:`_CURVE_T`) and ``tm`` the mean of
    the corners' parameters. ``None`` where the two places are more than a quarter
    of the edge apart: the partition's ends jump in the bay, so one parameter names
    two places on its two stations and the patch between them is not the surface.
    """
    mid = 0.5 * (pa + pb)
    s0 = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(curve[:, :2], axis=0), axis=1))])
    s, _, _ = _project(curve, mid)
    slide = abs(s - float(np.interp(tm, _CURVE_T, s0)))
    if slide > _QUARTER * float(np.linalg.norm(pb - pa)):
        return None
    return float(np.interp(s, s0, _CURVE_T))


def quadratic_shell_mesh(mesh: ShellMesh, geo, *, n_t: int = 33, tol: float = 1e-6,
                         strict: bool = False) -> QuadraticShellMesh:
    """The curved 8-node / 6-node version of ``mesh`` (plan G20).

    Parameters
    ----------
    mesh:
        A linear shell mesh from :func:`~implicit_geometry_kernel.mesh.shell_mesh`
        (either mesher). Elements of five or more nodes are refused.
    geo:
        The blade it was meshed from.
    n_t:
        Samples across each partition for its smooth patch (see
        :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch`).
    tol:
        A corner farther than ``tol`` times the local chord from its partition's
        mid-line on the cut is off the patch; its edges' mid-side nodes are put
        on the cut instead.
    strict:
        Check the result with
        :func:`~implicit_geometry_kernel.mesh.shell.invariants.check_quadratic_shell_mesh`
        (conformity and a positive scaled Jacobian at every sample point) and
        raise :class:`~implicit_geometry_kernel.mesh.shell.ShellMeshInvariantError`
        on any problem.

    Returns
    -------
    QuadraticShellMesh
        Corners as ``mesh``; one shared mid-side node per edge, on the geometry.
    """
    from implicit_geometry_kernel.blade.patch import PartitionPatch

    if any(len(e) > 4 for e in mesh.elements):
        raise ValueError("the mesh has polygons of five or more nodes: only triangles and quads can be made quadratic")
    nodes = np.asarray(mesh.nodes, float)
    cuts = _Cuts(geo)
    cached = _CachedGeo(geo, cuts)
    stations = sorted(float(z) for z in mesh.stations)

    # Every edge once, with the elements on it, in first-use order.
    users: dict[tuple[int, int], list[int]] = {}
    for i, conn in enumerate(mesh.elements):
        for a, b in zip(conn, conn[1:] + conn[:1]):
            users.setdefault((a, b) if a < b else (b, a), []).append(i)

    def chord_at(z: float) -> float:
        return float(geo.interpolate(float(z))[0])

    # The (t, distance) of a node on a partition's run at the node's own span.
    t_cache: dict = {}

    def node_t(n: int, part: str) -> float:
        key = (n, part)
        if key not in t_cache:
            p = nodes[n]
            run = cuts.run(float(p[2]), part)
            if run is None:
                t_cache[key] = np.nan
            else:
                s, dist, length = _project(np.asarray(run.points, float), p)
                ok = dist <= tol * chord_at(float(p[2])) and length > 0.0
                t_cache[key] = s / length if ok else np.nan
        return t_cache[key]

    patches: dict = {}

    def patch_for(part: str, za: float, zb: float):
        """The partition's patch over the contiguous run of stations holding [za, zb], or None."""
        key = part
        if key not in patches:
            present = [z for z in stations if cuts.run(z, part) is not None]
            patches[key] = (present, {})
        present, built = patches[key]
        # A node inside a bay (a count transition's, decision 0052) is held by the bay's two stations.
        z_lo, z_hi = min(za, zb), max(za, zb)
        lo = next((k for k in range(len(present) - 1, -1, -1) if present[k] <= z_lo + 1e-9), None)
        hi = next((k for k, z in enumerate(present) if z >= z_hi - 1e-9), None)
        if lo is None or hi is None:
            return None
        # The contiguous stretch of present stations (as consecutive mesh stations) around lo..hi.
        idx = [stations.index(z) for z in present]
        a, b = min(lo, hi), max(lo, hi)
        while a > 0 and idx[a - 1] == idx[a] - 1:
            a -= 1
        while b < len(idx) - 1 and idx[b + 1] == idx[b] + 1:
            b += 1
        if b - a < 1:
            return None
        if (a, b) not in built:
            try:
                built[(a, b)] = PartitionPatch(cached, part, present[a:b + 1], n_t=n_t, sampling="flag")
            except ValueError as exc:
                from implicit_geometry_kernel.provenance import emit_event
                emit_event("fallback", "mesh.shell.quadratic", "no partition patch for these bays, so their elements stay straight", error=str(exc))
                built[(a, b)] = None
        return built[(a, b)]

    curves: dict = {}

    def patch_curve(patch, zm: float) -> np.ndarray:
        """The patch's curve at mid-bay ``zm``, at the parameters :data:`_CURVE_T`."""
        key = (id(patch), round(zm, 12))
        if key not in curves:
            curves[key] = np.asarray(patch.points(_CURVE_T, zm), float)
        return curves[key]

    mids: list[np.ndarray] = []
    methods: list[str] = []
    edge_ids: dict[tuple[int, int], int] = {}
    requests: dict = {}  # (patch id, z) -> [(edge, t)]
    bond_across: list = []  # (edge, bay): trailing-edge bond edges across a bay, off the junction
    patch_by_id: dict = {}
    run_of: dict[tuple[int, int], tuple[str, str]] = {}  # edge -> (member, part) of a mid-node on a sheet
    for edge, els in users.items():
        a, b = edge
        pa, pb = nodes[a], nodes[b]
        sheet = [i for i in els if mesh.surface[i] in _SHEETS]
        edge_ids[edge] = len(mids)
        mids.append(0.5 * (pa + pb))
        if not sheet:
            methods.append("plane")
            continue
        # The trailing-edge bond's junction with the skin goes on the skin's
        # patch, like the rest of the trailing edge; on a web it is the web's.
        members = [i for i in sheet if mesh.surface[i] not in ("skin", "trailing_edge_bond")]
        if not members and all(mesh.surface[i] == "trailing_edge_bond" for i in sheet):
            members = sheet
        i0 = members[0] if members else sheet[0]
        part = mesh.partition[i0]
        member = "loop" if mesh.surface[i0] == "skin" else mesh.name[i0]
        ta, tb = node_t(a, part), node_t(b, part)
        run_of[edge] = (member, part)
        if mesh.surface[i0] == "trailing_edge_bond":
            # The bond is a strip a few skin thicknesses wide; the trailing
            # edge's sagitta across a bay can be wider. An edge along a station
            # goes on the bond's mid-line; one across a bay moves with the
            # bond's junction in that bay (below), so the strip does not fold.
            across = abs(float(pa[2]) - float(pb[2])) > 1e-9
            q = None if across else _section_mid(cuts, member, pa, pb)
            if q is not None:
                mids[-1] = q
            elif across:
                bond_across.append((edge, int(mesh.bay[i0])))
            methods.append("section" if q is not None else "plane")
            continue
        patch = patch_for(part, float(pa[2]), float(pb[2])) if np.isfinite(ta) and np.isfinite(tb) else None
        if patch is not None:
            patch_by_id[id(patch)] = patch
            zm = 0.5 * (float(pa[2]) + float(pb[2]))
            tm: float | None = 0.5 * (ta + tb)
            along = abs(float(pa[2]) - float(pb[2])) <= 1e-9
            if not along and not (max(ta, tb) <= _END_T or min(ta, tb) >= 1.0 - _END_T):
                tm = _place_across(patch_curve(patch, zm), 0.5 * (ta + tb), pa, pb)
            if tm is not None:
                requests.setdefault((id(patch), round(zm, 12)), []).append((edge, tm, zm))
                methods.append("patch")
                continue
        q = _section_mid(cuts, member, pa, pb)
        if q is not None:
            mids[-1] = q
        methods.append("section" if q is not None else "plane")
    for (pid, _zkey), items in requests.items():
        patch = patch_by_id[pid]
        zm = items[0][2]
        pts = patch.points([t for _e, t, _z in items], zm)
        for (edge, _t, _z), p in zip(items, pts):
            mids[edge_ids[edge]] = p

    if bond_across:
        # Each moves as the bond's junction with the skin moves in its bay.
        skin_nodes = {int(k) for e, srf in zip(mesh.elements, mesh.surface) if srf == "skin" for k in e}
        shift: dict = {}
        for (a, b), els in users.items():
            if a in skin_nodes and b in skin_nodes and abs(float(nodes[a, 2] - nodes[b, 2])) > 1e-9:
                for i in els:
                    if mesh.surface[i] == "trailing_edge_bond":
                        k = edge_ids[(a, b)]
                        shift[int(mesh.bay[i])] = (mids[k] - 0.5 * (nodes[a] + nodes[b]), methods[k])
        for edge, bay in bond_across:
            if bay in shift:
                k = edge_ids[edge]
                mids[k] = mids[k] + shift[bay][0]
                methods[k] = shift[bay][1]

    _hold_to_curvature(mids, methods, edge_ids, run_of, nodes, cuts, chord_at)

    n_lin = len(nodes)
    mid_arr = np.asarray(mids, float).reshape(-1, 3)
    edges = list(users)
    elements = []
    for conn in mesh.elements:
        extra = []
        for a, b in zip(conn, conn[1:] + conn[:1]):
            extra.append(n_lin + edge_ids[(a, b) if a < b else (b, a)])
        elements.append(tuple(int(n) for n in conn) + tuple(extra))
    chord_mid = 0.5 * (nodes[[e[0] for e in edges]] + nodes[[e[1] for e in edges]]) if edges else np.empty((0, 3))
    curved = QuadraticShellMesh(
        linear=mesh,
        nodes=np.vstack([nodes, mid_arr]),
        elements=tuple(elements),
        mid_edge=np.asarray(edges, dtype=np.int64).reshape(-1, 2),
        mid_method=tuple(methods),
        mid_offset=np.linalg.norm(mid_arr - chord_mid, axis=1),
    )
    if strict:
        from implicit_geometry_kernel.mesh.shell.invariants import assert_quadratic_shell_mesh

        return assert_quadratic_shell_mesh(curved)
    _warn_on_folds(curved)
    return curved


def _run_under(runs, pa: np.ndarray, pb: np.ndarray, eps: float) -> np.ndarray | None:
    """The points of the run, of a partition's pieces, that the edge ``pa``-``pb`` lies on:
    the nearest, and only if both ends are within ``eps`` of it, else ``None``."""
    best = None
    for run in runs:
        poly = np.asarray(run.points, float)[:, :2]
        if len(poly) < 2:
            continue
        d = max(_to_run(poly, np.asarray(pa, float)[:2]), _to_run(poly, np.asarray(pb, float)[:2]))
        if best is None or d < best[0]:
            best = (d, np.asarray(run.points, float))
    return best[1] if best is not None and best[0] <= eps else None


def _to_run(poly: np.ndarray, p: np.ndarray) -> float:
    """Distance from ``p`` to the polyline ``poly``; a piece of no length counts as its point."""
    a, d = poly[:-1], np.diff(poly, axis=0)
    dd = np.einsum("ij,ij->i", d, d)
    t = np.zeros(len(a))
    long = dd > 0.0
    t[long] = np.clip(np.einsum("ij,ij->i", p - a[long], d[long]) / dd[long], 0.0, 1.0)
    return float(np.min(np.linalg.norm(a + t[:, None] * d - p, axis=1)))


def _hold_to_curvature(mids, methods, edge_ids, run_of, nodes, cuts, chord_at) -> None:
    """Refuse a mid-side node further from its edge than its cut's curvature explains (BG-308).

    A node of an edge along a station that is too far is put on the cut instead, with a
    ``fallback`` event; one still too far raises: the mesher never hands back a node off the
    blade. The limit is :func:`_explained_offset` on the edge's own cut. An edge across a
    bay is not checked: its offset can come from the span's curvature (a root transition,
    prebend, a curved taper), which no cut gives; nor is one with no piece of its partition
    in the cut within the cut's tolerance of both its ends (counted in the event). A
    partition can come in pieces; the edge is judged on the piece it lies on.
    """
    from implicit_geometry_kernel.provenance import emit_event

    moved = unread = 0
    for edge, (member, part) in run_of.items():
        k = edge_ids[edge]
        pa, pb = nodes[edge[0]], nodes[edge[1]]
        if abs(float(pa[2]) - float(pb[2])) > DEFAULT_TOLERANCES.coincident:
            continue
        off = float(np.linalg.norm(mids[k] - 0.5 * (pa + pb)))
        if off <= _DEGENERATE * float(np.linalg.norm(pb - pa)):
            continue
        z = float(pa[2])
        poly = _run_under(cuts.runs(z, part), pa, pb, DEFAULT_TOLERANCES.fidelity * chord_at(z))
        if poly is None:
            unread += 1
            continue
        limit = _explained_offset(poly, pa, pb, DEFAULT_TOLERANCES.fidelity * chord_at(z))
        if off <= limit:
            continue
        q = _section_mid(cuts, member, pa, pb)
        if q is not None and float(np.linalg.norm(q - 0.5 * (pa + pb))) <= limit:
            mids[k] = q
            methods[k] = "section"
            moved += 1
            continue
        raise ValueError(f"quadratic_shell_mesh: the mid-side node of an edge of {part!r} at z = {pa[2]:.6g} to "
                         f"{pb[2]:.6g} m is {off:.3g} m from the edge, more than the cut's curvature allows "
                         f"({limit:.3g} m), and the cut gives none nearer (BG-308)")
    if moved or unread:
        emit_event("fallback", "mesh.shell.quadratic",
                   "mid-side nodes further from their edges than the cut's curvature allows are put on the cut",
                   edges=moved, unchecked=unread)


def _warn_on_folds(curved: QuadraticShellMesh) -> None:
    """Warn, with the margin, where a curved element folds (rule 7: never hand one back silently)."""
    import warnings

    if not len(curved.elements):
        return
    scaled = scaled_jacobians(curved)
    folded = np.flatnonzero(~(scaled > 0.0))
    if not len(folded):
        return
    mesh = curved.linear
    bays = tuple(sorted({int(mesh.bay[i]) for i in folded})) if len(getattr(mesh, "bay", ())) else ()
    parts = sorted({str(mesh.partition[i]) for i in folded}) if len(getattr(mesh, "partition", ())) else []
    worst = float(np.min(scaled[folded]))
    hint = ""
    if any("trailing_edge" in p for p in parts):
        hint = (" On a blunt or flatback trailing edge this is the pinch; BladeGeometry(trailing_edge=\"medial\")"
                " meshes it without folding (decision 0030).")
    warnings.warn(
        FoldedElementsWarning(
            f"{len(folded)} curved elements fold (smallest scaled Jacobian {worst:.3g}) in bays {list(bays)}"
            f" of {parts}; pass strict=True to refuse such a mesh.{hint}",
            elements=tuple(int(i) for i in folded), bays=bays, min_scaled_jacobian=worst,
        ),
        stacklevel=3,
    )


__all__ = ["MID_METHODS", "FoldedElementsWarning", "QuadraticShellMesh", "quad8_derivatives", "quadratic_shell_mesh",
           "scaled_jacobians", "tri6_derivatives"]
