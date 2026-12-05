"""The blade's conforming shell mesh: quads on the skin and webs, triangles on ribs and the tip.

:func:`shell_mesh` is the kernel's mesh product. Skin and web mid-surfaces are
all-quad mapped strips between span stations. That quad sheet is the node
source: each interior rib and the tip closure is a triangle mesh whose boundary
nodes are indices into the sheet. The fill may add interior nodes only. Every element carries the partition it
lies on and that partition's shell data from the cut
(:class:`~implicit_geometry_kernel.blade.shell_graph.ShellRun`): mesh
thickness, layer names and thicknesses, and the cap eccentricity. Nodes stay on
the skin mid-surface; a consumer applies the eccentricity in its constitutive
law.

A call with no size uses :data:`TIP_H_OVER_C` of the local chord. An explicit
``h`` or ``n_span`` leaves that default off.
"""
from __future__ import annotations

import time
import warnings
from dataclasses import replace
from typing import Any, Mapping, Sequence

import numpy as np

from implicit_geometry_kernel.blade.topology import (
    rib_cell_polygons_from_samples,
    sample_region_polylines,
)
from implicit_geometry_kernel.blade.topology.region_counts import region_counts
from implicit_geometry_kernel.mesh.fill import triangulate_ring
from implicit_geometry_kernel.mesh.quality import MeshRunQuality, quality_rollup, volume_ratio_from_edges
from implicit_geometry_kernel.mesh.quality.metrics import _measure
from implicit_geometry_kernel.mesh.tables import (
    StationDecision, StripDecision, assemble,
)
from implicit_geometry_kernel.profiling import report_stage, stage
from implicit_geometry_kernel.mesh.shell.stations import (
    _chord_at,
    _grade_stations,
    _size_fraction,
    _target_edge,
    _unique_z,
    mesh_stations,
)
from implicit_geometry_kernel.mesh.shell.types import MeshRecipe, ShellMesh
from implicit_geometry_kernel.mesh.shell.orient import (
    _nearest_runs,
    _oriented,
    _plain_ruled,
    _point_key,
    _ruled_station_queries,
    _split_crossed_triangles,
    _weld_triangles,
)
from implicit_geometry_kernel.mesh.shell.spanwise import (
    _closest_on_loop_many,
    _freeze_sagitta,
    _sagitta_pending,
    _span_edges,
)
from implicit_geometry_kernel.mesh.shell.section_blend import (
    _bay_weight,
    _branch_names,
    _cut_chord,
    _edge_sagitta,
    _ensure_site_cuts,
    _lerp_polylines,
    _pin_station_skin_ends,
    _place_polylines,
    _placed_cuts,
    _resample_counts,
    _ring_walks,
    _section_projector,
    _shared_count_gap,
    _snap_stations,
    _station_kind,
    _station_ring,
    _template_at,
)
from implicit_geometry_kernel.mesh.shell.stations import (
    TIP_H_OVER_C,
)
from implicit_geometry_kernel.mesh.shell.orient import (
    orient_shell_elements,
)


SURFACES = ("skin", "web", "rib", "tip_closure", "stringer", "trailing_edge_bond")


_RULED_MEDIAL = (
    "the ruled-strip mesher (removed in 0.9.9) does not mesh trailing_edge='medial' "
    "(decision 0030): mesh it with the partition mesher, method='partition' or 'auto' with h")


RULED_DEPRECATION = (
    "the ruled-strip shell mesher is deprecated and goes in 0.9.9 (decision 0015): "
    "it runs for method=\"ruled\", for a mesh sized by n_span, h_over_c, region_h or "
    "refine or by no size at all, and where the partition mesher refuses a blade. "
    "Size the mesh by h alone, shell_mesh(geo, h=...), to use the partition mesher"
)


def shell_mesh(geo, n_span: int | None = None, *, h: float | None = None,
               h_over_c: float | None = None, n_chord: int = 8,
               zs: Sequence[float] | None = None, polygon_size: float | None = None,
               region_h: Mapping[str, float] | None = None,
               refine: Sequence[tuple[float, float, float]] = (), method: str = "auto",
               sub_partitions: Sequence[Any] = (), strict: bool = False,
               junction_refine: float | None = None, section_curve: str = "polyline",
               section_rtol: float = 1e-3, section_sampling: str = "raise") -> ShellMesh:
    """The blade's conforming shell mesh.

    Stations are ``zs`` or :func:`mesh_stations`. With no size and no station
    count the edge is :data:`TIP_H_OVER_C` of the local chord. ``h`` (metres)
    alone leaves that default off. ``h_over_c`` is the same fraction and
    overrides the default; passing it with ``h`` uses the smaller edge at each
    station. ``n_span`` with no size stays a station count. Each region's node
    count then follows its length
    (:func:`~implicit_geometry_kernel.blade.topology.region_counts.region_counts`);
    a count with no size gives every region ``n_chord`` nodes (odd).
    ``region_h`` sets the element size of named regions
    (``{"le_su": h / 3, "le_pr": h / 3}`` refines the leading edge) and
    ``refine`` adds span stations in ``(z0, z1, dz)`` windows (see
    :func:`mesh_stations`). ``polygon_size`` is the rib and tip triangle spacing
    (default: the median edge of the station ring).

    The skin and web quads are built first. Every interior rib and the tip
    closure indexes those nodes. The triangle fill adds interior nodes only.

    ``method="partition"`` uses the (t, z) partition mesher instead
    (:func:`~implicit_geometry_kernel.mesh.shell.partition_mesh.partition_mesh`,
    decision 0015): it needs ``h``, takes ``zs`` and ``sub_partitions``, and
    meshes webs and caps that start or end along the span on persistent mesh
    lines (decision 0018). ``"auto"`` (the default since 0.9.6) uses
    the partition mesher where it applies and this mesher otherwise
    (``constructor`` tells which built the mesh: ``"partition"`` on its skin
    and web quads). It applies when the mesh is sized by ``h`` alone (no
    ``n_span``, ``h_over_c``, ``region_h`` or ``refine``, which only this
    mesher takes) and the partition mesher accepts the blade. ``"ruled"`` is
    this mesher. It is deprecated and goes in 0.9.9: every call that ends in it
    warns (:data:`RULED_DEPRECATION`), including a call with no size.

    ``junction_refine`` refines the skin and web at every web foot, sized by
    the joint angle (partition mesher only; see
    :func:`~implicit_geometry_kernel.mesh.shell.partition_mesh.partition_mesh`).
    Like ``sub_partitions``, it needs ``h`` alone, and ``"auto"`` raises rather
    than fall back to a mesher that cannot refine junctions.

    ``section_curve="spline"`` puts the station nodes on smooth section
    curves, with web feet where the curves meet (partition mesher only, opt
    in; ``section_rtol`` and ``section_sampling`` set its leave-one-out check).
    Like ``junction_refine``, ``"auto"`` raises rather than fall back.

    A blade built with ``trailing_edge="medial"`` (decision 0030) is meshed by
    the partition mesher only: ``method="ruled"`` raises ``NotImplementedError``,
    and ``"auto"`` raises rather than fall back.

    ``strict=True`` checks the finished mesh against the hard invariants of
    :func:`~implicit_geometry_kernel.mesh.shell.invariants.check_shell_mesh`
    and raises :class:`~implicit_geometry_kernel.mesh.shell.invariants.ShellMeshInvariantError`
    on any violation; a partition mesh is also checked by
    :func:`~implicit_geometry_kernel.mesh.shell.invariants.check_junctions`.
    """
    medial = getattr(geo, "trailing_edge", "pinch") == "medial"
    if strict:
        from implicit_geometry_kernel.mesh.shell.invariants import assert_shell_mesh

        built = shell_mesh(
            geo, n_span, h=h, h_over_c=h_over_c, n_chord=n_chord, zs=zs, polygon_size=polygon_size,
            region_h=region_h, refine=refine, method=method, sub_partitions=sub_partitions,
            junction_refine=junction_refine, section_curve=section_curve, section_rtol=section_rtol,
            section_sampling=section_sampling)
        on_cuts = "partition" in tuple(built.constructor)
        return assert_shell_mesh(built, geo=geo if on_cuts else None)
    if method == "auto" and (h is None or n_span is not None or h_over_c is not None or region_h or refine):
        method = "ruled"  # sized in a way only the ruled-strip mesher takes
        if sub_partitions or junction_refine is not None or section_curve != "polyline":
            raise ValueError("sub_partitions, junction_refine and section_curve need the partition mesher, "
                             "which is sized by h alone")
    if method in ("partition", "auto"):
        if h is None:
            raise ValueError(f'method="{method}" needs h')
        from implicit_geometry_kernel.mesh.shell.partition_mesh import PartitionMeshError, partition_mesh

        try:
            return partition_mesh(geo, h=float(h), zs=zs, sub_partitions=sub_partitions, polygon_size=polygon_size,
                                  junction_refine=junction_refine, section_curve=section_curve,
                                  section_rtol=section_rtol, section_sampling=section_sampling)
        except PartitionMeshError:
            if method == "partition" or junction_refine is not None or section_curve != "polyline" or medial:
                raise
        sub_partitions = ()  # the ruled mesh has no band lines; apply bands with assign_sub_partitions
    elif method != "ruled":
        raise ValueError(f'method must be "ruled", "partition" or "auto", got {method!r}')
    if sub_partitions:
        raise ValueError('sub_partitions need method="partition"; for the ruled mesh use assign_sub_partitions')
    if junction_refine is not None:
        raise ValueError('junction_refine needs method="partition" or "auto"')
    if section_curve != "polyline":
        raise ValueError('section_curve="spline" needs method="partition" or "auto"')
    if medial:
        raise NotImplementedError(_RULED_MEDIAL)
    warnings.warn(RULED_DEPRECATION, DeprecationWarning, stacklevel=2)
    with stage("implicit_geometry_kernel", "shell_mesh") as rec:
        mesh = _shell_mesh_body(
            geo, n_span, h=h, h_over_c=h_over_c, n_chord=n_chord, zs=zs,
            polygon_size=polygon_size, region_h=region_h, refine=refine)
        rec.set("elements", len(mesh.elements))
        if h is not None:
            rec.set("edge_length", float(h))
        if mesh.recipe is not None and mesh.recipe.tip_h_over_c is not None:
            rec.set("h_over_c", float(mesh.recipe.tip_h_over_c))
        from implicit_geometry_kernel.blade.digest import geometry_digest

        return replace(mesh, geometry_digest=geometry_digest(geo, mesh.stations))


def _mark(name: str, started: float, **measures: int | float) -> None:
    """Record one step of the mesh. Wall time is since ``started``."""
    report_stage(
        "implicit_geometry_kernel", name, time.perf_counter() - started, None, started,
        measures=measures or None,
    )


def _sample_stations(geo, zs: Sequence[float], n_chord: int, h: float | None,
                     h_over_c: float | None, region_h: Mapping[str, float] | None,
                     log: list | None = None):
    with stage("implicit_geometry_kernel", "shell_stations") as rec:
        started = time.perf_counter()
        cuts, keys = _placed_cuts(geo, zs)
        _mark("shell_place", started, stations=len(zs))
        started = time.perf_counter()
        sites = {round(z, 9): cut for z, cut in _ensure_site_cuts(geo)}
        pack = geo.__dict__.setdefault("_mesh_site_pack", {})
        for key, cut in sites.items():
            if key in pack:
                continue
            tmpl = _template_at(geo, cut, float(cut.z), n_chord, h, h_over_c)
            pack[key] = (tmpl, sample_region_polylines(
                cut, cut.shell_graph(), tmpl, geo.region_graph))
        tmpls = []
        for z, cut, key in zip(zs, cuts, keys):
            donor = pack.get(key[0], (None, None))[0]
            tmpls.append(_template_at(geo, cut, float(z), n_chord, h, h_over_c, donor))
        _mark("shell_templates", started, stations=len(zs))
        started = time.perf_counter()
        smps: list = []
        for cut, key, tmpl in zip(cuts, keys, tmpls):
            left = pack.get(key[0])
            right = pack.get(key[1])
            if left is None:
                smps.append(sample_region_polylines(
                    cut, cut.shell_graph(), tmpl, geo.region_graph))
                continue
            left_tmpl, left_smp = left
            if key[0] == key[1] or right is None:
                smp = _place_polylines(left_smp, sites[key[0]], cut)
                smps.append(_pin_station_skin_ends(smp, tmpl))
                continue
            right_tmpl, right_smp = right
            names = _branch_names(tmpl)
            if _branch_names(left_tmpl) != names or _branch_names(right_tmpl) != names:
                smp = sample_region_polylines(
                    cut, cut.shell_graph(), tmpl, geo.region_graph)
                smps.append(_pin_station_skin_ends(smp, tmpl))
                continue
            weight = _bay_weight(float(sites[key[0]].z), float(sites[key[1]].z), float(cut.z))
            smp = _lerp_polylines(left_smp, right_smp, sites[key[0]], sites[key[1]], cut, weight)
            smps.append(_pin_station_skin_ends(smp, tmpl))
        _mark("shell_polylines", started, stations=len(zs))
        started = time.perf_counter()
        if h is not None or h_over_c is not None:
            h_at = [_target_edge(geo, z, h, h_over_c) for z in zs]
            chords = [_chord_at(geo, z) for z in zs]
            walks = [_ring_walks(smp, tmpl, _station_ring(cut), _cut_chord(cut))
                     for cut, smp, tmpl in zip(cuts, smps, tmpls)]
            tmpls = region_counts(
                tmpls, walks, h_at, region_h=region_h, zs=zs, chords=chords, log=log)
            smps[:] = walks
            _resample_counts(smps, tmpls, sizing=list(zip(h_at, chords)), uniform=set(region_h or ()))
            _mark("shell_counts", started, stations=len(zs))
            started = time.perf_counter()
        for smp, tmpl in zip(smps, tmpls):
            _pin_station_skin_ends(smp, tmpl)
        _snap_stations(cuts, smps, tmpls)
        from implicit_geometry_kernel.blade.topology.map_loft import align_event_polylines
        bands = align_event_polylines(smps, tmpls)
        geo.__dict__["_mesh_bands"] = bands
        _mark("shell_align", started, stations=len(zs))
        rec.set("stations", len(zs))
        return cuts, tmpls, smps


def _shell_mesh_body(geo, n_span: int | None = None, *, h: float | None = None,
                     h_over_c: float | None = None, n_chord: int = 8,
                     zs: Sequence[float] | None = None, polygon_size: float | None = None,
                     region_h: Mapping[str, float] | None = None,
                     refine: Sequence[tuple[float, float, float]] = ()) -> ShellMesh:
    if getattr(geo, "trailing_edge", "pinch") == "medial":
        raise NotImplementedError(_RULED_MEDIAL)
    explicit = zs is not None
    fraction = _size_fraction(n_span, h, h_over_c, explicit)
    if region_h and h is None and fraction is None:
        raise ValueError("region_h needs h or h_over_c")
    started = time.perf_counter()
    if zs is not None:
        zs = tuple(sorted(float(z) for z in zs))
    else:
        zs = mesh_stations(geo, n_span, h=h, h_over_c=fraction, refine=refine)
    inserted: dict[float, str] = {}
    if (h is not None or fraction is not None) and not explicit:
        zs, inserted = _freeze_sagitta(geo, zs, h, fraction)
    _mark("shell_span", started, stations=len(zs))
    count_log: list = []
    _cuts, tmpls, smps = _sample_stations(geo, zs, n_chord, h, fraction, region_h, count_log)
    refused: list[StationDecision] = []
    started = time.perf_counter()
    passes = 0
    if (h is not None or fraction is not None) and not explicit:
        for _pass in range(8):
            passes += 1
            pending: list[tuple[float, str]] = []
            for i in _shared_count_gap(tmpls):
                pending.append((0.5 * (float(zs[i]) + float(zs[i + 1])), "count_step"))
            present = {round(float(z), 9) for z in zs}
            sag_pending, sag_refused = _sagitta_pending(geo, zs, h, fraction, present)
            pending.extend(sag_pending)
            refused.extend(sag_refused)
            graded, changed, grade_refused = _grade_stations(geo, zs, tmpls, smps, h, fraction)
            refused.extend(grade_refused)
            fresh: list[float] = []
            present = {round(float(z), 9) for z in zs}
            for z, origin in pending:
                key = round(float(z), 9)
                if key in present or any(abs(float(z) - float(s)) <= 1e-6 for s in zs):
                    refused.append(StationDecision(
                        float(z), origin, True, "step would land on a station"))
                else:
                    fresh.append(float(z))
                    inserted[key] = origin
                    present.add(key)
            if changed:
                for z in graded:
                    key = round(float(z), 9)
                    if key not in present:
                        fresh.append(float(z))
                        inserted[key] = "grade"
                        present.add(key)
            if not fresh:
                break
            zs = _unique_z(list(zs) + fresh)
            count_log.clear()
            _cuts, tmpls, smps = _sample_stations(geo, zs, n_chord, h, fraction, region_h, count_log)
    _mark("shell_insert", started, passes=passes, stations=len(zs))
    cuts = _cuts
    station_log = tuple(
        StationDecision(float(z), _station_kind(geo, float(z), inserted, explicit), False, "")
        for z in zs
    ) + tuple(refused)
    # A tip station that only carries LE branches is too collapsed to loft onto:
    # fanning every dying panel onto those two arcs leaves open fan edges. Drop
    # it from the loft and close the tip on the last full station instead.
    tip_z = float(geo.tip_closure_z)
    tip_closure_at = tip_z
    if (
        len(zs) >= 2
        and abs(float(zs[-1]) - tip_z) <= 1e-8
        and {b.name for b in tmpls[-1].loop} <= {"le_su", "le_pr"}
    ):
        zs = tuple(zs[:-1])
        cuts = cuts[:-1]
        tmpls = tmpls[:-1]
        smps = smps[:-1]
        tip_closure_at = float(zs[-1])
        if hasattr(geo, "__dict__") and "_mesh_bands" in geo.__dict__:
            geo.__dict__["_mesh_bands"] = list(geo.__dict__["_mesh_bands"][:-1])
    started = time.perf_counter()
    graphs = [c.shell_graph() for c in cuts]
    _mark("shell_graphs", started, stations=len(zs))

    index: dict[tuple[float, float, float], int] = {}
    nodes: list[np.ndarray] = []
    origins: list[str] = []

    def add_node(p: np.ndarray, origin: str = "station") -> int:
        key = _point_key(p)
        k = index.get(key)
        if k is None:
            k = index[key] = len(nodes)
            nodes.append(np.array(key))
            origins.append(origin)
        elif origin == "station":
            origins[k] = "station"
        return k

    station_ids: list[dict[str, np.ndarray]] = []
    for tmpl, smp in zip(tmpls, smps):
        ids_at: dict[str, np.ndarray] = {}
        for branch in (*tmpl.loop, *tmpl.webs):
            pts = smp.get(branch.name)
            if pts is None:
                continue
            pts = np.asarray(pts, float)
            row = np.empty(len(pts), np.int64)
            for k, point in enumerate(pts):
                row[k] = add_node(point, "station")
            ids_at[branch.name] = row
        station_ids.append(ids_at)

    elements: list[tuple[int, ...]] = []
    rows: list[tuple[str, str, str, float, float, tuple[str, ...], tuple[float, ...]]] = []
    meta: list[tuple[int, float, float, str, int, int]] = []

    def add(ids: list[int], row, record) -> None:
        if len(ids) > 1 and ids[0] == ids[-1]:
            ids = ids[:-1]
        # Consecutive weld of loft corners (collapsed edge) can leave three
        # distinct indices. Keep an all-quad sheet by repeating the last
        # corner; ``edge_use`` ignores the zero-length self-edge.
        if row[1] not in ("rib", "tip_closure"):
            compact: list[int] = []
            for k in ids:
                if not compact or compact[-1] != k:
                    compact.append(k)
            if len(compact) == 3:
                ids = [compact[0], compact[1], compact[2], compact[2]]
            elif len(compact) < 3:
                return
            else:
                ids = compact
        least = 3 if row[1] in ("rib", "tip_closure") else 4
        if len(ids) < least or (row[1] in ("rib", "tip_closure") and len(ids) != 3):
            raise ValueError(
                f"element of {row[0]!r} has {len(ids)} nodes; "
                "skin and webs are quads, ribs and the tip are triangles"
            )
        elements.append(tuple(ids))
        rows.append(row)
        meta.append(record)

    def ids_of(face: np.ndarray, face_origins: Sequence[str]) -> list[int]:
        out: list[int] = []
        for p, origin in zip(np.asarray(face, float), face_origins):
            k = add_node(p, origin)
            if not out or out[-1] != k:
                out.append(k)
        return out

    web_names = {w.name for t in tmpls for w in t.webs}
    project, loop_at = _section_projector(geo, web_names)
    strips: list[StripDecision] = []
    from implicit_geometry_kernel.blade.topology.map_loft import (
        _ruled_quad_array,
        _ruled_quad_masks,
        loft_mapped_strips,
    )

    def weld(pts: np.ndarray) -> np.ndarray:
        out = np.empty(len(pts), np.int64)
        for k, point in enumerate(np.asarray(pts, float)):
            out[k] = add_node(point, "station")
        return out

    def ruled_ids(station: int, name: str, pts: np.ndarray) -> np.ndarray:
        """Node ids for a ruled strip end.

        The station cache is keyed by region name, but an event bay's parent
        walk can reuse another region's polyline under a new name (or the
        reverse). Only reuse the cache when every point already maps to the
        cached id; otherwise weld from ``pts`` so neighbouring bays share
        the same station nodes.
        """
        pts = np.asarray(pts, float)
        known = station_ids[station].get(name)
        if known is not None and len(known) == len(pts):
            if all(index.get(_point_key(p)) == int(known[k]) for k, p in enumerate(pts)):
                return known
        return weld(pts)

    def record_strips(i: int, bay_log: list[dict]) -> None:
        c0 = _chord_at(geo, float(zs[i]))
        c1 = _chord_at(geo, float(zs[i + 1]))
        den = max(c0, c1)
        chord_ratio = abs(c1 - c0) / den if den > 0.0 else 0.0
        z0, z1 = float(zs[i]), float(zs[i + 1])
        for row in bay_log:
            strips.append(StripDecision(
                bay=i, z0=z0, z1=z1,
                region=row["region"], n0=int(row["n0"]), n1=int(row["n1"]),
                constructor=row["constructor"], trigger=row["trigger"],
                adv_a=int(row["adv_a"]), adv_b=int(row["adv_b"]),
                ties=int(row["ties"]), note=row["note"],
                chord_ratio=chord_ratio,
                site0=int(row.get("site0", -1)), site1=int(row.get("site1", -1)),
            ))

    def emit_faces(i: int, faces, by_region: dict) -> None:
        pending_faces = []
        z0, z1 = float(zs[i]), float(zs[i + 1])
        for face in faces:
            info = by_region.get(face.name, {})
            xyz = np.asarray(face.face, float)
            zc = float(np.mean(xyz[:, 2]))
            j = i if abs(zc - z0) <= abs(z1 - zc) else i + 1
            on = xyz[np.abs(xyz[:, 2] - zs[j]) <= 1e-12]
            p = (on if len(on) else xyz)[:, :2].mean(axis=0)
            surface = "web" if face.name in web_names else "skin"
            pending_faces.append((j, surface, p, face, info, xyz))
        buckets: dict[tuple[int, str], list] = {}
        for item in pending_faces:
            buckets.setdefault((item[0], item[1]), []).append(item)
        for (j, surface), items in buckets.items():
            runs = graphs[j].webs if surface == "web" else graphs[j].loop
            chosen = _nearest_runs(runs, np.stack([item[2] for item in items]))
            for run, (_j, _surface, _p, face, info, xyz) in zip(chosen, items):
                if run is None:
                    raise ValueError(f"no {surface} partition at z = {zs[j]} for {face.name!r}")
                add(ids_of(xyz, face.origins),
                    (face.name, surface, run.name, float(run.thickness), float(run.eccentricity_m),
                     tuple(run.layers), tuple(float(t) for t in run.layer_thicknesses_m)),
                    (i, z0, z1, face.constructor, int(info.get("n0", 0)), int(info.get("n1", 0))))

    def emit_ruled(i: int, pairs) -> None:
        z0, z1 = float(zs[i]), float(zs[i + 1])
        bay_log: list[dict] = []
        blocks = []
        for name, pa, pb in pairs:
            pa = np.asarray(pa, float)
            pb = np.asarray(pb, float)
            note = ""
            if len(pa) >= 2 and len(pa) == len(pb):
                quads = _ruled_quad_array(pa, pb)
                keep, bow = _ruled_quad_masks(quads)
                if np.any(bow):
                    note = "bowtie"
                if np.any(keep):
                    blocks.append((name, pa, pb, quads, keep, bow))
            bay_log.append({
                "region": name, "n0": int(len(pa)), "n1": int(len(pb)),
                "constructor": "ruled", "trigger": "",
                "adv_a": 0, "adv_b": 0, "ties": 0, "note": note,
                "site0": -1, "site1": -1,
            })
        names1 = {w.name for w in tmpls[i + 1].webs}
        names0 = {w.name for w in tmpls[i].webs}
        for web in tmpls[i].webs:
            if web.name not in smps[i + 1] or web.name not in names1:
                bay_log.append({
                    "region": web.name, "n0": int(len(smps[i].get(web.name, ()))), "n1": 0,
                    "constructor": "omitted", "trigger": "",
                    "adv_a": 0, "adv_b": 0, "ties": 0, "note": "web omitted",
                    "site0": -1, "site1": -1,
                })
        for web in tmpls[i + 1].webs:
            if web.name not in smps[i] or web.name not in names0:
                bay_log.append({
                    "region": web.name, "n0": 0, "n1": int(len(smps[i + 1].get(web.name, ()))),
                    "constructor": "omitted", "trigger": "",
                    "adv_a": 0, "adv_b": 0, "ties": 0, "note": "web omitted",
                    "site0": -1, "site1": -1,
                })
        record_strips(i, bay_log)
        if not blocks:
            return
        queries = []
        for block_i, (name, _pa, _pb, quads, keep, _bow) in enumerate(blocks):
            xy, tip = _ruled_station_queries(quads, z0, z1)
            surface = "web" if name in web_names else "skin"
            for k in np.flatnonzero(keep):
                queries.append((int(tip[k]), surface, xy[k], name, int(k), block_i))
        grouped: dict[tuple[int, str], list] = {}
        for item in queries:
            grouped.setdefault((item[0], item[1]), []).append(item)
        run_of: dict[tuple[int, int], Any] = {}
        for (at_tip, surface), items in grouped.items():
            station = i + 1 if at_tip else i
            runs = graphs[station].webs if surface == "web" else graphs[station].loop
            chosen = _nearest_runs(runs, np.stack([item[2] for item in items]))
            for run, item in zip(chosen, items):
                if run is None:
                    raise ValueError(f"no {surface} partition at z = {zs[station]} for {item[3]!r}")
                run_of[(item[5], item[4])] = run
        for block_i, (name, pa, pb, _quads, keep, bow) in enumerate(blocks):
            left, right = ruled_ids(i, name, pa), ruled_ids(i + 1, name, pb)
            quad_ids = np.stack([left[:-1], left[1:], right[1:], right[:-1]], axis=1)
            n0, n1 = int(len(pa)), int(len(pb))
            for k in np.flatnonzero(keep):
                run = run_of[(block_i, int(k))]
                surface = "web" if name in web_names else "skin"
                row = (name, surface, run.name, float(run.thickness), float(run.eccentricity_m),
                       tuple(run.layers), tuple(float(t) for t in run.layer_thicknesses_m))
                ids = [int(v) for v in quad_ids[k]]
                if bow[k]:
                    add(ids[:3], row, (i, z0, z1, "bowtie", n0, n1))
                    add([ids[0], ids[2], ids[3]], row, (i, z0, z1, "bowtie", n0, n1))
                else:
                    add(ids, row, (i, z0, z1, "ruled", n0, n1))

    with stage("implicit_geometry_kernel", "shell_strips"):
        bands = geo.__dict__.get("_mesh_bands") or ()
        for i in range(len(zs) - 1):
            pairs = bands[i] if i < len(bands) else None
            event = pairs is not None and any(len(pa) != len(pb) for _name, pa, pb in pairs)
            plain = pairs is not None and not event and _plain_ruled(pairs)
            if plain:
                emit_ruled(i, pairs)
                continue
            bay_log: list[dict] = []
            faces = loft_mapped_strips(
                smps[i], smps[i + 1], tmpls[i], tmpls[i + 1],
                on_section=project, strip_log=bay_log, pairs=pairs,
            )
            record_strips(i, bay_log)
            emit_faces(i, faces, {row["region"]: row for row in bay_log})

    n_source = len(nodes)
    started = time.perf_counter()
    for si, (z, tmpl, smp) in enumerate(zip(zs, tmpls, smps)):
        members: list = [m for m in geo.transverse if abs(float(m.z) - z) <= 1e-8]
        rings: list[tuple[str, str, np.ndarray, Any]] = []
        for m in members:
            for name, ring in rib_cell_polygons_from_samples(tmpl, smp, m):
                rings.append((name, "rib", np.asarray(ring, float), m))
        if abs(z - tip_closure_at) <= 1e-8 and getattr(geo, "tip_closure", None) is not None:
            tip = geo.tip_closure
            for name, ring in rib_cell_polygons_from_samples(tmpl, smp, str(tip.name)):
                rings.append((name, "tip_closure", np.asarray(ring, float), tip))
        station: list[tuple[tuple, np.ndarray]] = []
        for name, surface, ring, member in rings:
            for p in ring:
                pkey = _point_key(p)
                hit = index.get(pkey)
                if hit is None or hit >= n_source:
                    raise ValueError(f"partition ring vertex at z = {z} is not a skin or web node")
            if surface == "rib":
                ring_row = (name, surface, str(member.name), float(member.thickness), 0.0,
                       (str(member.name),), (float(member.thickness),))
            else:
                t_tip = float(geo.tip_closure_thickness())
                ring_row = (name, surface, str(member.partition), t_tip, 0.0,
                       (str(member.partition),), (t_tip,))
            ring_faces = triangulate_ring(
                ring, size=polygon_size, pattern="unstructured", split_boundary=False,
            )
            if len(ring_faces) == 0:
                continue
            station.append((ring_row, np.asarray(ring_faces, float)))
        if not station:
            continue
        welded = _weld_triangles(
            np.concatenate([ring_faces for _ring_row, ring_faces in station], axis=0),
            index, nodes, origins,
        )
        offset = 0
        for ring_row, ring_faces in station:
            block = welded[offset:offset + len(ring_faces)]
            offset += len(ring_faces)
            for tri in block:
                if int(tri[0]) < 0:
                    continue
                ids = [int(k) for k in tri]
                kind = "interior" if any(k >= n_source for k in ids) else "inherited"
                add(ids, ring_row, (si, float(z), float(z), kind, 0, 0))
    _mark("shell_ribs", started, stations=len(zs))

    with stage("implicit_geometry_kernel", "shell_quality"):
        started = time.perf_counter()
        _split_crossed_triangles(elements, rows, meta, nodes)
        _mark("shell_split", started)
        started = time.perf_counter()
        pts = np.asarray(nodes, float).reshape(-1, 3)
        te_at = {float(z): np.asarray(smp["te_su"][-1], float) for z, smp in zip(zs, smps) if len(smp.get("te_su", ()))}
        elements, flip_flags = _oriented(pts, elements, [r[1] for r in rows], zs, te_at)
        _mark("shell_orient", started)
        started = time.perf_counter()
        on_skin = {k for e, s in zip(elements, (r[1] for r in rows)) if s == "skin" for k in e}
        distance = np.zeros(len(pts))
        by_station: dict[float, list[int]] = {}
        for k, origin in enumerate(origins):
            if origin == "station" or k not in on_skin:
                continue
            by_station.setdefault(round(float(pts[k, 2]), 9), []).append(k)
        for ks in by_station.values():
            idx = np.asarray(ks, np.int64)
            loop = loop_at(float(pts[idx[0], 2]))
            if loop is None or len(loop) < 2:
                continue
            distance[idx] = np.linalg.norm(pts[idx] - _closest_on_loop_many(loop, pts[idx]), axis=1)
        _mark("shell_distance", started)
        started = time.perf_counter()
        # Leading and trailing rulings come from the airfoil stack. The offset
        # skin stays out of the mesh until it matches the section midline.
        le, te, le_sag, te_sag, _budget = _span_edges(geo, zs)
        edge_sagitta = _edge_sagitta(
            geo, pts, origins, zs, elements, [r[1] for r in rows],
            span=(le, te, le_sag, te_sag),
        )
        _mark("shell_sagitta", started)
        started = time.perf_counter()
        partition = [r[2] for r in rows]
        thickness = np.array([r[3] for r in rows], float)
        table, jmax = _measure(pts, elements, thickness, with_ratio=False)
        _mark("shell_measure", started)
    started = time.perf_counter()
    edge = tuple(_target_edge(geo, z, h, fraction) for z in zs) if (h is not None or fraction is not None) else ()
    recipe = MeshRecipe(
        tip_h_over_c=fraction,
        h=None if h is None else float(h),
        h_over_c=None if h_over_c is None else float(h_over_c),
        n_span=None if n_span is None else int(n_span),
        region_h=tuple(sorted((str(k), float(v)) for k, v in (region_h or {}).items())),
        refine=tuple((float(a), float(b), float(dz)) for a, b, dz in refine),
        edge=edge,
    )
    mesh = ShellMesh(
        nodes=pts,
        elements=tuple(elements),
        name=tuple(r[0] for r in rows),
        surface=tuple(r[1] for r in rows),
        partition=tuple(partition),
        thickness=thickness,
        eccentricity=np.array([r[4] for r in rows], float),
        layers=tuple(r[5] for r in rows),
        layer_thicknesses=tuple(r[6] for r in rows),
        stations=tuple(float(z) for z in zs),
        quality=(),
        recipe=recipe,
        element_quality=table,
        n_source=n_source,
        bay=tuple(m[0] for m in meta),
        z0=tuple(m[1] for m in meta),
        z1=tuple(m[2] for m in meta),
        constructor=tuple(m[3] for m in meta),
        n0=tuple(m[4] for m in meta),
        n1=tuple(m[5] for m in meta),
        flipped=tuple(flip_flags),
        node_origin=tuple(origins),
        section_distance=distance,
        counts=tuple(count_log),
        station_log=station_log,
        strips=tuple(strips),
        edge_sagitta=edge_sagitta,
    )
    facts = assemble(mesh, float(zs[0]))
    table["volume_ratio"] = volume_ratio_from_edges(facts["edges"], table["shell_volume"])
    _mark("shell_assemble", started, elements=len(elements))
    return replace(
        mesh, element_quality=table, quality=quality_rollup(partition, table, jmax), **facts,
    )


__all__ = [
    "SURFACES",
    "TIP_H_OVER_C",
    "MeshRecipe",
    "MeshRunQuality",
    "ShellMesh",
    "mesh_stations",
    "orient_shell_elements",
    "shell_mesh",
]
