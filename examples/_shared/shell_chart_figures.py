"""Section-arc charts and physical element quality for the blade shell gallery."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LogNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from implicit_geometry_kernel.blade.topology.map_walk import _chord_fracs
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME
from implicit_geometry_kernel.plotting.blade import save_fig
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from _shared.shell_patch_audit import quality_stats


_TOL = DEFAULT_TOLERANCES.coincident
_SS, _PS = "#126792", "#bd4a13"
_FILL = {"Skin": "#c9deeb", "Cap": "#749d8c", "Closure": "#df956c"}


@dataclass(frozen=True)
class SectionChart:
    chord: float
    perimeter: float
    te: float
    le: float
    closure_ss: float | None
    closure_ps: float | None


def section_chart(cut):
    """Locate the physical TE seam and nose in the same arc coordinate as node_arc."""
    graph = cut.shell_graph(include_solids=False)
    intervals = graph.arc_intervals()
    points, arcs = [], []
    closure = None
    for run in graph.loop:
        xy = run.points[:, :2]
        start, end = intervals[run.name]
        offsets = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
        points.append(xy)
        arcs.append(start + offsets)
        if run.name == CLOSURE_NAME:
            closure = (xy, offsets, start, end)
    xy, arc = np.vstack(points), np.concatenate(arcs)
    perimeter = max(intervals[r.name][1] for r in graph.loop)
    chord = _chord_fracs(cut, xy)
    le = arc[np.argmin(chord)]
    seam = graph._aft_face_vertex
    if seam is None:
        seam = next((r.points[0, :2] for r in graph.branches if r.name == BOND_NAME), xy[np.argmax(chord)])
    te = arc[np.argmin(np.linalg.norm(xy - seam, axis=1))]
    ss = ps = None
    if closure is not None:
        # The closure run walks from the suction limit through the seam to pressure.
        pts, offsets, start, end = closure
        ss = offsets[np.argmin(np.linalg.norm(pts - seam, axis=1))]
        te = start + ss
        ps = max(0., end - te)  # the seam may coincide with the pressure endpoint
    return SectionChart(cut.chord, perimeter, te, le, ss, ps)


def _phase(arc, origin, length, direction):
    return (direction * (arc - origin) / length + 0.5) % 1.0 - 0.5


def cell_arcs(phase, lengths):
    """Unwrap each cell before cropping so the opposite cut cannot cross the chart."""
    return (phase - np.rint(phase - phase[:, :1])) * lengths


def mirror_gap(signed, width):
    """Symmetric maximum nearest-node distance in the common displayed arc window."""
    sides = [np.unique(np.maximum(0., sign * signed[sign * signed >= -_TOL])) for sign in (1, -1)]
    inside = [v[v <= width] for v in sides]
    gaps = []
    for source, opposite in zip(inside, reversed(sides)):
        if not len(source) or not len(opposite):
            return len(inside[0]), len(inside[1]), None
        gaps.append(np.min(np.abs(source[:, None] - opposite), axis=1).max())
    return len(inside[0]), len(inside[1]), max(gaps)


def _reflected_edges(polys):
    """Split mesh edges at zero before reflecting the pressure-side pieces."""
    # Drawing a second copy of a shared edge darkens it and can obscure coincidences.
    seen = set()
    ss, ps = [], []
    for poly in polys:
        for a, b in zip(poly, np.roll(poly, -1, axis=0)):
            edge = tuple(sorted((tuple(a), tuple(b))))
            if edge in seen:
                continue
            seen.add(edge)
            for sign, segments in ((1, ss), (-1, ps)):
                y0, y1 = sign * a[1], sign * b[1]
                if max(y0, y1) <= 0:
                    continue
                seg = np.array([(a[0], y0), (b[0], y1)])
                if min(y0, y1) < 0:
                    seg[int(y1 < 0)] = (a[0] + y0 / (y0 - y1) * (b[0] - a[0]), 0.)
                segments.append(seg)
    return ss, ps


def _patch_edges(mesh, ids, polys):
    """Interfaces with different mesh patch names, including subpartitions of one host."""
    owners = {}
    boundaries = []
    for i, poly in zip(ids, polys):
        cell = mesh.elements[i]
        name = mesh.name[i]
        for j, node in enumerate(cell):
            prev = cell[j - 1]
            key = (min(prev, node), max(prev, node))
            if owners.setdefault(key, name) != name:
                boundaries.append(poly[[j - 1, j]])
    return boundaries


def _plate(root, concept, region, edge, limits, width, polys, ids, mesh, rows, sections):
    fig, axes = plt.subplots(3, 2, figsize=(14, 9), layout="constrained")
    owner, mirror, jac, skew, aspect, volume = axes.ravel()
    fig.suptitle(f"{concept}   ·   {region.replace('_', ' ')}   ·   {edge.upper()} shell", fontsize=15)
    for ax in axes.flat:
        ax.set(xlim=limits, ylim=(-width, width), xlabel="Span z [m]", ylabel="Signed arc [m]")
        ax.axhline(0, color="#273138", lw=0.7, zorder=3)
        ax.tick_params(labelsize=8)
    hosts = np.asarray(mesh.partition)[ids]
    kinds = ["Closure" if h == CLOSURE_NAME else "Cap" if h.startswith("spar_cap") else "Skin" for h in hosts]
    owner.add_collection(PolyCollection(polys, facecolors=[_FILL[k] for k in kinds],
                                        edgecolors="#31454b", linewidths=0.35))
    owner.add_collection(LineCollection(_patch_edges(mesh, ids, polys), colors="#101719", linewidths=1.4))
    owner.set_title("Shell midsurface partitions (bold boundaries)")
    owner.legend(handles=[Patch(color=c, label=k) for k, c in _FILL.items() if k in kinds],
                 loc="upper right", fontsize=8, ncol=3)
    mirror.set(ylim=(0, width), ylabel="Distance from seam [m]" if edge == "te" else "Distance from nose [m]",
               title="Suction and reflected pressure mesh")
    handles = []
    for segments, color, style, label in zip(_reflected_edges(polys), (_SS, _PS), ("solid", "dashed"), ("SS", "PS")):
        mirror.add_collection(LineCollection(segments, colors=color, linestyles=style, linewidths=0.8))
        handles.append(Line2D([], [], color=color, ls=style, label=label))
    if edge == "te" and any(s.closure_ss is not None for s in sections):
        for attr, color, marker in (("closure_ss", _SS, "o"), ("closure_ps", _PS, "x")):
            points = [(z, getattr(s, attr)) for z, s in zip(rows, sections) if getattr(s, attr) is not None]
            mirror.scatter(*zip(*points), c=color, marker=marker, s=9, zorder=4)
            handles.append(Line2D([], [], color=color, marker=marker, ls="", label=attr[-2:].upper() + " closure limit"))
    mirror.legend(handles=handles, loc="upper right", fontsize=7, ncol=2)
    q = mesh.element_quality[ids]
    ideal = np.array([180 - 360 / len(p) for p in polys])
    angle = np.maximum(ideal - q["angle_min"], q["angle_max"] - ideal)
    for ax, values, title, norm, palette, ext in (
        (jac, q["scaled_jacobian"], "Scaled Jacobian", Normalize(0, 1), "viridis", "min"),
        (skew, angle, "Maximum corner skew [°]", Normalize(0, 90), "magma", "max"),
        (aspect, q["aspect"], "Aspect ratio", LogNorm(1, 100), "magma", "max"),
        (volume, q["volume_ratio"], "Edge-neighbour shell volume ratio", LogNorm(1, 100), "magma", "max"),
    ):
        cmap = plt.get_cmap(palette).copy()
        cmap.set_under("#c32343")
        cmap.set_over("#20a4af")
        coll = PolyCollection(polys, array=values, norm=norm, cmap=cmap, edgecolors="#637074", linewidths=0.20)
        ax.add_collection(coll)
        worst = values.min() if ax is jac else values.max()
        ax.set_title(f"{title}   ·   {'min' if ax is jac else 'max'} {worst:.3g}")
        fig.colorbar(coll, ax=ax, fraction=.035, pad=.015, extend=ext)
    save_fig(fig, root, concept, "conformal_maps", f"{region}_{edge}", dpi=125)


def _write_csv(path, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def write_shell_charts(root: Path, concept, geo, mesh, windows):
    """Draw both edge charts for each gallery window and export their patch and row statistics."""
    stations = np.asarray(mesh.stations)
    sections = [section_chart(geo.section_at(float(z))) for z in stations]
    skin = np.flatnonzero(np.asarray(mesh.surface) == "skin")
    arity = np.fromiter(map(len, mesh.elements), int)
    if not len(skin):
        raise ValueError(f"{concept} has no skin elements")
    blocks = []
    for n in np.unique(arity[skin]):
        ids = skin[arity[skin] == n]
        blocks.append((ids, np.asarray([mesh.elements[i] for i in ids])))
    nodes = np.unique(np.concatenate([cell.ravel() for _, cell in blocks]))
    station_id = np.searchsorted(stations, mesh.nodes[nodes, 2])
    if (np.any(station_id == len(stations)) or not np.array_equal(stations[station_id], mesh.nodes[nodes, 2])
            or not np.isfinite(mesh.node_arc[nodes]).all() or np.any(np.asarray(mesh.node_host)[nodes] != "loop")):
        raise ValueError("A skin chart requires a station and loop arc at every skin node")
    perim = np.array([s.perimeter for s in sections])
    lengths = np.zeros(len(mesh.nodes))
    lengths[nodes] = perim[station_id]
    patch_stats, row_stats = [], []
    names = np.asarray(mesh.name)
    bays = np.asarray(mesh.bay)
    for edge, direction in (("te", -1), ("le", 1)):
        origins = np.array([getattr(s, edge) for s in sections])
        phase = np.zeros(len(mesh.nodes))
        phase[nodes] = _phase(mesh.node_arc[nodes], origins[station_id], lengths[nodes], direction)
        projected = []
        for ids, cell in blocks:
            signed = cell_arcs(phase[cell], lengths[cell])
            projected.append((ids, np.stack((mesh.nodes[cell, 2], signed), axis=-1)))
        for region, z0, z1 in windows:
            a, b = [int(np.argmin(abs(stations - z))) for z in (z0, z1)]
            subset = sections[a:b + 1]
            width = min(min(0.5 * s.chord, 0.22 * s.perimeter) for s in subset)
            cells, polys = [], []
            for ids, pts in projected:
                inside = ((a <= bays[ids]) & (bays[ids] < b) & (pts[:, :, 1].min(axis=1) < width)
                          & (pts[:, :, 1].max(axis=1) > -width))
                cells.extend(ids[inside])
                polys.extend(pts[inside])
            ids = np.asarray(cells, int)
            if not len(ids):
                raise ValueError(f"{concept} has no skin cells in {region}_{edge} between {z0} and {z1} m")
            limits = stations[[a, b]]
            _plate(root, concept, region, edge, limits, width, polys, ids, mesh, stations[a:b + 1], subset)
            for j in range(a, b + 1):
                signed = phase[nodes[station_id == j]] * perim[j]
                ss_n, ps_n, gap = mirror_gap(signed, width)
                row_stats.append(dict(region=region, edge=edge, z_m=stations[j], half_width_m=width,
                                      ss_nodes=ss_n, ps_nodes=ps_n, max_mirror_gap_m=gap,
                                      te_closure_ss_m=sections[j].closure_ss, te_closure_ps_m=sections[j].closure_ps))
            for patch, n in sorted(set(zip(names[ids], arity[ids]))):
                group = ids[(names[ids] == patch) & (arity[ids] == n)]
                stats = quality_stats(mesh, group, n)
                metrics = stats["metrics"]
                patch_stats.append(dict(region=region, edge=edge, z0_m=limits[0], z1_m=limits[1], patch=patch,
                                        corners=n, elements=len(group), aspect_max=metrics["aspect"]["worst"],
                                        aspect_p95=metrics["aspect"]["tail"], skew_max=metrics["skew"]["worst"],
                                        skew_angle_max_deg=stats["skew_angle_max_deg"],
                                        scaled_jacobian_min=metrics["scaled_jacobian"]["worst"],
                                        aspect_worst_element=metrics["aspect"]["element"],
                                        jacobian_worst_element=metrics["scaled_jacobian"]["element"],
                                        neighbour_volume_ratio_max=metrics["volume_ratio"]["worst"],
                                        shell_volume_m3=stats["shell_volume_m3"]))
    out = root / concept / "conformal_maps"
    _write_csv(out / "patch_quality.csv", patch_stats)
    _write_csv(out / "row_symmetry.csv", row_stats)
