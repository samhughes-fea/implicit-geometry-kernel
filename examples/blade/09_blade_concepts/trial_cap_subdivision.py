"""Compare a pressure-cap subdivision with the published shared web-foot experiment."""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from _shared.shell_cap_subdivision import loss_corner, perimeter, subdivide
from _shared.shell_event_chart import TrialBlocked, build_graph, cavity, point_key, resolve_traces, trace_slabs
from _shared.shell_event_layout import allocation, assemble_layout, harmonic_positions
from _shared.shell_event_quality import evaluate, outline
from _shared.shell_patch_audit import topology_grid
from _shared.shell_web_contact import split_cavity_edge
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from trial_event_maps import build_fixture, distinct_windows


def plot_face(path, section, cases, event, cut):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    fig, axes = plt.subplots(2, len(cases), figsize=(4 * len(cases), 6), sharey="row", layout="constrained")

    def signed(p):
        z, q = p
        sec = section(float(z))
        return z, sec.lo + sec.width * q

    panels = [[np.array([signed(locations[n]) for n in c]) for c in cells] for _, locations, cells in cases]
    vertices = np.concatenate([p for polygons in panels for p in polygons])
    z0, z1 = vertices[:, 0].min(), vertices[:, 0].max()
    # Expand the interval from the nearest inboard row to the event. Use the
    # arc range actually intersected by its edges so sub-millimetre cells remain visible.
    extent = event[0] - z0
    bounds = np.array([-extent, 0.2 * extent]) * 1000
    arcs = []
    for polygons in panels:
        for polygon in polygons:
            for a, b in zip(polygon, np.roll(polygon, -1, axis=0)):
                if z0 <= a[0] <= event[0] + 0.2 * extent:
                    arcs.append(a[1])
                if min(a[0], b[0]) < event[0] + 0.2 * extent < max(a[0], b[0]):
                    t = (event[0] + 0.2 * extent - a[0]) / (b[0] - a[0])
                    arcs.append(a[1] + t * (b[1] - a[1]))
    arc_margin = 0.05 * (max(arcs) - min(arcs))
    for col, ((title, locations, _), polygons) in enumerate(zip(cases, panels)):
        for zoom, ax in enumerate(axes[:, col]):

            def transform(points):
                pts = np.array(points, copy=True)
                if zoom:
                    pts[..., 0] = (pts[..., 0] - event[0]) * 1000
                return pts

            ax.add_collection(
                PolyCollection(
                    [transform(p) for p in polygons], edgecolors="#23394c", facecolors="#bbd4d4", linewidths=0.8
                )
            )
            ax.plot(*transform(signed(event)), "o", color="#b6331c", ms=4)
            if col >= 2:
                ax.plot(*transform([signed(locations[n]) for n in cut]).T, color="#b6331c", lw=1.3)
            ax.autoscale_view()
            if zoom:
                ax.set_xlim(*bounds)
                ax.set_ylim(min(arcs) - arc_margin, max(arcs) + arc_margin)
                ax.set_xlabel("Span from closure loss [mm]")
            else:
                padding = 0.02 * (z1 - z0)
                ax.set_xlim(z0 - padding, z1 + padding)
                ax.set_xlabel("Span z [m]")
        axes[0, col].set_title(title)
    for ax in axes[:, 0]:
        ax.set_ylabel("Signed arc from TE [m]")
    fig.savefig(path, dpi=155)
    plt.close(fig)


def compare(geo, mesh, grid, record, output):
    w = next(
        w
        for w in distinct_windows(mesh, grid)
        if w["kind"] == "interruption"
        and (w["first"], w["last"]) == (record["event"]["first"], record["event"]["last"])
    )
    attempt = next(a for a in record["attempts"] if a["span_m"] == record["span_m"])
    first, last = attempt["first"], attempt["last"]
    web, section, old, ex, uv = cavity(geo, mesh, first, last)
    slabs = trace_slabs(section, mesh.stations[first : last + 1], grid["observations"])
    contact, attachments, ex = split_cavity_edge(mesh, web, section, old, ex, uv, slabs, {})
    graph = resolve_traces(build_graph(slabs, ex, uv), section, DEFAULT_TOLERANCES.fidelity)
    counts, regular, _ = allocation(graph, section, transition=record["transition_face"])
    if counts.tolist() != record["allocation"]["counts"] or list(contact.edge) != record["selected_contact"]["edge"]:
        raise ValueError("Reference counts or web-foot edge changed")
    base, moved, groups, blocks = assemble_layout(graph, section, counts, regular, mesh)
    result = {k: record[k] for k in ("concept", "h_m", "requested_rows")}
    result["bay"] = first
    result["loss_bracket_m"] = w["brackets"][0]
    measurements = []

    def measure(label, locations, cells, original):
        check, _ = evaluate(
            mesh,
            section,
            old,
            uv,
            graph,
            locations,
            cells,
            original_layout=original,
            contact=contact,
            attachments=attachments,
            geo=geo,
            audit_face=face,
        )
        target = check["face"]
        cavity = check["after"]
        face_v0 = sum(m["shell_volume_m3"] for m in target["original"]["by_shape"].values())
        volume = sum(m["shell_volume_m3"] for m in cavity.values())
        v0 = sum(m["shell_volume_m3"] for m in check["before"].values())
        measurements.append(
            dict(
                layout=label,
                **target["candidate"]["by_shape"]["4"],
                angle_min_deg=target["candidate"]["angle_min_deg"],
                angle_max_deg=target["candidate"]["angle_max_deg"],
                face_volume_change_pct=100 * (target["candidate"]["by_shape"]["4"]["shell_volume_m3"] / face_v0 - 1)
                if face_v0
                else None,
                min_edge_m=target["candidate"]["min_edge_m"],
                face_crossings=target["crossings_3d"],
                face_reversed_facets=target["physical_probes"]["reversed_facets"],
                face_wrong_owner_samples=target["physical_probes"]["wrong_owner"],
                cavity_crossings=check["crossings_3d"],
                cavity_jacobian_min=cavity["4"]["scaled_jacobian_min"],
                cavity_aspect_max=cavity["4"]["aspect_max"],
                cavity_skew_max_deg=cavity["4"]["corner_skew_max_deg"],
                cavity_volume_ratio_max=cavity["4"]["volume_ratio_max"],
                cavity_volume_change_pct=100 * (volume / v0 - 1),
                cavity_wrong_owner_samples=check["physical_probes"]["wrong_owner"],
                cavity_reversed_facets=check["physical_probes"]["reversed_facets"],
                cavity_chart_folds=check["folded_chart_cells"],
            )
        )
        return check

    try:
        face, event = loss_corner(graph, np.mean(w["brackets"][0]), "pressure_surface")
    except TrialBlocked as exc:
        return dict(result, decision="blocked", reason=str(exc), measurements=[])
    ring = perimeter(groups[face])
    anchor = next(n for n in ring if point_key(*base[n]) == event)
    lift = lambda p: section(float(p[0])).point(p[1])
    xyz = {n: mesh.nodes[n] if n < len(mesh.nodes) else lift(base[n]) for n in ring}
    if contact.node in ring:
        xyz[contact.node] = contact.xyz
    width = section(event[0]).width
    result.update(
        owner=graph.owners[face][0],
        perimeter_edges=len(ring),
        min_perimeter_edge_m=min(np.linalg.norm(xyz[n] - xyz[ring[i - 1]]) for i, n in enumerate(ring)),
        web_foot_contact_z_m=contact.uv[0],
        event_uv=event,
        inherited_harmonic_failures=sum("blocked" in b for j, b in enumerate(blocks) if j != face),
    )
    result["previous_cap_harmonic_failure"] = blocks[face].get("blocked")
    result["attached_triangles"] = {
        mesh.surface[i]: sum(len(c) == 3 for c in cells) for i, cells in attachments.items()
    }
    for label, place in (("equal_arc", base), ("harmonic", moved)):
        check = measure("shared_" + label, place, groups, base)
        expected = record[label]
        if expected["crossings_3d"] != check["crossings_3d"] or not np.isclose(
            expected["after"]["4"]["scaled_jacobian_min"], check["after"]["4"]["scaled_jacobian_min"]
        ):
            raise ValueError("Could not reproduce the shared-contact comparison")
    result.update(
        original_face=check["face"]["original"],
        original_cavity=check["before"],
        original_face_crossings=check["face"]["original_crossings_3d"],
        original_face_probes=check["face"]["original_physical_probes"],
        original_crossings=check["original_crossings_3d"],
        measurements=measurements,
    )
    try:
        candidate = subdivide(ring, anchor, base, xyz, lift, 0.0, max(base) + 1, width)
    except TrialBlocked as exc:
        return dict(result, decision="blocked", reason=str(exc))
    quads, cut = candidate.cells, candidate.cut
    split = {**base, **candidate.added}
    new_groups = groups.copy()
    new_groups[face] = quads
    if outline(quads) != outline(groups[face]):
        raise ValueError("Changed pressure-cap perimeter")
    diag = measure("subdivided_before_smoothing", split, new_groups, split)
    entry = measurements[-1]
    if (
        not np.isclose(entry["scaled_jacobian_min"], candidate.min_jacobian)
        or entry["min_edge_m"] <= DEFAULT_TOLERANCES.coincident
    ):
        raise ValueError("Embedded pressure-cap quality differs from the presmoothing screen")
    reference = lambda p: p * np.array([1.0, width])
    smoothed = {**moved, **candidate.added}
    result.update(
        cut_uv=[split[n].tolist() for n in cut],
        methods=candidate.methods,
        endpoint_count=candidate.endpoint_count,
        feasible_routes=candidate.feasible_routes,
    )
    original_cells = [mesh.elements[i] for i in old if mesh.partition[i].split(":")[0] == graph.owners[face][0]]
    panels = [
        ("Original mesh", uv, original_cells),
        (
            "Previous fill (fallback)" if result["previous_cap_harmonic_failure"] else "Previous harmonic fill",
            moved,
            groups[face],
        ),
        ("Subdivision", split, quads),
    ]
    try:
        for half, cells in candidate.pieces:
            smoothed.update(harmonic_positions(split, cells, half, reference, lift))
    except (TrialBlocked, np.linalg.LinAlgError) as exc:
        result["harmonic_failure"] = str(exc)
    else:
        diag = measure("subdivided_after_smoothing", smoothed, new_groups, split)
        panels.append(("Subdivision after smoothing", smoothed, quads))
    result["reasons"] = rejection_reasons(result)
    result["decision"] = "rejected" if result["reasons"] else "passes local checks"
    final = measurements[-1]
    result["last_evaluated_layout"] = final["layout"]
    result["crossing_intervals_m"] = diag["crossing_intervals_m"]
    result["per_patch_quality"] = diag["patches"]
    result["incident_face_probes"] = diag["incident_face_probes"]
    result["worst_patch_cells"] = diag["worst_patch_cells"]["after"]
    name = f"{record['concept']}_{record['h_m']}_{record['requested_rows'] or 'auto'}_{first}.png"
    plot_face(output / name, section, panels, event, cut)
    result["figure"] = name
    return result


def rejection_reasons(result):
    final = result["measurements"][-1]
    reasons = [
        f"{sheet} retains {count} attached triangle" for sheet, count in result["attached_triangles"].items() if count
    ]
    for field in (
        "face_crossings",
        "face_reversed_facets",
        "face_wrong_owner_samples",
        "cavity_crossings",
        "cavity_reversed_facets",
        "cavity_wrong_owner_samples",
        "cavity_chart_folds",
    ):
        if final[field]:
            reasons.append(f"{field}: {final[field]}")
    if final["cavity_jacobian_min"] <= 0:
        reasons.append("nonpositive cavity quad Jacobian")
    original = result["original_face"]["by_shape"].get("4")
    if original:
        if final["scaled_jacobian_min"] < original["scaled_jacobian_min"]:
            reasons.append("pressure-cap minimum scaled Jacobian below the original")
        for field in ("aspect_max", "corner_skew_max_deg", "volume_ratio_max"):
            if final[field] > original[field]:
                reasons.append(f"pressure-cap {field} above the original")
    if result.get("inherited_harmonic_failures") or result.get("harmonic_failure"):
        reasons.append("incomplete harmonic placement")
    return reasons


def run(task):
    record, output = task
    geo = build_fixture(record["concept"], record["fixture"])
    reference = shell_mesh(geo, h=0.08, strict=True)
    grid = topology_grid(geo, mesh=reference)
    h, n = record["h_m"], record["requested_rows"]
    if h == 0.08 and n is None:
        mesh = reference
    else:
        rows = np.linspace(geo.stations[0].z, geo.stations[-1].z, n) if n else None
        mesh = shell_mesh(geo, h=h, zs=rows, strict=True)
    return compare(geo, mesh, grid, record, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path, default=here / "web_contact_trial" / "event_trials.json")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    cases = [
        r
        for r in json.loads(args.reference.read_text(encoding="utf-8"))
        if r["event"]["kind"] == "interruption" and "selected_contact" in r
    ]
    args.output.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(run, [(r, args.output) for r in cases]))
    (args.output / "subdivision.json").write_text(
        json.dumps(results, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n", encoding="utf-8"
    )
    rows = [
        {**{k: r[k] for k in ("concept", "h_m", "requested_rows", "bay")}, **m}
        for r in results
        for m in r["measurements"]
    ]
    if rows:
        with (args.output / "patch_quality.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    for r in results:
        print(r["concept"], r["h_m"], r["requested_rows"], r["decision"])


if __name__ == "__main__":
    main()
