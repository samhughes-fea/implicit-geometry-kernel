"""Locate event-local mapping trials on strictly built gallery and catalogue meshes."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from blade_concepts import KEYS
from implicit_geometry_kernel.catalogue import SYSTEM_TYPE_KEYS
from implicit_geometry_kernel.mesh import shell_mesh
from qualify_shell_patches import build_fixture
from _shared.shell_patch_audit import CLOSURE_NAME, topology_grid


def event_windows(mesh, grid):
    """Pair witnessed interruption endpoints; also locate acute closure wedges at cap handoffs."""
    rows = np.asarray(mesh.stations)
    windows = []
    start = None
    events = grid["observations"]
    for e in sorted(events, key=lambda item: item["z"]):
        if e["kind"] != "physical_te" or e["feature"] != "interrupted":
            continue
        if e["change"] == "gained":
            start = e
        elif start is not None:
            windows.append(dict(kind="interruption", brackets=[start["bracket"], e["bracket"]]))
            start = None
    for e in events:
        if e["kind"] != "adjacency" or CLOSURE_NAME not in e["feature"] or "cap" not in e["feature"]:
            continue
        a, b = e["bracket"]
        bay = int(np.searchsorted(rows, (a + b) / 2) - 1)
        cells = [
            i
            for i in np.flatnonzero(np.asarray(mesh.bay) == bay)
            if mesh.partition[i] == CLOSURE_NAME
            and len(mesh.elements[i]) == 3
            and mesh.element_quality["angle_min"][i] < 10
        ]
        if cells and not any(w["brackets"] == [e["bracket"]] for w in windows):
            windows.append(dict(kind="acute_wedge", brackets=[e["bracket"]], cells=cells))
    for w in windows:
        lo, hi = w["brackets"][0][0], w["brackets"][-1][-1]
        first = max(0, int(np.searchsorted(rows, lo, side="right")) - 1)
        last = min(len(rows) - 1, int(np.searchsorted(rows, hi)))
        w.update(first=first, last=last, span_m=rows[[first, last]].tolist())
    return windows


def baseline(geo, mesh, grid=None):
    if grid is None:
        grid = topology_grid(geo, mesh=mesh)
    windows = event_windows(mesh, grid)
    return dict(
        elements=len(mesh.elements),
        stations=len(mesh.stations),
        windows=windows,
        unresolved=grid["unresolved_brackets_m"],
        missing_anchors=[z for z in grid["anchors_m"] if np.min(abs(np.asarray(mesh.stations) - z)) > 1e-9],
        ordinary_skin_nonquads=sum(
            len(e) != 4 and host != CLOSURE_NAME and s == "skin"
            for e, host, s in zip(mesh.elements, mesh.partition, mesh.surface)
        ),
        min_quad_jacobian=float(mesh.element_quality["scaled_jacobian"][list(mesh.quads)].min()),
    )


def trial_window(geo, mesh, grid, w, *, figure=None, split_contact=False):
    """Try the smallest physical cavity first and retain evidence for every blocked expansion."""
    from _shared.shell_event_chart import TrialBlocked, build_graph, cavity, trace_slabs, resolve_traces
    from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
    from _shared.shell_event_layout import allocation, assemble_layout
    from _shared.shell_event_quality import evaluate
    from _shared.shell_event_plot import plot_trial
    from _shared.shell_web_contact import contact_rejections, split_cavity_edge

    first, last = w["first"], w["last"]
    attempts = []
    eligible = []
    tried = set()
    for a, b in [
        (first, last),
        (first, last + 1),
        (first - 1, last),
        (first, last + 2),
        (first - 1, last + 1),
    ]:
        if a < 0 or b >= len(mesh.stations) or (a, b) in tried:
            continue
        tried.add((a, b))
        record = dict(first=a, last=b, span_m=list(mesh.stations[a : b + 1]))
        attempts.append(record)
        try:
            web, section, old, external, uv = cavity(geo, mesh, a, b)
            record.update(web=web, exterior=len(external), original_cells=len(old))
            slabs = trace_slabs(section, mesh.stations[a : b + 1], grid["observations"])
            contact = None
            attachments = {}
            if split_contact:
                contact, attachments, external = split_cavity_edge(mesh, web, section, old, external, uv, slabs, record)
            graph = resolve_traces(build_graph(slabs, external, uv), section, DEFAULT_TOLERANCES.fidelity)
            data = (section, old, uv, slabs, graph, contact, attachments)
            if len(external) % 2:
                eligible.append((record, data))
                raise TrialBlocked("Odd exterior edge count")
            counts, regular, score = allocation(graph, section)
            selected = (record, data, counts, regular, score, None)
            break
        except TrialBlocked as exc:
            record["all_quad_blocked"] = str(exc)
    else:
        selected = None
        for record, data in eligible:
            section, _, _, _, graph, _, _ = data
            options = []
            for j, owner in enumerate(graph.owners):
                if owner[0] != CLOSURE_NAME:
                    continue
                try:
                    counts, regular, score = allocation(graph, section, transition=j)
                    # Keep regular charts where available, then choose among
                    # count-feasible transitions at the lowest resolution cost.
                    options.append(((-len(regular), sum(counts), score["selected_K"], j), counts, regular, score, j))
                except TrialBlocked as exc:
                    record.setdefault("mixed_blocked", []).append(str(exc))
            if options:
                _, cnt, reg, score, j = min(options, key=lambda o: o[0])
                selected = record, data, cnt, reg, score, j
                break
    result = dict(event=w, attempts=attempts)
    if selected is None:
        result["decision"] = "no feasible tested cavity"
        return result
    record, (section, old, uv, slabs, graph, contact, attachments), counts, regular, score, transition = selected
    result.update(span_m=record["span_m"], web=record["web"], allocation=score, transition_face=transition)
    result["traces"] = [
        dict(
            z_m=float(z),
            cut_m=float(s.z),
            web_width_m=float(s.width),
            ps_arc_m=float(s.lo),
            ss_arc_m=float(s.hi),
            bands=[dict(q0=float(a), q1=float(b), name=n) for a, b, _, n in s.bands],
        )
        for zs, secs in slabs
        for z, s in zip(zs, secs)
    ]
    try:
        control, harmonic, groups, blocks = assemble_layout(graph, section, counts, regular, mesh)
        result["blocks"] = blocks
        for label, layout in (("equal_arc", control), ("harmonic", harmonic)):
            checked, new = evaluate(
                mesh,
                section,
                old,
                uv,
                graph,
                layout,
                groups,
                original_layout=control,
                contact=contact,
                attachments=attachments,
                geo=geo,
            )
            result[label] = checked
        if contact:
            result["selected_contact"] = record["contacts"][0]
            result["incident_faces"] = record["incident_faces"]
        if figure is not None:
            plot_trial(
                figure,
                mesh,
                section,
                old,
                uv,
                control,
                harmonic,
                new,
                graph,
                groups,
                slabs,
                contact=contact,
                attachments=attachments,
            )
        checked = result["harmonic"]
        reasons = []
        if any("blocked" in b for b in blocks):
            reasons.append("harmonic chart failure")
        for k in ("folded_chart_cells", "crossings_3d", "wrong_owner_samples"):
            if checked[k]:
                reasons.append(k)
        if checked["physical_probes"]["reversed_facets"]:
            reasons.append("reversed 3D facets")
        if checked["physical_probes"]["wrong_owner"]:
            reasons.append("off-owner 3D facet samples")
        if contact is not None:
            reasons.extend(contact_rejections(checked))
        for n, m in checked["before"].items():
            if n not in checked["after"]:
                continue
            other = checked["after"][n]
            for k in ("aspect_max", "corner_skew_max_deg", "volume_ratio_max", "scaled_jacobian_min"):
                if (other[k] - m[k]) * (-1 if k == "scaled_jacobian_min" else 1) > 1e-8:
                    reasons.append(f"{n}-corner {k}")
        for row in checked["patches"]:
            a, b = row["before"], row["after"]
            if row["region"] == "neighbour" and b["volume_ratio_max"] > a["volume_ratio_max"] + 1e-8:
                reasons.append("neighbour volume ratio")
                break
        result["decision"] = "reject" if reasons else "requires independent volume and convergence review"
        result["reasons"] = list(dict.fromkeys(reasons))
    except TrialBlocked as exc:
        result.update(decision="blocked at embedding", reason=str(exc))
    return result


def distinct_windows(mesh, grid):
    result = {}
    for w in event_windows(mesh, grid):
        k = w["kind"], w["first"], w["last"]
        if k not in result:
            result[k] = w
        else:
            result[k]["brackets"] += w["brackets"]
    return list(result.values())


def trial_cases(geo, mesh, reference, case, output, split_contact=False):
    results = []
    for w in distinct_windows(mesh, reference):
        figure = None
        if split_contact:
            figure = (
                output
                / f"{case['concept']}_{case['h_m']}_{case['requested_rows'] or 'auto'}_{w['kind']}_{w['first']}.png"
            )
        elif case["fixture"] == "gallery" and case["h_m"] == 0.08 and case["requested_rows"] is None:
            figure = output / f"{case['concept']}_{w['kind']}_{w['first']}.png"
        result = trial_window(geo, mesh, reference, w, figure=figure, split_contact=split_contact)
        if figure is not None and figure.exists() and "harmonic" in result:
            result["figure"] = figure.name
        results.append(result)
    return results


def qualify_concept(task):
    key, fixture, output, split_contact = task
    reference = None
    cases = []
    for h, n in [(0.08, None), (0.12, None), (0.08, 41), (0.12, 41)] if fixture == "gallery" else [(0.12, None)]:
        geo = build_fixture(key, fixture)
        rows = None if n is None else np.linspace(geo.stations[0].z, geo.stations[-1].z, n)
        mesh = shell_mesh(geo, h=h, zs=rows, strict=True)
        grid = topology_grid(geo, mesh=mesh)
        if reference is None:
            reference = grid
        case = dict(concept=key, fixture=fixture, h_m=h, requested_rows=n, **baseline(geo, mesh, grid))
        case["split_contact"] = split_contact
        case["trials"] = trial_cases(geo, mesh, reference, case, output, split_contact)
        cases.append(case)
        print(key, h, n, len(case["trials"]), "event windows", flush=True)
    return cases


def export(output, cases):
    import csv

    cases = sorted(cases, key=lambda c: (c["fixture"], c["concept"], c["h_m"], c["requested_rows"] or 0))

    def write_csv(filename, data):
        with (output / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)

    summary = []
    patches = []
    details = []
    for c in cases:
        identity = {k: c[k] for k in ("fixture", "concept", "h_m", "requested_rows")}
        summary.append(
            dict(
                **identity,
                elements=c["elements"],
                stations=c["stations"],
                min_quad_jacobian=c["min_quad_jacobian"],
                ordinary_skin_nonquads=c["ordinary_skin_nonquads"],
                missing_anchors=len(c["missing_anchors"]),
                unresolved_brackets=len(c["unresolved"]),
                witnessed_interruptions=sum(w["kind"] == "interruption" for w in c["windows"]),
                trial_windows=len(c["trials"]),
            )
        )
        if c.get("split_contact"):
            summary[-1].update(
                windows_with_contacts=sum(any(a.get("contacts") for a in t["attempts"]) for t in c["trials"]),
                assembled_splits=sum("harmonic" in t for t in c["trials"]),
                rejected_splits=sum(t["decision"] == "reject" for t in c["trials"]),
            )
        for trial in c["trials"]:
            entry = dict(**identity, **trial)
            for label in ("equal_arc", "harmonic"):
                if label not in trial:
                    continue
                result = dict(trial[label])
                entry[label] = result
                for p in result.pop("patches"):
                    both = {m: v for m, v in p.items() if m not in ("before", "after")}
                    cols = {}
                    for phase in ("before", "after"):
                        metrics = p[phase] or {}
                        for m in (
                            "elements",
                            "scaled_jacobian_min",
                            "aspect_max",
                            "corner_skew_max_deg",
                            "skew_max",
                            "volume_ratio_max",
                            "shell_volume_m3",
                        ):
                            cols[phase + "_" + m] = metrics.get(m)
                    patches.append(
                        dict(
                            **identity,
                            event=trial["event"]["kind"],
                            bay=trial["event"]["first"],
                            placement=label,
                            **both,
                            **cols,
                        )
                    )
            details.append(entry)
    write_csv("qualification.csv", summary)
    if patches:
        write_csv("patch_quality.csv", patches)
    (output / "event_trials.json").write_text(
        json.dumps(details, indent=2, default=lambda x: x.item(), allow_nan=False) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fixture", choices=("gallery", "constant", "both"), default="both")
    parser.add_argument("--split-contact", action="store_true", help="Trial one shared cap/skin/web contact split")
    parser.add_argument("--keys", nargs="+")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    args.output.mkdir(exist_ok=True, parents=True)
    tasks = []
    for fixture, keys in (("gallery", KEYS), ("constant", SYSTEM_TYPE_KEYS)):
        if args.fixture not in (fixture, "both"):
            continue
        tasks.extend((k, fixture, args.output, args.split_contact) for k in keys if not args.keys or k in args.keys)
    if args.keys and set(args.keys) - {k for k, _, _ in tasks}:
        parser.error("Unknown key for this fixture")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        cases = [case for group in pool.map(qualify_concept, tasks) for case in group]
    export(args.output, cases)


if __name__ == "__main__":
    main()
