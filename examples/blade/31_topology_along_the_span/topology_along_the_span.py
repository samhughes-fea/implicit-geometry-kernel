"""Topology along the span: signature, events, skeleton and joints (decisions 0039, 0041; R8.8, R11.6).

A ten-metre blade whose aft web runs out at the chord's end and whose pressure skin
carries a stringer from z = 2.5 to 6 m. Checks:

1. `topology_events` places each change at its span position; applying the events
   from the root rebuilds `topology_signature` at every one of 41 stations, and each
   event sits at the change (decision 0039);
2. the stringer's ends are the blade's `forced_stations` (R8.8);
3. the field brackets the web's end within its gap tolerance and a probe reports the
   next event (R11.6); the field carries the stringer too: its ends are field events
   and a jet inside its extent has its run (BG-118);
4. `blade_skeleton` follows every junction and free edge through the stations: the
   stringer's two curves start and end at its terminations;
   the shell graph's core runs lie inside the skin, on their solid regions (BG-119);
5. `joint_angles` gives the dihedral of every web foot, inside 30-150 degrees, so
   `joint_issues` is empty.

    python examples/blade/31_topology_along_the_span/topology_along_the_span.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, TEAL, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, Stringer  # noqa: E402
from implicit_geometry_kernel.blade import (  # noqa: E402
    BladeField,
    blade_skeleton,
    joint_angles,
    joint_issues,
    probe,
    section_skeleton,
    topology_events,
    topology_signature,
)

TOL = 1e-4  # event location tolerance, m
ZS = np.linspace(0.0, 10.0, 41)
STRINGER = Stringer("stringer_te", 0.75, 0.004, 0.03, extent=(2.5, 6.0), side="pressure")
CLASS_COLOUR = {"junction": NAVY, "free_edge": RED, "partition_boundary": SERIES[3], "termination": TEAL}


def blade() -> BladeGeometry:
    stations = [Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         web_offsets=(0.4, 1.2), pitch_axis=0.3, trailing_edge="pinch", stringers=(STRINGER,))


def signature(geo, z: float) -> set[str]:
    return set(topology_signature(geo.section_at(float(z)).shell_graph()))


def check_events(geo):
    print("1. events rebuild the signature from the root (decision 0039)")
    events = topology_events(geo, ZS, tol=TOL)
    for e in events:
        print(f"   z = {e.z:8.4f} m  {e.side:6s} {e.name} ({e.kind})")
    sigs = [signature(geo, z) for z in ZS]
    current, k = set(sigs[0]), 0
    for z, sig in zip(ZS[1:], sigs[1:]):
        while k < len(events) and events[k].z <= z:
            e = events[k]
            current = current - {e.name} if e.side == "lost" else current | {e.name}
            k += 1
        assert current == sig, z
    for e in events:
        if e.z < ZS[-1]:
            before, after = signature(geo, e.z - 2 * TOL), signature(geo, e.z + 2 * TOL)
            assert (e.name in before) != (e.name in after), e
    print(f"   {len(events)} events; the signature is rebuilt at all {ZS.size} stations")
    stringer = sorted(e.z for e in events if e.name == STRINGER.name)
    assert abs(stringer[0] - 2.5) <= TOL and abs(stringer[1] - 6.0) <= TOL
    print("2. the stringer's ends are forced stations (R8.8)")
    forced = tuple(float(z) for z in geo.forced_stations())
    print(f"   forced_stations {forced}")
    assert all(any(abs(f - z) <= TOL for f in forced) for z in stringer)
    return events, sigs


def check_field(geo, events):
    print("3. the field brackets the web's end and the probe reports it (R11.6)")
    field = BladeField(geo)
    web = next(e for e in events if e.kind == "dropped_web")
    (fe,) = [e for e in field.events() if web.name in e.lost]
    gap = field.tolerances.fidelity
    print(f"   field event ({fe.z0:.5f}, {fe.z1:.5f}) m around topology_events' {web.z:.5f} m; "
          f"bracket {1e3 * (fe.z1 - fe.z0):.3f} mm against {1e3 * gap:.1f} mm")
    assert fe.z0 - TOL <= web.z <= fe.z1 + TOL and fe.z1 - fe.z0 <= gap
    jet = probe(field, 7.0)
    assert jet.topology.after is fe
    print(f"   probe at s = 7 m: next event loses {jet.topology.after.lost}")
    # the stringer is a run of the field inside its extent, and its two ends are events (BG-118)
    ends = [e for e in field.events() if STRINGER.name in (*e.gained, *e.lost)]
    assert len(ends) == 2 and all(e.z1 - e.z0 <= gap for e in ends)
    assert ends[0].z0 - TOL <= STRINGER.extent[0] <= ends[0].z1 + TOL
    assert ends[1].z0 - TOL <= STRINGER.extent[1] <= ends[1].z1 + TOL
    inside, outside = probe(field, 5.0), probe(field, 2.0)
    assert STRINGER.name in inside.runs and STRINGER.name not in outside.runs
    assert inside.topology.after is ends[1]
    run = inside.runs[STRINGER.name]
    print(f"   stringer events at z = {ends[0].z1:.4f} and {ends[1].z0:.4f} m; the jet at s = 5 m has its run, "
          f"{1e3 * run.length:.1f} mm deep; the jet at s = 2 m does not (BG-118)")
    return field


def check_skeleton(geo):
    print("4. skeleton curves follow every junction and free edge (blade_skeleton)")
    curves = blade_skeleton(geo, ZS)
    for c in curves:
        if c.key[1] == STRINGER.name:
            print(f"   {c.key}: {c.starts} at z = {c.z.min():.2f}, {c.ends} at z = {c.z.max():.2f}")
            assert c.starts == c.ends == "termination"
            assert abs(c.z.min() - 2.5) < 0.25 + 1e-9 and abs(c.z.max() - 6.0) < 0.25 + 1e-9
    print(f"   {len(curves)} curves")
    graph, cut = geo.section_at(4.0).shell_graph(), geo.section_at(4.0)
    skin = np.vstack([np.asarray(r.points)[:, :2] for r in graph.runs() if r.kind == "skin"])
    for run in graph.runs():
        if run.kind == "core":
            P = np.asarray(run.points)[:, :2]
            region = next(r for r in cut.solid_regions() if r.name == run.name)
            Q = np.asarray(region.polygon.exterior.coords)
            inside = bool(np.all(P.min(0) >= skin.min(0) - 1e-9) and np.all(P.max(0) <= skin.max(0) + 1e-9))
            print(f"   core run {run.name}: x [{P[:, 0].min():.3f}, {P[:, 0].max():.3f}], "
                  f"y [{P[:, 1].min():.3f}, {P[:, 1].max():.3f}]; its region x [{Q[:, 0].min():.3f}, "
                  f"{Q[:, 0].max():.3f}]; inside the skin's box: {inside} (BG-119)")
            assert inside
    print("5. web-foot dihedrals (joint_angles, joint_issues)")
    angles = [a for a in joint_angles(geo, ZS) if a.member.startswith("shear_web")]
    for a in angles:
        print(f"   {a.member} end {a.end}: dihedral {np.nanmin(a.dihedral_deg):.1f} to "
              f"{np.nanmax(a.dihedral_deg):.1f} deg")
    issues = joint_issues(angles)
    assert not issues, issues
    return curves, angles


def figure(geo, events, sigs, curves, angles) -> None:
    fig = plt.figure(figsize=(14.0, 8.6))
    grid = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], hspace=0.32, wspace=0.22)
    ax0, ax1 = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
    ax2, ax3 = fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])

    names = sorted(set().union(*sigs) | {e.name for e in events}, key=lambda n: (n.split("_")[0], n))
    for i, name in enumerate(names):
        present = np.array([name in s for s in sigs])
        edges = np.flatnonzero(np.diff(np.r_[0, present.astype(int), 0]))
        for a, b in zip(edges[::2], edges[1::2]):
            if b - 1 > a:
                ax0.plot([ZS[a], ZS[b - 1]], [i, i], color=NAVY, lw=4, solid_capstyle="butt")
            else:
                ax0.plot([ZS[a]], [i], "s", color=NAVY, ms=5)
    for e in events:
        ax0.axvline(e.z, color=RED, lw=0.8, ls="--")
        ax0.annotate(e.side, (e.z, len(names) - 0.4), color=RED, fontsize=7, ha="center")
    ax0.set_yticks(range(len(names)), names, fontsize=7)
    ax0.set(xlabel="z [m]", title="(a) the signature along the span and its events")

    for c in curves:
        cls = "termination" if "termination" in c.classes else ("free_edge" if "free_edge" in c.classes
                                                                 else ("junction" if c.key[0] == "junction"
                                                                       else "partition_boundary"))
        ax1.plot(c.points[:, 2], c.points[:, 0], color=CLASS_COLOUR[cls], lw=1.0, marker=".", ms=2)
    for cls, colour in CLASS_COLOUR.items():
        ax1.plot([], [], color=colour, label=cls.replace("_", " "))
    ax1.set(xlabel="z [m]", ylabel="x [m]", title="(b) skeleton curves in plan view")
    ax1.legend(fontsize=7, loc="lower left")

    for colour, a in zip(SERIES, angles):
        ax2.plot(a.z, a.dihedral_deg, color=colour, marker=".", label=f"{a.member} end {a.end}")
    ax2.axhspan(30, 150, color=REFERENCE, alpha=0.04)
    ax2.set(xlabel="z [m]", ylabel="dihedral [deg]", title="(c) web-foot dihedral (inside 30-150 deg)")
    ax2.legend(fontsize=7)

    graph = geo.section_at(4.0).shell_graph()
    for run in graph.runs():
        if run.kind == "core":  # the cores are filled from the solid regions below
            continue
        P = np.asarray(run.points)
        ax3.plot(P[:, 0], P[:, 1], color=REFERENCE, lw=0.8)
    for br in graph.branches:
        P = np.asarray(br.points)
        ax3.plot(P[:, 0], P[:, 1], color=RED, lw=1.4)
    for node in section_skeleton(graph).nodes:
        cls = next((c for c in ("termination", "free_edge", "junction") if c in node.classes), "partition_boundary")
        ax3.plot(node.point[0], node.point[1], "o", color=CLASS_COLOUR[cls], ms=5)
    for region in geo.section_at(4.0).solid_regions():
        if region.kind == "core":
            P = np.asarray(region.polygon.exterior.coords)
            ax3.fill(P[:, 0], P[:, 1], color=SERIES[0], alpha=0.12, lw=0)
    ax3.set_aspect("equal")
    ax3.set(xlabel="x [m]", ylabel="y [m]", title="(d) the section at z = 4 m and its skeleton nodes")
    fig.subplots_adjust(bottom=0.08, left=0.14, right=0.98, top=0.95)
    note(fig, "The aft web runs out where it leaves the chord; the cap edge that followed it moves to the "
              "layout's own cap width there. The stringer (red in d) runs from z = 2.5 to 6 m.")
    save(fig, __file__, "topology_along_the_span")


def main():
    geo = blade()
    events, sigs = check_events(geo)
    check_field(geo, events)
    curves, angles = check_skeleton(geo)
    figure(geo, events, sigs, curves, angles)


if __name__ == "__main__":
    main()
