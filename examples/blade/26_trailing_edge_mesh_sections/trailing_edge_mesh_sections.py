"""The mid-surface mesh at a section cut, over the outer mould line, at every trailing edge.

Each panel cuts the shell mesh with a plane (``probe_mesh``) and draws the cut over the
outer mould line (OML) the mesh was built from, zoomed on the trailing edge. The OML
ends on a smooth arc (root cylinder, round trailing edge), on two vertices (flatback,
truncated face) or on one vertex (sharp aerofoil); the mid-surface mesh answers with a
closure across the face, or with a bond from the point where the two skins meet to the
truncation cut (decision 0030, ``trailing_edge="medial"``, the default from 0.9.15).
The last row follows one blade whose face closes along the span, through the station
where the closure becomes a bond. The checks:

1. the trailing-edge partitions of the mesh section are those of the regime: a closure
   and no bond, or a bond and no closure, (R6.20);
2. the mesh section is one closed ring under a closure, and one ring with one branch
   under a bond: one node where three walls meet and one free end;
3. the bond leaves the ring at the ring's trailing-edge vertex, behind the point where
   the two stacks meet, and stops at the truncation point or the trailing-edge
   point, (R6.21) and (R6.22); the vertex is within 0.1 mm of the mid-line, and on
   it where the ring still has a short aft face (BG-115);
4. along the span the mesh changes from closure to bond at the station next to the
   crossing of the margin, (R6.20).

    python examples/blade/26_trailing_edge_mesh_sections/trailing_edge_mesh_sections.py
"""

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, TEAL, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import trailing_edge_crossings, trailing_edge_measures  # noqa: E402
from implicit_geometry_kernel.mesh import probe_mesh, shell_mesh  # noqa: E402

CHORD, PITCH, T = 2.0, 0.35, 0.01
H = 0.01  # mesh edge length, metres
LENGTH, Z = 0.2, 0.1  # the prismatic blades and their cut, metres
SPAN = 1.0  # of the blade whose face closes along the span
CLOSURE, BOND = "trailing_edge_closure", "trailing_edge_bond"
ORANGE = "#eb6834"
COLOUR = {CLOSURE: ORANGE, BOND: RED}


def foils():
    """Aerofoil, how the OML ends, and the regime the mesh must answer with."""
    naca = Airfoil.naca4
    return {
        "root cylinder": (Airfoil.ellipse(1.0), "smooth arc", "closure"),
        "round": (Airfoil.cylinder_to_airfoil(naca("2430"), 0.6), "smooth arc", "closure"),
        "flatback 7 %": (naca("2430").with_te_thickness(0.07, spacing="cosine"), "two vertices", "closure"),
        "face 2 %": (naca("2424").with_te_thickness(0.02, spacing="cosine"), "two vertices", "closure"),
        "face 0.4 %": (naca("2418").with_te_thickness(0.004, spacing="cosine"), "two vertices", "bond"),
        "sharp": (naca("2418"), "one vertex", "bond"),
    }


def prismatic(af):
    st = [Station(0.0, CHORD, af, pitch_axis=PITCH), Station(LENGTH, CHORD, af, pitch_axis=PITCH)]
    return BladeGeometry(st, "0A-LC-0R", T, pitch_axis=PITCH, trailing_edge="medial")


def closing():
    """A 2 % face at the root closing to a sharp trailing edge at the tip."""
    a = Airfoil.naca4("2424").with_te_thickness(0.02, spacing="cosine")
    b = Airfoil.naca4("2418")
    st = [Station(0.0, CHORD, a, pitch_axis=PITCH), Station(SPAN, CHORD, b, pitch_axis=PITCH)]
    return BladeGeometry(st, "0A-LC-0R", T, pitch_axis=PITCH, trailing_edge="medial")


def oml(geo, z):
    c, _, _, _, (x, yu, yl) = geo.interpolate(z)
    return np.vstack([np.column_stack([x, yu])[::-1], np.column_stack([x, yl])[1:]]) * c


def section(mesh, z):
    """The mesh section's segments in the section frame: (partition, ends (2, 2), thickness)."""
    sec = probe_mesh(mesh, z)
    assert sec.at_station and not any(s.weights.any() for s in sec.segments)  # the cut is made of mesh nodes
    return [(s.partition, s.points[:, :2] + [CHORD * PITCH, 0.0], s.thickness) for s in sec.segments]


def degrees(segs):
    return Counter(Counter(tuple(np.round(p, 9)) for _, ends, _ in segs for p in ends).values())


def ends_of(segs, partition):
    """The two ends of a chain of segments: its points used once."""
    c = Counter(tuple(np.round(p, 9)) for part, ends, _ in segs if part == partition for p in ends)
    return np.array([p for p, n in c.items() if n == 1])


def off_line(p, line):
    """Distance from a point to a polyline."""
    a, b = line[:-1], line[1:]
    d = b - a
    u = np.clip(((p - a) * d).sum(1) / (d * d).sum(1), 0.0, 1.0)
    return float(np.linalg.norm(a + u[:, None] * d - p, axis=1).min())


def check_section(name, segs, m, regime):
    parts = Counter(p for p, _, _ in segs)
    assert m.regime == regime, (name, m.regime)
    assert (parts[CLOSURE] > 0, parts[BOND] > 0) == (regime == "closure", regime == "bond"), (name, parts)
    deg = degrees(segs)
    if regime == "closure":
        assert set(deg) == {2}, (name, deg)
        gap = (0.0, 0.0)
    else:
        assert deg[3] == 1 and deg[1] == 1 and set(deg) == {1, 2, 3}, (name, deg)
        e = ends_of(segs, BOND)
        stop = np.asarray(m.truncation_point if m.truncation_point is not None else m.bond_points[-1])
        k = int(np.argmin(np.linalg.norm(e - stop, axis=1)))
        gap = (float(np.linalg.norm(e[k] - stop)), off_line(e[1 - k], m.bond_points))
        # The root is the mid ring's own trailing-edge vertex. Just past the changeover the ring
        # still has a short aft face, and the vertex is where that face crosses the mid-line (BG-115).
        assert gap[0] < 1e-9 and gap[1] < 1e-4, (name, gap)
    return parts, deg, gap


def check_cases():
    print("1-3. the mesh section at each trailing edge")
    out = {}
    for name, (af, ending, regime) in foils().items():
        geo = prismatic(af)
        m = trailing_edge_measures(geo, Z)
        segs = section(shell_mesh(geo, h=H, zs=np.linspace(0.0, LENGTH, 11)), Z)
        parts, deg, gap = check_section(name, segs, m, regime)
        print(f"   {name:14s} OML ends on {ending:12s} {m.structure_shape:11s} {regime:7s} "
              f"closure {parts[CLOSURE]:2d}  bond {parts[BOND]:2d} segments  "
              f"three-wall nodes {deg[3]}  free ends {deg[1]}  bond end off its stop {gap[0]:.0e} m, "
              f"root off the mid-line {1e6 * gap[1]:.0f} um")
        out[name] = (geo, m, segs, ending)
    return out


def check_span():
    print("4. the closure becomes a bond along the span")
    geo = closing()
    zs = np.linspace(0.0, SPAN, 51)
    crossings, measures = trailing_edge_crossings(geo, zs)
    assert len(crossings) == 1
    zc = float(crossings[0])
    mesh = shell_mesh(geo, h=H, zs=zs)
    cuts, worst = {}, (0.0, 0.0)
    for z, m in zip(zs, measures):
        segs = section(mesh, float(z))
        regime = "closure" if z < zc else "bond"
        gap = check_section(f"z = {z:.2f}", segs, m, regime)[2]
        worst = max(worst, (gap[1], float(z)))
        cuts[float(z)] = (m, segs)
    below, above = zs[zs < zc].max(), zs[zs > zc].min()
    print(f"   margin crosses zero at z = {zc:.3f} m; closure up to the station z = {below:.2f} m, "
          f"bond from z = {above:.2f} m, on all {len(zs)} stations")
    print(f"   the bond's root is furthest off the mid-line at z = {worst[1]:.2f} m: {1e3 * worst[0]:.2f} mm")
    return geo, zc, cuts, (float(below), float(above))


def draw(ax, ring, m, segs, title, span=None):
    ax.plot(ring[:, 0], ring[:, 1], color=REFERENCE, lw=1.0)
    for part, ends, _ in segs:
        c = COLOUR.get(part, NAVY)
        ax.plot(ends[:, 0], ends[:, 1], "-o", color=c, lw=1.6 if c != NAVY else 1.1, ms=2.6)
    if m.face_ends is None:
        ax.plot(*m.te_point, "s", color=REFERENCE, ms=5, mfc="white")
    elif m.structure_shape == "truncated":
        f = np.asarray(m.face_ends)
        ax.plot(f[:, 0], f[:, 1], "s", color=REFERENCE, ms=5, mfc="white", ls="none")
    if m.truncation_ends is not None:
        e = np.asarray(m.truncation_ends)
        ax.plot(e[:, 0], e[:, 1], color=TEAL, lw=1.8)
    if m.meet_point is not None:
        ax.plot(*m.meet_point, "D", color=TEAL, ms=5, mfc="none")
    x_te, y_te = m.te_point
    if span is None:
        thick = float(np.max(m.mid_thickness))
        span = 0.75 * thick if m.structure_shape == "cylindrical" else (
            0.09 if m.face_height > 0.05 else 0.03 if m.closure else 0.016)
    ax.set_xlim(x_te - 2.0 * span, x_te + 0.25 * span)
    ax.set_ylim(y_te - span, y_te + span)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=8.5)
    ax.tick_params(labelsize=7)


def figure(cases, span):
    geo, zc, cuts, (below, above) = span
    fig, axes = plt.subplots(3, 3, figsize=(12, 10.6))
    for ax, (name, (g, m, segs, ending)) in zip(axes.flat[:6], cases.items()):
        draw(ax, oml(g, Z), m, segs, f"{name}: OML ends on {ending}\nmesh: {m.structure_shape}, {m.regime}")
    for ax, z in zip(axes[2], (below, above, SPAN)):
        m, segs = cuts[z]
        where = "last closure station" if z == below else "first bond station" if z == above else "tip, sharp"
        draw(ax, oml(geo, z), m, segs,
             f"closing face, z = {z:.2f} m ({where})\nface {1e3 * m.face_height:.1f} mm, margin {1e3 * m.margin:+.1f} mm: "
             f"{m.regime}", span=0.016)
    a = axes[0, 0]
    a.plot([], [], color=REFERENCE, lw=1.0, label="outer mould line")
    a.plot([], [], "s", color=REFERENCE, mfc="white", ms=5, ls="none", label="OML trailing-edge vertex")
    a.plot([], [], "-o", color=NAVY, lw=1.1, ms=2.6, label="mesh section: skin")
    a.plot([], [], "-o", color=ORANGE, lw=1.6, ms=2.6, label=CLOSURE)
    a.plot([], [], "-o", color=RED, lw=1.6, ms=2.6, label=BOND)
    a.plot([], [], "D", color=TEAL, mfc="none", ms=5, ls="none", label="the stacks meet (R6.21)")
    a.plot([], [], color=TEAL, lw=1.8, label="truncation cut (R6.22)")
    fig.legend(*a.get_legend_handles_labels(), loc="upper center", ncol=4, fontsize=8, frameon=False)
    note(fig, f"2 m chord, 10 mm skins, t_ply = 1 mm, shell_mesh(h = {1e3 * H:.0f} mm), trailing_edge='medial'. Dots are "
              "mesh nodes in the cut plane.\nBottom "
              f"row: a 2 % face closing to a sharp edge over {SPAN:.0f} m; the margin crosses zero at z = {zc:.2f} m. "
              "Section frame, metres.")
    fig.tight_layout(rect=(0, 0.035, 1, 0.94))
    save(fig, __file__, "trailing_edge_mesh_sections")


if __name__ == "__main__":
    figure(check_cases(), check_span())
