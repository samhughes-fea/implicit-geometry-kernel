"""Trailing-edge shapes and regimes against the exact solid (decision 0030, plan TE5).

Draws Figure R6.2 of the R manual (docs/r/R6_midsurfaces_cells.md) and checks:

1. each section a blade sweeps through reports its shape and regime, (R6.23);
2. the medial shell graph, read as thin walls, gives the area and the two second
   moments of the exact solid (the OML minus its inward offset) in every regime, and
   the pinch is shown beside it, (R6.18)-(R6.22);
3. the sliver behind the truncation point is t_min^2 / (4 tan a), and it is all the
   shell loses: against the solid without it the shell agrees to 1e-4, (R6.24).

    python examples/blade/23_trailing_edge_shapes/trailing_edge_shapes.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, TEAL, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import trailing_edge_measures  # noqa: E402
from implicit_geometry_kernel.geos import Polygon, dumps, lib, loads  # internal: R6.24 check: the exact solid by GEOS overlay

CHORD, PITCH, Z = 2.0, 0.35, 0.5
GAUGES = (0.004, 0.01, 0.02)
T_FIGURE = 0.01
CLOSURE = "#eb6834"


def foils():
    naca = Airfoil.naca4
    return {
        "root cylinder": (Airfoil.ellipse(1.0), "cylindrical", "closure"),
        "round": (Airfoil.cylinder_to_airfoil(naca("2430"), 0.6), "blunt", "closure"),
        "flatback 7 %": (naca("2430").with_te_thickness(0.07, spacing="cosine"), "truncated", "closure"),
        "face 2 %": (naca("2424").with_te_thickness(0.02, spacing="cosine"), "truncated", "closure"),
        "face 0.4 %": (naca("2418").with_te_thickness(0.004, spacing="cosine"), "truncated", "bond"),
        "sharp OML": (naca("2418"), "truncated", "bond"),
    }


def blade(af, t, trailing_edge="medial", **kw):
    st = [Station(0.0, CHORD, af, pitch_axis=PITCH), Station(1.0, CHORD, af, pitch_axis=PITCH)]
    return BladeGeometry(st, "0A-LC-0R", t, pitch_axis=PITCH, trailing_edge=trailing_edge, **kw)


def oml(geo):
    c, _, _, _, (x, yu, yl) = geo.interpolate(Z)
    return Polygon(np.vstack([np.column_stack([x, yu])[::-1], np.column_stack([x, yl])[1:]]) * c)


def ring_moments(xy):
    x, y = xy[:, 0], xy[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cr = x * y1 - x1 * y
    return np.array([cr.sum() / 2, ((x + x1) * cr).sum() / 6, ((y + y1) * cr).sum() / 6,
                     ((x * x + x * x1 + x1 * x1) * cr).sum() / 12, ((y * y + y * y1 + y1 * y1) * cr).sum() / 12])


def central(m):
    a, sx, sy, ixx, iyy = m
    return np.array([a, ixx - sx ** 2 / a, iyy - sy ** 2 / a])


def solid(poly, t):
    """Area, edgewise and flapwise second moments of the OML minus its inward offset by t."""
    inner = loads(lib.buffer(dumps(poly), -t, join_style=2))
    band = loads(lib.difference(dumps(poly), dumps(inner)))
    parts = [band] if isinstance(band, Polygon) else [g for g in getattr(band, "geoms", []) if isinstance(g, Polygon)]
    out = np.zeros(5)
    for p in parts:
        e = ring_moments(np.asarray(p.exterior.coords)[:-1])
        out += np.sign(e[0]) * e
        for r in p.interiors:
            i = ring_moments(np.asarray(r.coords)[:-1])
            out -= np.sign(i[0]) * i
    return central(out)


def walls(geo, t):
    """The shell graph's runs and branches with the thickness each node carries."""
    out = []
    for run in list(geo.section_at(Z).shell_graph().runs()) + list(geo.section_at(Z).shell_graph().branches):
        p = np.asarray(run.points)[:, :2] + [CHORD * PITCH, 0.0]  # blade frame to section frame
        if run.kind == "core" or len(p) < 2:
            continue
        if run.node_thickness_m:
            w = np.asarray(run.node_thickness_m)
        elif run.available_depth_m:
            w = np.minimum(t, np.asarray(run.available_depth_m))
        else:
            w = np.full(len(p), run.thickness)
        out.append((run.kind, p, w))
    return out


def shell(geo, t):
    out = np.zeros(5)
    for _, p, w in walls(geo, t):
        a, b = p[:-1], p[1:]
        d = b - a
        L = np.linalg.norm(d, axis=1)
        m = 0.5 * (a + b)
        th = 0.5 * (w[:-1] + w[1:])
        c2 = (d[:, 0] / L) ** 2
        s2 = 1.0 - c2
        A = th * L
        out += [A.sum(), (A * m[:, 0]).sum(), (A * m[:, 1]).sum(),
                (A * m[:, 0] ** 2 + A * L ** 2 * c2 / 12 + th ** 3 * L * s2 / 12).sum(),
                (A * m[:, 1] ** 2 + A * L ** 2 * s2 / 12 + th ** 3 * L * c2 / 12).sum()]
    return central(out)


def behind(poly, ends):
    """The OML behind the truncation cut (the sliver) and in front of it."""
    (xa, ya), (xb, yb) = ends
    d = np.array([xb - xa, yb - ya])
    n = np.array([d[1], -d[0]]) / np.hypot(*d)
    n = n if n[0] > 0 else -n
    a, b, big = np.array([xa, ya]), np.array([xb, yb]), 100.0
    box = Polygon(np.array([a - d * big, b + d * big, b + d * big + n * big, a - d * big + n * big]))
    return loads(lib.intersection(dumps(poly), dumps(box))), loads(lib.difference(dumps(poly), dumps(box)))


def check_shapes():
    print("1. shape and regime (R6.23)")
    for name, (af, shape, regime) in foils().items():
        m = trailing_edge_measures(blade(af, T_FIGURE), Z)
        print(f"   {name:14s} {m.structure_shape:11s} {m.regime:7s} face {1e3 * m.face_height:7.1f} mm  margin {1e3 * m.margin:+7.1f} mm")
        assert (m.structure_shape, m.regime) == (shape, regime)


def check_solid():
    print("2. shell against the exact solid, EA / EI edge / EI flap in %")
    worst = 0.0
    for name, (af, _, _) in foils().items():
        for t in GAUGES:
            row = []
            for te in ("medial", "pinch"):
                geo = blade(af, t, te)
                err = 100.0 * (shell(geo, t) / solid(oml(geo), t) - 1.0)
                row.append(" ".join(f"{e:+6.2f}" for e in err))
                if te == "medial":
                    worst = max(worst, float(np.abs(err).max()))
            print(f"   {name:14s} t = {1e3 * t:4.0f} mm  medial [{row[0]}]  pinch [{row[1]}]")
    print(f"   largest medial error {worst:.3f} %")
    assert worst < 0.1


def check_sliver():
    print("3. the sliver behind the truncation point (R6.24)")
    af = Airfoil.naca4("2418")
    xs = np.array([0.98, 1.0])
    su = np.diff(af.surface("upper", xs))[0] / 0.02
    sl = np.diff(af.surface("lower", xs))[0] / 0.02
    alpha = 0.5 * abs(float(np.arctan(su) - np.arctan(sl)))
    rows = []
    for t_ply in (0.5e-3, 1e-3, 2e-3):
        geo = blade(af, 0.004, trailing_edge_ply_thickness=t_ply)
        m = trailing_edge_measures(geo, Z)
        sliver, kept = behind(oml(geo), m.truncation_ends)
        t_min = 2.0 * t_ply
        est = t_min ** 2 / (4.0 * np.tan(alpha))
        sh, full, res = shell(geo, 0.004), solid(oml(geo), 0.004), solid(kept, 0.004)
        print(f"   t_ply {1e3 * t_ply:3.1f} mm  sliver {1e6 * sliver.area:6.2f} mm2 (R6.24 {1e6 * est:6.2f})  "
              f"EA vs full {100 * (sh[0] / full[0] - 1):+.3f} %  vs resolved {100 * (sh[0] / res[0] - 1):+.4f} %")
        assert abs(sliver.area / est - 1.0) < 2e-2
        assert np.all(np.abs(sh / res - 1.0) < 1e-4)
        rows.append((t_ply, sliver.area, est))
    return rows


def figure():
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.2))
    for ax, (name, (af, _, _)) in zip(axes.flat, foils().items()):
        geo = blade(af, T_FIGURE)
        m = trailing_edge_measures(geo, Z)
        poly = oml(geo)
        ring = np.asarray(poly.exterior.coords)
        ax.plot(ring[:, 0], ring[:, 1], color=REFERENCE, lw=1.0, label="OML")
        inner = loads(lib.buffer(dumps(poly), -T_FIGURE, join_style=2))
        for g in ([inner] if isinstance(inner, Polygon) else getattr(inner, "geoms", [])):
            r = np.asarray(g.exterior.coords)
            ax.plot(r[:, 0], r[:, 1], color=REFERENCE, lw=0.6, ls="--")
        for kind, p, _ in walls(geo, T_FIGURE):
            colour = {"trailing_edge_closure": CLOSURE, "trailing_edge_bond": RED}.get(kind, NAVY)
            ax.plot(p[:, 0], p[:, 1], color=colour, lw=2.0 if colour != NAVY else 1.2)
        if m.meet_point is not None:
            ax.plot(*m.meet_point, "o", color=TEAL, ms=4)
        if m.truncation_ends is not None:
            e = np.asarray(m.truncation_ends)
            ax.plot(e[:, 0], e[:, 1], color=TEAL, lw=2.0)
            sliver, _ = behind(poly, m.truncation_ends)
            if not sliver.is_empty and isinstance(sliver, Polygon):
                s = np.asarray(sliver.exterior.coords)
                ax.fill(s[:, 0], s[:, 1], color=TEAL, alpha=0.4, lw=0)
        x_te = m.te_point[0]
        half = max(0.6 * float(np.max(m.mid_thickness)), 0.03) if name == "root cylinder" else (
            0.06 if m.face_height > 0.05 else 0.025)
        span = 1.2 * half if name != "sharp OML" else 0.012
        ax.set_xlim(x_te - 2.0 * span, x_te + 0.2 * span)
        ax.set_ylim(m.te_point[1] - span, m.te_point[1] + span)
        ax.set_aspect("equal")
        ax.set_title(f"{name}: {m.structure_shape}, {m.regime}", fontsize=9)
        ax.tick_params(labelsize=7)
    axes[0, 0].plot([], [], color=NAVY, lw=1.2, label="skin mid ring")
    axes[0, 0].plot([], [], color=CLOSURE, lw=2.0, label="trailing_edge_closure")
    axes[0, 0].plot([], [], color=RED, lw=2.0, label="trailing_edge_bond")
    axes[0, 0].plot([], [], color=TEAL, lw=2.0, label="truncation cut, sliver")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=5, fontsize=8, frameon=False)
    note(fig, "2 m chord, 10 mm skins, t_ply = 1 mm, trailing_edge='medial'; dashed: the inner mould line of the "
              "exact solid. Section frame, metres; each panel is zoomed on its trailing edge.")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    save(fig, __file__, "trailing_edge_shapes")


if __name__ == "__main__":
    check_shapes()
    check_solid()
    check_sliver()
    figure()
