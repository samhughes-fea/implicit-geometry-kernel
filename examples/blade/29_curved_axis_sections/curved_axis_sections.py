"""Sections normal to a curved reference axis (decisions 0024 and 0044, R8.28, R11.8-R11.13).

A prebent blade probed two ways: on the plane of constant z, `probe(field, s)`, and on
the plane normal to the reference axis, `probe(field, s, plane="normal")`. Checks:

1. arc length along the axis: ds/dz = 1 / cos(slope), and z(s) inverts s(z) (decision 0044);
2. every point of a normal probe lies in its plane, and the plane's normal is the
   axis tangent, the frame's d3 (R11.8-R11.10);
3. on a blade that leans by the axis slope, the normal section's area is the z
   section's times cos(slope) (R11.13);
4. on a straight axis the two probes are the same section.

    python examples/blade/29_curved_axis_sections/curved_axis_sections.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, TEAL, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, probe, reference_axis  # noqa: E402

FILL = {"skin": NAVY, "cap": RED, "web": TEAL, "trailing_edge_bond": NAVY}
S_PROBES = (2.0, 6.0)


def blade(bend: float = 0.02) -> BladeGeometry:
    """Eight metres, tapering 2.0 to 0.8 m, prebent by ``bend * z^2`` toward +y."""
    stations = [Station(float(z), 2.0 - 0.15 * z, Airfoil.naca4("0024" if z < 3 else "2418"), twist=10.0 - z,
                        pitch_axis=0.3, offset=(0.0, bend * z * z)) for z in range(0, 9)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                         pitch_axis=0.3, span_interp="pchip")


def wall_area(jet) -> float:
    return sum(r.area for r in jet.regions() if r.kind != "core")


def check_arc_length(axis) -> None:
    print("1. arc length along the axis (decision 0044)")
    z = np.linspace(0.0, 8.0, 33)
    s = axis.arc_length(z)
    ds_dz = np.gradient(s, z, edge_order=2)
    cos = np.cos(np.radians(axis.slope_deg(z)))
    print(f"   tip: z = 8 m, s = {s[-1]:.4f} m; largest |ds/dz cos(slope) - 1| {np.abs(ds_dz * cos - 1).max():.1e}; "
          f"largest |z(s(z)) - z| {np.abs(axis.z_at(s) - z).max():.1e} m")
    assert np.abs(ds_dz * cos - 1.0).max() < 1e-3
    assert np.abs(axis.z_at(s) - z).max() < 1e-9


def check_normal_plane(field) -> list[tuple[float, float, float]]:
    print("2. the normal probe lies in its plane, normal to the axis (R11.8-R11.10)")
    print("3. normal area against z area times cos(slope) (R11.13)")
    rows = []
    for s in np.linspace(0.5, 7.5, 8):
        jz, jn = probe(field, s), probe(field, s, plane="normal")
        P = jn.to_blade(jn.mid_surface().points)
        n = jn.placement.basis[2]
        off = np.abs((P - jn.placement.origin) @ n).max()
        assert off < 1e-9 and np.allclose(n, jn.placement.frame[2], atol=1e-9)
        cos = float(n[2])  # the plane's tilt from the z plane is the axis slope
        ratio = wall_area(jn) / wall_area(jz)
        rows.append((float(s), cos, ratio))
        print(f"   s = {s:3.1f} m  off-plane {off:.0e} m  cos(slope) {cos:.5f}  A_n / A_z {ratio:.5f}")
        assert abs(ratio / cos - 1.0) < 1e-4
    return rows


def check_straight() -> None:
    print("4. on a straight axis the two probes are the same section")
    field = BladeField(blade(bend=0.0))
    jz, jn = probe(field, 3.3), probe(field, 3.3, plane="normal")
    d = max(np.abs(np.asarray(jz.runs[k].points) - np.asarray(jn.runs[k].points)).max() for k in jz.runs)
    print(f"   largest point difference {d:.1e} m")
    assert d < 1e-9


def draw_regions(ax, jet, *, filled: bool, colour: str, label: str) -> None:
    first = True
    for reg in jet.regions():
        if reg.kind == "core":
            continue
        for ring in reg.rings:
            ring = np.asarray(ring, float)
            if filled:
                ax.fill(ring[:, 0], ring[:, 1], color=FILL.get(reg.kind, NAVY), lw=0, alpha=0.85,
                        label=label if first else None)
            else:
                ax.plot(*np.vstack([ring, ring[:1]]).T, color=colour, lw=0.7, label=label if first else None)
            first = False


def figure(geo, axis, field, rows) -> None:
    fig = plt.figure(figsize=(13.0, 8.6))
    grid = fig.add_gridspec(2, 2, height_ratios=[0.8, 1.0], hspace=0.3, wspace=0.22)
    ax0, ax1, ax2 = fig.add_subplot(grid[0, :]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])

    # (a) the axis, side view, with both planes at the probes
    z = np.linspace(0.0, 8.0, 200)
    p = axis.point(z)
    ax0.plot(z, p[:, 1], color=REFERENCE, lw=1.4, label="reference axis")
    for k, s in enumerate(S_PROBES):
        jn = probe(field, s, plane="normal")
        o, d2 = jn.placement.origin, jn.placement.basis[1]
        half = 0.9
        ax0.plot([o[2]] * 2, [o[1] - half, o[1] + half], color=SERIES[1], lw=1.2,
                 label="plane of constant z" if k == 0 else None)
        ax0.plot([o[2] - half * d2[2], o[2] + half * d2[2]], [o[1] - half * d2[1], o[1] + half * d2[1]],
                 color=SERIES[0], lw=1.2, label="plane normal to the axis" if k == 0 else None)
        ax0.annotate(f"s = {s:g} m", (o[2], o[1] - half), textcoords="offset points", xytext=(6, 0), fontsize=8)
    ax0.set_aspect("equal")
    ax0.set(xlabel="z [m]", ylabel="y (prebend) [m]", title="(a) the axis and the two planes, side view")
    ax0.legend(fontsize=8, loc="upper left", frameon=False)

    # (b) the two sections at the outboard probe
    s = S_PROBES[1]
    draw_regions(ax1, probe(field, s, plane="normal"), filled=True, colour=SERIES[0], label="normal plane")
    draw_regions(ax1, probe(field, s), filled=False, colour=SERIES[1], label="plane of constant z")
    ax1.set_aspect("equal")
    ax1.set(xlabel="$\\xi_1$ [m]", ylabel="$\\xi_2$ [m]", title=f"(b) the walls at s = {s:g} m: on the z plane the prebend\nshows up as section motion")
    ax1.legend(fontsize=8, loc="center right")

    # (c) area ratio against cos(slope)
    s, cos, ratio = (np.array(c) for c in zip(*rows))
    ax2.plot(s, cos, color=REFERENCE, ls="--", lw=1.0, label="cos(slope)  (R11.13)")
    ax2.plot(s, ratio, color=SERIES[0], marker="o", lw=0, label="$A_n / A_z$, wall regions")
    ax2.set(xlabel="s [m]", ylabel="ratio", title="(c) the normal section is the z section shortened by the slope")
    ax2.legend(fontsize=8)
    fig.subplots_adjust(bottom=0.1)
    note(fig, "probe(field, s) cuts the plane z = z(s); probe(field, s, plane=\"normal\") cuts the plane normal to "
              "the axis, so bending of the axis does not show up as section motion.")
    save(fig, __file__, "curved_axis_sections")


def main():
    geo = blade()
    axis = reference_axis(geo)
    field = BladeField(geo)
    check_arc_length(axis)
    rows = check_normal_plane(field)
    check_straight()
    figure(geo, axis, field, rows)


if __name__ == "__main__":
    main()
