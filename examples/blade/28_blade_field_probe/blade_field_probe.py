"""The blade as one field, and a section as a probe of it (decision 0041, R11).

Builds a `BladeField` on a three-station blade, probes `SectionJet`s along the span
and checks:

1. refinement adds stations until every bay's measured midpoint gap is within
   `Tolerances.fidelity` (R11.4);
2. a probe at a defining station is the builder's cut (`gap_bound_m = 0`, R11.1),
   and between stations its bound is the bay's gap;
3. the jet's thin-wall integrals (R11.12) against its exact solid regions (R11.13)
   at three gauges: second order in the gauge, (t/c)^2, for a skin-only section and
   for one with spar caps and webs (bug log BG-116, fixed). The sums on the
   mid-surface (`eccentric=False`) are first order with caps and are drawn dashed.

    python examples/blade/28_blade_field_probe/blade_field_probe.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, TEAL, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, probe  # noqa: E402

FILL = {"skin": NAVY, "cap": RED, "web": TEAL, "trailing_edge_bond": NAVY, "core": "#d9d6cf"}
S_SECTION = 1.37  # a span position between stations


def blade(t_skin: float = 0.004, layout: str = "2D-F-LC-0R") -> BladeGeometry:
    stations = [
        Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
        Station(2.0, 1.0, Airfoil.naca4("4418"), twist=4.0, pitch_axis=0.3),
        Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3),
    ]
    walls = {} if layout.startswith("0") else {"spar_cap_thickness": 3.0 * t_skin,
                                                "shear_web_thickness": 1.5 * t_skin}
    return BladeGeometry(stations, layout, t_skin, pitch_axis=0.3, **walls)


def exact_moments(jet) -> tuple[float, float, float]:
    """Area and the two second moments about the centroid of the walls' solid regions."""
    regions = [r for r in jet.regions() if r.kind != "core"]
    area = sum(r.area for r in regions)
    cx = sum(r.area * r.centroid[0] for r in regions) / area
    cy = sum(r.area * r.centroid[1] for r in regions) / area
    ixx = sum(r.ixx + r.area * (r.centroid[1] - cy) ** 2 for r in regions)
    iyy = sum(r.iyy + r.area * (r.centroid[0] - cx) ** 2 for r in regions)
    return area, ixx, iyy


def check_refinement(field) -> None:
    r = field.report
    print("1. refinement to the fidelity (R11.4)")
    print(f"   {len(r.defining)} defining stations, {r.added} added, {r.builder_cuts} builder cuts, "
          f"{r.build_seconds:.1f} s")
    print(f"   largest midpoint gap {1e3 * r.max_gap:.3f} mm, fidelity {1e3 * r.fidelity:.1f} mm")
    assert r.max_gap <= r.fidelity and not r.cap_hit


def check_probe(field) -> None:
    print("2. a probe at a station is the builder; between stations it carries the bay's gap (R11.1)")
    at = probe(field, 2.0).provenance
    mid = probe(field, S_SECTION).provenance
    print(f"   s = 2.00 m: gap bound {at.gap_bound_m:.1e} m;  s = {S_SECTION} m: {1e3 * mid.gap_bound_m:.3f} mm "
          f"between stations {mid.stations}")
    assert at.gap_bound_m == 0.0
    assert 0.0 < mid.gap_bound_m <= field.report.fidelity


def check_thin_wall() -> list[tuple[str, float, float, float, float, float]]:
    print("3. thin-wall integrals (R11.12) against the exact regions (R11.13), relative error")
    rows = []
    for layout in ("0A-LC-0R", "2D-F-LC-0R"):
        for t in (0.002, 0.004, 0.008):
            jet = probe(BladeField(blade(t, layout)), S_SECTION)
            thin, on_mid = jet.integrals(), jet.integrals(eccentric=False)
            area, ixx, iyy = exact_moments(jet)
            row = (layout, t, thin.area / area - 1.0, thin.ixx / ixx - 1.0, thin.iyy / iyy - 1.0, on_mid.ixx / ixx - 1.0)
            rows.append(row)
            print(f"   {layout:10s} t = {1e3 * t:3.0f} mm  area {row[2]:+.1e}  Ixx {row[3]:+.1e}  Iyy {row[4]:+.1e}"
                  f"  (Ixx on the mid-surface {row[5]:+.1e})")
    assert all(abs(v) < 2e-3 for row in rows for v in row[2:5])
    for layout in ("0A-LC-0R", "2D-F-LC-0R"):
        sel = [row for row in rows if row[0] == layout]
        # what is left is the trailing-edge wedge, in the area and Iyy: quadratic in t from 4 to 8 mm (BG-116)
        assert abs(sel[-1][2]) > 3.0 * abs(sel[-2][2]) and abs(sel[-1][4]) > 3.0 * abs(sel[-2][4])
        # Ixx hardly sees the wedge: the strips with their end faces are the solid elsewhere
        # (R7.24, IN-002), so its error is the field's own gap to the section builder at every gauge
        assert all(abs(row[3]) < 1e-4 for row in sel)
    return rows


def figure(field, rows) -> None:
    fig = plt.figure(figsize=(13.0, 8.2))
    grid = fig.add_gridspec(2, 2, height_ratios=[0.75, 1.15], hspace=0.3, wspace=0.25)
    ax1 = fig.add_subplot(grid[0, :])
    ax0 = fig.add_subplot(grid[1, 0])
    ax2 = fig.add_subplot(grid[1, 1])

    # (b) the bays and their gaps
    r = field.report
    for z0, z1, gap, run in r.bay_gaps:
        ax0.plot([z0, z1], [1e3 * gap] * 2, color=NAVY, lw=2.0, solid_capstyle="butt")
    ax0.axhline(1e3 * r.fidelity, color=RED, ls="--", lw=1.0, label="fidelity")
    for z in r.defining:
        ax0.axvline(z, color=REFERENCE, lw=0.8)
    for z in sorted(set(r.stations) - set(r.defining)):
        ax0.axvline(z, color=SERIES[0], lw=0.6, ls=":")
    ax0.plot([], [], color=REFERENCE, lw=0.8, label="defining station")
    ax0.plot([], [], color=SERIES[0], lw=0.6, ls=":", label="added station")
    ax0.set(xlabel="z [m]", ylabel="midpoint gap [mm]", title="(b) bays of the refined field", yscale="log")
    ax0.legend(fontsize=8, loc="lower left")

    # (a) the jet at S_SECTION: exact regions and the runs of the mid-surface
    jet = probe(field, S_SECTION)
    for reg in jet.regions():
        for ring in reg.rings:
            ring = np.asarray(ring, float)
            ax1.fill(ring[:, 0], ring[:, 1], color=FILL.get(reg.kind, "#999999"),
                     alpha=0.25 if reg.kind == "core" else 0.85, lw=0)
    for run in jet.runs.values():
        p = np.asarray(run.points, float)
        ax1.plot(p[:, 0], p[:, 1], color="white", lw=0.7)
    ax1.set_aspect("equal")
    ax1.set(xlabel="$\\xi_1$ [m]", ylabel="$\\xi_2$ [m]",
            title=f"(a) probe(field, s = {S_SECTION} m): exact regions (filled) and mid-surface runs (white)")

    # (c) thin-wall error against gauge
    for layout, colour, marker in (("0A-LC-0R", NAVY, "o"), ("2D-F-LC-0R", RED, "s")):
        sel = [row for row in rows if row[0] == layout]
        t = np.array([row[1] for row in sel]) * 1e3
        ax2.plot(t, [abs(row[3]) for row in sel], color=colour, marker=marker, label=f"{layout}  $I_{{xx}}$")
        ax2.plot(t, [abs(row[2]) for row in sel], color=colour, marker=marker, ls=":", mfc="none",
                 label=f"{layout}  area")
        if layout != "0A-LC-0R":
            ax2.plot(t, [abs(row[5]) for row in sel], color=colour, marker=marker, ls="--", lw=0.8, mfc="none",
                     label=f"{layout}  $I_{{xx}}$ on the mid-surface")
    t = np.array([2.0, 8.0])
    ax2.plot(t, 1e-3 * (t / 2.0) ** 2, color=REFERENCE, ls="--", lw=0.8, label="slope 2, the R11.12 order")
    ax2.set(xscale="log", yscale="log", xlabel="skin thickness [mm]", ylabel="|thin-wall / exact - 1|",
            title="(c) thin-wall integrals against the exact regions")
    ax2.set_xticks([2, 4, 8], ["2", "4", "8"])
    ax2.minorticks_off()
    ax2.legend(fontsize=7)
    fig.subplots_adjust(bottom=0.1)
    note(fig, "The field is refined until every bay's midpoint gap is within 1 mm; a probe reads the section anywhere on "
              "it.\nPanel (c): with or without spar caps and webs the integrals follow the R11.12 order; summed on "
              "the mid-surface instead, the capped section is linear in t (bug BG-116).")
    save(fig, __file__, "blade_field_probe")


def main():
    field = BladeField(blade())
    check_refinement(field)
    check_probe(field)
    rows = check_thin_wall()
    figure(field, rows)


if __name__ == "__main__":
    main()
