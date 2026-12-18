"""Manufactured solutions and an independent integrator for the blade field (V7).

V1 checks results against closed forms on the cases R derives; V7 adds blades whose
field is known exactly and the same quantity computed by code that shares nothing
with the kernel. Checks:

1. a self-similar blade (one aerofoil, a straight axis, no twist, every gauge
   proportional to the chord, the chord linear in z) is the root section scaled by
   k(z) = c(z)/c(0): every run point is k X(t, 0) and its span rate is k'/k X, to
   round-off, not to the field's 1 mm fidelity;
2. its thin-wall area scales as k^2, the centroid as k and second moments as k^4;
3. moving the tip station by d along x moves every point by d z/L, rigidly:
   dX/d offset_x[1] = (z/L, 0, 0), and area and moments do not change;
4. each solid region of three layouts, twisted and untwisted, integrated again
   here from its rings by Green's theorem in plain NumPy (exterior minus holes)
   agrees with the jet's regions (`SectionJet.regions`) to round-off.

    python examples/blade/35_manufactured_and_independent/manufactured_and_independent.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, REFERENCE, SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, probe  # noqa: E402

C0, C1, L = 2.0, 1.0, 4.0
ZS = np.linspace(0.25, 3.75, 15)
#: Regions below 1 mm^2 are compared by area only, against the section's.
SLIVER = 1e-6
LAYOUTS = ("2D-F-LC-0R", "3D-F-LE-10R", "5D-F-LE-0R")


def chord(z):
    return C0 + (C1 - C0) * z / L


def k(z):
    return chord(z) / C0


def self_similar_field():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, C0, foil, pitch_axis=0.3), Station(L, C1, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", lambda z: 0.004 * chord(z),
                        spar_cap_thickness=lambda z: 0.006 * chord(z),
                        shear_web_thickness=lambda z: 0.003 * chord(z),
                        pitch_axis=0.3, trailing_edge="pinch")
    return BladeField(geo)


def check_points_and_rates(field):
    print("1. self-similar blade: X(t, z) = k(z) X(t, 0) and dX/dz = k'/k X")
    t = np.linspace(0.02, 0.98, 25)
    err_x, err_rate = [], []
    for z in ZS:
        e = 0.0
        for name in field.run_names(1.0):
            root = field.point(name, t, 0.0)
            want = np.column_stack([root[:, :2] * k(z), np.full(len(t), z)])
            e = max(e, np.abs(field.point(name, t, z) - want).max())
        err_x.append(e)
        jet = probe(field, z)
        rates = jet.rates()
        k_rate = (C1 - C0) / L / chord(jet.z)
        err_rate.append(max(np.abs(rates.runs[n].total - r.points[:, :2] * k_rate).max()
                            for n, r in jet.runs.items()))
    err_x, err_rate = np.array(err_x), np.array(err_rate)
    print(f"   {len(ZS)} sections: |X - k X0| up to {err_x.max():.1e} m; |dX/dz - k'/k X| up to {err_rate.max():.1e}")
    assert err_x.max() < 1e-14 and err_rate.max() < 1e-14
    return err_x, err_rate


def check_integrals(field):
    print("2. area ~ k^2, centroid ~ k, second moments ~ k^4")
    root = probe(field, 0.0).integrals()
    rel = {"area": [], "centroid": [], "Ixx": [], "Iyy": []}
    for z in ZS:
        jet = probe(field, z)
        got, kk = jet.integrals(), k(jet.z)
        rel["area"].append(abs(got.area / (root.area * kk ** 2) - 1.0))
        rel["centroid"].append(abs(got.centroid[0] / (root.centroid[0] * kk) - 1.0))
        rel["Ixx"].append(abs(got.ixx / (root.ixx * kk ** 4) - 1.0))
        rel["Iyy"].append(abs(got.iyy / (root.iyy * kk ** 4) - 1.0))
    rel = {key: np.array(v) for key, v in rel.items()}
    print("   relative error up to " + ", ".join(f"{key} {v.max():.1e}" for key, v in rel.items()))
    assert max(v.max() for v in rel.values()) < 1e-13
    return rel


def check_rigid_shear(field):
    print("3. dX/d offset_x[1] = (z/L, 0, 0); area and moments unchanged")
    d = field.derivative("offset_x[1]")
    err_pt, err_jet = [], []
    for z in ZS:
        want = np.array([z / L, 0.0, 0.0])
        err_pt.append(max(np.abs(d.point(name, [0.1, 0.4, 0.7, 0.9], z) - want).max()
                          for name in field.run_names(z)))
        jet = d.jet(z)
        e = np.abs(np.asarray(jet["points"]) - want[:2]).max()
        e = max(e, abs(jet["centroid"][0] - z / L), *(abs(jet[key]) for key in ("area", "ixx", "iyy", "ixy")))
        err_jet.append(e)
    err_pt, err_jet = np.array(err_pt), np.array(err_jet)
    # Both are differences of rebuilt blades (decision 0045), exact for this linear
    # family, so what is left is round-off over the step: about 1e-12 for the field's
    # points (V7 quotes 1e-13 at one z; over 15 sections it reaches 1.3e-12) and
    # about 1e-16 / 1e-4 per metre for the jet's central difference.
    print(f"   field derivative off by up to {err_pt.max():.1e}; jet derivative (central difference) by {err_jet.max():.1e}")
    assert err_pt.max() < 1e-11 and err_jet.max() < 1e-9
    return err_pt, err_jet


def ring_moments(xy):
    """Signed area, first and second moments of one closed ring by Green's theorem."""
    p = np.asarray(xy, float)[:, :2]
    if not np.allclose(p[0], p[-1]):
        p = np.vstack([p, p[:1]])
    x0, y0, x1, y1 = p[:-1, 0], p[:-1, 1], p[1:, 0], p[1:, 1]
    c = x0 * y1 - x1 * y0
    a = c.sum() / 2.0
    sx = ((x0 + x1) * c).sum() / 6.0
    sy = ((y0 + y1) * c).sum() / 6.0
    ixx = ((y0 * y0 + y0 * y1 + y1 * y1) * c).sum() / 12.0
    iyy = ((x0 * x0 + x0 * x1 + x1 * x1) * c).sum() / 12.0
    ixy = ((x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0) * c).sum() / 24.0
    return np.array([a, sx, sy, ixx, iyy, ixy])


def polygon_moments(polygon):
    """Area, centroid and second moments about the centroid of a polygon with holes."""
    total = np.zeros(6)
    for part in getattr(polygon, "geoms", None) or (polygon,):
        m = ring_moments(part.exterior.coords)
        total += np.sign(m[0]) * m
        for hole in part.interiors:
            h = ring_moments(hole.coords)
            total -= np.sign(h[0]) * h
    a, sx, sy, ixx, iyy, ixy = total
    cx, cy = sx / a, sy / a
    return a, (cx, cy), ixx - a * cy * cy, iyy - a * cx * cx, ixy - a * cx * cy


def check_independent():
    print("4. regions integrated again from their rings in plain NumPy")
    rows = []
    for layout in LAYOUTS:
        for twist in (0.0, 12.0):
            stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=twist, pitch_axis=0.3),
                        Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
            geo = BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                                pitch_axis=0.3, trailing_edge="pinch")
            field = BladeField(geo)
            z = field.report.stations[len(field.report.stations) // 3]
            rings = {r.name: r.polygon for r in geo.section_at(z).solid_regions()}
            regions = probe(field, z).regions()
            scale = sum(r.ixx + r.iyy for r in regions)
            worst = np.zeros(3)
            slivers = 0
            scale_area = sum(r.area for r in regions)
            for region in regions:
                area, centroid, ixx, iyy, ixy = polygon_moments(rings[region.name])
                if area < SLIVER:
                    # a sliver (a cap edge just past a web foot): its round-off is
                    # relative to the section, so only its area is compared, absolutely
                    slivers += 1
                    worst[0] = max(worst[0], abs(region.area - area) / scale_area)
                    continue
                worst[0] = max(worst[0], abs(region.area - area) / max(area, 1e-6))
                worst[1] = max(worst[1], np.abs(np.asarray(region.centroid) - centroid).max())
                worst[2] = max(worst[2], max(abs(region.ixx - ixx), abs(region.iyy - iyy),
                                             abs(region.ixy - ixy)) / scale)
            rows.append((layout, twist, len(regions), worst))
            print(f"   {layout:12s} twist {twist:4.1f}: {len(regions):2d} regions ({slivers} slivers); area {worst[0]:.1e} (rel), "
                  f"centroid {worst[1]:.1e} m, moments {worst[2]:.1e} of the section's")
            assert worst[0] < 1e-11 and worst[1] < 1e-12 and worst[2] < 1e-11
    return rows, geo, z


def figure(field, pts, ints, shear, rows, geo, z) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.4))
    fig.subplots_adjust(hspace=0.55, wspace=0.24, bottom=0.1, left=0.07, right=0.97)
    ax = axes[0, 0]
    t = np.linspace(0.0, 1.0, 200)
    for zz, colour in zip((0.0, 2.0, 4.0), SERIES):
        for name in field.run_names(1.0):
            p = field.point(name, t, zz)
            ax.plot(p[:, 0] / k(zz), p[:, 1] / k(zz), color=colour, lw=2.4 - 0.7 * zz / 2.0,
                    label=f"z = {zz:.0f} m, scaled by 1/k" if name == field.run_names(1.0)[0] else None)
    ax.set(aspect="equal", xlabel="x / k [m]", ylabel="y / k [m]",
           title="(a) every section is the root section scaled by k(z)")
    ax.legend(fontsize=8, loc="lower right")

    ax = axes[0, 1]
    floor = 1e-18
    ax.semilogy(ZS, np.maximum(pts[0], floor), "o-", color=SERIES[0], label="points: |X - k X0|")
    ax.semilogy(ZS, np.maximum(pts[1], floor), "s-", color=SERIES[1], label="span rates: |dX/dz - k'/k X|")
    for (key, v), m, c in zip(ints.items(), "^v<>", SERIES[2:]):
        ax.semilogy(ZS, np.maximum(v, floor), m + "--", color=c, lw=0.8, label=f"{key} (relative)")
    ax.semilogy(ZS, np.maximum(shear[0], floor), "D-", color=NAVY, label="dX/d offset_x[1] - z/L")
    ax.semilogy(ZS, np.maximum(shear[1], floor), "x:", color=NAVY, label="its jet (central difference)")
    ax.axhline(1e-3, color=REFERENCE, ls="--", lw=0.8)
    ax.text(0.3, 1.4e-3, "field fidelity, 1 mm", fontsize=8)
    ax.set(xlabel="z [m]", ylabel="error", ylim=(1e-19, 1e-1),
           title="(b) manufactured blade: errors are round-off, not fidelity")
    ax.legend(fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))

    ax = axes[1, 0]
    labels = [f"{lay}\n{tw:.0f}°" for lay, tw, _, _ in rows]
    x = np.arange(len(rows))
    for i, (name, colour) in enumerate(zip(("area (rel)", "centroid [m]", "moments (of section)"), SERIES)):
        ax.bar(x + (i - 1) * 0.26, [max(r[3][i], 1e-18) for r in rows], 0.26, color=colour, label=name)
    ax.set_yscale("log")
    ax.set_xticks(x, labels, fontsize=7)
    ax.set(ylabel="largest difference over the regions", ylim=(1e-18, 1e-9),
           title="(c) jet regions against a NumPy Green integrator")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    for i, region in enumerate(geo.section_at(z).solid_regions()):
        for part in getattr(region.polygon, "geoms", None) or (region.polygon,):
            xy = np.asarray(part.exterior.coords)
            ax.fill(xy[:, 0], xy[:, 1], facecolor=SERIES[i % len(SERIES)], alpha=0.75, edgecolor="black", lw=0.3)
            for hole in part.interiors:
                h = np.asarray(hole.coords)
                ax.fill(h[:, 0], h[:, 1], facecolor="white", edgecolor="black", lw=0.3)
    ax.set(aspect="equal", xlabel="x [m]", ylabel="y [m]",
           title=f"(d) the regions integrated: {LAYOUTS[-1]}, z = {z:.2f} m")
    note(fig, "Self-similar blade: NACA 0018, chord 2 m to 1 m over 4 m, gauges proportional to chord. "
              "Panel (c): NACA 0024 to 2412, 1.2 m to 0.7 m.")
    save(fig, __file__, "manufactured_and_independent")


def main():
    field = self_similar_field()
    pts = check_points_and_rates(field)
    ints = check_integrals(field)
    shear = check_rigid_shear(field)
    rows, geo, z = check_independent()
    figure(field, pts, ints, shear, rows, geo, z)


if __name__ == "__main__":
    main()
