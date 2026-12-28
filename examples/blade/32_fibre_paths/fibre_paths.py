"""Fibre paths, surface tensors and the ply-angle reference field (R8.19, R8.24, R8.25, R8.30, decision 0046).

Two blades of circular section, pitch axis at mid-chord: a cylinder (chord 1 m
throughout) and a cone (1 m to 0.5 m over 4 m). On the leading-edge skin patch:

1. on the cylinder a geodesic is a helix, z - z0 = s cos(alpha), with zero geodesic
   curvature, and the fixed-angle path is the same curve (R8.24, R8.25);
2. on the cone the geodesic keeps Clairaut's r sin(alpha) and its angle drifts; the
   fixed-angle path holds its angle and needs steering, kappa_g > 0 (R8.25);
3. along the fixed-angle path the normal curvature and geodesic torsion of R8.30
   equal Euler's k1 cos^2 phi + k2 sin^2 phi and (k2 - k1) sin phi cos phi from the
   patch's principal curvatures;
4. the surface tensors: both surfaces are developable (K = 0), the cylinder's k = 1/r,
   and the Gauss-Bonnet residual of each patch is round-off (R8.19);
5. `field.fibre_direction(run, t, z, angle)` is cos(angle) e1 + sin(angle) e2 of
   `field.reference_frame`, a unit vector in the tangent plane (decision 0046).

    python examples/blade/32_fibre_paths/fibre_paths.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import (  # noqa: E402
    BladeField,
    PartitionPatch,
    fixed_angle_path,
    geodesic_path,
)

LE = "skin_suction_surface:leading_edge"
TE = "skin_suction_surface:trailing_edge"
ALPHA = -30.0  # ply angle, deg
START = (0.05, 0.2)  # (t, z) of every path


def blade(tip_chord: float) -> BladeGeometry:
    foil = Airfoil.ellipse(1.0)
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.5), Station(4.0, tip_chord, foil, pitch_axis=0.5)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.5)


def radius(points: np.ndarray) -> np.ndarray:
    """Distance from the blade axis (the circle's centre is on the pitch axis, x = y = 0)."""
    return np.hypot(points[:, 0], points[:, 1])


def check_cylinder(patch):
    print("1. cylinder: the geodesic is a helix and the fixed-angle path is the same curve (R8.24, R8.25)")
    g = geodesic_path(patch, *START, ALPHA)
    f = fixed_angle_path(patch, *START, ALPHA)
    helix = np.abs(g.z - g.z[0] - g.s * np.cos(np.radians(ALPHA))).max()
    n = min(len(f.s), len(g.s))
    same = np.abs(f.points[:n] - g.points[:n]).max()
    kg = np.abs(g.geodesic_curvature[2:-2]).max()
    print(f"   {len(g.s)} samples over {g.s[-1]:.3f} m: |z - z0 - s cos a| {helix:.1e} m, "
          f"|kappa_g| {kg:.1e} 1/m, fixed-angle path within {same:.1e} m")
    assert helix < 2e-5 and kg < 1e-4 and same < 5e-5
    return g, f


def check_cone(patch):
    print("2. cone: Clairaut on the geodesic, steering on the fixed-angle path (R8.25)")
    g = geodesic_path(patch, *START, ALPHA)
    f = fixed_angle_path(patch, *START, ALPHA)
    c = radius(g.points) * np.sin(g.angle)
    drift = np.degrees(g.angle[-1] - g.angle[0])
    hold = np.abs(np.degrees(f.angle) - ALPHA).max()
    steer = np.abs(f.geodesic_curvature[2:-2]).max()
    print(f"   geodesic: r sin(a) from {c.min():.6f} to {c.max():.6f} m (relative spread "
          f"{(c.max() - c.min()) / abs(c.mean()):.1e}); angle drifts {drift:+.2f} deg")
    print(f"   fixed angle: held to {hold:.1e} deg; largest steering kappa_g {steer:.3f} 1/m "
          f"(radius {1 / steer:.1f} m)")
    assert (c.max() - c.min()) / abs(c.mean()) < 1e-3 and abs(drift) > 0.2
    assert hold < 1e-2 and steer > 1e-2
    return g, f


def check_darboux(patch, f):
    print("3. normal curvature and geodesic torsion against Euler (R8.30)")
    kn, tg = [], []
    for t, z, T in zip(f.t, f.z, f.tangent):
        p = patch.at(float(t), float(z))
        cos, sin = float(np.dot(T, p.d1)), float(np.dot(T, p.d2))
        kn.append(p.k1 * cos ** 2 + p.k2 * sin ** 2)
        tg.append((p.k2 - p.k1) * sin * cos)
    kn, tg = np.array(kn), np.array(tg)
    e_n = np.abs(np.abs(f.normal_curvature) - np.abs(kn)).max()
    e_t = np.abs(np.abs(f.geodesic_torsion) - np.abs(tg)).max()
    print(f"   largest |kappa_n - Euler| {e_n:.1e} 1/m, |tau_g - Euler| {e_t:.1e} 1/m "
          f"(signs follow the patch normal)")
    assert e_n < 1e-6 and e_t < 1e-6
    return kn, tg


def check_tensors(cyl, cone, cone_te) -> None:
    print("4. surface tensors and Gauss-Bonnet (R8.19)")
    t, z = np.tile(np.linspace(0.1, 0.8, 8), 7), np.repeat(np.linspace(0.5, 3.5, 7), 8)
    # The cone's leading-edge panel ends where the cap does, and the cap end crosses the
    # cone's generators along the span (by about 0.9 deg), so between stations that patch
    # is off the cone by a little: |K| about 1e-5. Developability is checked on the
    # trailing-edge panel, whose edges (a web foot and the trailing edge) are generators.
    a, b, le = cyl.tensors(t, z), cone_te.tensors(t, z), cone.tensors(t, z)
    k_cyl = np.maximum(np.abs(a.k1), np.abs(a.k2))
    end = cyl.tensors(np.array([0.98]), np.array([2.0]))
    print(f"   near the cap edge (t = 0.98) the cylinder's |k| is {max(abs(end.k1[0]), abs(end.k2[0])):.3f} "
          f"against 1/r = {1 / 0.498:.3f} 1/m (R8 Limit 6: a vertex near the end moves it)")
    print(f"   |K| cylinder {np.abs(a.gaussian).max():.1e}, cone {np.abs(b.gaussian).max():.1e} 1/m^2 "
          f"(trailing-edge panel; {np.abs(le.gaussian).max():.1e} on the leading-edge panel, whose cap end "
          f"crosses the generators); "
          f"cylinder |k| - 1/r {np.abs(k_cyl - 1 / 0.498).max():.1e} 1/m")
    print(f"   Gauss-Bonnet residual: cylinder {cyl.gauss_bonnet():.1e}, cone {cone.gauss_bonnet():.1e} rad")
    assert np.abs(a.gaussian).max() < 1e-6 and np.abs(b.gaussian).max() < 1e-5
    assert np.abs(k_cyl - 1 / 0.498).max() < 2e-3
    assert abs(cyl.gauss_bonnet()) < 1e-8 and abs(cone.gauss_bonnet()) < 1e-8


def check_reference_field(geo) -> None:
    print("5. the ply-angle reference field (decision 0046)")
    field = BladeField(geo)
    t = np.linspace(0.1, 0.9, 9)
    R = field.reference_frame(LE, t, 2.0)
    worst = 0.0
    for deg in (0.0, 45.0, -45.0, 90.0):
        a = np.radians(deg)
        d = field.fibre_direction(LE, t, 2.0, a)
        expect = np.cos(a) * R[:, 0] + np.sin(a) * R[:, 1]
        worst = max(worst, np.abs(d - expect).max(), np.abs(np.einsum("ij,ij->i", d, R[:, 2])).max(),
                    np.abs(np.linalg.norm(d, axis=1) - 1).max())
    print(f"   0, +-45, 90 deg: largest departure from cos e1 + sin e2, unit length, normal part {worst:.1e}")
    assert worst < 1e-12


def figure(cyl, cone, paths_cyl, paths_cone, kn, tg) -> None:
    fig = plt.figure(figsize=(14.0, 8.4))
    grid = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.25)
    ax0 = fig.add_subplot(grid[0, 0], projection="3d")
    ax1 = fig.add_subplot(grid[0, 1])
    ax2 = fig.add_subplot(grid[1, 0])
    ax3 = fig.add_subplot(grid[1, 1])

    ts = np.linspace(0.0, 1.0, 21)
    for patch, offset in ((cyl, 0.0), (cone, 1.4)):
        for z in np.linspace(0.0, 1.0, 6):
            P = patch.points(ts, z)
            ax0.plot(P[:, 2], P[:, 0] + offset, P[:, 1], color=REFERENCE, lw=0.4, alpha=0.5)
    for (g, f), offset in ((paths_cyl, 0.0), (paths_cone, 1.4)):
        ax0.plot(g.points[:, 2], g.points[:, 0] + offset, g.points[:, 1], color=NAVY, lw=1.6)
        ax0.plot(f.points[:, 2], f.points[:, 0] + offset, f.points[:, 1], color=RED, lw=1.0, ls="--")
    ax0.plot([], [], color=NAVY, label="geodesic")
    ax0.plot([], [], color=RED, ls="--", label="fixed angle")
    ax0.set(xlabel="z [m]", ylabel="x [m] (cone shifted by 1.4)", zlabel="y [m]",
            title=f"(a) {ALPHA:g} deg paths on the cylinder (front) and cone (back)")
    ax0.view_init(elev=24, azim=-60)
    ax0.legend(fontsize=8, loc="upper left")

    g, f = paths_cone
    ax1.plot(g.s, np.degrees(g.angle), color=NAVY, label="geodesic: angle drifts")
    ax1.plot(f.s, np.degrees(f.angle), color=RED, ls="--", label="fixed angle: held")
    ax1b = ax1.twinx()
    c = radius(g.points) * np.sin(g.angle)
    ax1b.plot(g.s, 1e6 * (c / c[0] - 1), color=SERIES[2], lw=1.0, label="Clairaut r sin(a), ppm")
    ax1b.set_ylabel("r sin(a) / start - 1 [ppm]", color=SERIES[2])
    ax1.set(xlabel="arc length s [m]", ylabel="angle to the axis [deg]", title="(b) on the cone")
    ax1.legend(fontsize=8, loc="upper left")
    ax1b.legend(fontsize=8, loc="lower right")

    ax2.plot(f.s, f.geodesic_curvature, color=RED, label="$\\kappa_g$ fixed angle (steering)")
    ax2.plot(g.s, g.geodesic_curvature, color=NAVY, label="$\\kappa_g$ geodesic")
    ax2.set(xlabel="arc length s [m]", ylabel="geodesic curvature [1/m]", title="(c) steering on the cone")
    ax2.legend(fontsize=8)

    ax3.plot(f.s, np.abs(f.normal_curvature), color=SERIES[0], label="$|\\kappa_n|$ (R8.30)")
    ax3.plot(f.s, np.abs(kn), color=REFERENCE, ls=":", lw=1.6, label="Euler")
    ax3.plot(f.s, np.abs(f.geodesic_torsion), color=SERIES[1], label="$|\\tau_g|$ (R8.30)")
    ax3.plot(f.s, np.abs(tg), color=REFERENCE, ls="--", lw=0.9, label="$(k_2 - k_1)\\sin\\phi\\cos\\phi$")
    ax3.set(xlabel="arc length s [m]", ylabel="[1/m]", title="(d) the Darboux frame along the fixed-angle path")
    ax3.legend(fontsize=8)
    fig.subplots_adjust(bottom=0.08)
    note(fig, "Leading-edge skin patch of circular blades, pitch axis at mid-chord; paths start at t = 0.05, "
              "z = 0.2 m and stop at the patch edge.")
    save(fig, __file__, "fibre_paths")


def main():
    cyl_geo, cone_geo = blade(1.0), blade(0.5)
    stations = np.linspace(0.0, 4.0, 9)
    cyl, cone = PartitionPatch(cyl_geo, LE, stations), PartitionPatch(cone_geo, LE, stations)
    paths_cyl = check_cylinder(cyl)
    paths_cone = check_cone(cone)
    kn, tg = check_darboux(cone, paths_cone[1])
    check_tensors(cyl, cone, PartitionPatch(cone_geo, TE, stations))
    check_reference_field(cone_geo)
    figure(cyl, cone, paths_cyl, paths_cone, kn, tg)


if __name__ == "__main__":
    main()
