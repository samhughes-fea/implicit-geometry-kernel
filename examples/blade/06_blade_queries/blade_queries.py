"""Ply-drop thickness, a point query, OML STL and validate().

    python examples/blade/06_blade_queries/blade_queries.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, PlyDrop, Station  # noqa: E402


def main():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    drop = PlyDrop("spar_buildup", s0=0.2, s1=0.5, z0=2.0, z1=8.0, thickness=0.01, taper=0.2)
    blade = BladeGeometry(stations, "2D-F-LC-0R", 0.003, spar_cap_thickness=0.008,
                          shear_web_thickness=0.002, web_positions=(0.18, 0.48), ply_drops=(drop,), pitch_axis=0.3)
    print("T(z=5, s=0.35) =", float(blade.thickness_at(5.0, 0.35)))
    print("key points:", sorted(blade.key_points(5.0)))
    p = blade.section_at(5.0).walls[0].points[4]
    hit = blade.query(p.reshape(1, 3))
    print("query member", hit["member"][0], "distance", float(hit["distance"][0]))
    out = Path(__file__).resolve().parent / "figures" / "oml.stl"
    out.parent.mkdir(exist_ok=True)
    blade.write_oml(out, n_span=12, n_chord=24)
    print("wrote", out.relative_to(Path(__file__).resolve().parents[2]), "issues", blade.validate())
    figure(blade, drop)


def figure(blade: BladeGeometry, drop: PlyDrop) -> None:
    """T(z, s) over the skin, and its cut at the query station z = 5 m."""
    s = np.linspace(0.0, 1.0, 201)
    z = np.linspace(0.0, 10.0, 101)
    t = np.array([[float(blade.thickness_at(zi, si)) for si in s] for zi in z]) * 1e3
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11.0, 4.2), gridspec_kw={"width_ratios": [1.3, 1.0]})
    im = ax0.pcolormesh(s, z, t, shading="auto", cmap="viridis")
    fig.colorbar(im, ax=ax0, label="T [mm]")
    ax0.add_patch(plt.Rectangle((drop.s0, drop.z0), drop.s1 - drop.s0, drop.z1 - drop.z0,
                                fill=False, ec=RED, lw=1.2, ls="--", label="ply drop window"))
    ax0.axhline(5.0, color="white", lw=0.8, ls=":")
    ax0.set(xlabel="s (chord fraction from the leading edge)", ylabel="z [m]", title="thickness_at(z, s)")
    ax0.legend(loc="upper right", fontsize=8)
    ax1.plot(s, t[50], color=NAVY, lw=1.6)
    ax1.axvspan(drop.s0, drop.s1, color=RED, alpha=0.12, label="drop window")
    ax1.set(xlabel="s", ylabel="T [mm]", title="z = 5 m")
    ax1.legend(fontsize=8)
    fig.subplots_adjust(bottom=0.2, wspace=0.3)
    note(fig, "PlyDrop adds geometry-only thickness in its window and ramps it linearly over `taper` outside it, in s and in z.")
    save(fig, __file__, "thickness_field")


if __name__ == "__main__":
    main()
