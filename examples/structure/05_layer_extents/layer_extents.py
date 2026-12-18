"""Layer extents and sub-partitions: properties that step on one mid-surface (decisions 0016, 0028, 0036).

Four 2 mm plies on the suction spar cap, uc0 innermost and longest, each ply outside
it 0.1 narrower in t and 0.7 m shorter, and a 10 mm band on the pressure trailing-edge skin.
Checks:

1. `check_layer_extents` accepts the plies and `drop_stations` are the interior span
   ends: 1.9, 2.6, 3.3 and 4.0 m;
2. a shell mesh made with the plies as `sub_partitions` has a station at every drop
   and a line at every ply edge, so no element straddles one; a plain mesh does;
3. the plies stack innermost-first, outer plies stopping first, and each ply's
   footprint on the mesh equals the integral of the patch's area element over its
   (t, z) window (R8.19);
4. `apply_layer_extents` keeps each covered skin element's outer face where it was:
   eccentricity (stack - gauge) / 2; the nodes do not move;
5. a `SubPartition` steps thickness inside its window and nowhere else, with the
   nodes unchanged (decision 0016); `point_layers` reads the stack at points of a cut.

    python examples/structure/05_layer_extents/layer_extents.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, add_faces_3d, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import PartitionPatch, point_layers  # noqa: E402
from implicit_geometry_kernel.mesh import (  # noqa: E402
    apply_layer_extents,
    assign_layer_extents,
    assign_sub_partitions,
    shell_mesh,
)
from implicit_geometry_kernel.structure import (  # noqa: E402
    LayerExtent,
    SubPartition,
    check_layer_extents,
    check_sub_partitions,
    drop_stations,
)

HOST = "spar_cap_suction_surface"
BAND_HOST = "skin_pressure_surface:trailing_edge"
H = 0.15  # mesh size, m
PLIES = [LayerExtent(f"uc{k}", HOST, (0.05 * k, 1.0 - 0.05 * k), 0.002, (0.0, 4.0 - 0.7 * k), position=k)
         for k in range(4)]
BAND = SubPartition("te_band", BAND_HOST, (0.2, 0.6), 0.010, z_range=(1.0, 3.0))


def blade() -> BladeGeometry:
    stations = [Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                Station(5.0, 0.6, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                         pitch_axis=0.3)


def element_areas(mesh) -> np.ndarray:
    X = np.asarray(mesh.nodes, float)
    out = []
    for element in mesh.elements:
        P = X[list(element)]
        if len(P) == 4:
            out.append(0.5 * np.linalg.norm(np.cross(P[2] - P[0], P[3] - P[1])))
        else:
            out.append(0.5 * sum(np.linalg.norm(np.cross(P[i] - P[0], P[i + 1] - P[0])) for i in range(1, len(P) - 1)))
    return np.asarray(out)


def window_area(patch, t_range, z_range, n: int = 12, bays: int = 8) -> float:
    """Gauss-Legendre integral of the patch's area element over a (t, z) window."""
    x, w = np.polynomial.legendre.leggauss(n)
    (t0, t1), (z0, z1) = t_range, z_range
    t = 0.5 * (t1 - t0) * (x + 1) + t0
    total = 0.0
    for za in np.linspace(z0, z1, bays + 1)[:-1]:
        dz = (z1 - z0) / bays
        z = za + 0.5 * dz * (x + 1)
        da = patch.tensors(np.repeat(t, n), np.tile(z, n)).area_element.reshape(n, n)
        total += float((w[:, None] * w[None, :] * da).sum()) * 0.25 * (t1 - t0) * dz
    return total


def check_extents(geo):
    print("1. the plies are valid and drop at the interior span ends")
    assert check_layer_extents(PLIES) == []
    drops = drop_stations(PLIES, 0.0, 5.0)
    print(f"   drop_stations {tuple(round(z, 3) for z in drops)}")
    assert np.allclose(drops, (1.9, 2.6, 3.3, 4.0))
    print("2. ply edges are mesh lines")
    mesh = shell_mesh(geo, h=H, method="partition", sub_partitions=PLIES)
    plain = shell_mesh(geo, h=H, method="partition")
    a, b = assign_layer_extents(mesh, geo, PLIES), assign_layer_extents(plain, geo, PLIES)
    gap = max(min(abs(np.asarray(mesh.stations) - z)) for z in drops)
    print(f"   with the plies: largest drop-to-station gap {gap:.1e} m, {int(a.straddles.sum())} of "
          f"{int(a.covered.sum())} covered elements straddle an edge; plain mesh: {int(b.straddles.sum())}")
    assert gap < 1e-9 and not a.straddles.any() and b.straddles.any()
    return mesh, a


def check_stack(geo, mesh, a):
    print("3. stacking order and each ply's footprint against the patch integral (R8.19)")
    covered = np.flatnonzero(a.covered)
    for i in covered:
        assert a.layers[i] == tuple(f"uc{k}" for k in range(len(a.layers[i])))
    counts = sorted({len(a.layers[i]) for i in covered})
    print(f"   every covered element holds uc0..uc(n-1), n in {counts}")
    assert counts == [1, 2, 3, 4]
    areas = element_areas(mesh)
    patch = PartitionPatch(geo, HOST, np.linspace(0.0, 5.0, 11))
    rows = []
    for ply in PLIES:
        on_mesh = float(sum(areas[i] for i in covered if ply.name in a.layers[i]))
        exact = window_area(patch, ply.t_range, ply.z_range)
        rows.append((ply.name, on_mesh, exact))
        print(f"   {ply.name}: mesh {on_mesh:.5f} m^2, patch integral {exact:.5f} m^2, "
              f"relative {on_mesh / exact - 1:+.1e}")
        assert abs(on_mesh / exact - 1) < 1e-3
    return rows


def check_apply(geo, mesh, a):
    print("4. applied plies keep each skin element's outer face (decision 0036)")
    out = apply_layer_extents(mesh, geo, PLIES)
    worst = 0.0
    for i in np.flatnonzero(a.covered):
        if mesh.surface[i] == "skin":
            total = sum(out.layer_thicknesses[i])
            worst = max(worst, abs(out.eccentricity[i] - 0.5 * (total - mesh.thickness[i])))
    print(f"   largest |e - (stack - gauge)/2| {worst:.1e} m; nodes moved: "
          f"{not np.array_equal(out.nodes, mesh.nodes)}")
    assert worst < 1e-15 and np.array_equal(out.nodes, mesh.nodes)
    return out


def check_band(geo, mesh) -> None:
    print("5. a sub-partition steps thickness, never geometry (decision 0016)")
    assert check_sub_partitions([BAND]) == []
    s = assign_sub_partitions(mesh, geo, [BAND])
    inside = s.band == BAND.name
    thick = np.asarray(s.thickness)
    rest = ~inside
    print(f"   {int(inside.sum())} elements in the band at {1e3 * thick[inside].min():.1f} to "
          f"{1e3 * thick[inside].max():.1f} mm; elsewhere unchanged: "
          f"{np.array_equal(thick[rest], np.asarray(mesh.thickness)[rest])}")
    assert inside.any() and np.allclose(thick[inside], BAND.thickness)
    assert np.array_equal(thick[rest], np.asarray(mesh.thickness)[rest])
    for z in (1.0, 3.0):
        p = point_layers(geo.section_at(z), geo, PLIES, HOST, np.array([0.02, 0.5]))
        print(f"   point_layers at z = {z:g} m: t = 0.02 {p.layers[0]}, t = 0.5 {p.layers[1]}")
    p = point_layers(geo.section_at(1.0), geo, PLIES, HOST, np.array([0.5]))
    assert p.layers[0] == ("uc0", "uc1", "uc2", "uc3")


def figure(geo, mesh, a, out, rows) -> None:
    fig = plt.figure(figsize=(14.0, 8.4))
    grid = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.22)
    ax0 = fig.add_subplot(grid[0, 0])
    ax1 = fig.add_subplot(grid[0, 1], projection="3d")
    ax2 = fig.add_subplot(grid[1, 0])
    ax3 = fig.add_subplot(grid[1, 1])

    for k, ply in enumerate(PLIES):
        (t0, t1), (z0, z1) = ply.t_range, ply.z_range
        ax0.fill([z0, z1, z1, z0], [t0, t0, t1, t1], color=SERIES[k], alpha=0.25, lw=0)
        ax0.plot([z0, z1, z1, z0, z0], [t0, t0, t1, t1, t0], color=SERIES[k], lw=1.2, label=ply.name)
    for z in drop_stations(PLIES, 0.0, 5.0):
        ax0.axvline(z, color=REFERENCE, ls="--", lw=0.6)
    ax0.set(xlabel="z [m]", ylabel="t across the cap", xlim=(0.0, 5.0), ylim=(0.0, 1.0),
            title="(a) ply windows on the suction cap; dashed: drop stations")
    ax0.legend(fontsize=8, loc="upper right")

    nodes = np.asarray(mesh.nodes, float)
    faces, value = [], []
    for i, (element, surface) in enumerate(zip(mesh.elements, mesh.surface)):
        if mesh.partition[i] != HOST:
            continue
        faces.append(nodes[list(element)][:, [2, 0, 1]])
        value.append(1e3 * sum(out.layer_thicknesses[i]) if a.covered[i] else 0.0)
    coll = add_faces_3d(ax1, faces, cmap="viridis", linewidths=0.2, edgecolors="#1f2937")
    coll.set_array(np.asarray(value))
    fig.colorbar(coll, ax=ax1, shrink=0.6, pad=0.08, label="ply stack [mm]")
    ax1.set_box_aspect((3.0, 1.0, 0.3), zoom=1.5)
    ax1.view_init(elev=55, azim=-70)
    ax1.set_zticks([])
    ax1.locator_params(axis="y", nbins=3)
    ax1.set(xlabel="z [m]", ylabel="x [m]", zlabel="", title="(b) the cap's mesh: lines at every ply edge")

    names = [r[0] for r in rows]
    x = np.arange(len(rows))
    ax2.bar(x - 0.2, [r[1] for r in rows], 0.4, color=NAVY, label="sum over mesh elements")
    ax2.bar(x + 0.2, [r[2] for r in rows], 0.4, color=SERIES[2], label="patch integral (R8.19)")
    for xi, r in zip(x, rows):
        ax2.annotate(f"{r[1] / r[2] - 1:+.1e}", (xi, r[1]), ha="center", va="bottom", fontsize=8)
    ax2.set_xticks(x, names)
    ax2.set(ylabel="footprint [m$^2$]", title="(c) each ply's footprint")
    ax2.legend(fontsize=8)

    for k, z in enumerate((1.0, 2.2, 3.0, 3.7)):
        p = point_layers(geo.section_at(z), geo, PLIES, HOST, np.array([0.5]))
        for (lo, hi), key in zip(p.intervals[0], p.layers[0]):
            colour = SERIES[int(key[2:])]
            ax3.fill_between([k - 0.35, k + 0.35], 1e3 * lo, 1e3 * hi, color=colour, alpha=0.7, lw=0)
            ax3.annotate(key, (k, 1e3 * 0.5 * (lo + hi)), ha="center", va="center", fontsize=7, color="white")
    ax3.axhline(0.0, color=RED, lw=0.8, label="skin mid-surface (n = 0)")
    ax3.set_xticks(range(4), ["z = 1.0", "z = 2.2", "z = 3.0", "z = 3.7"])
    ax3.set(ylabel="n through the wall [mm]", title="(d) point_layers at mid-cap: outer face kept, outer plies drop first")
    ax3.legend(fontsize=8, loc="lower right")
    fig.subplots_adjust(bottom=0.08)
    note(fig, "Plies and bands step thickness and eccentricity only: every node stays on the one mid-surface "
              "(decision 0004).")
    save(fig, __file__, "layer_extents")


def main():
    geo = blade()
    mesh, a = check_extents(geo)
    rows = check_stack(geo, mesh, a)
    out = check_apply(geo, mesh, a)
    check_band(geo, mesh)
    figure(geo, mesh, a, out, rows)


if __name__ == "__main__":
    main()
