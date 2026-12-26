"""The layered solid on the blade field: design velocities, span rates and a VTU file (decision 0050).

A layered solid (example 25) keeps, for every wall node, the record that places it on
the blade field: its run, its position along the run and its depth in the stack. With
the field of the same blade it gives:

1. ``solid.node_velocities(field.derivative(p))``: how every node moves when a blade
   parameter changes, at fixed topology (rule 10). Here the parameter is the chord of
   the outboard station.
2. ``solid.span_rates(field)``: ``dX/dz`` and ``d2X/dz2`` of every node line.
3. ``mesh.write_solid_vtu(solid, path)``: the mesh with its regions, layers, wall
   frames and provenance in one file for ParaView or a solver's reader (rule 11).

Checks:

1. on its own blade's field the nodes on the stations do not move, and the spanwise
   mid-side nodes move from the chords' middles onto the twisted surface;
2. the velocity is in the section plane, and at each station its largest value is the
   trailing edge's, ``(1 - pitch axis) z / L`` to a few per cent;
3. Simpson's rule on ``dX/dz`` along a node line gives the step between two stations;
4. the file reads back node for node, with the regions and the provenance.

    python examples/blade/27_solid_mesh_on_the_field/solid_mesh_on_the_field.py
"""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import note, plt, save  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField  # noqa: E402
from implicit_geometry_kernel.mesh import layered_solid_mesh, read_vtu_arrays, column_shell_mesh, write_solid_vtu  # noqa: E402

LENGTH, PITCH_AXIS = 6.0, 0.3
ZS = [2.0, 2.25, 2.5]
PARAMETER = "chord[1]"


def box_spar():
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, twist=8.0, pitch_axis=PITCH_AXIS),
                Station(LENGTH, 0.8, foil, twist=0.0, pitch_axis=PITCH_AXIS)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=PITCH_AXIS, trailing_edge="pinch")


def station_faces(solid, station):
    """The corner nodes of each element face that lies on one station."""
    polys = []
    for el, kind in zip(solid.elements, solid.kinds):
        n = 4 if kind.startswith("Hex") else 3
        for face in (el[:n], el[n : 2 * n]):
            if np.all(solid.node_station[face] == station):
                polys.append(np.asarray(face, int))
    return polys


def main() -> None:
    geo = box_spar()
    shell = column_shell_mesh(geo, h=0.05, zs=ZS)
    solid = layered_solid_mesh(geo, shell, order=2)
    # the field has the mesh's stations and each bay's middle (the mid-side nodes' plane) as its own
    middles = [0.5 * (a + b) for a, b in zip(ZS, ZS[1:])]
    field = BladeField(geo, zs=sorted([0.0, *ZS, *middles, LENGTH]))
    print(f"{solid.n_nodes} nodes, {solid.n_elements} elements on {len(solid.z)} stations")

    # 1. on its own field the station nodes stay where they are
    placed = solid.node_positions(field)
    on_station = solid.node_station >= 0
    assert np.array_equal(placed[on_station], solid.nodes[on_station])
    bulge = float(np.linalg.norm(placed - solid.nodes, axis=1).max())
    print(f"  on its own field the station nodes stay; the spanwise mid-side nodes move up to {bulge:.1e} m "
          "from the chords' middles onto the twisted surface")
    assert 0.0 < bulge < 1e-4

    # 2. design velocity of the outboard chord
    velocity = solid.node_velocities(field.derivative(PARAMETER))
    speed = np.linalg.norm(velocity, axis=1)
    assert np.all(np.isfinite(velocity)) and np.all(velocity[:, 2] == 0.0)
    for k, z in enumerate(ZS):
        on = solid.node_station == k
        largest, expected = float(speed[on].max()), (1.0 - PITCH_AXIS) * z / LENGTH
        print(f"  z = {z} m: largest |dX/dp| {largest:.4f}, trailing edge of a scaled section {expected:.4f}")
        assert abs(largest / expected - 1.0) < 0.03

    # 3. span rates
    first, second = solid.span_rates(field)
    assert np.all(first[:, 2] == 1.0) and np.all(second[:, 2] == 0.0)
    where = {(float(z), int(i)): n for n, (z, i) in enumerate(zip(solid.nodes[:, 2], solid.node_section))}
    z0, z1 = ZS[0], ZS[1]
    lines = [(where[z0, i], where[0.5 * (z0 + z1), i], where[z1, i]) for i in range(solid.section.n_nodes)
             if (z0, i) in where and (0.5 * (z0 + z1), i) in where and (z1, i) in where]
    a, m, b = (np.array(x) for x in zip(*lines))
    simpson = (z1 - z0) / 6.0 * (first[a] + 4.0 * first[m] + first[b])
    miss = np.linalg.norm(simpson - (solid.nodes[b] - solid.nodes[a]), axis=1)
    print(f"  span rates: Simpson's rule on dX/dz misses the step between z = {z0} and {z1} m by "
          f"{np.median(miss):.1e} m (median of {len(lines)} node lines)")
    assert np.median(miss) < 1e-4 * (z1 - z0)

    # 4. the file
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "solid.vtu"
        names = write_solid_vtu(solid, path, cell_data={"volume": solid.volumes()})
        back = read_vtu_arrays(path)
        size = path.stat().st_size
    assert np.array_equal(back["Points"], solid.nodes)
    assert [names[i] for i in back["region"]] == list(solid.region)
    assert back["_meta"]["provenance"]["inputs_digest"] == solid.provenance()["inputs_digest"]
    print(f"  solid.vtu: {size / 1e6:.1f} MB, {len(names)} regions, data arrays "
          f"{sorted(k for k in back if k not in ('Points', 'connectivity', 'offsets', 'types', '_meta'))}")

    # figure: the velocity on the first station, and the two span rates along the loop
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.0, 4.4), gridspec_kw={"width_ratios": [1.5, 1.0]})
    polys = station_faces(solid, 0)
    colours = [float(speed[p].mean()) for p in polys]
    patch = PolyCollection([solid.nodes[p][:, :2] for p in polys], array=np.array(colours), cmap="viridis",
                           edgecolors="#1f2937", linewidths=0.15)
    ax.add_collection(patch)
    shown = np.flatnonzero((solid.node_station == 0) & (solid.node_shell >= 0))
    pick = shown[np.argsort(solid.nodes[shown, 0])][::3]
    ax.quiver(solid.nodes[pick, 0], solid.nodes[pick, 1], velocity[pick, 0], velocity[pick, 1], color="black",
              angles="xy", scale_units="xy", scale=2.5, width=0.0022)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.margins(0.08)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(f"Design velocity dX/dp at z = {ZS[0]} m, p = chord of the outboard station", fontsize=9)
    fig.colorbar(patch, ax=ax, label="|dX/dp| (m per m)", shrink=0.8)

    on = (solid.node_station == 0) & (solid.node_shell >= 0)
    order = np.argsort(solid.nodes[on, 0])
    x = solid.nodes[on, 0][order]
    bx.plot(x, np.linalg.norm(first[on, :2], axis=1)[order], ".", ms=3, label="|dX/dz| in the section plane")
    bx.plot(x, np.linalg.norm(second[on], axis=1)[order], ".", ms=3, label="|d2X/dz2| (1/m)")
    bx.set_xlabel("x (m)")
    bx.set_ylabel("span rate")
    bx.set_title(f"Span rates of the nodes under the shell's nodes, z = {ZS[0]} m", fontsize=9)
    bx.legend(frameon=False, fontsize=8)
    note(fig, "Velocities at fixed topology and fixed node records (decision 0050 rule 10); the section scales "
              "about the pitch axis, so the trailing edge moves most.")
    save(fig, __file__, "solid_mesh_on_the_field")
    print("all checks passed")


if __name__ == "__main__":
    main()
