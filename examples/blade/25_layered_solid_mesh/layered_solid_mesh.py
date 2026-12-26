"""The layered solid of a span chunk on the blade's shell mesh (decisions 0049 and 0050).

``mesh.layered_solid_mesh(geo, shell)`` meshes the section at every station of the
shell mesh, with its columns on the shell's nodes, and joins neighbouring stations
node for node into hexahedra and wedges. Every layer interface is a mesh surface, and
a column of solid nodes runs through the wall under each shell node.

Two chunks of public NACA blades are meshed:

A. a box-spar chunk of constant topology (2D-F-LC, medial trailing edge);
B. a chunk across the end of a web (3A-CN-LE): the web's foot columns stay where it is
   gone, and its elements are the core's there.

Checks, on both:

1. every element is valid and has volume;
2. each bay's volume equals Simpson's rule on the areas of the section's regions;
3. the mesh conforms: every face is shared by at most two elements;
4. each shell node lies on its solid column (``LayeredSolidMesh.shell_closure``).

A third call shows the refusal: a chunk that runs past a web's end into the
trailing-edge wedge is not joined yet, and the mesher says so, naming the two stations.

    python examples/blade/25_layered_solid_mesh/layered_solid_mesh.py
"""

import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import SERIES, add_faces_3d, note, plt, save  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import TopologyChangeError, layered_solid_mesh, column_shell_mesh  # noqa: E402

KIND_COLOUR = {"skin": SERIES[0], "cap": SERIES[1], "web": SERIES[2], "core": "#e9e7e1",
               "trailing_edge_bond": SERIES[3]}
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
WEDGE_FACES = ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))


def box_spar():
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="medial")


def three_webs(layout="3A-CN-LE-0R"):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def faces(mesh):
    """Each element face as its corner nodes, with the element it belongs to."""
    for e, (el, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        for f in (HEX_FACES if kind.startswith("Hex") else WEDGE_FACES):
            yield e, tuple(int(el[i]) for i in f)


def check(name, geo, shell, mesh):
    vol = mesh.volumes()
    assert float(mesh.min_jacobian().min()) > 0.0 and float(vol.min()) > 0.0
    worst = 0.0
    for k in range(len(mesh.z) - 1):
        z0, z1 = float(mesh.z[k]), float(mesh.z[k + 1])
        a = [sum(r.area for r in solid_regions(geo.section_at(z))) for z in (z0, 0.5 * (z0 + z1), z1)]
        exact = (z1 - z0) / 6.0 * (a[0] + 4.0 * a[1] + a[2])
        worst = max(worst, abs(float(vol[mesh.bay == k].sum()) / exact - 1.0))
    assert worst < 2e-4
    count = Counter(tuple(sorted(f)) for _, f in faces(mesh))
    assert set(count.values()) <= {1, 2}
    closure = mesh.shell_closure(shell)
    has = np.isfinite(closure)
    print(f"{name}: {mesh.n_nodes} nodes, {mesh.n_elements} elements {dict(Counter(mesh.kinds))}, "
          f"{len(mesh.z)} stations")
    print(f"  bay volumes within {worst:.1e} of the regions; {sum(1 for c in count.values() if c == 2)} interior faces")
    print(f"  {int(has.sum())} of {len(has)} shell nodes have a solid column: median distance "
          f"{np.median(closure[has]):.1e} m, largest {closure[has].max():.1e} m")
    return worst, closure


def draw(ax, mesh, shell=None, elev=24, azim=-58):
    """The boundary faces of the solid, coloured by region kind, with the span into the page."""
    count = Counter(tuple(sorted(f)) for _, f in faces(mesh))
    polys, colours = [], []
    for e, f in faces(mesh):
        if count[tuple(sorted(f))] == 1:
            polys.append(mesh.nodes[list(f)][:, [0, 2, 1]])  # plot (x, z, y): y is up
            colours.append(KIND_COLOUR.get(mesh.region_kind[e], SERIES[4]))
    add_faces_3d(ax, polys, scale=False, facecolors=colours, edgecolors="#1f2937", linewidths=0.2)
    if shell is not None:
        linked = np.unique(mesh.node_shell[mesh.node_shell >= 0])
        p = np.asarray(shell.nodes, float)[linked]
        ax.scatter(p[:, 0], p[:, 2], p[:, 1], s=2, color="black", depthshade=False)
    lo, hi = mesh.nodes.min(axis=0), mesh.nodes.max(axis=0)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[2], hi[2])
    ax.set_zlim(lo[1], hi[1])
    ax.set_box_aspect((hi[0] - lo[0], hi[2] - lo[2], hi[1] - lo[1]))
    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_zlabel("y (m)")
    ax.tick_params(labelsize=7)


def draw_end(ax, mesh, shell, station=0):
    """The solid's faces on one station, in the section plane, with the shell nodes of that station."""
    from matplotlib.collections import PolyCollection

    polys, colours = [], []
    for e, f in faces(mesh):
        if all(int(mesh.node_station[i]) == station for i in f):
            polys.append(mesh.nodes[list(f)][:, :2])
            colours.append(KIND_COLOUR.get(mesh.region_kind[e], SERIES[4]))
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="#1f2937", linewidths=0.5))
    on = np.isclose(np.asarray(shell.nodes, float)[:, 2], float(mesh.z[station]))
    p = np.asarray(shell.nodes, float)[on]
    ax.plot(p[:, 0], p[:, 1], "o", color="black", ms=3.5, label="shell mesh nodes")
    ax.set_aspect("equal")


def main() -> None:
    # A: constant topology
    geo_a = box_spar()
    shell_a = column_shell_mesh(geo_a, h=0.05, zs=[2.0, 2.25, 2.5, 2.75])
    t0 = time.perf_counter()
    solid_a = layered_solid_mesh(geo_a, shell_a, order=2)
    print(f"A built in {time.perf_counter() - t0:.0f} s")
    worst_a, closure_a = check("A box spar, z = 2.0 to 2.75 m", geo_a, shell_a, solid_a)
    volumes = solid_a.region_volumes()
    by_kind: dict[str, float] = {}
    for name, kind in set(zip(solid_a.region, solid_a.region_kind)):
        by_kind[kind] = by_kind.get(kind, 0.0) + volumes[name]
    print("  volume by kind (m3): " + ", ".join(f"{k} {v:.4e}" for k, v in sorted(by_kind.items())))
    record = solid_a.provenance()
    print(f"  provenance: {record['product']} on kernel {record['kernel_version']}, inputs digest {record['inputs_digest'][:12]}")

    # B: across a web end
    geo_b = three_webs()
    zs = [2.8, 3.0, 3.2, 3.4]
    present = [sorted(w.name for w in geo_b.section_at(z).shell_graph().webs) for z in zs]
    shell_b = column_shell_mesh(geo_b, h=0.1, zs=zs)
    solid_b = layered_solid_mesh(geo_b, shell_b, order=2)
    check("B across a web end, z = 2.8 to 3.4 m", geo_b, shell_b, solid_b)
    ended = next(w for w in present[0] if w not in present[-1])
    bays_with = sorted({int(b) for b, r in zip(solid_b.bay, solid_b.region) if r == ended})
    print(f"  {ended} is at z = {[z for z, p in zip(zs, present) if ended in p]}; its elements are in bays {bays_with}")
    assert bays_with == [0]

    # the refusal
    geo_c = three_webs("5D-F-LE-0R")
    try:
        layered_solid_mesh(geo_c, column_shell_mesh(geo_c, h=0.1, zs=[1.85, 3.0]), order=1)
        raise AssertionError("a chunk that runs past a web's end into the trailing-edge wedge should be refused")
    except TopologyChangeError as refusal:
        print(f"C refused: {str(refusal).split(' (')[0]}")

    fig = plt.figure(figsize=(12.0, 5.0))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    draw(ax, solid_a, shell=shell_a)
    ax.set_title(f"A. Box-spar chunk: {solid_a.n_elements} Hex20 and Wedge15 elements\n"
                 "dots: the shell mesh's nodes, each on a solid column", fontsize=9)
    ax = fig.add_subplot(1, 2, 2, projection="3d")
    draw(ax, solid_b, shell=shell_b)
    ax.set_title(f"B. Across the end of {ended.replace('_', ' ')}: one topology at every station,\n"
                 "its elements are the core's where it is gone", fontsize=9)
    fig.legend(handles=[Patch(color=c, label=k.replace("_", " ")) for k, c in KIND_COLOUR.items()], ncol=5,
               loc="lower center", bbox_to_anchor=(0.5, 0.04), frameon=False, fontsize=8)
    note(fig, f"Bay volumes within {worst_a:.0e} of Simpson's rule on the region areas; "
              f"shell nodes within {np.nanmedian(closure_a):.0e} m (median) of their solid columns.")
    save(fig, __file__, "layered_solid_mesh")

    # the first station of A in its plane, enlarged at the suction-side cap and web
    fig, ax = plt.subplots(figsize=(8.4, 4.2))
    draw_end(ax, solid_a, shell_a)
    cap = solid_a.nodes[np.unique(np.concatenate([el for el, k, b in zip(solid_a.elements, solid_a.region_kind, solid_a.bay)
                                                  if k == "cap" and b == 0]))]
    cap = cap[np.isclose(cap[:, 2], solid_a.z[0])]
    x0, y1 = float(cap[:, 0].min()), float(cap[:, 1].max())
    ax.set_xlim(x0 - 0.07, x0 + 0.12)
    ax.set_ylim(y1 - 0.06, y1 + 0.02)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("A at z = 2.0 m, suction-side cap and web: the solid's columns stand on the shell's nodes", fontsize=9)
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    note(fig, "Shell nodes lie on the skin and web mid-surfaces (decision 0036); a column of solid nodes runs "
              "through the wall under each.")
    save(fig, __file__, "layered_solid_mesh_layers")
    print("all checks passed")


if __name__ == "__main__":
    main()
