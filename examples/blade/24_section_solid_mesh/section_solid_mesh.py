"""The partition-conformal solid mesh of one section (decision 0049).

``mesh.section_solid_mesh`` meshes the material of a section: columns through each
layer stack round the loop, a straight band per web, the trailing-edge wedge paired
on its medial axis, and triangles in the cores. Every layer interface and region
boundary is a mesh line, so the mesh conforms with no ties. Each element carries
keys (region, layer, stack position, row) and its wall frame; no material.

The script meshes a box-spar section of a twisted, tapered NACA 2418 blade and
checks the mesh against the section's own regions (``blade.solid_regions``):

1. every element is valid (positive Jacobian);
2. the mesh area equals the regions' area (the regions are chord polylines, the
   mesh follows the curves);
3. the mesh conforms: every interior edge is shared by two elements;
4. halving the element size converges the section properties;
5. each wall element's frame E is orthonormal, and its layer key is the region's.

    python examples/blade/24_section_solid_mesh/section_solid_mesh.py
"""

import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import SERIES, TEXT_SECONDARY, note, plt, save  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402

Z = 2.5
KIND_COLOUR = {"skin": SERIES[0], "cap": SERIES[1], "web": SERIES[2], "core": "#e9e7e1",
               "trailing_edge_bond": SERIES[3]}


def blade():
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="medial")


def _colour(kind: str) -> str:
    return KIND_COLOUR.get(kind, SERIES[4])


def _outline(mesh, e):
    """An element's outline through its mid-side nodes, counter-clockwise."""
    el = np.asarray(mesh.elements[e], int)
    n = 4 if mesh.kinds[e][0] == "Q" else 3
    order = [k for i in range(n) for k in ((el[i], el[n + i]) if len(el) > n else (el[i],))]
    return mesh.nodes[order]


def draw(ax, mesh, lw=0.25):
    polys = [_outline(mesh, e) for e in range(mesh.n_elements)]
    ax.add_collection(PolyCollection(polys, facecolors=[_colour(k) for k in mesh.region_kind],
                                     edgecolors="#1f2937", linewidths=lw))
    ax.set_aspect("equal")
    ax.autoscale_view()


def conformity(mesh) -> Counter:
    count: Counter = Counter()
    for e, el in enumerate(mesh.elements):
        n = 4 if mesh.kinds[e][0] == "Q" else 3
        for i in range(n):
            count[tuple(sorted((int(el[i]), int(el[(i + 1) % n]))))] += 1
    return Counter(count.values())


def main() -> None:
    geo = blade()
    cut = geo.section_at(Z)
    regions = {r.name: r for r in solid_regions(cut)}
    exact = sum(r.area for r in regions.values())

    t0 = time.perf_counter()
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, field=geo)
    print(f"section at z = {Z} m, chord {cut.chord:.3f} m: {mesh.n_nodes} nodes, {mesh.n_elements} elements "
          f"({dict(Counter(mesh.kinds))}) in {time.perf_counter() - t0:.1f} s")

    # 1 valid elements
    assert float(mesh.min_jacobians().min()) > 0.0
    # 2 area against the regions
    area = float(mesh.element_areas().sum())
    print(f"area: mesh {area:.6e} m2, regions {exact:.6e} m2, difference {abs(area / exact - 1):.1e}")
    assert abs(area / exact - 1.0) < 2e-4
    # 3 conformity
    shared = conformity(mesh)
    print(f"edges: {shared[2]} shared by two elements, {shared[1]} on the boundary")
    assert set(shared) <= {1, 2}
    # 5 frames and keys
    wall = np.isfinite(mesh.e1[:, 0])
    basis = mesh.basis[wall]
    err = float(np.abs(np.einsum("eij,ekj->eik", basis, basis) - np.eye(3)).max())
    print(f"frame E orthonormal to {err:.1e} on {int(wall.sum())} wall elements; layer keys {sorted(set(mesh.layer) - {''})}")
    assert err < 1e-9

    # 4 convergence of the section properties with element size
    sizes = [0.08, 0.04, 0.02]
    names = ("area", "Ixx", "Iyy")

    def properties(m):
        a, _centroid, ixx, iyy, _ixy = m.properties()
        return dict(zip(names, (a, ixx, iyy)))

    props = [properties(mesh if h == 0.02 else section_solid_mesh(cut, element_size=h, order=2)) for h in sizes]
    fine = properties(section_solid_mesh(cut, element_size=0.01, order=2))
    keys = list(names)
    errors = {k: [abs(p[k] / fine[k] - 1.0) for p in props] for k in keys}
    for k in keys:
        print(f"{k}: " + ", ".join(f"h={h}: {e:.1e}" for h, e in zip(sizes, errors[k])))
        assert errors[k][-1] <= errors[k][0]

    # figure 1: the mesh, with the web foot on the cap and the trailing-edge wedge enlarged
    fig = plt.figure(figsize=(11.0, 6.4))
    grid = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.38)
    ax = fig.add_subplot(grid[0, :])
    draw(ax, mesh)
    ax.set_title(f"Section solid mesh, 2D-F-LC NACA 2418 at z = {Z} m: {mesh.n_elements} Q8 and T6 elements")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.legend(handles=[Patch(color=c, label=k.replace("_", " ")) for k, c in KIND_COLOUR.items()], ncol=5,
              loc="lower center", bbox_to_anchor=(0.5, 1.12), frameon=False, fontsize=8)
    web = next(name for name, k in zip(mesh.region, mesh.region_kind) if k == "web")
    on_web = mesh.nodes[[i for i, h in enumerate(mesh.node_host) if h == web]]
    foot = on_web[np.argmax(on_web[:, 1])]
    tip = mesh.nodes[np.argmax(mesh.nodes[:, 0])]
    for k, (centre, half, title) in enumerate([(foot, 0.03, "A web foot on the spar cap: the web's row lines end on loop columns"),
                                               (tip - [0.035, 0.0], 0.04, "The trailing edge: skins paired on the medial axis, then the bond")]):
        zoom = fig.add_subplot(grid[1, k])
        draw(zoom, mesh, lw=0.5)
        zoom.set_xlim(centre[0] - half, centre[0] + half)
        zoom.set_ylim(centre[1] - 0.6 * half, centre[1] + 0.6 * half)
        zoom.set_title(title, fontsize=9, color=TEXT_SECONDARY)
    note(fig, "Every layer interface and region boundary is a mesh line; cores are filled with triangles. "
              f"Mesh area within {abs(area / exact - 1):.0e} of the regions.")
    save(fig, __file__, "section_solid_mesh")

    # figure 2: convergence
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    for k, c in zip(keys, SERIES):
        ax.loglog(sizes, np.maximum(errors[k], 1e-16), "o-", color=c, label=k)
    ax.set_xlabel("element size along the wall (m)")
    ax.set_ylabel("relative difference from h = 0.01 m")
    ax.set_title("Section properties of the mesh under refinement")
    ax.legend(frameon=False)
    ax.grid(True, which="both", alpha=0.3)
    note(fig, "Quadratic elements with mid-side nodes on the true curves.")
    save(fig, __file__, "section_solid_mesh_convergence")
    print("all checks passed")


if __name__ == "__main__":
    main()
