"""The kernel's solid meshes against Gmsh meshes of the same regions (plan L10, SR12).

``mesh.gmsh.section_solid_mesh`` and ``mesh.gmsh.span_solid_mesh`` mesh the exact solid
regions (decision 0032) with OpenCascade and Gmsh, code that shares nothing with the
kernel's own solid meshers. The section is compared by area, second moments and the
torsion constant of the material: a potential solved over the mesh, which a crack or an
overlap between two regions changes where an area does not. The layered solid is compared
by the volume of every region.

Needs the ``mesh`` extra (Gmsh); skipped without it. CI runs it in the ``fuzz``
workflow's ``validation`` job.
"""

from __future__ import annotations

import importlib.util
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("gmsh", exc_type=ImportError)

from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import column_shell_mesh, layered_solid_mesh  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh as kernel_section_mesh  # noqa: E402
from implicit_geometry_kernel.mesh.gmsh import section_solid_mesh, span_solid_mesh  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "bench_solid_mesh", Path(__file__).resolve().parents[2] / "scripts" / "bench_solid_mesh.py")
bench = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench)

Z = 2.0


@pytest.fixture(scope="module", params=[("2D-F-LC-0R", "pinch"), ("3D-F-LC-0R", "medial")], ids="-".join)
def geo(request):
    return bench.blade(*request.param)


def _faces(elements, corners):
    """How many elements share each side, a side given by its corner positions in the element."""
    return Counter(tuple(sorted(int(e[i]) for i in side)) for e in elements for side in corners)


def test_gmsh_section_mesh_tiles_the_regions(geo):
    cut = geo.section_at(Z)
    regions = {r.name: r for r in solid_regions(cut)}
    mesh = section_solid_mesh(cut, 0.03, wall_size=0.01)
    areas = mesh.region_areas()
    assert set(areas) == set(regions)
    for name, region in regions.items():
        # vertices within 0.1 um are one, so a region moves by that much at most
        assert areas[name] == pytest.approx(region.area, rel=1e-9), name
    for region in regions.values():
        for key in {key for key, _ in region.partials}:  # a web cuts a cap into two parts
            inside = [a for a, n, k in zip(mesh.element_areas(), mesh.region, mesh.layer) if (n, k) == (region.name, key)]
            parts = [polygon.area for k, polygon in region.partials if k == key]
            assert sum(inside) == pytest.approx(sum(parts), rel=1e-9), (region.name, key)
    assert mesh.min_jacobians().min() > 0.0
    # conforming: the sides of one element only are the section's outline, one closed curve
    # (the cores fill every cell)
    edges = _faces(mesh.elements, [(0, 1), (1, 2), (2, 0)])
    assert max(edges.values()) == 2
    ends = Counter(n for e, count in edges.items() if count == 1 for n in e)
    assert set(ends.values()) == {2}


@pytest.mark.parametrize("regions, torsion", [("all", 5e-4), ("walls", 3e-3)])
def test_section_mesh_matches_gmsh(geo, regions, torsion):
    ours = bench.section_rows(geo, Z, 0.02, 0.004, regions)[0]
    # R7.4: the kernel's edges are the curves, the regions' are their chords; the torsion
    # constant adds the coarse quadratic mesh's own error, largest on the walls alone
    assert ours["difference"]["area"] == pytest.approx(0.0, abs=2e-4)  # R7.4
    assert ours["difference"]["ixx"] == pytest.approx(0.0, abs=3e-4)  # R7.4
    assert ours["difference"]["iyy"] == pytest.approx(0.0, abs=3e-4)  # R7.4
    assert ours["difference"]["torsion"] == pytest.approx(0.0, abs=torsion)  # R7.4
    for name, d in ours["region_area_difference"].items():
        # the bond is 1 cm2 in 1400: its curved edges against the regions' chords are 0.24 %
        assert d == pytest.approx(0.0, abs=5e-3 if name == "trailing_edge_bond" else 5e-4), name  # R7.4


def test_the_torsion_constant_sees_a_crack():
    """The measure the comparison leans on: closed form of a square, and a slit it must notice."""
    from dataclasses import replace

    geo = bench.blade()
    mesh = kernel_section_mesh(geo.section_at(Z), element_size=0.02, regions="walls")
    whole = bench.torsion_constant(mesh)
    # part the web from the suction-side cap: its elements take their own copy of the shared nodes
    web = [i for i, r in enumerate(mesh.region) if r == "shear_web_0"]
    cap = {int(n) for e, r in zip(mesh.elements, mesh.region) if r != "shear_web_0" for n in e}
    foot = sorted(n for n in {int(n) for i in web for n in mesh.elements[i]} & cap if mesh.nodes[n, 1] > 0.0)
    copy = {n: mesh.n_nodes + k for k, n in enumerate(foot)}
    elements = list(mesh.elements)
    for i in web:
        elements[i] = np.array([copy.get(int(n), int(n)) for n in elements[i]])
    parted = replace(mesh, nodes=np.vstack([mesh.nodes, mesh.nodes[foot]]), elements=tuple(elements))
    assert parted.properties()[0] == pytest.approx(mesh.properties()[0], rel=1e-12)
    assert bench.torsion_constant(parted) < 0.99 * whole


def test_torsion_constant_of_a_square():
    """J of a unit square, 0.140577 (Timoshenko), for every element kind."""
    from types import SimpleNamespace

    n = 12
    x = np.linspace(-0.5, 0.5, 2 * n + 1)
    nodes = np.array([(a, b) for b in x for a in x])
    at = lambda i, j: j * (2 * n + 1) + i  # noqa: E731
    quads = [[at(i, j), at(i + 2, j), at(i + 2, j + 2), at(i, j + 2), at(i + 1, j), at(i + 2, j + 1), at(i + 1, j + 2),
              at(i, j + 1), at(i + 1, j + 1)] for j in range(0, 2 * n, 2) for i in range(0, 2 * n, 2)]
    halves = [[q[a] for a in t] for q in quads for t in ((0, 1, 2, 4, 5, 8), (0, 2, 3, 8, 6, 7))]
    for kind, elements, size, tol in (("Q8", quads, 8, 1e-4), ("T6", halves, 6, 1e-4), ("Q4", quads, 4, 1e-2), ("T3", halves, 3, 2e-2)):
        used, conn = np.unique(np.array(elements)[:, :size], return_inverse=True)
        square = SimpleNamespace(nodes=nodes[used], elements=conn.reshape(-1, size), kinds=[kind] * len(elements),
                                 properties=lambda: (1.0, (0.0, 0.0)))
        assert bench.torsion_constant(square) == pytest.approx(0.140577, rel=tol), kind


@pytest.mark.parametrize("order", [1, 2])
def test_layered_solid_matches_gmsh(order):
    geo = bench.blade("3D-F-LC-0R", "medial")
    zs = [Z, Z + 0.25]
    reference = span_solid_mesh(geo, zs, 0.06, wall_size=0.03, order=order)
    assert reference.volumes().min() >= 0.0  # none inverted; Gmsh may leave a flat one in a 3 mm wall
    assert reference.elements.shape[1] == (4 if order == 1 else 10)
    faces = _faces(reference.elements, [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)])
    assert max(faces.values()) == 2
    if order == 2:
        mids = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        X = reference.nodes[reference.elements]
        for k, (a, b) in enumerate(mids):
            np.testing.assert_allclose(X[:, 4 + k], 0.5 * (X[:, a] + X[:, b]), atol=1e-12)
        return
    solid = layered_solid_mesh(geo, column_shell_mesh(geo, h=0.05, zs=zs), h=0.05, order=2)
    ours, theirs = solid.region_volumes(), reference.region_volumes()
    assert set(ours) == set(theirs)
    for name, volume in theirs.items():
        assert ours[name] == pytest.approx(volume, rel=5e-3 if name == "trailing_edge_bond" else 5e-4), name  # R7.4
    assert sum(ours.values()) == pytest.approx(sum(theirs.values()), rel=2e-4)  # R7.4


def test_options_and_topology_are_checked():
    geo = bench.blade()
    cut = geo.section_at(Z)
    for bad in ({"h": 0.0}, {"h": 0.02, "wall_size": -1.0}, {"h": 0.02, "order": 3}, {"h": 0.02, "regions": "skins"}):
        with pytest.raises(ValueError):
            section_solid_mesh(cut, **bad)
    with pytest.raises(ValueError, match="increasing"):
        span_solid_mesh(geo, [Z], 0.05)
    # an edge of a cap passes a web's foot between these stations. Layouts without caps, which had a sliver of
    # skin of their own beside the bond at one station, join since 0.9.19 (BG-213)
    with pytest.raises(ValueError, match="cannot be joined"):
        span_solid_mesh(bench.blade("4C-F-LC-0R", "medial"), [Z, Z + 0.25], 0.05)
