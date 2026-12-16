"""The partition-conformal solid mesh of a section (decision 0049, BG-106).

Closure checks against the section's own regions (``blade.solid_regions``): the mesh
covers the same material, element by element inside one region, and conforms (every
interior edge is shared by two elements with the same mid-side node).
"""

from collections import Counter

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import solid_regions
from implicit_geometry_kernel.mesh import SectionSolidMesh, section_solid_mesh

H = 0.01


def _cut(layout: str, trailing_edge: str, foil: str = "2418"):
    af = Airfoil.naca4(foil)
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge=trailing_edge)
    return geo.section_at(2.5)


# one layout per mesher feature: plain box spar, a pinched trailing edge, a cap face on a
# run end (1C), four webs and their extra row lines (4A), angled webs that cut a cap
# down to the skin (4C), and a slanted web landing on a cap face (5D)
CASES = [
    ("2D-F-LC-0R", "medial"),
    ("2D-F-LC-0R", "pinch"),
    ("1C-F-PA-0R", "medial"),
    ("4A-CN-LC-0R", "medial"),
    ("4C-CN-LC-0R", "medial"),
    ("5D-CN-LC-0R", "medial"),
]


@pytest.fixture(scope="module", params=CASES, ids=["-".join(c) for c in CASES])
def meshed(request):
    cut = _cut(*request.param)
    return cut, section_solid_mesh(cut, element_size=H, order=2), {r.name: r for r in solid_regions(cut)}


def _corner_edges(mesh: SectionSolidMesh):
    for e, el in enumerate(mesh.elements):
        n = 4 if mesh.kinds[e].startswith("Q") else 3
        for i in range(n):
            a, b = int(el[i]), int(el[(i + 1) % n])
            mid = int(el[n + i]) if mesh.order == 2 else -1
            yield e, (min(a, b), max(a, b)), mid


def test_every_element_is_valid(meshed):
    _, mesh, _ = meshed
    assert np.all(mesh.min_jacobians() > 0.0)
    assert set(mesh.kinds) <= {"Q8", "T6"}


def test_the_mesh_covers_the_section_material(meshed):
    """Total area: the regions are chord polylines, the mesh follows the true curves."""
    _, mesh, regions = meshed
    total = sum(r.area for r in regions.values())
    assert sum(mesh.region_areas().values()) == pytest.approx(total, rel=2e-4)
    assert float(mesh.element_areas().sum()) == pytest.approx(sum(mesh.region_areas().values()), rel=1e-12)


def test_every_region_is_meshed_and_webs_and_cores_match(meshed):
    """Webs and cores have the same boundaries in both; skins and caps split their
    shared corners and the trailing-edge wedge differently (bands square to the run
    against columns along the normal, the wedge to one band against the medial axis)."""
    _, mesh, regions = meshed
    areas = mesh.region_areas()
    assert set(areas) == set(regions)
    for name, r in regions.items():
        if r.kind == "web":
            assert areas[name] == pytest.approx(r.area, rel=5e-3), name
        if r.kind == "core":
            assert areas[name] == pytest.approx(r.area, rel=5e-3), name


def test_the_mesh_conforms(meshed):
    """Each corner edge is in one element (the outer mould line) or two, with one mid node."""
    _, mesh, _ = meshed
    count = Counter()
    mids: dict[tuple[int, int], set[int]] = {}
    for _, edge, mid in _corner_edges(mesh):
        count[edge] += 1
        mids.setdefault(edge, set()).add(mid)
    assert max(count.values()) == 2
    assert all(len(m) == 1 for m in mids.values())
    # the free edges close into one ring: the outer mould line (cores are filled)
    free = [e for e, c in count.items() if c == 1]
    degree = Counter(k for e in free for k in e)
    assert set(degree.values()) == {2}
    # no hanging nodes: a mid-side node is never a corner
    corners = {k for _, edge, _ in _corner_edges(mesh) for k in edge}
    assert not corners & {m for m in mids_of(mesh)}


def mids_of(mesh: SectionSolidMesh) -> set[int]:
    return {mid for _, _, mid in _corner_edges(mesh) if mid >= 0}


def test_layers_are_recorded(meshed):
    cut, mesh, regions = meshed
    for e in range(mesh.n_elements):
        assert mesh.region[e] in regions
        assert mesh.region_kind[e] == regions[mesh.region[e]].kind
        if mesh.region_kind[e] in ("skin", "cap", "web"):
            assert mesh.layer[e], e


def test_first_order_has_the_same_corners():
    cut = _cut("2D-F-LC-0R", "medial")
    q2 = section_solid_mesh(cut, element_size=H, order=2)
    q1 = section_solid_mesh(cut, element_size=H, order=1)
    assert set(q1.kinds) <= {"Q4", "T3"}
    assert q1.n_elements == q2.n_elements
    corners = {int(k) for e, el in enumerate(q2.elements) for k in el[: (4 if q2.kinds[e] == "Q8" else 3)]}
    np.testing.assert_allclose(q1.nodes, q2.nodes[sorted(corners)], atol=1e-12)
    assert np.all(q1.min_jacobians() > 0.0)


def test_area_converges_with_element_size():
    """The quadratic mesh's area is independent of h to well below the polyline gap."""
    cut = _cut("2D-F-LC-0R", "medial")
    a = [sum(section_solid_mesh(cut, element_size=h, order=2).region_areas().values()) for h in (0.02, 0.01)]
    assert a[0] == pytest.approx(a[1], rel=1e-5)


def test_rows_per_layer_and_walls_only():
    cut = _cut("2D-F-LC-0R", "medial")
    one = section_solid_mesh(cut, element_size=H, order=2)
    two = section_solid_mesh(cut, element_size=H, order=2, rows_per_layer=2)
    walls = section_solid_mesh(cut, element_size=H, order=2, regions="walls")
    area = sum(one.region_areas().values())
    assert sum(two.region_areas().values()) == pytest.approx(area, rel=1e-6)
    assert "core" not in set(walls.region_kind)
    assert all(np.all(m.min_jacobians() > 0.0) for m in (two, walls))


def test_bad_options_are_refused():
    cut = _cut("2D-F-LC-0R", "medial")
    with pytest.raises(ValueError):
        section_solid_mesh(cut, order=3)
    with pytest.raises(ValueError):
        section_solid_mesh(cut, element_size=-1.0)
