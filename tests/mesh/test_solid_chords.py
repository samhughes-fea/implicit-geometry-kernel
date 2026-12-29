"""The area the element edges cut off a region's outline (R14 Section 3.4), and the check that uses it (BG-252)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.mesh.solid.chords import chord_area, mean_thickness
from implicit_geometry_kernel.mesh.solid.section import _Mesher
from implicit_geometry_kernel.section.boundary import Polygon
from tests.mesh.test_section_solid_mesh import _cut

CORNER = np.pi / 6.0
GAP = 1e-9


def _arc(r: float, a0: float, a1: float, n: int) -> np.ndarray:
    a = np.linspace(a0, a1, n)
    return r * np.column_stack([np.cos(a), np.sin(a)])


def _band(r0: float, r1: float, n: int, order: int):
    """A quarter ring of radii ``r0`` and ``r1`` as a finely drawn region and as ``n`` elements."""
    region = Polygon(np.vstack([_arc(r1, 0.0, np.pi / 2.0, 4001), _arc(r0, np.pi / 2.0, 0.0, 4001)]))
    inner, outer = (_arc(r, 0.0, np.pi / 2.0, 2 * n + 1) for r in (r0, r1))
    nodes = np.vstack([inner, outer, 0.5 * (inner + outer)])
    m = 2 * n + 1
    elements = []
    for i in range(0, 2 * n, 2):
        el = [i, m + i, m + i + 2, i + 2]
        elements.append(el if order == 1 else [*el, 2 * m + i, m + i + 1, 2 * m + i + 2, i + 1])
    return nodes, elements, region


def _area(nodes: np.ndarray, elements: list[list[int]]) -> float:
    """The elements' area: the corners' polygon, and 4/3 of each mid-side node's triangle."""
    total = 0.0
    for el in elements:
        x = nodes[el[:4]]
        y = np.roll(x, -1, axis=0)
        total += 0.5 * float(np.sum(x[:, 0] * y[:, 1] - y[:, 0] * x[:, 1]))
        if len(el) == 8:
            u, v = nodes[el[4:]] - x, y - x
            total += 2.0 / 3.0 * float(np.sum(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]))
    return total


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("n", [2, 5])
def test_the_slivers_are_the_whole_area_error_of_a_curved_band(n, order):
    """Two to five elements on a quarter ring: the area error is up to 10 % and the slivers hold all of it."""
    nodes, elements, region = _band(1.0, 1.1, n, order)
    error = _area(nodes, elements) - region.area
    assert abs(error) > 1e-9
    assert chord_area(nodes, elements, [region], CORNER, GAP) == pytest.approx(error, rel=1e-6)


def test_a_linear_edge_cuts_off_the_segment_of_its_arc():
    """The closed form of one linear element: the two segments between chord and arc, r^2 (t - sin t) / 2 each."""
    nodes, elements, region = _band(1.0, 1.1, 1, 1)
    t = np.pi / 2.0
    want = -0.5 * (1.1**2 - 1.0**2) * (t - np.sin(t))
    assert chord_area(nodes, elements, [region], CORNER, GAP) == pytest.approx(want, rel=1e-6)


@pytest.mark.parametrize("short", [0.01, 0.1])
def test_a_band_that_ends_short_is_not_explained_by_the_element_size(short):
    """Elements that stop before the region's end face: the strip they leave out is not in the slivers."""
    region = Polygon(np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 0.1], [0.0, 0.1]]))
    nodes = np.array([[0.0, 0.0], [2.0 - short, 0.0], [2.0 - short, 0.1], [0.0, 0.1]])
    assert chord_area(nodes, [[0, 1, 2, 3]], [region], CORNER, GAP) == pytest.approx(0.0, abs=1e-12)


def test_an_edge_that_leaves_a_straight_outline_at_one_end_is_not_explained_by_the_element_size_bg303():
    """A web's side whose foot is off by 1 mm in 2 m: the triangle beside it is a fault, not a sliver."""
    region = Polygon(np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 0.1], [0.0, 0.1]]))
    nodes = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 0.101], [0.0, 0.1]])
    assert chord_area(nodes, [[0, 1, 2, 3]], [region], CORNER, GAP, 1e-4) == pytest.approx(0.0, abs=1e-12)


def test_an_edge_within_the_merging_length_of_the_outline_is_on_it():
    region = Polygon(np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 0.1], [0.0, 0.1]]))
    nodes = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 0.101], [0.0, 0.1]])
    assert chord_area(nodes, [[0, 1, 2, 3]], [region], CORNER, GAP, 1.01e-3) == pytest.approx(1e-3, rel=1e-9)
    assert chord_area(nodes, [[0, 1, 2, 3]], [region], CORNER, GAP, 0.99e-3) == pytest.approx(0.0, abs=1e-12)


def test_an_edge_across_a_corner_is_not_explained_by_the_element_size():
    region = Polygon(np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]))
    nodes = np.array([[0.0, 0.0], [0.5, 0.0], [1.0, 0.5], [1.0, 1.0], [0.0, 1.0]])
    assert chord_area(nodes, [[0, 1, 2], [0, 2, 3, 4]], [region], CORNER, GAP) == pytest.approx(0.0, abs=1e-12)


def test_pieces_of_a_region_that_touch_are_one_outline():
    nodes, elements, region = _band(1.0, 1.1, 3, 1)
    whole = chord_area(nodes, elements, [region], CORNER, GAP)
    ring = np.asarray(region.exterior.coords)[:, :2]
    cut = 1717      # a cut across the band inside an element
    a = Polygon(np.vstack([ring[:cut + 1], ring[8001 - cut:8002]]))
    b = Polygon(ring[cut:8002 - cut])
    assert a.area + b.area == pytest.approx(region.area, rel=1e-9)
    assert chord_area(nodes, elements, [a, b], CORNER, GAP) == pytest.approx(whole, rel=1e-6)


def test_the_mean_thickness_of_a_strip():
    assert mean_thickness([Polygon(np.array([[0, 0], [1, 0], [1, 0.01], [0, 0.01]]))]) == pytest.approx(0.01 / 1.01)


def test_the_area_check_takes_the_element_size_off_and_no_more_bg252():
    """Linear elements 60 mm long leave a leading-edge skin more than the bound short, which is the element
    size and is not refused; 0.4 % of a spar cap in no element (BG-252) is."""
    mesher = _Mesher(_cut("2D-F-LC-0R", "pinch"), 0.06, 1, 1, None, "walls")
    areas = mesher.build().region_areas()
    own: dict[str, float] = {}
    for r in mesher.regions:
        if r.kind != "core":
            own[r.name] = own.get(r.name, 0.0) + float(r.area)
    assert max(abs(areas[n] / a - 1.0) for n, a in own.items()) > 1.0 / 640.0
    mesher._check_regions(areas)
    cap = next(r.name for r in mesher.regions if r.kind == "cap")
    with pytest.raises(ValueError, match=f"of region '{cap}' where the section has"):
        mesher._check_regions({**areas, cap: 0.996 * own[cap]})
