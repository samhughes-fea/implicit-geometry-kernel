"""BG-240: an element is measured on the layout it stands on, level by level across its bay (R9.42)."""

import numpy as np
import pytest

from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.partition_mesh import shell_graph_at
from implicit_geometry_kernel.mesh.shell.partition_shares import _overlap
from tests.test_shell_topology import _09_geo


def test_two_trapezoids_share_the_area_between_their_straight_edges():
    square = (0.0, 1.0, 0.0, 1.0)
    assert _overlap(square, (0.25, 2.0, 0.25, 2.0)) == pytest.approx(0.75, abs=1e-12)
    assert _overlap(square, (2.0, 3.0, 2.0, 3.0)) == 0.0
    # a strip whose edge crosses the element from one corner to the other holds half of it
    assert _overlap(square, (0.0, 5.0, 1.0, 5.0)) == pytest.approx(0.5, abs=1e-12)
    # an element that narrows to a point (a triangle) on a strip that holds its left half
    assert _overlap((0.0, 1.0, 0.5, 0.5), (-1.0, 0.5, -1.0, 0.5)) == pytest.approx(0.25, abs=1e-12)


@pytest.fixture(scope="module")
def blade():
    """A gallery blade whose third web drops out along the span, so its caps are laid anew inside a bay."""
    return _09_geo("3C-F-LE-0R")


@pytest.fixture(scope="module")
def mesh(blade):
    return shell_mesh(blade, h=0.12)


def _cap_width(blade, z):
    return sum(float(np.linalg.norm(np.diff(np.asarray(r.points, float)[:, :2], axis=0), axis=1).sum())
               for r in shell_graph_at(blade, float(z)).loop if r.name.startswith("spar_cap"))


def _areas(mesh):
    nodes = np.asarray(mesh.nodes, float)
    out = np.zeros(len(mesh.elements))
    for i, conn in enumerate(mesh.elements):
        p = nodes[list(conn)]
        c = p.mean(axis=0)
        out[i] = sum(0.5 * np.linalg.norm(np.cross(p[k] - c, p[(k + 1) % len(p)] - c)) for k in range(len(p)))
    return out


def test_the_caps_keep_their_area_in_a_bay_where_the_layout_changes(blade, mesh):
    rows = np.asarray(sorted(set(mesh.stations)), float)
    names = [frozenset(r.name for r in shell_graph_at(blade, float(z)).loop) for z in rows]
    # the bays about mid-span whose two rows do not have the same partitions: the third web drops out
    changing = [b for b in range(len(rows) - 1) if 6.5 < rows[b] < 7.5 and names[b] != names[b + 1]]
    assert changing
    area = _areas(mesh)
    narrowing = 0.0
    for b in changing:
        z0, z1 = rows[b], rows[b + 1]
        narrowing = max(narrowing, _cap_width(blade, z0 + 1e-6) - _cap_width(blade, z1 - 1e-6))
        levels = z0 + (np.arange(8) + 0.5) / 8.0 * (z1 - z0)
        true = float(np.mean([_cap_width(blade, z) for z in levels])) * (z1 - z0)
        carried = sum(area[i] * s for i, shares in enumerate(mesh.partition_shares) if mesh.surface[i] == "skin"
                      and mesh.bay[i] == b for name, s in shares if name.startswith("spar_cap"))
        # the elements were wholly their root row's partition, 21 % too much cap in one of these bays;
        # flat elements on the curved skin and eight levels to the bay leave under 2 % (R9 Section 3.23)
        assert carried == pytest.approx(true, rel=0.02), (z0, z1)  # R9.23
    assert narrowing > 0.05  # the caps do narrow across one of them
