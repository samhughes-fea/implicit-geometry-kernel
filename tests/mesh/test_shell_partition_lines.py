"""The partitions of the shell mesh change where the section's own runs end."""

import numpy as np
import pytest

from implicit_geometry_kernel.mesh import shell_mesh
from tests.test_shell_topology import _09_geo

H = 0.12


def _misplaced(geo, mesh, z):
    """Distance from each partition change on row ``z``, on either side of it, to the nearest run end of the section."""
    nodes = np.asarray(mesh.nodes)
    ends = np.array([p for run in geo.section_at(z).shell_graph().loop for p in (run.points[0], run.points[-1])])[:, :2]
    on_row = np.abs(nodes[:, 2] - z) < 1e-9
    out = []
    for side in (-1.0, 1.0):
        names: dict = {}
        for element, surface, name in zip(mesh.elements, mesh.surface, mesh.partition):
            if surface == "skin" and side * (nodes[list(element), 2].mean() - z) > 0.0:
                for n in element:
                    if on_row[n]:
                        names.setdefault(n, set()).add(name)
        out += [np.linalg.norm(ends - nodes[n, :2], axis=1).min() for n, on in names.items() if len(on) > 1]
    return np.array(out)


@pytest.mark.parametrize("key", ["1B-F-LC-0R", "3B-CN-LC-0R"])
def test_a_cap_edge_keeps_its_place_over_a_long_bay(key):
    """BG-168: the cap edge moves 3 to 5 % of the loop in 0.6 m, and was meshed 60 mm from its place."""
    geo = _09_geo(key)
    mesh = shell_mesh(geo, h=H, zs=[2.0, 2.6, 3.2])
    for z in (2.0, 2.6, 3.2):
        off = _misplaced(geo, mesh, z)
        assert len(off) and off.max() < 0.1 * H


def test_a_closure_that_changes_hands_at_the_root_is_meshed():
    """BG-166: the closure ends on the third web's cap at the root and on the fourth's 26 mm outboard."""
    mesh = shell_mesh(_09_geo("4C-F-PA-0R"), h=H, zs=[0.0, 0.0258, 0.0379, 0.0536, 0.0837])
    assert {"trailing_edge_closure", "spar_cap_suction_surface_3"} <= set(mesh.partition)
