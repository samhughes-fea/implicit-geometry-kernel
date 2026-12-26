"""A web that leaves the section and returns along the span (BG-149)."""

import numpy as np

from implicit_geometry_kernel.mesh.shell import check_shell_mesh
from implicit_geometry_kernel.mesh.shell.partition_mesh import _station_runs
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

from tests.mesh.test_shell_curvature_classes import H, _blade


def test_station_runs_are_the_unbroken_runs_root_first():
    src = {(j, "w"): None for j in (0, 1, 2, 6, 7, 9)} | {(3, "other"): None}
    assert _station_runs(src, "w", 10) == [[0, 1, 2], [6, 7], [9]]
    assert _station_runs(src, "absent", 10) == []


def test_a_web_with_two_runs_is_two_strips():
    # The waist is too narrow for the third web of the layout between z = 0.55 m and 1.5 m.
    mesh = shell_mesh(_blade("waist", "3D-F-LE-10R"), h=H, strict=True)
    assert check_shell_mesh(mesh) == []
    stations = np.asarray(mesh.stations, float)
    first, second = mesh.blocks.member("shear_web_2"), mesh.blocks.member("shear_web_2#2")
    assert first.stations[0] == 0 and second.stations[-1] == len(stations) - 1
    gap = (stations[first.stations[-1]], stations[second.stations[0]])
    assert gap[1] - gap[0] > 0.9
    nodes = np.asarray(mesh.nodes, float)
    z = np.array([nodes[list(e)][:, 2].mean() for i, e in enumerate(mesh.elements) if mesh.partition[i] == "shear_web_2"])
    assert z.size and not np.any((z > gap[0]) & (z < gap[1]))
    assert np.any(z < gap[0]) and np.any(z > gap[1])
    # The webs that run the whole span are one member each.
    assert len(mesh.blocks.member("shear_web_0").stations) == len(stations)
