"""BG-107: the loop's arc intervals follow the chain of runs on every layout (decision 0037)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station


@pytest.mark.parametrize("layout", ["3B-F-PA-0R", "4B-F-PA-0R", "5B-CN-PA-0R", "2D-F-LC-0R"])
def test_each_run_starts_where_the_one_before_it_in_a_ends(layout):
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, pitch_axis=0.3)]
    graph = BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3,
                          trailing_edge="medial").section_at(2.5).shell_graph()
    runs = {r.name: np.asarray(r.points)[:, :2] for r in graph.loop}
    intervals = graph.arc_intervals()
    seq = sorted((intervals[name][0], name) for name in runs)
    assert seq[0][0] == 0.0
    for (_, k), (_, k2) in zip(seq, seq[1:] + seq[:1]):
        # in a, run k2 follows run k: on the section it starts where k ends (0.10 m apart before)
        assert np.linalg.norm(runs[k][-1] - runs[k2][0]) <= 1e-9
