"""A cap that stops in a web is cap up to that web's foot, on a skin that slants across the web too (BG-317).

The cap's end was projected square to the skin, which lands off the foot by the cap's depth times
the tangent of the slant. The skin past the foot was then named cap with no cap over it, so a reader
that gives a cap's run the cap's thickness counted more cap than there is, and the shell mesh kept
a column of narrow elements there.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import column_shell_mesh
from implicit_geometry_kernel._numeric import feet_where_it_stops
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES


def _twisted_blade(twist, cap):
    return BladeGeometry([Station(0.0, 0.40, Airfoil.naca4("0036"), twist=twist, pitch_axis=0.3),
                          Station(2.0, 0.25, Airfoil.naca4("0018"), pitch_axis=0.3)],
                         "2D-F-LC-0R", skin_thickness=0.002, pitch_axis=0.3, spar_cap_thickness=cap,
                         shear_web_thickness=0.003, web_positions=(0.18, 0.48))


def _slanted_blade():
    foil = Airfoil.naca4("4424", closed_te=True)
    return BladeGeometry([Station(z, 0.30 - 0.14 * z, foil, twist=-24.0 + 19.2 * (z / 1.4) ** 0.6, pitch_axis=0.3)
                          for z in np.linspace(0.0, 1.4, 8)],
                         "2D-F-LC-0R", skin_thickness=0.0015, spar_cap_thickness=0.003, shear_web_thickness=0.0016,
                         pitch_axis=0.3, n_airfoil_points=80, trailing_edge="medial", trailing_edge_ply_thickness=0.00025)


@pytest.mark.parametrize("cap", [0.009, 0.03])
@pytest.mark.parametrize("twist", [30.0, 20.0, -30.0, 60.0, -60.0])
def test_the_cap_run_ends_on_the_feet_of_its_webs(twist, cap):
    """Equations: the inputs put a cap between the webs, so its run goes from foot to foot (was up to 12 mm past one)."""
    cut = _twisted_blade(twist, cap).section_at(0.0)
    graph = cut.shell_graph()
    feet = np.vstack([np.asarray(w.points, float)[[0, -1], :2] for w in graph.webs])
    caps = [r for r in graph.loop if r.kind == "cap"]
    assert len(caps) == 2
    for run in caps:
        for end in np.asarray(run.points, float)[[0, -1], :2]:
            assert np.linalg.norm(feet - end, axis=1).min() <= DEFAULT_TOLERANCES.coincident


def test_the_place_of_a_cap_s_end_is_the_foot_only_where_the_cap_stops_in_the_web():
    """Equations: a web 4 mm thick along x = 0. A cap end 1.9 mm past its mid-line is in it, one 2.1 mm past is not."""
    web = (np.array([[0.0, 0.0], [0.0, -0.1]]), 0.004)
    for past, expected in ((0.0019, True), (0.0021, False)):
        cap = np.array([[-0.05, -0.01], [past, -0.01]])
        first, last = feet_where_it_stops(cap, cap, np.array([[-0.045, 0.0], [0.006, 0.0]]), [web])
        assert first is None
        assert (last is not None) is expected
        if last is not None:
            assert np.array_equal(last, [0.0, 0.0])


@pytest.mark.parametrize("points, stops", [
    ([[-0.05, -0.01], [-0.0015, -0.01]], True),  # ends 0.5 mm inside the web's near face, square to it
    ([[-0.05, -0.05], [-0.0006, -0.012], [-0.0006, -0.004]], False),  # turns and lies along the web, short of its mid-line
    ([[0.001, -0.05], [0.0005, -0.004]], False),  # lies in the web over its whole length
])
def test_a_cap_that_lies_along_a_web_does_not_stop_in_it(points, stops):
    """Equations: a cap that wraps a round nose beside the web ends within the web's thickness and is bonded past its foot."""
    web, cap = (np.array([[0.0, 0.0], [0.0, -0.1]]), 0.004), np.array(points)
    assert (feet_where_it_stops(cap, cap, np.array([[-0.045, 0.0], [0.006, 0.0]]), [web])[1] is not None) is stops


@pytest.mark.parametrize("counts", ["span", "width"])
@pytest.mark.parametrize("blade, h, zs", [(_slanted_blade, 0.012, np.linspace(0.0, 0.6, 51)),
                                          (lambda: _twisted_blade(30.0, 0.009), 0.025, np.linspace(0.0, 1.0, 41))],
                         ids=["slanted", "twisted"])
def test_no_column_of_narrow_elements_runs_beside_a_webs_foot(blade, h, zs, counts):
    """Numerics: the nearest node was 0.4 mm from a foot on the slanted blade and 2.0 mm on the twisted one."""
    mesh = column_shell_mesh(blade(), h=h, zs=zs, counts=counts)
    nodes, surface = np.asarray(mesh.nodes), np.asarray(mesh.surface)
    feet = {n for e, s in zip(mesh.elements, surface) if s == "web" for n in e}
    beside = [np.linalg.norm(nodes[a] - nodes[b]) for e, s in zip(mesh.elements, surface) if s == "skin"
              for a, b in zip(e, (*e[1:], e[0]))
              if abs(nodes[a, 2] - nodes[b, 2]) < DEFAULT_TOLERANCES.coincident and (a in feet) != (b in feet)]
    assert min(beside) > 0.25 * h
