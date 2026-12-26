"""The shell mesher holds no length of its own: a blade scaled up is meshed the same (plan row SS6)."""

import numpy as np
import pytest

from implicit_geometry_kernel import BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeConcept
from implicit_geometry_kernel.mesh import shell_mesh
from tests.test_shell_topology import _09_stations


def _blade(key, scale):
    """The gallery blade with every length times ``scale``, the section's 1 mm trailing-edge ply included."""
    stations = [Station(s.z * scale, s.chord * scale, s.airfoil, twist=s.twist, pitch_axis=s.pitch_axis)
                for s in _09_stations()]
    size = 0.6 * scale
    return BladeGeometry.from_concept(
        BladeConcept(key), stations, 0.004 * size, spar_cap_thickness=0.008 * size, shear_web_thickness=0.004 * size,
        pitch_axis=([s.z for s in stations], [s.pitch_axis for s in stations]), trailing_edge_ply_thickness=1e-3 * scale)


@pytest.mark.parametrize("key", ["0A-LC-0R", "3D-F-LC-0R"])
def test_a_scaled_blade_has_the_scaled_mesh(key):
    small, large = (shell_mesh(_blade(key, k), h=0.4 * k) for k in (1.0, 8.0))
    off = np.abs(np.asarray(large.nodes) / 8.0 - np.asarray(small.nodes)).max()
    assert off < 1e-9 * np.ptp(np.asarray(small.nodes)[:, 2])
    # The tip closure's fill of a symmetric section has ties, which round-off may break either way.
    strips = [[(e, p) for e, s, p in zip(m.elements, m.surface, m.partition) if s != "tip_closure"] for m in (small, large)]
    assert strips[0] == strips[1]
