"""BG-067: an element's stack and eccentricity come from one owning station."""

import math

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh


def _stepped_blade():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("0024"), twist=0.0, pitch_axis=0.3),
        Station(6.0, 0.6, Airfoil.naca4("0018"), twist=0.0, pitch_axis=0.3),
    ]
    # A cap step every 1.1 m, so each step falls inside a mesh bay.
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004,
        spar_cap_thickness=lambda z: 0.030 - 0.004 * math.floor(z / 1.1),
        shear_web_thickness=0.004, pitch_axis=0.3,
    )


def test_bg067_partition_mesh_takes_every_shell_field_from_the_owning_station():
    geo = _stepped_blade()
    mesh = shell_mesh(geo, h=0.25, method="partition")
    n = len(mesh.elements)
    assert len(mesh.owner_z) == n
    caps = [i for i in range(n) if mesh.partition[i].startswith("spar_cap")]
    assert caps
    stepped = 0
    for i in caps:
        z0, z1, owner = mesh.z0[i], mesh.z1[i], mesh.owner_z[i]
        assert owner == z0  # quads are owned by their bay root
        cap_layer = max(mesh.layer_thicknesses[i])
        assert np.isclose(mesh.eccentricity[i], 0.5 * cap_layer, atol=1e-12)
        assert np.isclose(cap_layer, 0.030 - 0.004 * math.floor(owner / 1.1), atol=1e-12)
        if math.floor(z0 / 1.1) != math.floor(z1 / 1.1):
            stepped += 1
    assert stepped > 0  # the blade really has cap steps inside bays


def test_bg067_ribs_and_tip_are_owned_by_their_own_station():
    geo = _stepped_blade()
    mesh = shell_mesh(geo, h=0.25, method="partition")
    for i, surface in enumerate(mesh.surface):
        if surface in ("rib", "tip_closure"):
            assert mesh.owner_z[i] == mesh.z0[i] == mesh.z1[i]


def test_bg067_ruled_tie_stays_on_the_root_station():
    from implicit_geometry_kernel.mesh.shell.orient import _ruled_station_queries

    z0, z1 = 0.1, 0.7  # mid-bay is not exact in binary
    quads = np.array([[[0.0, 0.0, z0], [1.0, 0.0, z0], [1.0, 0.0, z1], [0.0, 0.0, z1]]])
    _xy, tip = _ruled_station_queries(quads, z0, z1)
    assert not tip.any()


def test_bg067_strict_gate_flags_an_owner_outside_the_bay():
    from dataclasses import replace

    from implicit_geometry_kernel.mesh.shell.invariants import check_shell_mesh

    mesh = shell_mesh(_stepped_blade(), h=0.25, method="partition")
    assert not [m for m in check_shell_mesh(mesh) if "owned" in m or "owner_z" in m]
    bad = list(mesh.owner_z)
    bad[0] = 0.5 * (mesh.z0[0] + mesh.z1[0])
    msgs = check_shell_mesh(replace(mesh, owner_z=tuple(bad)))
    assert any("outside their bay" in m for m in msgs)
