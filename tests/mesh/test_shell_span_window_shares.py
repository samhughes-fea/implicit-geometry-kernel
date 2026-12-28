"""A span window's end that shares a mesh row is carried at its covered share (BG-243, R9.45)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import assign_layer_extents
from implicit_geometry_kernel.structure import LayerExtent
from tests.test_shell_topology import _09_geo

KEY, H, RIB, GAP = "2D-F-PA-3R", 0.4, 6.0, 0.01


@pytest.fixture(scope="module")
def geo():
    return _09_geo(KEY)


@pytest.fixture(scope="module")
def hosts(geo):
    plain = shell_mesh(geo, h=H)
    return sorted({p for p, s in zip(plain.partition, plain.surface) if s == "skin" and "closure" not in p})


def _plies(geo, hosts, window, mesh_lines="all"):
    extents = tuple(LayerExtent(f"ply_{k}", host, (0.0, 1.0), 0.001, z_range=window, position=0.0, layer="ply",
                                mesh_lines=mesh_lines) for k, host in enumerate(hosts))
    mesh = shell_mesh(geo, h=H, sub_partitions=extents, strict=True)
    return mesh, assign_layer_extents(mesh, geo, extents), set(hosts)


@pytest.mark.parametrize("window, mesh_lines", [
    ((0.0, RIB + GAP), "all"),      # ends just past the rib's row
    ((0.0, RIB - GAP), "all"),      # ends just before it
    ((RIB + GAP, 12.0), "all"),     # starts just past it
    ((RIB - GAP, 12.0), "all"),     # starts just before it
    ((0.0, RIB + GAP), "span"),
])
def test_a_window_end_beside_a_row_gives_the_bay_its_covered_share_and_no_straddle(geo, hosts, window, mesh_lines):
    mesh, got, hosts = _plies(geo, hosts, window, mesh_lines)
    stations = np.asarray(mesh.stations, float)
    end = window[1] if window[1] < 12.0 else window[0]
    assert np.min(np.abs(stations - RIB)) < 1e-9 and np.min(np.abs(stations - end)) > 1e-3  # the end has no row
    assert not got.straddles.any()
    z = np.asarray(mesh.nodes, float)[:, 2]
    lo, hi = stations[stations < end].max(), stations[stations > end].min()
    covered = (min(hi, window[1]) - max(lo, window[0])) / (hi - lo)
    assert 0.01 < covered < 0.99
    for i, conn in enumerate(mesh.elements):
        if mesh.partition[i] not in hosts:
            continue
        z0, z1 = z[list(conn)].min(), z[list(conn)].max()
        share = sum(got.layer_shares[i])
        if z0 >= lo - 1e-9 and z1 <= hi + 1e-9 and z1 - z0 > 1e-9:
            # An element of the bay the end lies in: the share of its own span the window covers.
            own = (min(z1, window[1]) - max(z0, window[0])) / (z1 - z0)
            assert share == pytest.approx(own, abs=1e-9)
            assert got.layer_thicknesses[i] == pytest.approx((0.001 * own,), abs=1e-12)
        elif z1 <= lo + 1e-9 or z0 >= hi - 1e-9:
            assert share == pytest.approx(1.0 if window[0] - 1e-9 <= 0.5 * (z0 + z1) <= window[1] + 1e-9 else 0.0, abs=1e-12)


def test_a_window_end_on_the_row_itself_gives_no_partial_ply_and_the_same_mesh(geo, hosts):
    on_row, got, _hosts = _plies(geo, hosts, (0.0, RIB))
    beside, _got, _hosts = _plies(geo, hosts, (0.0, RIB + GAP))
    assert not got.straddles.any()
    assert all(s in (0.0, 1.0) for shares in got.layer_shares for s in shares)
    assert np.array_equal(np.asarray(on_row.nodes), np.asarray(beside.nodes)) and on_row.elements == beside.elements


def _stepped(end):
    """The gallery blade with a skin one ply thicker inboard of ``end``."""
    from implicit_geometry_kernel import BladeGeometry
    from implicit_geometry_kernel.blade.concepts import BladeConcept
    from tests.test_shell_topology import _09_stations

    st = _09_stations()
    return BladeGeometry.from_concept(BladeConcept(KEY), st, lambda z: 0.0034 if z < end else 0.0024,
                                      spar_cap_thickness=0.0048, shear_web_thickness=0.0024,
                                      pitch_axis=([s.z for s in st], [s.pitch_axis for s in st]))


@pytest.mark.parametrize("gap", [GAP, -GAP, 0.0, 3e-10])
def test_the_wall_and_the_plies_agree_where_the_blades_own_thickness_steps_at_the_end(hosts, gap):
    # BG-242 (R9.46): the wall follows the same covered share as the ply, for an end just
    # past the rib's row, just before it, on it, and past it by less than a section cut's step.
    end = RIB + gap
    stepped = _stepped(end)
    skins = [host for host in hosts if host.startswith("skin")]
    mesh, got, _hosts = _plies(stepped, skins, (0.0, end))
    on = [i for i, p in enumerate(mesh.partition) if p in skins]
    plies = np.array([sum(got.layer_thicknesses[i]) for i in on])
    wall = np.asarray(mesh.thickness, float)[on]
    assert np.max(np.abs(wall - 0.0024 - plies)) < 1e-12
    partial = int(np.sum((plies > 1e-12) & (plies < 0.001 - 1e-12)))
    assert (partial > 0) == (abs(gap) == GAP)
    assert not got.straddles.any()
