"""Per-node surface frame from the analytic partition patches (decision 0017)."""

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh.shell.fields import node_frame
from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh


def _blade():
    foil = Airfoil.naca4("0018")
    stations = [
        Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3),
        Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3,
    )


@pytest.fixture(scope="module")
def blade_and_mesh():
    geo = _blade()
    return geo, partition_mesh(geo, h=0.1)


def _on(mesh, part):
    return sorted({k for e, p in zip(mesh.elements, mesh.partition) if p == part for k in e})


@pytest.mark.parametrize("part", ["skin_suction_surface:leading_edge", "shear_web_0"])
def test_frame_is_orthonormal_right_handed_and_normal_to_the_elements(blade_and_mesh, part):
    geo, mesh = blade_and_mesh
    f = node_frame(mesh, geo, partition=part, orient="patch")
    on = _on(mesh, part)
    e1, e2, n = f["e1"][on], f["e2"][on], f["normal"][on]
    assert np.all(np.isfinite(n))
    for a in (e1, e2, n):
        assert np.linalg.norm(a, axis=1) == pytest.approx(1.0, abs=1e-12)
    assert np.abs(np.einsum("ij,ij->i", e1, e2)).max() < 1e-12
    assert np.abs(np.einsum("ij,ij->i", e1, n)).max() < 1e-12
    assert np.cross(n, e1) == pytest.approx(e2, abs=1e-12)
    # Each element's face normal agrees with the mean of its nodes' frame
    # normals, up to the element's sense (node normals turn across a nose element).
    nodes = np.asarray(mesh.nodes, float)
    for i, (e, p) in enumerate(zip(mesh.elements, mesh.partition)):
        if p != part:
            continue
        q = nodes[list(e)]
        face = np.cross(q[2] - q[0], q[3] - q[1])
        face /= np.linalg.norm(face)
        mean = f["normal"][list(e)].mean(axis=0)
        assert abs(mean @ face) / np.linalg.norm(mean) > 0.98
    # Off the partition: NaN.
    off = sorted(set(range(len(nodes))) - set(on))
    assert np.all(np.isnan(f["normal"][off]))


def test_web_frame_lies_across_the_web(blade_and_mesh):
    geo, mesh = blade_and_mesh
    f = node_frame(mesh, geo, partition="shear_web_0", orient="patch")
    on = _on(mesh, "shear_web_0")
    # e1 runs across the web in the section plane; the normal is nearly in-plane too.
    assert np.abs(f["e1"][on, 2]).max() < 1e-9
    assert np.abs(f["normal"][on, 2]).max() < 0.1


def test_tip_closure_frame_is_exact(blade_and_mesh):
    geo, mesh = blade_and_mesh
    tip = [i for i, s in enumerate(mesh.surface) if s == "tip_closure"]
    part = mesh.partition[tip[0]]
    if not all(mesh.surface[i] in ("rib", "tip_closure") for i, p in enumerate(mesh.partition) if p == part):
        pytest.skip("the tip closure shares its partition name with skin elements")
    f = node_frame(mesh, geo, partition=part, orient="patch")
    k = mesh.elements[tip[0]][0]
    assert f["normal"][k].tolist() == [0.0, 0.0, 1.0]


def test_unknown_partition_raises(blade_and_mesh):
    geo, mesh = blade_and_mesh
    with pytest.raises(ValueError):
        node_frame(mesh, geo, partition="nope", orient="patch")



def test_default_orient_is_the_mesh_sense(blade_and_mesh):
    """Since 0.9.8 leaving ``orient`` out gives ``"mesh"`` (the element sense), with no warning."""
    geo, mesh = blade_and_mesh
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        default = node_frame(mesh, geo, partition="shear_web_0")
    sense = node_frame(mesh, geo, partition="shear_web_0", orient="mesh")
    ok = np.isfinite(sense["normal"][:, 0])
    assert np.array_equal(default["normal"][ok], sense["normal"][ok])
