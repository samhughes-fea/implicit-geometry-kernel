"""The partition mesher on ``trailing_edge="medial"`` blades (decision 0030, plan TE3)."""
from __future__ import annotations

import dataclasses
import os

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from implicit_geometry_kernel.mesh.shell import (
    check_junctions,
    check_quadratic_shell_mesh,
    check_shell_mesh,
    partition_mesh,
)

CLOSURE, BOND = "trailing_edge_closure", "trailing_edge_bond"


def _blade(root, mid, tip, *, code="2D-F-LC-0R", length=10.0, **kw):
    stations = [Station(0.0, 2.0, root, pitch_axis=0.5),
                Station(0.3 * length, 2.4, mid, pitch_axis=0.35, twist=8.0),
                Station(length, 1.0, tip, pitch_axis=0.3)]
    return BladeGeometry(stations, code, 0.006, spar_cap_thickness=0.012, shear_web_thickness=0.005,
                         web_positions=(0.2, 0.5), pitch_axis=0.35, trailing_edge="medial", **kw)


def _flatback_to_sharp(**kw):
    root = Airfoil.naca4("2430").with_te_thickness(0.08, spacing="cosine")
    mid = Airfoil.naca4("2424").with_te_thickness(0.03, spacing="cosine")
    return _blade(root, mid, Airfoil.naca4("2418"), **kw)


def _cylinder_to_sharp(**kw):
    mid = Airfoil.naca4("2430").with_te_thickness(0.06, spacing="cosine")
    return _blade(Airfoil.ellipse(1.0), mid, Airfoil.naca4("2418"), **kw)


def _bays(mesh, partition):
    return {int(b) for b, p in zip(mesh.bay, mesh.partition) if p == partition}


def _gate(mesh, geo):
    assert check_shell_mesh(mesh) == []
    assert check_junctions(mesh, geo) == []
    assert check_quadratic_shell_mesh(quadratic_shell_mesh(mesh, geo)) == []


@pytest.fixture(scope="module")
def flatback():
    geo = _flatback_to_sharp()
    return geo, partition_mesh(geo, h=0.3)


@pytest.fixture(scope="module")
def cylinder():
    geo = _cylinder_to_sharp(code="2D-F-LC-2R")
    return geo, partition_mesh(geo, h=0.3)


@pytest.mark.parametrize("case", ["flatback", "cylinder"])
def test_medial_blades_pass_the_gate(case, request):
    geo, mesh = request.getfixturevalue(case)
    _gate(mesh, geo)
    assert BOND in mesh.surface and CLOSURE in mesh.partition


@pytest.mark.parametrize("case", ["flatback", "cylinder"])
def test_closure_and_bond_change_over_in_one_bay(case, request):
    geo, mesh = request.getfixturevalue(case)
    closure, bond = _bays(mesh, CLOSURE), _bays(mesh, BOND)
    # inboard closure, outboard bond, each one unbroken run, never in one bay
    assert closure == set(range(min(closure), max(closure) + 1))
    assert bond == set(range(min(bond), max(bond) + 1))
    assert max(closure) + 1 == min(bond) and not closure & bond
    # the changeover bay: the closure ends in triangles; skin triangles only there
    last = max(closure)
    tris = [i for i, e in enumerate(mesh.elements) if mesh.surface[i] == "skin" and len(e) == 3]
    assert tris and all(mesh.partition[i] == CLOSURE for i in tris)
    assert any(mesh.bay[i] == last for i in tris)
    # the bond starts as an all-quad strip
    assert all(len(e) == 4 for e, s in zip(mesh.elements, mesh.surface) if s == BOND)


def test_the_closure_follows_a_root_cylinder_down_to_one_element(cylinder):
    _geo, mesh = cylinder
    per_bay = {}
    for b, p, e in zip(mesh.bay, mesh.partition, mesh.elements):
        if p == CLOSURE and len(e) == 4:
            per_bay[int(b)] = per_bay.get(int(b), 0) + 1
    counts = [per_bay[b] for b in sorted(per_bay)]
    # many quads round the cylinder's aft arc at the root, one on the face near the changeover
    assert counts[0] >= 4 and counts[-1] == 1
    # Counted at the stations, so a row more or fewer in a bay does not change the answer: the
    # closure's first part (the one that shuts first) never gains an edge along the span, and
    # once the closure is one part its count never rises. The aft arc may gain edges while the
    # first part gives up its length to it.
    loop = mesh.blocks.members[0]
    at = [tuple(n for n, shut in zip(c, f) if shut) for c, f in zip(loop.counts, loop.closure) if any(f)]
    first = [c[0] for c in at if len(c) == 2]
    one = [c[0] for c in at if len(c) == 1]
    assert first and one
    assert all(a >= b for a, b in zip(first, first[1:]))
    assert all(a >= b for a, b in zip(one, one[1:]))


def test_bond_elements_take_the_section_thickness_at_their_nodes(flatback):
    """Half-way along the bay (BG-340), at the mean of the places the nodes of each side have on their own rows."""
    geo, mesh = flatback
    nodes = np.asarray(mesh.nodes)
    bond = [i for i, s in enumerate(mesh.surface) if s == BOND]
    assert len({round(float(mesh.thickness[i]), 9) for i in bond}) > 1

    def run_at(z):
        run = next(b for b in geo.section_at(z).shell_graph().branches if b.name == BOND)
        pts = np.asarray(run.points, float)[:, :2]
        return pts, run_t(pts), run.node_thickness_m

    for i in bond:
        z0, z1 = float(mesh.z0[i]), float(mesh.z1[i])
        assert mesh.wall_z[i] == 0.5 * (z0 + z1)
        places = []
        for z in (z0, z1):
            pts, t_run, _t = run_at(z)
            on = [k for k in mesh.elements[i] if abs(nodes[k, 2] - z) < 1e-9]
            places.append(sorted(float(t_run[int(np.argmin(np.linalg.norm(pts - nodes[k, :2], axis=1)))]) for k in on))
        _pts, t_run, thickness = run_at(mesh.wall_z[i])
        h = np.interp(np.mean(places, axis=0), t_run, thickness)
        assert mesh.thickness[i] == pytest.approx(np.mean(h), rel=1e-5)


def test_bond_normals_are_consistent_and_point_to_one_side(flatback):
    _geo, mesh = flatback
    nodes = np.asarray(mesh.nodes)
    normals = []
    for e, s in zip(mesh.elements, mesh.surface):
        if s == BOND:
            p = nodes[list(e)]
            normals.append(np.cross(p[1] - p[0], p[-1] - p[0])[:2])
    # the bond lies near the chord line, so every normal leans the same way across it
    ref = normals[0] / np.linalg.norm(normals[0])
    assert all(n @ ref > 0.0 for n in normals)


def test_health_checks_know_the_trailing_edge(flatback):
    _geo, mesh = flatback
    bond_i = next(i for i, s in enumerate(mesh.surface) if s == BOND)
    closure_bay = min(_bays(mesh, CLOSURE))
    bay = list(mesh.bay)
    bay[bond_i] = closure_bay
    assert any("both a trailing-edge closure and a bond" in p
               for p in check_shell_mesh(dataclasses.replace(mesh, bay=tuple(bay))))
    # A skin triangle is admitted in the closure and where two mesh lines meet
    # (decision 0052); one cut from a quad that touches no mesh line is neither.
    on_a_line = {n for line in mesh.skeleton for n in line.node if n >= 0}
    quad = next(i for i, e in enumerate(mesh.elements)
                if mesh.surface[i] == "skin" and len(e) == 4 and not on_a_line & set(e))
    elements = list(mesh.elements)
    elements[quad] = elements[quad][:3]
    assert any("skin triangles outside the trailing-edge closure" in p
               for p in check_shell_mesh(dataclasses.replace(mesh, elements=tuple(elements))))


def test_shell_mesh_takes_medial_blades_to_the_partition_mesher():
    geo = _flatback_to_sharp(length=6.0)
    mesh = shell_mesh(geo, h=0.4, method="auto", strict=True)
    assert "partition" in tuple(mesh.constructor) and BOND in mesh.surface


# --- fuzzer over the regimes: cylinder, flatback, thin blunt, sharp ------------------------

hypothesis = pytest.importorskip("hypothesis")
from hypothesis import HealthCheck, Phase, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

_FOILS = {
    "cylinder": lambda: Airfoil.ellipse(1.0),
    "flatback": lambda: Airfoil.naca4("2430").with_te_thickness(0.07, spacing="cosine"),
    "blunt": lambda: Airfoil.naca4("2424").with_te_thickness(0.02, spacing="cosine"),
    "thin_blunt": lambda: Airfoil.naca4("2418").with_te_thickness(0.004, spacing="cosine"),
    "sharp": lambda: Airfoil.naca4("2418"),
}
_ORDER = list(_FOILS)

_regimes = st.fixed_dictionaries({
    "root": st.sampled_from(_ORDER[:3]),
    "tip": st.sampled_from(_ORDER[2:]),
    "code": st.sampled_from(["2D-F-LC-0R", "2D-F-LC-2R"]),
    "depth": st.sampled_from([None, 0.01, 0.03]),
    "length": st.floats(6.0, 12.0),
})


def _fuzz(params, h):
    root, tip = _FOILS[params["root"]](), _FOILS[params["tip"]]()
    mid = _FOILS[_ORDER[min(_ORDER.index(params["root"]) + 1, _ORDER.index(params["tip"]))]]()
    geo = _blade(root, mid, tip, code=params["code"], length=params["length"],
                 trailing_edge_depth=params["depth"])
    mesh = partition_mesh(geo, h=h)
    # The linear gate only: where the trailing edge moves farther across a bay
    # than its skin elements are wide, curved skin elements there fold, with a
    # pinched trailing edge as well (more often); the curved gate runs on the
    # fixed blades above.
    assert check_shell_mesh(mesh) == []
    assert check_junctions(mesh, geo) == []


@settings(max_examples=3, deadline=None, derandomize=True, suppress_health_check=[HealthCheck.too_slow],
          phases=(Phase.explicit, Phase.reuse, Phase.generate))
@given(params=_regimes, h=st.floats(0.3, 0.45))
def test_fuzz_medial_regimes_pass_the_gate(params, h):
    _fuzz(params, h)


@pytest.mark.skipif(not os.environ.get("IGK_FUZZ"), reason="long fuzz run: set IGK_FUZZ=1")
@settings(max_examples=30, deadline=None, suppress_health_check=[HealthCheck.too_slow],
          phases=(Phase.explicit, Phase.reuse, Phase.generate))
@given(params=_regimes, h=st.floats(0.15, 0.45))
def test_fuzz_medial_regimes_pass_the_gate_long(params, h):
    _fuzz(params, h)


def test_no_bond_element_is_thinner_than_two_plies(flatback):
    # decision 0030, amendment 1: the sharp tip's structure stops at 2 t_ply (1 mm default)
    geo, mesh = flatback
    bond = np.nonzero(np.asarray(mesh.surface) == BOND)[0]
    assert len(bond) and float(np.min(np.asarray(mesh.thickness)[bond])) >= 2e-3 - 1e-12
