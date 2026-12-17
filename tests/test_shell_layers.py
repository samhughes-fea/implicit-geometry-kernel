"""Shell mesh layers: station staircase, on-section quads, shared web feet, rib vertices."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh.shell import shell_mesh
from implicit_geometry_kernel.mesh.tables import mesh_failures, write_mesh_tables
from implicit_geometry_kernel.mesh.export import write_vtk

def _concept():
    """Example 15's self-similar two-web blade."""
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3, twist=8.0),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-4R", 0.004, pitch_axis=0.3,
        spar_cap_thickness=0.008, shear_web_thickness=0.004,
    )


def _taper():
    """Constant edge, chord falling by five, so a region's arc leaves the hold band."""
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3, twist=8.0),
        Station(2.0, 0.4, Airfoil.naca4("0012"), pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-4R", 0.004, pitch_axis=0.3,
        spar_cap_thickness=0.008, shear_web_thickness=0.004,
    )


def _angles(face: np.ndarray) -> list[float]:
    out = []
    for i in range(len(face)):
        a, b = face[i - 1] - face[i], face[(i + 1) % len(face)] - face[i]
        out.append(float(np.degrees(np.arccos(np.clip(
            a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1.0, 1.0)))))
    return out


def _site_halves(faces) -> tuple[list, list]:
    """Step-patch faces split into the two sites by their centroid along the strip."""
    sites = [f for f in faces if f.constructor == "step_patch"]
    xs = [float(np.mean(f.face[:, 0])) for f in sites]
    mid = 0.5 * (min(xs) + max(xs))
    left, right = [], []
    for face, x in zip(sites, xs):
        angles = tuple(round(a, 6) for a in sorted(_angles(face.face)))
        (left if x < mid - 1e-9 else right).append(angles)
    return left, right


@pytest.fixture(scope="module")
def taper():
    return shell_mesh(_taper(), h=0.12)


def test_mesh_tables_and_vtk_carry_the_record(tmp_path, taper):
    write_mesh_tables(taper, tmp_path)
    summary = (tmp_path / "summary.txt").read_text(encoding="utf-8")
    assert "quads under 20 deg: 0" in summary
    assert "open edges off the root: 0" in summary
    assert "t-junctions: 0" in summary
    assert "inverted elements: 0" in summary
    for name in ("nodes.csv", "elements.csv", "edges.csv", "counts.csv", "stations.csv",
                 "strips.csv", "corners.csv", "loops.csv", "failures.csv", "health_counts.csv"):
        assert (tmp_path / name).exists()
    header = (tmp_path / "elements.csv").read_text(encoding="utf-8").splitlines()[0]
    assert "constructor" in header and "count0" in header
    assert (tmp_path / "strips.csv").read_text(encoding="utf-8") == ""  # no ruled strips on a partition mesh
    corners = (tmp_path / "corners.csv").read_text(encoding="utf-8").splitlines()[0]
    assert "element_id" in corners and "node_id" in corners and "angle_deg" in corners
    assert "yaw_deg" in corners and "pitch_deg" in corners and "roll_deg" in corners
    edge_header = (tmp_path / "edges.csv").read_text(encoding="utf-8").splitlines()[0]
    assert "dihedral_deg" in edge_header and "dx" in edge_header
    assert "chain_yaw_deg" in edge_header and "chain_pitch_deg" in edge_header
    assert "diagonal_min" in header
    assert "shallowest quad corner:" in summary
    assert "health hits:" in summary
    write_vtk(taper, tmp_path / "shell.vtk")
    assert (tmp_path / "shell.legend.txt").stat().st_size > 0
    assert "health_code" in (tmp_path / "shell.legend.txt").read_text(encoding="utf-8")
    edges = (tmp_path / "shell.edges.vtk").read_text(encoding="utf-8")
    assert f"CELL_TYPES {len(taper.edges)}" in edges
    assert "SCALARS meet int 1" in edges
    assert "SCALARS health_code int 1" in edges
    face = (tmp_path / "shell.vtk").read_text(encoding="utf-8")
    assert f"CELL_TYPES {len(taper.elements)}" in face
    assert "SCALARS health_code int 1" in face
    corner_vtk = (tmp_path / "shell.corners.vtk").read_text(encoding="utf-8")
    assert f"CELL_TYPES {len(taper.corners)}" in corner_vtk
    assert "SCALARS angle_deg double 1" in corner_vtk
    assert "SCALARS element_id int 1" in corner_vtk


def test_corner_rows_name_the_node_they_sit_on(taper):
    nodes = np.asarray(taper.nodes, float)
    by: dict[int, list] = {}
    for corner in taper.corners:
        element_id = int(corner["element_id"])
        element = taper.elements[element_id]
        assert element[int(corner["corner"])] == int(corner["node_id"])
        assert np.allclose((corner["x"], corner["y"], corner["z"]), nodes[int(corner["node_id"])])
        by.setdefault(element_id, []).append(corner)
    for i, element in enumerate(taper.elements):
        rows = by[i]
        assert len(rows) == len(element)
        assert min(float(row["angle_deg"]) for row in rows) == pytest.approx(
            float(taper.element_quality["angle_min"][i]), abs=1e-6)
        if len(element) == 4 and float(taper.element_quality["angle_min"][i]) < 20.0:
            assert len([row for row in rows if float(row["angle_deg"]) < 20.0]) == 1


def test_three_rotations_separate_a_flat_corner_from_a_fold():
    """Yaw is the in-plane turn, pitch leaves the element plane, roll is the fold about the edge."""
    from types import SimpleNamespace

    from implicit_geometry_kernel.mesh.tables import build_corners, build_edges

    flat = np.array([
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    ])
    sheet = SimpleNamespace(
        nodes=flat, elements=((0, 1, 2, 3),), surface=("skin",), name=("panel",),
        constructor=("ruled",), bay=(0,), node_origin=(),
    )
    corner = next(c for c in build_corners(sheet) if int(c["node_id"]) == 0)
    assert float(corner["angle_deg"]) == pytest.approx(90.0, abs=1e-6)
    assert float(corner["yaw_deg"]) == pytest.approx(90.0, abs=1e-6)
    assert float(corner["pitch_deg"]) == pytest.approx(0.0, abs=1e-6)
    assert float(corner["roll_deg"]) == pytest.approx(0.0, abs=1e-6)
    assert np.allclose((corner["dx_in"], corner["dy_in"], corner["dz_in"]), (-1.0, 0.0, 0.0))
    assert np.allclose((corner["dx_out"], corner["dy_out"], corner["dz_out"]), (0.0, 1.0, 0.0))

    bent = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.86602540378, 0.0, -0.5],
        [1.86602540378, 1.0, -0.5],
    ])
    pair = SimpleNamespace(
        nodes=bent, elements=((0, 1, 2, 3), (2, 1, 4, 5)), surface=("skin", "skin"),
        name=("te", "te"), constructor=("ruled", "ruled"), bay=(0, 0), node_origin=(),
    )
    edges = {(int(e["a"]), int(e["b"])): e for e in build_edges(pair)}
    hinge = edges[(1, 2)]
    assert float(hinge["dihedral_deg"]) == pytest.approx(30.0, abs=1e-6)
    assert all(float(e["dihedral_deg"]) == pytest.approx(0.0, abs=1e-6) for key, e in edges.items() if key != (1, 2))
    leaving = next(c for c in build_corners(pair) if int(c["element_id"]) == 0 and int(c["node_id"]) == 1)
    assert float(leaving["yaw_deg"]) == pytest.approx(90.0, abs=1e-6)
    assert float(leaving["roll_deg"]) == pytest.approx(30.0, abs=1e-6)
    assert abs(float(leaving["pitch_deg"])) < 1.0

    warped = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 1.0]])
    twist = SimpleNamespace(
        nodes=warped, elements=((0, 1, 2, 3),), surface=("skin",), name=("panel",),
        constructor=("ruled",), bay=(0,), node_origin=(),
    )
    lifted = next(c for c in build_corners(twist) if int(c["node_id"]) == 1)
    assert float(lifted["yaw_deg"]) == pytest.approx(90.0, abs=1e-6)
    assert float(lifted["pitch_deg"]) == pytest.approx(np.degrees(np.arctan(0.5)), abs=1e-6)
    assert float(lifted["roll_deg"]) == pytest.approx(np.degrees(np.arctan(0.5)), abs=1e-6)

    joined = np.array([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0], [2.0, 1.0, 0.0],
        [1.0, 0.0, 1.0], [1.0, 1.0, 1.0],
    ])
    triple = SimpleNamespace(
        nodes=joined,
        elements=((0, 1, 2, 3), (1, 4, 5, 2), (1, 2, 7, 6)),
        surface=("skin", "skin", "web"),
        name=("a", "b", "web"),
        constructor=("ruled", "ruled", "ruled"),
        bay=(0, 0, 0),
        node_origin=(),
    )
    shared = next(e for e in build_edges(triple) if {int(e["a"]), int(e["b"])} == {1, 2})
    assert int(shared["use"]) == 3
    assert float(shared["dihedral_deg"]) == pytest.approx(0.0, abs=1e-6)
    skin_roll = next(c for c in build_corners(triple) if int(c["element_id"]) == 0 and int(c["node_id"]) == 1)
    web_roll = next(c for c in build_corners(triple) if int(c["element_id"]) == 2 and int(c["node_id"]) == 1)
    assert float(skin_roll["roll_deg"]) == pytest.approx(0.0, abs=1e-6)
    assert float(web_roll["roll_deg"]) == pytest.approx(-90.0, abs=1e-6)


def test_a_forced_shallow_corner_points_at_its_node():
    from types import SimpleNamespace

    from implicit_geometry_kernel.mesh.quality import element_quality
    from implicit_geometry_kernel.mesh.tables import build_corners

    nodes = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.99, 0.001, 0.0],
        [0.0, 1.0, 0.0],
    ])
    elements = ((0, 1, 2, 3),)
    quality = element_quality(nodes, elements, [0.004])
    corners = build_corners(SimpleNamespace(
        nodes=nodes, elements=elements, name=("te",), surface=("skin",),
        constructor=("step_patch",), bay=(4,),
    ))
    sharp = [c for c in corners if float(c["angle_deg"]) < 20.0]
    assert len(sharp) == 1
    corner = sharp[0]
    assert int(corner["node_id"]) == 1
    assert int(corner["corner"]) == 1
    assert np.allclose((corner["x"], corner["y"], corner["z"]), nodes[int(corner["node_id"])])
    assert float(quality["angle_min"][0]) == pytest.approx(float(corner["angle_deg"]))
    groups = mesh_failures(SimpleNamespace(
        nodes=nodes, elements=elements, element_quality=quality,
        section_distance=np.zeros(len(nodes)), edges=(), constructor=("step_patch",),
        bay=(4,), z0=(0.0,), z1=(0.05,), corners=corners,
    ))
    assert len(groups) == 1
    assert groups[0]["corner"] == int(corner["corner"])
    assert groups[0]["constructor"] == "step_patch"
