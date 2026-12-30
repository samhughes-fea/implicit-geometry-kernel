"""The kernel's shell mesh: all-quad skin and webs, triangle ribs and tip, one conforming sheet."""

from collections import Counter

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, PlyDrop, Station, Stringer, TransverseMember
from implicit_geometry_kernel.mesh.quality import mesh_check
from implicit_geometry_kernel.mesh.shell import mesh_stations, shell_mesh


def _geo(key="2D-F-LC-4R"):
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    return BladeGeometry(stations, key, 0.004, pitch_axis=0.3,
                         spar_cap_thickness=0.008, shear_web_thickness=0.004)


@pytest.fixture(scope="module")
def mesh():
    return _geo(), shell_mesh(_geo(), h=0.08)


def test_elements_are_quads_and_triangles(mesh):
    _geo_, m = mesh
    for e, surface in zip(m.elements, m.surface):
        assert len(set(e)) == len(e)
        if surface in ("skin", "web", "trailing_edge_bond"):
            assert len(e) == 4
        else:
            assert len(e) == 3
    assert {"skin", "web", "rib", "tip_closure", "trailing_edge_bond"} == set(m.surface)


def test_one_conforming_sheet_open_only_at_the_root(mesh):
    _geo_, m = mesh
    use = m.edge_use()
    bond = {k for e, s in zip(m.elements, m.surface) if s == "trailing_edge_bond" for k in e}
    free = [e for e, n in use.items() if n == 1 and not set(e) <= bond]  # the bond's aft edge is free
    assert free
    for a, b in free:
        assert m.nodes[a, 2] == 0.0 and m.nodes[b, 2] == 0.0


def test_rib_and_tip_perimeters_are_skin_and_web_nodes(mesh):
    _geo_, m = mesh
    shell_nodes = {k for e, s in zip(m.elements, m.surface) if s in ("skin", "web") for k in e}
    for kind in ("rib", "tip_closure"):
        edges: Counter = Counter()
        for e, s in zip(m.elements, m.surface):
            if s == kind:
                for a, b in zip(e, e[1:] + e[:1]):
                    edges[(min(a, b), max(a, b))] += 1
        perimeter = {k for (a, b), n in edges.items() if n == 1 for k in (a, b)}
        assert perimeter and perimeter <= shell_nodes, kind


def test_mesh_quality_is_reported_per_partition(mesh):
    _geo_, m = mesh
    assert m.quality
    names = {row.partition for row in m.quality}
    assert names == set(m.partition)
    kinds = {}
    for part, surface in zip(m.partition, m.surface):
        kinds.setdefault(part, set()).add(surface)
    for row in m.quality:
        assert row.n > 0
        assert row.aspect_min >= 1.0
        assert row.aspect_max >= row.aspect_min
        assert row.jacobian_max <= 1.0 + 1e-12
        if kinds[row.partition] <= {"skin", "web"}:
            assert row.inverted == 0
            assert row.jacobian_min > 0.0


def test_elements_carry_their_partition_data(mesh):
    geo, m = mesh
    assert np.all(m.thickness > 0.0)
    loop = {r.name for z in m.stations for r in geo.section_at(z).shell_graph().loop}
    for surface, part, ecc, layers, lt in zip(m.surface, m.partition, m.eccentricity, m.layers, m.layer_thicknesses):
        assert len(layers) == len(lt)
        if surface == "skin":
            assert part in loop
            assert (ecc > 0.0) == part.startswith("spar_cap")
    ribs = {r.name: r.thickness for r in geo.transverse}
    for surface, part, t in zip(m.surface, m.partition, m.thickness):
        if surface == "rib":
            assert t == ribs[part]
        if surface == "tip_closure":
            assert t == pytest.approx(geo.tip_closure_thickness())


def test_stations_include_ribs_and_tip():
    geo = _geo()
    zs = mesh_stations(geo, 5)
    for r in geo.transverse:
        assert any(abs(z - r.z) < 1e-9 for z in zs)
    assert zs[0] == 0.0 and zs[-1] == pytest.approx(geo.tip_closure_z)
    with pytest.raises(ValueError):
        mesh_stations(geo)


def _catalogue():
    import os
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    env = os.environ.get("PRIVATE_DATA_DIR")
    for path in ([Path(env)] if env else []) + [root / "private_data"]:
        if (path / "wind" / "nrel5mw" / "nrel5mw.yaml").is_file() or (path / "nrel5mw" / "nrel5mw.yaml").is_file():
            return path
    return None


@pytest.mark.skipif(_catalogue() is None, reason="private blade data not cloned")
@pytest.mark.parametrize("rel", ["nrel5mw/nrel5mw.yaml", "iea22/IEA-22-280-RWT.yaml"])
def test_published_blade_mesh_is_all_quad_and_conforming(rel):
    import runpy
    from pathlib import Path

    ns = runpy.run_path(str(Path(__file__).resolve().parents[1] / "examples" / "_shared"
                            / "private_data.py"))
    _name, geo, _ = ns["load_windio"](ns["catalogue_yaml"](_catalogue(), rel))
    m = shell_mesh(geo, h=0.05 * max(float(s.chord) for s in geo.stations))
    # quads, but for the triangles of a trailing-edge closure's changeover bay (decisions 0030 and 0052;
    # the medial trailing edge is the default since 0.9.15)
    odd = {(s, p) for e, s, p in zip(m.elements, m.surface, m.partition) if s in ("skin", "web") and len(e) != 4}
    assert odd <= {("skin", "trailing_edge_closure")}
    assert all(len(e) == 3 for e, s in zip(m.elements, m.surface) if s in ("skin", "web") and len(e) != 4)
    assert all(len(e) == 3 for e, s in zip(m.elements, m.surface) if s in ("rib", "tip_closure"))
    z_root = float(geo.stations[0].z)
    web = {k for e, s in zip(m.elements, m.surface) if s == "web" for k in e}
    skin = {k for e, s in zip(m.elements, m.surface) if s == "skin" for k in e}
    bond = {frozenset(side) for e, s in zip(m.elements, m.surface) if s == "trailing_edge_bond"
            for side in zip(e, e[1:] + e[:1])}
    for (a, b), n in m.edge_use().items():
        if n != 1:
            continue
        # open only along the root, along a web's start or end line, or along the free sides of a
        # trailing-edge bond, whose forward side is on the skin (decision 0030)
        if frozenset((a, b)) in bond:
            assert not (a in skin and b in skin)
            continue
        on_root = abs(m.nodes[a, 2] - z_root) < 1e-9 and abs(m.nodes[b, 2] - z_root) < 1e-9
        assert on_root or (a in web and b in web)


def test_vtk_keeps_triangles(tmp_path, mesh):
    from implicit_geometry_kernel.mesh import write_vtk

    _geo_, m = mesh
    path = tmp_path / "shell.vtk"
    parts = write_vtk(m, path)
    text = path.read_text().splitlines()
    i = text.index(f"CELL_TYPES {len(m.elements)}")
    types = [int(t) for t in text[i + 1:i + 1 + len(m.elements)]]
    assert types.count(9) == len(m.quads) and types.count(5) == len(m.triangles)
    assert types.count(7) == len(m.polygons)
    assert set(parts) == set(m.partition)
    assert f"POINTS {len(m.nodes)} double" in text


def test_gmsh_benchmark_wrapper_is_supported():
    """Decision 0019: the Gmsh wrapper is a supported benchmark, not deprecated."""
    pytest.importorskip("gmsh")
    import warnings

    from implicit_geometry_kernel.mesh.gmsh import triangulate_ring

    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        tris = triangulate_ring(np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]))
    assert tris


def _corner_angles(face):
    out = []
    for i in range(len(face)):
        a, b = face[i - 1] - face[i], face[(i + 1) % len(face)] - face[i]
        out.append(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1.0, 1.0))))
    return out


def test_sized_quads_have_no_slivers():
    m = shell_mesh(_geo(), h=0.08)
    angles = [a for i in m.quads for a in _corner_angles(m.nodes[list(m.elements[i])])]
    # A tapering station edge is a little off a right angle. 20° is the sliver line.
    assert min(angles) > 20.0 and max(angles) < 165.0


def _area_vector(p):
    return 0.5 * np.sum(np.cross(p, np.roll(p, -1, axis=0)), axis=0)


def test_normals_out_of_the_skin_to_the_te_on_webs_and_along_z_on_ribs(mesh):
    _geo_, m = mesh
    skin = [i for i, s in enumerate(m.surface) if s == "skin"]
    runs: dict = {}
    for i in skin:
        e = m.elements[i]
        for a, b in zip(e, e[1:] + e[:1]):
            runs.setdefault((min(a, b), max(a, b)), []).append((a, b))
    for key, uses in runs.items():
        if len(uses) == 2:
            assert uses[0] != uses[1], key  # neighbours run a shared edge in opposite directions
    flux = 0.0
    for i in skin:
        p = m.nodes[list(m.elements[i])]
        flux += float(_area_vector(p)[:2] @ (p.mean(axis=0)[:2] - np.array([0.0, 0.0])))
    assert flux > 0.0
    for e, s in zip(m.elements, m.surface):
        a = _area_vector(m.nodes[list(e)])
        if s == "web":
            assert a[0] > 0.0  # untwisted blade: the TE is +x
        elif s in ("rib", "tip_closure"):
            assert a[2] > 0.0


def _plain(scale: float = 1.0, length: float = 4.0, chord0: float = 2.0, chord1: float = 1.0,
           layout: str = "0A-LC-0R", **kwargs):
    stations = [
        Station(0.0, chord0 * scale, Airfoil.naca4("0012"), pitch_axis=0.5),
        Station(length * scale, chord1 * scale, Airfoil.naca4("0012"), pitch_axis=0.5),
    ]
    return BladeGeometry(stations, layout, 0.004, pitch_axis=0.5, **kwargs)


def _skin_edges(m, surface: str = "skin"):
    """Spanwise edges (dz) and edges that lie in a station."""
    span, chord = [], []
    for i in m.quads:
        if m.surface[i] != surface:
            continue
        e = m.nodes[list(m.elements[i])]
        for k in range(4):
            d = e[k] - e[k - 1]
            (span if abs(d[2]) > 1e-8 else chord).append(float(np.linalg.norm(d)))
    return span, chord


def test_h_bounds_the_edge_and_the_sharp_te_stays_a_shared_corner():
    h = 0.4
    geo = _plain(length=6.0, chord1=1.5)
    m = shell_mesh(geo, h=h)
    span, chord = _skin_edges(m)
    assert span and chord
    # The station step is h. On a taper the 3D edge is a little longer than that step.
    assert max(span) <= h * 1.02 and min(span) >= 0.5 * h * (1 - 1e-6)
    assert max(chord) <= h * 1.02

    skin = [i for i in m.quads if m.surface[i] == "skin"]
    on_root = {k for i in skin for k in m.elements[i] if abs(m.nodes[k, 2]) < 1e-8}
    te = max(on_root, key=lambda k: float(m.nodes[k, 0]))
    sides = []
    for i in skin:
        elem = m.elements[i]
        if te not in elem:
            continue
        others = m.nodes[[k for k in elem if k != te]]
        y = others[:, 1]
        assert np.all(y >= -1e-5) or np.all(y <= 1e-5)
        same = [k for k in elem if k != te and abs(m.nodes[k, 2] - m.nodes[te, 2]) < 1e-8]
        assert same
        length = min(float(np.linalg.norm(m.nodes[k] - m.nodes[te])) for k in same)
        assert 0.25 * h <= length <= 1.5 * h
        sides.append(float(np.mean(y)))
    assert any(s > 1e-6 for s in sides) and any(s < -1e-6 for s in sides)


def test_a_rib_does_not_leave_a_sliver_against_a_regular_station():
    geo = _plain(length=10.0, chord1=1.0, transverse=(TransverseMember("rib", 2.003, 0.012),))
    zs = np.asarray(mesh_stations(geo, h=0.5))
    i = int(np.argmin(np.abs(zs - 2.003)))
    assert zs[i] == pytest.approx(2.003, abs=1e-6)
    assert zs[i] - zs[i - 1] >= 0.25 - 1e-6
    assert zs[i + 1] - zs[i] >= 0.25 - 1e-6


def test_a_dropped_web_ends_on_its_station_and_the_tip_uses_the_webs_that_remain():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3,
                        spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        web_offsets=(0.4, 1.2))
    m = shell_mesh(geo, h=1.2)
    lost = geo.section_at(10.0).dropped_web_indices
    assert lost
    idx = int(lost[0])
    lo, hi = 0.0, 10.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if idx in geo.section_at(mid).dropped_web_indices:
            hi = mid
        else:
            lo = mid
    assert any(abs(z - hi) < 1e-3 for z in m.stations)
    reach: dict[str, float] = {}
    for elem, surface, name in zip(m.elements, m.surface, m.name):
        if surface != "web":
            continue
        reach[name] = max(reach.get(name, 0.0), float(m.nodes[list(elem), 2].max()))
    assert any(z <= hi + 1e-2 for z in reach.values())
    assert any(z > hi + 0.2 for z in reach.values())
    tip_cells = {m.name[i] for i, s in enumerate(m.surface) if s == "tip_closure"}
    assert len(tip_cells) == 2


def test_flapwise_web_feet_are_skin_nodes():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("2412"), pitch_axis=0.3, twist=12.0),
        Station(4.0, 1.6, Airfoil.naca4("2412"), pitch_axis=0.3, twist=4.0),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3,
                        spar_cap_thickness=0.008, shear_web_thickness=0.004)
    m = shell_mesh(geo, h=0.8)
    skin = {k for e, s in zip(m.elements, m.surface) if s == "skin" for k in e}
    by_z: dict[float, set[int]] = {}
    for e, s in zip(m.elements, m.surface):
        if s != "web":
            continue
        for k in e:
            if k in skin:
                by_z.setdefault(round(float(m.nodes[k, 2]), 6), set()).add(k)
    assert by_z
    assert all(len(ids) >= 2 for ids in by_z.values())


def test_ply_drop_and_stringer_add_stations_and_no_new_skin_partitions():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0012"), pitch_axis=0.5),
        Station(8.0, 1.0, Airfoil.naca4("0012"), pitch_axis=0.5),
    ]
    drop = PlyDrop("pad", 0.2, 0.45, 3.15, 3.40, 0.002)
    stringer = Stringer("stiff", 0.35, 0.01, 0.02, extent=(2.15, 5.4))
    bare = BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.5)
    full = BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.5,
                         ply_drops=(drop,), stringers=(stringer,))
    zs = mesh_stations(full, h=1.0)
    for z in (2.15, 3.15, 3.40, 5.4):
        assert any(abs(s - z) < 1e-6 for s in zs)
    m = shell_mesh(full, h=1.0)
    base = shell_mesh(bare, h=1.0)
    assert {p for p, s in zip(m.partition, m.surface) if s == "stringer"} == {"stiff"}  # meshed as a strip
    assert all("pad" not in str(p) for p in m.partition)
    skin = {p for p, s in zip(m.partition, m.surface) if s == "skin"}
    assert skin == {p for p, s in zip(base.partition, base.surface) if s == "skin"}


def test_an_explicit_size_leaves_the_chord_default_off(tmp_path):
    geo = _plain(length=10.0, chord1=1.0)
    sized = shell_mesh(geo, h=1.5)
    assert sized.recipe is not None and sized.recipe.tip_h_over_c is None and sized.recipe.h == 1.5
    steps = np.diff(sized.stations)
    assert steps.size and max(steps) <= 1.5 * 1.02 and min(steps) >= 0.75 - 1e-6

    assert mesh_check(sized).boundary_in_source
    from implicit_geometry_kernel.mesh import write_vtk
    path = tmp_path / "shell.vtk"
    write_vtk(sized, path)
    text = path.read_text()
    assert "SCALARS aspect double 1" in text and "SCALARS shell_volume double 1" in text
    assert "SCALARS skew double 1" in text and "SCALARS volume_ratio double 1" in text


def test_the_ruled_mesher_and_its_sizes_are_gone():
    """The ruled-strip mesher was deprecated in 0.9.7 and removed in 0.9.9."""
    geo = _geo()
    import inspect

    params = inspect.signature(shell_mesh).parameters
    assert params["h"].default is inspect.Parameter.empty  # h is required
    assert not {"n_span", "h_over_c", "n_chord", "region_h", "refine"} & set(params)
    with pytest.raises(ValueError, match="removed in 0.9.9"):
        shell_mesh(geo, h=0.5, method="ruled")
