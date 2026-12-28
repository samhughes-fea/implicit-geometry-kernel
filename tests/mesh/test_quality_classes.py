"""Shell elements are reported by what shapes them (issue 634, R9.48)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.mesh import column_shell_mesh, shell_mesh
from implicit_geometry_kernel.mesh.quality import (
    CLASSES, ClassLimits, class_failures, class_quality, element_classes,
)
from tests.test_shell_topology import _09_geo

KEY, H = "2D-F-PA-0R", 0.2


@pytest.fixture(scope="module")
def geo():
    return _09_geo(KEY)


@pytest.fixture(scope="module")
def mesh(geo):
    return shell_mesh(geo, h=H)


def test_every_element_has_one_class_and_the_classes_mean_what_they_say(mesh):
    classes = element_classes(mesh)
    assert len(classes) == len(mesh.elements) and set(classes) <= set(CLASSES)
    nodes = np.asarray(mesh.nodes, float)
    rows = np.round(np.asarray(mesh.stations, float), 9)
    changed = set()
    for i, (name, element) in enumerate(zip(classes, mesh.elements)):
        wall = mesh.surface[i] in ("skin", "web")
        assert (name == "closure") == (not wall)
        on_rows = bool(np.all(np.isin(np.round(nodes[list(element), 2], 9), rows)))
        if wall:
            assert (name == "in_change") == (len(element) != 4 or not on_rows)
            if name == "in_change":
                changed.add((mesh.partition[i], mesh.bay[i]))
    for i, name in enumerate(classes):
        if name in ("plain", "beside_change"):
            assert (name == "beside_change") == ((mesh.partition[i], mesh.bay[i]) in changed)
    assert {"plain", "beside_change", "in_change", "closure"} == set(classes)


def test_the_report_has_each_class_once_and_counts_every_element(mesh):
    report = class_quality(mesh)
    assert [q.name for q in report] == [c for c in CLASSES if c in set(element_classes(mesh))]
    assert sum(q.n for q in report) == len(mesh.elements)
    by = {q.name: q for q in report}
    # the pattern's own quads are the worst of the wall, and a plain element the best
    assert by["in_change"].corner_median > by["beside_change"].corner_median > by["plain"].corner_median
    assert by["plain"].over_30_degrees == 0
    assert all(q.over == () for q in report)


def test_columns_that_run_root_to_tip_change_count_only_at_the_closure(geo):
    spanned = column_shell_mesh(geo, h=H, counts="span")
    classes = element_classes(spanned)
    changed = {spanned.partition[i] for i, name in enumerate(classes) if name in ("in_change", "beside_change")}
    assert changed and all("closure" in name for name in changed)


def test_limits_are_per_class_and_nothing_is_judged_without_them(mesh):
    assert class_failures(mesh, {}) == ()
    by = {q.name: q for q in class_quality(mesh)}
    loose = {name: ClassLimits(corner=q.corner_max, edge_ratio=q.edge_ratio_max, size_jump=q.size_jump_max)
             for name, q in by.items()}
    assert class_failures(mesh, loose) == ()
    tight = dict(loose, plain=ClassLimits(corner=10.0))
    report = {q.name: q for q in class_quality(mesh, tight)}
    assert len(report["plain"].over) == by["plain"].over_10_degrees > 0
    assert all(not report[name].over for name in report if name != "plain")
    lines = class_failures(mesh, tight)
    assert len(lines) == 1 and lines[0].startswith("plain: ")


def _strip(top_shift):
    """One bay of one partition, four columns one unit wide and high; ``top_shift`` moves each top node sideways."""
    from types import SimpleNamespace

    bottom = [[float(k), 0.0, 0.0] for k in range(5)]
    top = [[float(k) + top_shift[k], 0.0, 1.0] for k in range(5)]
    elements = tuple((k, k + 1, 5 + k + 1, 5 + k) for k in range(4))
    return SimpleNamespace(nodes=np.array(bottom + top), elements=elements, partition=("p",) * 4, bay=(0,) * 4)


def test_a_partition_that_leans_as_its_edges_do_has_no_lean_beyond_the_outline():
    from implicit_geometry_kernel.mesh.quality import lean_beyond_outline

    plain = ("plain",) * 4
    # the whole strip sheared, and a strip whose one edge steps sideways with the columns sharing it
    assert np.max(lean_beyond_outline(_strip([0.3] * 5), plain)) < 1e-9
    fan = lean_beyond_outline(_strip([0.0, 0.1, 0.2, 0.3, 0.4]), plain)
    assert np.max(fan) < 1.0  # the blend is in the angle, the shares in the shift: under a degree here
    # one inside column moved alone: the two elements that share it lean beyond the outline, by its lean
    moved = lean_beyond_outline(_strip([0.0, 0.0, 0.2, 0.0, 0.0]), plain)
    assert moved[1] == pytest.approx(np.degrees(np.arctan(0.2)), abs=1e-9) and moved[2] == moved[1]
    assert moved[0] < 1e-9 and moved[3] < 1e-9
    assert not lean_beyond_outline(_strip([0.0, 0.0, 0.2, 0.0, 0.0]), ("in_change",) * 4).any()


def test_the_plain_class_reports_its_lean_beyond_the_outline_and_can_be_limited_on_it(mesh):
    by = {q.name: q for q in class_quality(mesh)}
    assert 0.0 < by["plain"].lean_max <= by["plain"].corner_max + 1e-9
    assert by["in_change"].lean_max == 0.0 and by["closure"].lean_max == 0.0
    tight = {q.name: q for q in class_quality(mesh, {"plain": ClassLimits(lean=0.5 * by["plain"].lean_max)})}
    assert 0 < len(tight["plain"].over) < tight["plain"].n


def test_a_partition_edge_that_steps_in_one_bay_alone_is_reported_as_a_step():
    from types import SimpleNamespace

    from implicit_geometry_kernel.mesh.quality import lean_beyond_outline, outline_step

    # five bays of one partition, four columns; the last edge moves 0.5 sideways within the middle bay only
    shift = [0.0, 0.0, 0.0, 0.5, 0.5, 0.5]
    rows = [[[k + shift[r] * k / 4.0, 0.0, float(r)] for k in range(5)] for r in range(6)]
    elements = tuple((5 * r + k, 5 * r + k + 1, 5 * r + 5 + k + 1, 5 * r + 5 + k) for r in range(5) for k in range(4))
    mesh = SimpleNamespace(
        nodes=np.array([p for row in rows for p in row]),
        elements=elements,
        partition=("p",) * 20,
        bay=tuple(r for r in range(5) for _ in range(4)),
    )
    plain = ("plain",) * 20
    step = outline_step(mesh, plain)
    # the stepped bay's last element carries the edge's whole lean; the bays beside it carry none
    assert step[11] == pytest.approx(np.degrees(np.arctan(0.5)), abs=1e-9)
    assert step[8] < step[9] < step[10] < step[11]
    assert np.max(step[:8]) < 1e-9 and np.max(step[12:]) < 1e-9
    # the columns share the step, so next to nothing is left between the edges
    assert np.max(lean_beyond_outline(mesh, plain)) < 2.0
    # one bay alone has nothing to be compared with
    assert not outline_step(_strip([0.0, 0.1, 0.2, 0.3, 0.4]), ("plain",) * 4).any()
