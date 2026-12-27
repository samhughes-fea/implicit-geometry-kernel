"""The shell mesh sizing contract (decision 0052, plan rows SS1 to SS6).

The contract bounds every skin and web quad of ``shell_mesh(geo, h=h)`` in multiples of ``h``. It holds on
every gallery concept and on every layout of the catalogue whose sections are feasible, at two element sizes
and with given stations. The full tier checks the gallery at ``H`` and each of the catalogue's 40 layouts
once, with the web placements and the four settings taken in turn; ``python tests/mesh/test_shell_sizing_contract.py``
measures all 120 keys in all four settings (about an hour on four cores) and prints what misses a check.
"""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.catalogue import SYSTEM_TYPE_KEYS
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality.jacobian import ACCEPTABLE
from tests.test_shell_topology import _09_geo

H = 0.12
"""Element size of the check in metres, on the 12 m gallery blade."""
MERGE_FRACTION = 0.1
"""``e`` of decision 0052: mesh lines closer than ``e h`` are one line."""
MAX_EDGE = 1.5
"""Longest edge of a quad, as a multiple of ``h``."""
PITCH_RATIO = 2.0
"""Largest ratio of the pitches of two neighbouring span rows."""

CONCEPTS = (
    "2D-F-LC-0R", "2D-F-LC-4R", "2D-F-LC-10R",
    "2D-F-LE-0R", "2D-F-LE-4R", "2D-F-LE-10R",
    "2D-F-PA-10R",
    "3D-F-LC-10R", "3D-F-LE-10R", "3D-F-PA-10R",
    "4D-F-PA-10R", "5D-F-PA-10R",
    "0A-LC-0R", "0B-LC-0R",
    "1B-F-LC-10R", "2A-F-LC-10R", "2C-F-LC-10R", "2D-CN-LC-10R",
)

SETTINGS = ((H, None), (0.2, None), (H, 61), (0.08, None))
"""Element size and number of evenly spaced stations (``None``: the mesher's own)."""


def measure(key: str, h: float = H, stations: int | None = None) -> dict:
    """Build the concept's shell mesh and measure what the contract bounds.

    With given stations the rows are the caller's: the longest edge is then the longest round the section.
    """
    zs = None if stations is None else list(np.linspace(0.0, 12.0, stations))
    try:
        mesh = shell_mesh(_09_geo(key), h=h, zs=zs)
    except InfeasibleSectionGeometry as exc:
        return {"infeasible": str(exc)}
    except Exception as exc:  # the contract's first clause: the mesh builds
        return {"error": f"{type(exc).__name__}: {exc}"}
    nodes = np.asarray(mesh.nodes, float)
    quads = np.array([i for i, e in enumerate(mesh.elements)
                      if len(e) == 4 and mesh.surface[i] in ("skin", "web")])
    corners = nodes[np.array([mesh.elements[i] for i in quads])]
    edges = np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2)
    along = np.ptp(np.stack([corners[..., 2], np.roll(corners[..., 2], -1, axis=1)]), axis=0) > 1e-9
    longest = edges if stations is None else np.where(along, 0.0, edges)
    target = np.asarray(mesh.element_quality["target_edge"], float)[quads]
    pitch = np.diff(np.asarray(mesh.stations, float))
    return {
        "quads": int(len(quads)),
        "min_edge": float(edges.min()),
        "max_edge": float(longest.max()),
        "aspect": float((edges.max(axis=1) / edges.min(axis=1)).max()),
        "thin": int((edges.min(axis=1) < MERGE_FRACTION * np.minimum(h, target)).sum()),
        "short": float((edges.min(axis=1) / np.minimum(h, target)).min()),
        "jacobian": float(mesh.element_quality["scaled_jacobian"][quads].min()),
        "pitch_ratio": float(np.max(np.maximum(pitch[:-1] / pitch[1:], pitch[1:] / pitch[:-1]))),
    }


def failing(m: dict, h: float = H) -> frozenset[str]:
    """Names of the contract's checks that the measurement ``m`` does not meet."""
    if "error" in m:
        return frozenset({"builds"})
    if "infeasible" in m:
        return frozenset()
    checks = {
        "shortest edge": m["short"] >= MERGE_FRACTION,
        "longest edge": m["max_edge"] <= MAX_EDGE * h * (1 + 1e-9),
        "jacobian": m["jacobian"] >= ACCEPTABLE["quad"]["scaled_jacobian"],
        "row pitch": m["pitch_ratio"] <= PITCH_RATIO * (1 + 1e-9),
    }
    return frozenset(name for name, met in checks.items() if not met)


@pytest.mark.parametrize("key", CONCEPTS)
def test_the_gallery_meets_the_sizing_contract(key):
    m = measure(key)
    assert "infeasible" not in m and not failing(m), f"{key}: {sorted(failing(m))}: {m}"


INFEASIBLE = frozenset(f"{layout}-{run}-LE-0R" for layout in ("1A", "1B", "1C") for run in ("CN", "F"))
"""One web placed from the leading edge has no room on this blade's root: the section refuses it, not the mesher."""


def _in_turn():
    """One key of each layout of the catalogue with one setting, placements and settings in turn."""
    layouts = list(dict.fromkeys(key.rsplit("-", 2)[0] for key in SYSTEM_TYPE_KEYS))
    for i, layout in enumerate(layouts):
        placement = ("LC", "LE", "PA")[(i + i // 3) % 3]
        yield f"{layout}-{placement}-0R", *SETTINGS[i % len(SETTINGS)]


@pytest.mark.parametrize("key, h, stations", list(_in_turn()))
def test_the_catalogue_meets_the_sizing_contract(key, h, stations):
    m = measure(key, h, stations)
    assert ("infeasible" in m) == (key in INFEASIBLE), f"{key}: {m}"
    assert not failing(m, h), f"{key} at h = {h}: {sorted(failing(m, h))}: {m}"


def test_the_contract_holds_where_the_caps_reach_the_leading_edge():
    """The worked examples' element size, on the layout whose mesh lines changed order there (BG-168)."""
    m = measure("2D-F-PA-10R", 0.08)
    assert not failing(m, 0.08), m


def test_the_contract_holds_where_the_closure_narrows_as_the_aft_web_ends():
    """BG-218: the bay where the fifth web ends has no slanted edge past the longest edge."""
    m = measure("5C-CN-PA-0R")
    assert not failing(m), m


def test_a_web_shorter_than_the_asked_edge_is_judged_against_its_own_height():
    """A web 3 to 13 mm tall near its end is the geometry: its elements are asked for no more (decision 0052)."""
    mesh = shell_mesh(_09_geo("2D-F-LE-0R"), h=H)
    nodes = np.asarray(mesh.nodes, float)
    target = np.asarray(mesh.element_quality["target_edge"], float)
    short = []
    for i, e in enumerate(mesh.elements):
        if mesh.surface[i] == "web" and len(e) == 4:
            p = nodes[list(e)]
            edges = np.linalg.norm(p - np.roll(p, -1, axis=0), axis=1)
            if edges.min() < MERGE_FRACTION * H:
                short.append(i)
                assert target[i] <= edges.max()  # no edge asked for that the web has no room for
                assert edges.min() >= MERGE_FRACTION * target[i]
    assert short  # the aft web is a few millimetres tall near its end
    # away from such members the target is the sizing rule's own edge
    assert float(np.median(target[[i for i, s in enumerate(mesh.surface) if s == "skin"]])) > 0.5 * H


def test_the_strip_beside_the_closure_keeps_its_count_through_the_root_bay():
    """The 26 mm root bay of the four-web layout is plain quads, none leaning by an edge (R9.28)."""
    mesh = shell_mesh(_09_geo("4D-F-PA-10R"), h=H)
    assert mesh.stations[1] - mesh.stations[0] < 0.25 * H
    quality = np.asarray(mesh.element_quality["scaled_jacobian"], float)
    root = [i for i, e in enumerate(mesh.elements) if mesh.surface[i] == "skin" and mesh.bay[i] == 0 and len(e) == 4]
    assert len(root) > 40
    assert float(quality[root].min()) > 0.6  # 0.36 where the strip took 6, 7, then 5 columns


def _row(job) -> tuple:
    key, h, stations = job
    m = measure(key, h, stations)
    return job, m, sorted(failing(m, h))


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    jobs = [(key, h, stations) for h, stations in SETTINGS for key in SYSTEM_TYPE_KEYS]
    with ProcessPoolExecutor() as pool:
        for (key, h, stations), m, missed in pool.map(_row, jobs):
            if missed or "infeasible" in m:
                print(key, h, stations, missed or "infeasible section", m, flush=True)
