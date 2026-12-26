"""The shell mesh sizing contract on every gallery concept (decision 0052, plan rows SS1 to SS6).

The contract bounds every skin and web quad of ``shell_mesh(geo, h=h)`` in multiples
of ``h``. It is not met yet: ``KNOWN`` lists, per concept, the checks that fail today.
The test is a ratchet in both directions. A check that starts failing is a regression;
a check that starts passing must be taken off the list in the same pull request, so
the list only shrinks. When it is empty the contract holds and ``KNOWN`` goes.

Run ``python tests/mesh/test_shell_sizing_contract.py`` for the measured table.
"""
from __future__ import annotations

import numpy as np
import pytest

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

KNOWN: dict[str, frozenset[str]] = {}
"""Checks a concept is recorded as failing (#448). Empty since the narrow-member rule; never grows."""


def measure(key: str, h: float = H) -> dict:
    """Build the concept's shell mesh and measure what the contract bounds."""
    try:
        mesh = shell_mesh(_09_geo(key), h=h)
    except Exception as exc:  # the contract's first clause: the mesh builds
        return {"error": f"{type(exc).__name__}: {exc}"}
    nodes = np.asarray(mesh.nodes, float)
    quads = np.array([i for i, e in enumerate(mesh.elements)
                      if len(e) == 4 and mesh.surface[i] in ("skin", "web")])
    corners = nodes[np.array([mesh.elements[i] for i in quads])]
    edges = np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2)
    target = np.asarray(mesh.element_quality["target_edge"], float)[quads]
    pitch = np.diff(np.asarray(mesh.stations, float))
    return {
        "quads": int(len(quads)),
        "min_edge": float(edges.min()),
        "max_edge": float(edges.max()),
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
    checks = {
        "shortest edge": m["short"] >= MERGE_FRACTION,
        "longest edge": m["max_edge"] <= MAX_EDGE * h * (1 + 1e-9),
        "jacobian": m["jacobian"] >= ACCEPTABLE["quad"]["scaled_jacobian"],
        "row pitch": m["pitch_ratio"] <= PITCH_RATIO * (1 + 1e-9),
    }
    return frozenset(name for name, met in checks.items() if not met)


@pytest.mark.parametrize("key", CONCEPTS)
def test_the_sizing_contract_fails_only_where_recorded(key):
    m = measure(key)
    now, recorded = failing(m), KNOWN.get(key, frozenset())
    assert not now - recorded, f"{key}: new failures of the sizing contract {sorted(now - recorded)}: {m}"
    assert not recorded - now, (
        f"{key}: {sorted(recorded - now)} now pass; take them off KNOWN in this file (decision 0052)")


if __name__ == "__main__":
    print("| Concept | Quads | Shortest edge / h | Longest edge / h | Worst aspect | Quads thinner than e h "
          "| Least scaled Jacobian | Row pitch ratio | Fails |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---|")
    for concept in CONCEPTS:
        r = measure(concept)
        if "error" in r:
            print(f"| {concept} | | | | | | | | builds: `{r['error'][:90]}` |")
            continue
        print(f"| {concept} | {r['quads']} | {r['min_edge'] / H:.4f} | {r['max_edge'] / H:.2f} | {r['aspect']:.0f} "
              f"| {r['thin']} | {r['jacobian']:.2f} | {r['pitch_ratio']:.1f} | {', '.join(sorted(failing(r))) or 'none'} |")
    print("\nKNOWN = {")
    for concept in CONCEPTS:
        f = failing(measure(concept))
        if f:
            print(f'    "{concept}": frozenset({{{", ".join(repr(n) for n in sorted(f))}}}),')
    print("}")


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
