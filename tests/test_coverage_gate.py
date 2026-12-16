"""The coverage gate script (plan RR4): floors only rise, and a package below its floor fails."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _gate():
    spec = importlib.util.spec_from_file_location("coverage_gate", ROOT / "scripts" / "coverage_gate.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _file(stmts, covered, branches=0, covered_branches=0):
    return {"summary": {"num_statements": stmts, "covered_lines": covered,
                        "num_branches": branches, "covered_branches": covered_branches}}


def test_lines_and_branches_count_together_per_package():
    gate = _gate()
    report = {"files": {
        "src/implicit_geometry_kernel/blade/a.py": _file(80, 72, 20, 18),
        "src/implicit_geometry_kernel/mesh/b.py": _file(100, 50),
        "src/implicit_geometry_kernel/__init__.py": _file(10, 10),
    }}
    measured = gate.measure(report)
    assert measured["blade"] == 90.0
    assert measured["mesh"] == 50.0
    assert measured["(top level)"] == 100.0
    assert measured["total"] == 100.0 * (90 + 50 + 10) / 210
    problems = gate.check(measured)
    assert any(p.startswith("mesh") for p in problems) and not any(p.startswith("blade") for p in problems)


def test_floors_never_exceed_their_targets():
    gate = _gate()
    assert all(gate.FLOORS[k] <= gate.TARGETS[k] for k in gate.FLOORS)
