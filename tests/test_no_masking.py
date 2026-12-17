"""No masking (decision 0048, plan rows RB6 and RB7).

A degenerate case must raise with its reason or be reported, never be turned into a
plausible number. This ratchet counts four patterns that mask; each count may only
fall. Run ``python tests/test_no_masking.py`` to list every hit.

* **guards**: a tiny constant that keeps a division or a root finite,
  ``np.maximum(x, 1e-24)`` or ``y + 1e-30``;
* **broad excepts**: ``except Exception`` / ``BaseException`` / ``RuntimeError`` /
  ``ValueError`` or a bare ``except:`` in the library (a narrow ``except`` that
  re-raises with context is fine, but it is counted until it is narrowed);
* **silent repairs**: ``buffer(0)`` and ``make_valid`` outside the GEOS binding and
  its thin adaptors, unless an ``emit_event`` in the next three lines reports it;
* **loose test tolerances**: an ``rtol``/``atol``/``abs``/``rel`` of ``1e-4`` or
  looser in a test line that cites no R equation (``R4.13``, ``R9.22`` ...).
"""

from __future__ import annotations

import io
import re
import tokenize
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src" / "implicit_geometry_kernel"
TESTS = ROOT / "tests"

GUARD = re.compile(
    r"np\.(?:maximum|fmax|clip)\([^\n]*?(?<![\w.])\d*\.?\d+e-(?:[89]|\d{2,})\b"
    r"|[+]\s*\d*\.?\d+e-(?:1[2-9]|[2-9]\d|\d{3})\b"
)
BROAD = re.compile(r"^\s*except\s*(?::|\(?\s*(?:Exception|BaseException|RuntimeError|ValueError)\b)")
REPAIR = re.compile(r"\bbuffer\((?:[^,()]+,\s*)?0(?:\.0)?\s*\)|\bmake_valid\(")
BINDING = re.compile(r"\bdef make_valid\(|geos_lib\.make_valid\(")
LOOSE = re.compile(r"\b(?:rtol|atol|abs|rel)\s*=\s*(\d*\.?\d+(?:e-?\d+)?)")
CITES_R = re.compile(r"\bR\d+\.\d+")

# Counts on 16 Dec 2026 (main with RB3 to RB5 merged). Lower them as the burn-down
# (plan RB7) removes hits; never raise them.
CEILING = {"guards": 0, "broad excepts": 10, "silent repairs": 0, "loose test tolerances": 0}


def _code(line: str) -> str:
    return line.split("#", 1)[0]


_BLANKED = {tokenize.STRING, tokenize.COMMENT} | (
    {tokenize.FSTRING_MIDDLE} if hasattr(tokenize, "FSTRING_MIDDLE") else set()
)


def _code_lines(text: str) -> list[str]:
    """The lines of ``text`` with comments and string literals blanked, so prose never matches."""
    lines = text.splitlines()
    out = [list(line) for line in lines]
    for tok in tokenize.generate_tokens(io.StringIO(text).readline):
        if tok.type not in _BLANKED:
            continue
        (r0, c0), (r1, c1) = tok.start, tok.end
        for r in range(r0, r1 + 1):
            row = out[r - 1]
            a = c0 if r == r0 else 0
            b = c1 if r == r1 else len(row)
            row[a:b] = " " * (b - a)
    return ["".join(row) for row in out]


def _handled(lines: list[str], n: int) -> bool:
    """An ``except`` whose block re-raises, or reports (an event, a warning, a validation
    issue) within its first three statements, masks nothing."""
    body = [line.strip() for line in lines[n:n + 12] if line.strip()][:3]
    if body and body[0].startswith("raise") or "raise" in body:
        return True
    return any(("emit_event(" in line or "warnings.warn(" in line or "issues.append(" in line) for line in body)


def hits() -> dict[str, list[str]]:
    out: dict[str, list[str]] = {k: [] for k in CEILING}
    for path in sorted(SRC.rglob("*.py")):
        rel = path.relative_to(ROOT)
        lines = _code_lines(path.read_text(encoding="utf-8"))
        for n, code in enumerate(lines, 1):
            if GUARD.search(code):
                out["guards"].append(f"{rel}:{n}")
            if BROAD.search(code) and not _handled(lines, n):
                out["broad excepts"].append(f"{rel}:{n}")
            if (REPAIR.search(code) and path.name != "lib.py" and not BINDING.search(code)
                    and not any("emit_event(" in nxt for nxt in lines[n - 1:n + 3])):
                out["silent repairs"].append(f"{rel}:{n}")
    for path in sorted(TESTS.rglob("*.py")):
        if path.name == Path(__file__).name:
            continue
        rel = path.relative_to(ROOT)
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if CITES_R.search(line):
                continue
            for m in LOOSE.finditer(_code(line)):
                try:
                    value = float(m.group(1))
                except ValueError:
                    continue
                if value >= 1e-4:
                    out["loose test tolerances"].append(f"{rel}:{n}")
                    break
    return out


def test_masking_does_not_grow():
    found = hits()
    grown = {k: (len(v), CEILING[k]) for k, v in found.items() if len(v) > CEILING[k]}
    assert not grown, (
        "masking grew (count, ceiling): "
        + ", ".join(f"{k} {n} > {c}" for k, (n, c) in grown.items())
        + ". Raise with the reason or report an event instead (decision 0048); "
        "run `python tests/test_no_masking.py` for the list."
    )


def _r_sections() -> set[str]:
    """Every ``R<chapter>.<n>`` that names a ``### 3.<n>`` heading of the R manual."""
    out = set()
    for path in (ROOT / "docs" / "r").glob("R*_*.md"):
        chapter = path.name.split("_", 1)[0]
        for m in re.finditer(r"^### 3\.(\d+) ", path.read_text(encoding="utf-8"), re.M):
            out.add(f"{chapter}.{m.group(1)}")
    return out


def test_a_loose_tolerance_cites_a_section_that_exists():
    """A citation that excuses a loose tolerance must name a real derivation (RB7)."""
    known = _r_sections()
    missing = []
    for path in sorted(TESTS.rglob("*.py")):
        if path.name == Path(__file__).name:
            continue
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            loose = any(float(m.group(1)) >= 1e-4 for m in LOOSE.finditer(_code(line))
                        if re.fullmatch(r"\d*\.?\d+(?:e-?\d+)?", m.group(1)))
            if loose:
                missing += [f"{path.relative_to(ROOT)}:{n} {r}" for r in CITES_R.findall(line) if r not in known]
    assert not missing, missing


def test_the_patterns_catch_what_they_name():
    assert GUARD.search("g2 = np.maximum(g, 1e-24)") and GUARD.search("x / (y + 1e-30)")
    assert not GUARD.search("tol = 1e-9")
    assert BROAD.search("    except Exception:") and BROAD.search("    except (ValueError, KeyError):")
    assert BROAD.search("    except:") and not BROAD.search("    except KeyError:")
    assert _handled(["    except ValueError as exc:", "        raise KeyError(1) from exc"], 1)
    assert _handled(["    except ValueError:", '        emit_event("fallback", "w", "m")'], 1)
    assert not _handled(["    except ValueError:", "        continue"], 1)
    assert REPAIR.search("poly.buffer(0)") and REPAIR.search("OPS.make_valid(geom)")
    assert REPAIR.search("OPS.buffer(poly, 0.0)") and not REPAIR.search("OPS.buffer(poly, 0.01)")
    assert BINDING.search("    def make_valid(self, geom):") and not BINDING.search("OPS.make_valid(geom)")
    assert LOOSE.search("pytest.approx(x, rel=1e-3)")
    assert "R7.8" in _r_sections() and "R7.99" not in _r_sections()


if __name__ == "__main__":
    for kind, where in hits().items():
        print(f"{kind}: {len(where)}")
        for w in where:
            print(f"  {w}")
