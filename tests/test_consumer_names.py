"""The kernel names no consumer packages in src/ or tests/."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BANNED = re.compile(
    r"shell[-_]fem|anisotropic[-_]section[-_]model|composite_laminate_model|"
    r"blade[-_]structure|blade_precompute|blade_structure_utilities|"
    r"material_utilities|laminate_constitutive_model",
    re.IGNORECASE,
)
ALLOW = {
    ROOT / "tests" / "test_consumer_names.py",
    ROOT / "tests" / "test_import_boundary.py",
    ROOT / "tests" / "section" / "test_import_boundary.py",
}


def _iter_text_files() -> list[Path]:
    out: list[Path] = []
    for folder in (ROOT / "src", ROOT / "tests", ROOT / "examples"):
        for path in folder.rglob("*"):
            if path.suffix.lower() not in {".py", ".md"}:
                continue
            if path.resolve() in {p.resolve() for p in ALLOW}:
                continue
            if "__pycache__" in path.parts:
                continue
            out.append(path)
    return out


def test_no_consumer_package_names_in_src_or_tests() -> None:
    hits: list[str] = []
    for path in _iter_text_files():
        for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if BANNED.search(line):
                rel = path.relative_to(ROOT).as_posix()
                hits.append(f"{rel}:{i}:{line.strip()}")
    assert not hits, "consumer package names still present:\n" + "\n".join(hits)


# Private consumers are never named anywhere in this public repository, docs and
# changelog included. Public sibling packages may be named in docs and history.
# The test must not name them either, so it holds only the SHA-256 of each
# lower-cased private name and hashes every word of every text file.
PRIVATE_SHA256 = frozenset({
    "f993c0219d692c82a6488aea3ce513163e2bd2cce90857141adc18972aa1a553",
    "96e8bdee3dc3919d34258c733f75ce930ece9b72a7c60e9786b7b01c35915bc3",
})
WORD = re.compile(r"[a-z0-9]+")
TEXT = {".py", ".md", ".toml", ".yml", ".yaml", ".txt", ".cfg", ".rst"}


def _private_words(line: str, hashes: frozenset[str] = PRIVATE_SHA256) -> list[str]:
    return sorted(
        w for w in set(WORD.findall(line.lower()))
        if hashlib.sha256(w.encode()).hexdigest() in hashes
    )


def test_the_private_name_check_matches_whole_words_by_hash() -> None:
    hashes = frozenset({hashlib.sha256(b"zebrafoil").hexdigest()})
    assert _private_words("see ZebraFoil-1 and zebrafoil_x", hashes) == ["zebrafoil"]
    assert _private_words("a zebrafoils word", hashes) == []


def test_no_private_consumer_names_anywhere() -> None:
    hits: list[str] = []
    for path in sorted(ROOT.rglob("*")):
        rel = path.relative_to(ROOT)
        if path.suffix.lower() not in TEXT or not path.is_file():
            continue
        if rel.parts[0] in {".git", "build", "dist", "reference_blades"} or "__pycache__" in rel.parts:
            continue
        if path.resolve() == Path(__file__).resolve():
            continue
        for i, line in enumerate(path.read_text(encoding="utf-8", errors="ignore").splitlines(), 1):
            if _private_words(line):
                hits.append(f"{rel.as_posix()}:{i}:{line.strip()}")
    assert not hits, "private consumer names present:\n" + "\n".join(hits)
