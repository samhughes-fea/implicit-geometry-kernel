"""The dependency set and GEOS build each release was tested with.

    python scripts/release_env.py            # write requirements/releases/<__version__>.txt
    python scripts/release_env.py --check    # the file for __version__ exists and is well formed
    python scripts/release_env.py --check --runtime   # ... and names the GEOS loaded here

``pyproject.toml`` keeps wide ranges (``numpy>=1.22``, ``numba>=0.59``) so the kernel
installs beside other packages. A result that must be reproduced needs the exact set
instead. The release pull request writes ``requirements/releases/0.9.N.txt``: the
pinned CI set (``requirements/ci.txt``), the Shapely wheel CI takes ``libgeos_c``
from, and the GEOS version that wheel carries. Install a release with it as a
constraints file::

    pip install -c requirements/releases/0.9.N.txt \
        "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.N"

Overlay and offset results can differ between GEOS builds (V4), so the GEOS line is
part of the record. Run the writer in CI's environment (Shapely wheel from the
workflow pin) so the line is the GEOS the release was tested with.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CI = ROOT / "requirements" / "ci.txt"
RELEASES = ROOT / "requirements" / "releases"
WORKFLOW = ROOT / ".github" / "workflows" / "tests.yml"
PYTHONS = ROOT / "pyproject.toml"

GEOS_LINE = re.compile(r"^# GEOS: (\S+) \(libgeos_c from the shapely ([0-9.]+) wheel\)$", re.M)
SHAPELY_PIN = re.compile(r'"shapely==([0-9.]+)"')
REQUIRED = ("numpy", "numba", "llvmlite", "scipy", "shapely")


def version() -> str:
    text = (ROOT / "src" / "implicit_geometry_kernel" / "__init__.py").read_text(encoding="utf-8")
    match = re.search(r'^__version__\s*=\s*"([^"]+)"', text, re.M)
    if not match:
        raise SystemExit("no __version__ in src/implicit_geometry_kernel/__init__.py")
    return match.group(1)


def workflow_shapely() -> str:
    pins = set(SHAPELY_PIN.findall(WORKFLOW.read_text(encoding="utf-8")))
    if len(pins) != 1:
        raise SystemExit(f"tests.yml pins shapely {sorted(pins) or 'nowhere'}; expected one version")
    return pins.pop()


def pythons() -> list[str]:
    return re.findall(r"Programming Language :: Python :: (3\.\d+)", PYTHONS.read_text(encoding="utf-8"))


def pins() -> list[str]:
    """Requirement lines of ``ci.txt`` without its ``# via`` comments."""
    out = []
    for line in CI.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            out.append(line.strip())
    return out


def render(ver: str, geos: str, shapely: str) -> str:
    head = [
        f"# implicit-geometry-kernel {ver}: the dependency set its CI tested.",
        "# Written by scripts/release_env.py in the release pull request; never edited later.",
        "# Install the release with the same versions:",
        f"#   pip install -c requirements/releases/{ver}.txt \\",
        f'#     "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v{ver}"',
        f"# GEOS: {geos} (libgeos_c from the shapely {shapely} wheel)",
        f"# Python: {', '.join(pythons())}",
        f"shapely=={shapely}",
    ]
    return "\n".join(head + [p for p in pins() if not p.startswith("shapely==")]) + "\n"


def check(ver: str, runtime: bool) -> list[str]:
    path = RELEASES / f"{ver}.txt"
    if not path.exists():
        return [f"requirements/releases/{path.name} is missing: run python scripts/release_env.py in the release PR"]
    text = path.read_text(encoding="utf-8")
    problems = []
    if f"implicit-geometry-kernel {ver}:" not in text:
        problems.append(f"{path.name} does not name version {ver}")
    geos = GEOS_LINE.search(text)
    if not geos:
        problems.append(f"{path.name} has no '# GEOS: <version> (libgeos_c from the shapely X wheel)' line")
    names = {re.split(r"[=<>;\s]", line, maxsplit=1)[0].lower() for line in text.splitlines() if line and line[0] != "#"}
    problems += [f"{path.name} does not pin {name}" for name in REQUIRED if name not in names]
    if runtime and geos:
        sys.path.insert(0, str(ROOT / "src"))
        from importlib.metadata import PackageNotFoundError
        from importlib.metadata import version as installed

        from implicit_geometry_kernel.geos.lib import geos_version, library_path

        try:
            same_wheel = installed("shapely") == geos.group(2) and "shapely" in library_path().lower()
        except PackageNotFoundError:
            same_wheel = False
        here = geos_version()
        if same_wheel and here != geos.group(1):
            problems.append(f"{path.name} records GEOS {geos.group(1)} but the same wheel loads {here} here")
        elif not same_wheel:
            print(f"GEOS here is {here} from {library_path() or 'the system loader'}, not the shapely "
                  f"{geos.group(2)} wheel; runtime comparison skipped")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="check the file for __version__; write nothing")
    parser.add_argument("--runtime", action="store_true", help="with --check: compare the GEOS loaded here")
    args = parser.parse_args(argv)
    ver = version()
    if args.check:
        problems = check(ver, args.runtime)
        for problem in problems:
            print(problem)
        return 1 if problems else 0
    sys.path.insert(0, str(ROOT / "src"))
    from implicit_geometry_kernel.geos.lib import geos_version

    RELEASES.mkdir(parents=True, exist_ok=True)
    path = RELEASES / f"{ver}.txt"
    path.write_text(render(ver, geos_version(), workflow_shapely()), encoding="utf-8")
    print(f"wrote {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
