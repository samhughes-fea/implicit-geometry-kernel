# Contributing

Thanks for helping. Read [AGENTS.md](AGENTS.md) (the rules) and
[SCOPE.md](SCOPE.md) (what belongs here) first. The kernel owns blade and wing **geometry** only: aerofoils,
planform, the layout catalogue, gauges in metres, spanwise members, span topology
and the shell mesh. Materials, stiffness, loads and solvers belong in packages
built on top of it.

## Set up

```bash
git clone https://github.com/samhughes-fea/implicit-geometry-kernel
cd implicit-geometry-kernel
pip install -e ".[dev]"
pre-commit install --hook-type pre-commit --hook-type commit-msg   # optional: ruff, links, commit messages
```

GEOS is needed for polygon offset and overlay; see [Install](README.md#install).

## Checks

Run these before opening a pull request. CI runs the same ones.

```bash
ruff check src tests examples scripts
mypy src/implicit_geometry_kernel
python scripts/check_links.py
python scripts/module_map.py --check     # the module map (D11) matches the source
python scripts/check_doors.py           # imports enter each directory through its door (decision 0053)
interrogate src/implicit_geometry_kernel   # public docstring coverage
pytest -q -m "not slow"                 # about 4 minutes; drop -m for everything (about 8)
python scripts/snapshots.py             # golden numbers and public-API snapshot
python scripts/run_examples.py          # optional: every example script
sphinx-build -W -b html docs docs/_build/html   # with the [docs] extra
```

## Rules

- **Workflow.** Issue, PR with `Closes #N`, squash commit, release: see
  [Workflow](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/workflow.md).
- **Commits.** Conventional Commits, checked on the PR title, which becomes the
  squash commit: see [Commit messages](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md).
- **Golden numbers.** A refactor leaves `tests/golden/*.json` unchanged. A change
  that moves geometry on purpose runs `python scripts/snapshots.py --update` and
  says why in `CHANGELOG.md`.
- **Public API.** See [API stability](docs/u/U5_stability.md). Adding a
  public name is fine; removing or changing one needs a release of
  `DeprecationWarning` first.
- **Versions and tags.** Releases stay on `0.9.x`. Follow
  [releasing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) and the [kernel release notes](docs/d/D4_releases.md): the release PR bumps
  `__version__` and the changelog heading; merging it makes the tag and the
  GitHub release (`release.yml`).
- **Plan doc.** Update the status in `docs/internal/REFACTOR_PLAN.md` in the same
  PR as the work.
- **Generic code.** `src/` and `tests/` do not name downstream projects or special
  case them.
- **No private data.** Never commit confidential blade inputs (aerofoil
  coordinates, layups, planforms). Published blades are read from a
  separate checkout set by `PRIVATE_DATA_DIR`, never copied in, and results
  or figures computed from them are not committed
  ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).
- **Figures.** Example PNGs are committed and shown in the example READMEs. Font
  rendering differs between machines, so commit a regenerated PNG only when the
  example's subject changed. `python scripts/figures.py --check` regenerates every
  figure and lists the ones that moved, with how much; it puts the tree back.
  Mesh exports (STL, OBJ, VTK) are not committed.
- **Types.** Follow the [typing roadmap](docs/d/D2_contributing/typing.md); a package
  never moves down a level.
- **Docs.** The manual is the Markdown under `docs/`; the API reference is built
  from docstrings (NumPy style). Keep both building with `-W`.

## Bugs

Log geometry defects in `docs/d/D7_bug_log/section.md` or `docs/d/D7_bug_log/blade.md`
with symptom, root cause, fix and the test that checks it.
