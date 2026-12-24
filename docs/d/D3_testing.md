# D3 · Testing, CI jobs and scripts

## 1. Layers of checking

| Layer | What it catches | Where | Runs |
|---|---|---|---|
| Unit and regression tests | A function's behaviour, every fixed defect | `tests/`, mirroring `src/implicit_geometry_kernel/` | `pytest` job |
| Invariant gate and fuzzer | Any shell mesh that breaks a hard invariant (R9.14), on random generic blades | `tests/test_mesh_invariants.py` (Hypothesis; `IGK_FUZZ=1` for the long run) | `pytest` job (short run) |
| Blade properties | Invariants of any valid blade: region tiling, probe closure, run orientation, reference-frame orthonormality, inverse map, digest stability ([V7](../v/V7_manufactured_and_independent.md)) | `tests/test_blade_properties.py` (Hypothesis; `IGK_FUZZ=1` for the long run) | `pytest` job (short run), `fuzz` workflow (long run) |
| Manufactured solutions | A blade whose field is known in closed form: field, jet, rates, derivatives and inverse map to round-off ([V7](../v/V7_manufactured_and_independent.md)) | `tests/blade/test_manufactured_solutions.py` | `pytest` job |
| Independent tools | Section regions integrated by OpenCascade ([V7](../v/V7_manufactured_and_independent.md)) | `tests/validation/` (needs the `cad` extra) | `fuzz` workflow |
| Golden numbers and API snapshot | Geometry or public API that moves without anyone meaning it to ([V4](../v/V4_golden_numbers.md)) | `tests/golden/`, `scripts/snapshots.py`, `tests/test_snapshots.py` | `pytest` job |
| Checks examples | Every derived result against a closed form, with a bound ([V1](../v/V1_analytic_checks.md) to [V3](../v/V3_mesh_convergence.md)) | `examples/**`, each check an `assert` | `examples` job |
| Rules as tests | Import layers, no downstream names in `src/` and `tests/` | `tests/test_import_boundary.py`, `tests/test_consumer_names.py` | `pytest` job |
| Consumer suites | A change that breaks a package built on the kernel ([V6](../v/V6_consumer_compatibility.md)) | `scripts/check_consumer.py` | `consumers` job, when configured |
| Docs build | Broken cross-references, equations, toctrees, docstrings | `docs/`, `scripts/check_links.py` | `docs` workflow |
| Module map | A module or public name added, renamed or removed without the map ([D11](D11_module_map.md)) following | `scripts/module_map.py`, `tests/test_module_map.py` | `pytest` job |
| Doors | An import that reaches past a directory's door, an underscore name across a directory boundary, siblings that import each other ([decision 0053](../decisions/0053-a-door-at-every-directory-level.md)) | `scripts/check_doors.py`, `tests/test_doors.py`, `docs/door-baseline.txt` | `pytest` job |

## 2. CI workflows

| Workflow | Trigger | Jobs | Required on `main` |
|---|---|---|---|
| [tests.yml](../../.github/workflows/tests.yml) | pull request, push to `main`, nightly, by hand | `plan` (what to run), `lint` (ruff, links, docstring coverage, mypy, build), `suite` (the tests, in parts), `coverage`, `pytest` (3.11, 3.12, 3.13: the result of the four), `core-install` (the package alone: every non-plotting module imports), `example-scripts` (in 4 parts), `examples` (their result); a new push to a pull request cancels its earlier run | `pytest` (all three), `core-install`, `examples` |
| [consumers.yml](../../.github/workflows/consumers.yml) | pull request, push to `main` | `consumers`: each downstream suite against this kernel ([V6](../v/V6_consumer_compatibility.md)) | |
| [docs.yml](../../.github/workflows/docs.yml) | pull request, push to `main` | `build` (`sphinx-build -W --keep-going`), `deploy` to GitHub Pages from `main` | |
| [pr-title.yml](../../.github/workflows/pr-title.yml) | pull request | `conventional`: the title is a Conventional Commit | |
| [codeql.yml](../../.github/workflows/codeql.yml) | pull request, push, weekly | CodeQL for Python and Actions | |
| [release.yml](../../.github/workflows/release.yml) | push to `main` | tags and publishes the release when a `chore(release): prepare 0.9.N` commit lands ([decision 0013](../decisions/0013-release-workflow-tags.md)) | |
| [label-sync.yml](../../.github/workflows/label-sync.yml) | label files change | syncs the repository labels from `.github/labels*.yml` | |
| [tool-drift.yml](../../.github/workflows/tool-drift.yml) | weekly | lint and typecheck with the newest ruff and mypy; not blocking | |
| [fuzz.yml](../../.github/workflows/fuzz.yml) | push to `main`, weekly, by hand | `fuzz`: the long Hypothesis runs (mesh gate, trailing-edge regimes, blade properties) on seed 20261215; `validation`: `tests/validation/` with the `cad` extra | |
| [figures.yml](../../.github/workflows/figures.yml) | weekly, by hand | `scripts/figures.py`: regenerates every committed figure and reports the ones that moved (artifact with the moved PNGs); not blocking | |

`scripts/ci_lane.py` chooses what the `suite` job runs:

| Event | Tests | Python | Parts | Coverage floors |
|---|---|---|---|---|
| Pull request | not marked `slow` | 3.11 | 4 | |
| Pull request that changes `src/implicit_geometry_kernel/mesh/`, `tests/mesh/` or a test file with slow tests | all | 3.11 | 8 | |
| Pull request labelled `full-ci` (then push, or re-run all jobs) | all | 3.11 | 8 | yes |
| Push to `main` | all | 3.11 | 8 | yes |
| Nightly, by hand | all | 3.11, 3.12, 3.13 | 8 each | yes, on 3.11 |

A change outside the mesh code can therefore break a slow mesh test and show it only on
`main`; use `full-ci` when that is likely. The slow tests are listed in
`tests/slow_tests.txt`. Each part is a separate machine running `pytest --part K/N`;
`tests/durations.json` holds the timings that balance the parts. To refresh it, download
the `results-*` artifacts of a run of every test and run
`python scripts/ci_lane.py durations` on their `durations-*.json`. The checks
`pytest (3.12)` and `pytest (3.13)` pass without testing on a pull request, because the
rules of `main` ask for them; the nightly run tests those versions. Coverage counts lines
and branches, with floors in total and per package (`scripts/coverage_gate.py`: total 78 %,
`blade` 85 %, `mesh` 79 %, `section` 72 %, raised as tests land toward 85 % and 90 %).
CI installs the pinned set in
`requirements/ci.txt`; Dependabot proposes the bumps. GEOS comes from the Shapely
wheel, so no job needs an apt mirror.

`main` is protected: the required checks in the last column must pass and the
branch must be up to date with `main` before a merge, and there is no auto-merge.
The docs build and the title check are not required but are expected green. Pull requests are
squash-merged, so the title becomes the commit
([workflow](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/workflow.md)).

## 3. Running the checks locally

From [CONTRIBUTING](D2_contributing.md), in the order CI runs them:

```bash
ruff check src tests examples scripts
mypy src/implicit_geometry_kernel
python scripts/check_links.py                 # relative links; new files must be git-added
python scripts/module_map.py --check          # module map matches the source
interrogate src/implicit_geometry_kernel      # public docstring coverage
pytest -q -m "not slow"                       # what most pull requests run; drop -m for everything
python scripts/snapshots.py                   # golden numbers and API
python scripts/run_examples.py                # every example; optional
sphinx-build -W -b html docs docs/_build/html # with the [docs] extra
```

While fixing a failure, re-run only what failed (`pytest tests/path::test_name`,
or one example script); run the whole suite again once it passes.

## 4. Scripts

| Script | Does |
|---|---|
| `scripts/run_examples.py` | Runs every example headless, in parallel, with a timeout; lists failures. `SKIP` names the scripts excluded and why; `--full` runs the slow galleries in full |
| `tests/test_example_imports.py` | Numbered examples and teaching scripts import public names only (a tiered package's `__all__`, or the `plotting` and `profiling` toolkits); a check of an implementation is marked `# internal: <what it checks>` on its import line, and the number of such names only falls |
| `tests/test_examples_catalogue.py` | Every numbered example has a README and a script and is linked from `examples/README.md` and its package README; every PNG it commits is named in its README (the `blade/09` gallery indexes its own) |
| `scripts/snapshots.py` | Checks or (`--update`) rewrites the golden numbers and the API snapshot |
| `scripts/check_links.py` | Checks every relative Markdown link in the repository |
| `scripts/module_map.py` | Writes the module map ([D11](D11_module_map.md)) from the source; `--check` fails when it is stale, `--coverage` lists public names that only the map names |
| `scripts/check_consumer.py PATH` | Installs a downstream checkout against this kernel and runs its tests |
| `scripts/ci_lane.py` | Chooses what the `tests` workflow runs (`plan`) and rewrites `tests/durations.json` (`durations`) |
| `scripts/bench_shell_mesh.py` | Times the shell mesh step by step |
| `scripts/tracker.py` | Writes the tracker page ([D10](D10_tracker.md)) from GitHub Issues; the docs build runs it first |

## 5. Writing a test

- Put it in the `tests/` folder that mirrors the module it tests.
- A test for a fixed defect is named after it (`..._bg062`) and the bug log entry
  names the test.
- A mesh test that takes 10 s or more on a CI runner goes in `tests/slow_tests.txt`.
- A test that needs the private blade data carries a `skipif` whose reason
  names the catalogue; `tests/conftest.py` then marks it `reference`, so
  `pytest -m private_data` selects them.
- A new derived result gets a check in its R document's checks example, with an
  `assert` and a printed error, and a row in [V1](../v/V1_analytic_checks.md).
