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
| Consumer suites | A change that breaks a package built on the kernel ([V6](../v/V6_consumer_compatibility.md)) | `scripts/check_consumer.py` | `consumers.yml`, on `main` and with `full-ci` |
| Docs build | Broken cross-references, equations, toctrees, docstrings | `docs/`, `scripts/check_links.py` | `docs` workflow |
| Module map | A module or public name added, renamed or removed without the map ([D11](D11_module_map.md)) following | `scripts/module_map.py`, `tests/test_module_map.py` | `pytest` job |
| Doors | An import that reaches past a directory's door, an underscore name across a directory boundary, siblings that import each other ([decision 0053](../decisions/0053-a-door-at-every-directory-level.md)) | `scripts/check_doors.py`, `tests/test_doors.py`, `docs/door-baseline.txt` | `pytest` job |

## 2. CI workflows

| Workflow | Trigger | Jobs | Required on `main` |
|---|---|---|---|
<<<<<<< HEAD
| [tests.yml](../../.github/workflows/tests.yml) | pull request (fast tier); push to `main`, weekly, by hand and a pull request labelled `full-ci` (full tier) | fast tier: `pytest (3.11)` (ruff, links, docstring coverage, mypy, the tests not marked slow, build), `core-install` (the package alone: every non-plotting module imports). On the full tier `3.11 shard` and `3.12 shard` (three jobs each: every test; lint and build on shard 1, mypy on 3.11 shard 2; no 3.12 on a push to `main`) take the place of that run, and `pytest (3.11)` and `pytest (3.12)` pass when every shard does. It adds `coverage shard` (3.13, three jobs: tests with coverage; lint and build on shard 1, mypy on shard 2), `pytest (3.13)` (combines the shards' coverage and applies the floors), `examples`; a new push to a pull request cancels its earlier run | `pytest (3.11)`, `core-install` |
| [consumers.yml](../../.github/workflows/consumers.yml) | push to `main`, a pull request labelled `full-ci` | `consumer (...)`: each downstream package's suite against this checkout (`.github/consumers.json`); not in the weekly or manual runs, so another repository's code never runs scheduled in `main`'s context. A new push to a pull request cancels its earlier run, and only the `full-ci` label starts one | |
| [python-3-12.yml](../../.github/workflows/python-3-12.yml) | nightly, by hand | `nightly 3.12 shard`: every test on Python 3.12, three jobs | |
=======
| [tests.yml](../../.github/workflows/tests.yml) | pull request (fast tier); push to `main`, weekly, by hand and a pull request labelled `full-ci` (full tier) | fast tier: `pytest (3.11)` (ruff, links, docstring coverage, mypy, the tests not marked slow, build), `core-install` (the package alone: every non-plotting module imports). On the full tier `3.11 shard` and `3.12 shard` (four jobs each: every test; lint and build on shard 1, mypy on 3.11 shard 2) take the place of that run, and `pytest (3.11)` and `pytest (3.12)` pass when every shard does. It adds `coverage shard` (3.13, four jobs: tests with coverage; lint and build on shard 1, mypy on shard 2), `pytest (3.13)` (combines the shards' coverage and applies the floors), `examples`; a new push to a pull request cancels its earlier run | `pytest (3.11)`, `core-install` |
| [consumers.yml](../../.github/workflows/consumers.yml) | push to `main`, a pull request labelled `full-ci` | `consumer (...)`: each downstream package's suite against this checkout (`.github/consumers.json`); not in the weekly or manual runs, so another repository's code never runs scheduled in `main`'s context | |
>>>>>>> origin/main
| [docs.yml](../../.github/workflows/docs.yml) | pull request, push to `main` | `build` (`sphinx-build -W --keep-going`), `deploy` to GitHub Pages from `main` | |
| [pr-title.yml](../../.github/workflows/pr-title.yml) | pull request | `conventional`: the title is a Conventional Commit | |
| [codeql.yml](../../.github/workflows/codeql.yml) | pull request, push, weekly | CodeQL for Python and Actions | |
| [release.yml](../../.github/workflows/release.yml) | push to `main` | tags and publishes the release when a `chore(release): prepare 0.9.N` commit lands ([decision 0013](../decisions/0013-release-workflow-tags.md)) | |
| [label-sync.yml](../../.github/workflows/label-sync.yml) | label files change | syncs the repository labels from `.github/labels*.yml` | |
| [tool-drift.yml](../../.github/workflows/tool-drift.yml) | weekly | lint and typecheck with the newest ruff and mypy; not blocking | |
| [fuzz.yml](../../.github/workflows/fuzz.yml) | push to `main`, weekly, by hand | `fuzz`: the long Hypothesis runs (mesh gate, trailing-edge regimes, blade properties) on seed 20261215; `validation`: `tests/validation/` with the `cad` extra | |
| [figures.yml](../../.github/workflows/figures.yml) | weekly, by hand | `scripts/figures.py`: regenerates every committed figure and reports the ones that moved (artifact with the moved PNGs); not blocking | |

The tests run in two tiers (#477, after the fast lane of the shared standard's
decision G-0014). A pull request runs the fast tier: the tests not marked `slow` on
Python 3.11, a few minutes. The `slow` mark comes from `tests/slow_tests.txt`, which
lists every test of 2 s or more on four workers (about 760 of 3,580 tests, nearly all of
the shell and solid meshing); add a test there when the fast tier grows past a few
minutes. Every push to `main`, the weekly run (Monday 02:41 UTC), a run by hand and a pull
request labelled `full-ci` also run the full tier: every test on 3.11 and 3.12 (a push
to `main` leaves 3.12 to the nightly `python-3-12.yml`), the 3.13
run with line and branch coverage and its floors in total and per package
(`scripts/coverage_gate.py`: total 78 %, `blade` 85 %, `mesh` 79 %, `section` 72 %,
raised as tests land toward 85 % and 90 %), the examples and, except in the weekly and
manual runs, the consumers' suites. So a
slow test or a floor that a merge breaks shows red on `main` within about half an hour,
a test that fails on 3.12 alone the next night;
label a pull request `full-ci` when it touches the meshers or anything the slow tests
cover. Every `pytest` job runs the tests on
one worker per core (`pytest -n auto --dist worksteal`, pytest-xdist) with one BLAS thread
per worker, and stops after 90 minutes. On the full tier 3.11 and 3.12
each run in four `shard` jobs, which stop after 60 minutes; the jobs named `pytest (3.11)`
and `pytest (3.12)` fail unless every one of the eight passed.
The 3.13 coverage run is four `coverage shard` jobs, split in the same way
(`pytest --shard 1/4` to `4/4`, whole test files assigned longest first by the times in
`tests/shard_weights.json`); the job named `pytest (3.13)` combines their coverage data and
applies the floors, and fails unless every shard passed. Each shard job keeps its test
times under coverage as the artifact `durations-shard-K`; when the shards drift apart
by more than a few minutes, download all four from a full-tier run and run
`python scripts/shard_weights.py durations-shard1.txt durations-shard2.txt durations-shard3.txt durations-shard4.txt`. Times from a
local run do not stand in for them: on 27 Dec two halves equal by local times, with or
without coverage, took 27 and 52 minutes in CI. CI installs the pinned set in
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
pytest -q -m "not slow"                       # about 4 minutes; drop -m for all (about 8)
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
| `scripts/shard_weights.py` | Writes `tests/shard_weights.json`, the seconds per test file that balance `pytest --shard K/N` (the 3.13 coverage shards), from a `pytest --durations=0` table; a stale entry only unbalances the shards |
| `tests/test_example_imports.py` | Numbered examples and teaching scripts import public names only (a tiered package's `__all__`, or the `plotting` and `profiling` toolkits); a check of an implementation is marked `# internal: <what it checks>` on its import line, and the number of such names only falls |
| `tests/test_examples_catalogue.py` | Every numbered example has a README and a script and is linked from `examples/README.md` and its package README; every PNG it commits is named in its README (the `blade/09` gallery indexes its own) |
| `scripts/snapshots.py` | Checks or (`--update`) rewrites the golden numbers and the API snapshot |
| `scripts/check_links.py` | Checks every relative Markdown link in the repository |
| `scripts/module_map.py` | Writes the module map ([D11](D11_module_map.md)) from the source; `--check` fails when it is stale, `--coverage` lists public names that only the map names |
| `scripts/check_consumer.py PATH` | Installs a downstream checkout against this kernel and runs its tests |
| `scripts/bench_shell_mesh.py` | Times the shell mesh step by step |
| `scripts/bench_solid_mesh.py` | Compares the solid meshes with Gmsh meshes of the same regions: area, second moments, torsion constant, element shape, time (needs the `mesh` extra) |
| `scripts/tracker.py` | Writes the tracker page ([D10](D10_tracker.md)) from GitHub Issues; the docs build runs it first |

## 5. Writing a test

- Put it in the `tests/` folder that mirrors the module it tests.
- A test for a fixed defect is named after it (`..._bg062`) and the bug log entry
  names the test.
- A test that takes 4 s or more goes in `SLOW` in `tests/conftest.py`.
- A test that needs the private blade data carries a `skipif` whose reason
  names the catalogue; `tests/conftest.py` then marks it `reference`, so
  `pytest -m private_data` selects them.
- A new derived result gets a check in its R document's checks example, with an
  `assert` and a printed error, and a row in [V1](../v/V1_analytic_checks.md).
