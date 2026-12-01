# V6 · Consumer compatibility

## 1. Purpose

V1 to V5 check the kernel against what its results should be. This document checks
it against what its callers expect: that the public sibling packages built on the
kernel still pass their own tests when they import the kernel's `main` rather than
the release they pin. A change that keeps every golden number and analytic check
can still break a caller, by renaming a region, changing a default or tightening an
argument. The kernel's own suite cannot see that; only the callers' suites can.

## 2. How it runs

`python scripts/check_consumer.py PATH [PYTEST ARGS]` installs this checkout of the
kernel, installs the package at `PATH` without its dependencies, confirms the
package imports the kernel from this checkout, and runs the package's tests.

The `consumers` job of `tests.yml` runs it for every package listed in the
repository variable `CONSUMER_REPOS`. **That variable is not set, so the job is
skipped on every pull request.** Until it is set, the check is run by hand, as
below. The kernel's source and tests name no consumer (AGENTS.md, rule 14); the
list lives only in the variable.

## 3. Results

Run on 2026-12-01 against `main` at 914ca3d, on Python 3.13, with each package at
the head of its own `main`:

| Package | Commit | Tests run | Result |
|---|---|---|---|
| shell-fem | 87c36c6 | full suite | 287 passed, 4 skipped, 1 xfailed, **1 failed** (9 min) |
| anisotropic-section-model | d20d7a0 | the 6 test files that import the kernel | 89 passed, 1 skipped (8 min) |
| 1d-fem | bc87430 | the 6 test files that import the kernel | 29 passed, 5 skipped (19 min) |

### 3.1 The shell-fem failure

`tests/test_blade_from_kernel_mesh.py::test_sets_and_normals` meshes a blade with
`shell_mesh(geo, h=0.1)` and asks for the element set `cap_su`. Since the partition
mesher became the default for a mesh sized by `h` alone (decision 0015, #113), that
call returns the partition mesher's regions, which are named after the cut's
partitions (`spar_cap_suction_surface`, `shear_web_0`, ...). The ruled mesher's
short names (`cap_su`, `te_su`, ...) are no longer there, and the lookup fails.

The kernel's changelog recorded the switch of default but not the change of region
names that came with it, and the consumer job that would have caught it was off.
Either side can close it:

- the test passes `method="ruled"` to keep the names it expects, or reads the
  partition names; or
- the kernel gives both meshers one set of region names, or maps the old names to
  the new.

Which is a decision for the maintainer. By rule 19 a name a consumer has to
translate is a kernel to-do; it is recorded in the consumer adapter gaps table of
the plan doc.

## 4. What is not checked

- **Packages not listed.** Only the public siblings above were run. A private
  caller is checked by its own owner with `check_consumer.py`.
- **Release pins.** Each package pins a kernel release; this check runs them
  against `main` on purpose, to see a break before it is released.
- **Results.** A consumer test that passes says the call still works, not that
  its numbers are unchanged. The kernel's numbers are pinned by
  [V4](V4_golden_numbers.md).

## 5. Recommendation

Set `CONSUMER_REPOS` so the job runs on every pull request, with one entry per
package above. A consumer's failing test then shows on the pull request that
caused it.
