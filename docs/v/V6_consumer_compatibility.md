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

The `consumers` job of `consumers.yml` (every push to `main` and pull requests labelled
`full-ci`) runs it for every package listed in
[`.github/consumers.json`](../../.github/consumers.json) (section 5). The kernel's
source and tests name no consumer (AGENTS.md, rule 16); the list lives only in
that file and in this document. The maintainer approved turning the job on
(2026-12-01) and moved the list from a repository variable into the file
(2026-12-04).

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

- the test passes `method="ruled"` to keep the names it expects (until 0.9.9,
  which removed that mesher), or reads the partition names; or
- the kernel gives both meshers one set of region names, or maps the old names to
  the new.

The maintainer chose the first (2026-12-01, decision 0020): the kernel keeps one
naming scheme, the partition names, and shell-fem#33 moves the test to them. Plan
row G21 is closed.

## 4. What is not checked

- **Packages not listed.** Only the public siblings above were run. A private
  caller is checked by its own owner with `check_consumer.py`.
- **Release pins.** Each package pins a kernel release; this check runs them
  against `main` on purpose, to see a break before it is released.
- **Results.** A consumer test that passes says the call still works, not that
  its numbers are unchanged. The kernel's numbers are pinned by
  [V4](V4_golden_numbers.md).

## 5. The consumer list

[`.github/consumers.json`](../../.github/consumers.json) lists each consumer as
`{"name", "repo", "ref", "setup", "pytest"}`. A change to it goes through a pull
request, so it is reviewed and has history; no repository variable or secret is
involved. Each entry installs what the consumer's own CI installs, except the
kernel, which is this checkout. An entry holds no version pins: its `setup`
installs the consumer's own requirements files, so a pin moves in the
consumer's pull request and never goes stale here. Keep the kernel out of the
files `setup` installs, or it replaces this checkout. Every listed package is
public, so the job checks them out with `github.token`; a private package is
checked by its own owner (section 4).
