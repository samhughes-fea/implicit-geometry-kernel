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
repository variable `CONSUMER_REPOS`; the job is skipped while it is empty, and
the check is then run by hand, as below. The kernel's source and tests name no
consumer (AGENTS.md, rule 16); the list lives only in the variable and in this
document. The maintainer approved turning the job on (2026-12-01); the value to
set is in section 5.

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

## 5. Turning the job on

Set the repository variable `CONSUMER_REPOS` (Settings, Secrets and variables,
Actions, Variables) to the JSON below. Each entry installs what the consumer's own
CI installs, except the kernel, which is this checkout. All three packages are
public, so the job needs no `CONSUMER_TOKEN`; add one (a read-only token) only if
a private package is listed.

```json
[
  {
    "name": "shell-fem",
    "repo": "samhughes-fea/shell-fem",
    "ref": "main",
    "setup": "sudo apt-get update && sudo apt-get install -y calculix-ccx libglu1-mesa && pip install \"laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.2.0\" scipy pytest gmsh matplotlib",
    "pytest": "--durations=10"
  },
  {
    "name": "anisotropic-section-model",
    "repo": "samhughes-fea/anisotropic-section-model",
    "ref": "main",
    "setup": "pip install \"laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.3.0\" scipy matplotlib pyyaml pytest && pip install --no-deps \"shell-fem @ git+https://github.com/samhughes-fea/shell-fem@ade2b801ee5428568ee56af4174281ece9e57e6a\"",
    "pytest": "--durations=10"
  },
  {
    "name": "1d-fem",
    "repo": "samhughes-fea/1d-fem",
    "ref": "main",
    "setup": "pip install -r consumer/requirements/ci.txt -r consumer/requirements/sections.txt",
    "pytest": "tests -n auto --durations=10"
  }
]
```

- **shell-fem** runs its full suite, with CalculiX and the Gmsh runtime from apt
  as its own CI installs them.
- **anisotropic-section-model** runs its full suite; shell-fem comes in at the commit
  its CI pins, without dependencies, as its own CI installs it.
- **1d-fem** runs its full suite in parallel (`-n auto`), as its own CI does.

Dry run of these entries on 2026-12-01 (kernel `main` at 6834b1b, Python 3.13,
four cores, each package at the head of its `main`, every step of the job run by
hand except the apt install):

| Package | Result | Time |
|---|---|---|
| shell-fem | 289 passed, 3 skipped, 1 xfailed, **1 failed** (`test_sets_and_normals`, the G21 break, fixed by shell-fem#33); `tests/test_gmsh.py` left out locally for want of `libGLU`, which the apt step installs | 8 min |
| anisotropic-section-model | 326 passed, 17 skipped | 6.5 min |
| 1d-fem | 936 passed, 14 skipped | 18 min |

A consumer's failing test then shows on the pull request that caused it. The job
is not a required check, so a break shows without blocking the merge; the
maintainer decides whether the kernel or the consumer moves.
