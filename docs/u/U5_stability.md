# U5 · API stability

The kernel is pre-1.0 and stays on `0.9.x` while the public API settles. Within
that line, these rules hold.

## What is public

- Names in the `__all__` of the top-level package and of each subpackage
  (`blade`, `section`, `structure`, `sdf`, `mesh`, `extract`, `frames`,
  `catalogue`, `contract`, `integration`, `plotting`, `tolerance`, `provenance`,
  `archive`). These are the names the
  [API reference](../api/index.md) documents.
- Their call signatures, return types and documented behaviour.

Everything else is internal: modules not re-exported by a package, names starting
with `_`, and attributes reached through a package `__getattr__` for tests. They
can change in any release. Inside the kernel the same idea goes down every
directory level: each directory has a door that the code around it imports from
([decision 0053](../decisions/0053-a-door-at-every-directory-level.md)). Those inner
doors are stable for the kernel's own code, not for downstream packages. A monkeypatch of an internal name must target the
module that uses it, which can move.

## Tiers

Every public name has one tier, listed in
[`tiers.toml`](U5_stability/tiers.toml) and recorded in the API snapshot
(`tests/golden/api.json`, field `tier`).

| Tier | Meaning | Changing it |
|------|---------|-------------|
| stable | The products and the records they return (blade, section, shell mesh, windIO in and out, frames, SDF nodes, span laws, layer extents), and every name a downstream package imports | Frozen. A removal, an incompatible signature change or a move to a lower tier is a break: deprecate first, label the pull request `breaking`, remove after one released `0.9.x` |
| provisional | Public but still settling: the blade field and section jet until their contract is written, newer features (skeleton, joint angles, fibre paths, feasibility, design parameters), the legacy strip records, plotting | May change after one released `0.9.x` of `DeprecationWarning` |
| internal | Leaving the public API. Still importable for one release with a `DeprecationWarning`; the table in `tiers.toml` says what to use instead | Goes from `__all__` in the release after the warning |

`plotting.blade` is the examples' figure toolkit: it is not in `plotting.__all__` and has no tier, so it can change in any release (coverage finding D5).

New names start as provisional unless the pull request that adds them says why they
are stable. Promoting a name (provisional to stable) is not a break.

```{literalinclude} U5_stability/tiers.toml
:language: toml
```

## Changing a public name

1. Add the new name or behaviour. Adding is allowed in any release.
2. Keep the old name working for at least one released `0.9.x` with a
   `DeprecationWarning` that names the replacement and the release it goes in.
3. Remove it in a later `0.9.x` and list it under "Removed" in `CHANGELOG.md` and
   in [MIGRATING](U5_stability/migrating.md).

Bug fixes that change results (for example a corrected trailing-edge
classification) are not deprecations; they are listed in the changelog with the
bug-log entry.

## Checks

- `tests/test_snapshots.py` compares the call signatures of every name in the
  `__all__` of the top-level package and of each public subpackage listed above
  with `tests/golden/api.json`; a removed name, a changed parameter or a new
  required parameter fails it. A new name, or a new optional parameter after the
  existing ones, does not. Moving a stable name to a lower tier fails it too.
- The `api-freeze` workflow (`scripts/api_freeze.py`) compares a pull request's API
  snapshot with its base branch: removing, changing incompatibly or demoting a name
  that is stable on the base fails it unless the pull request carries the
  `breaking` label. Additions and changes to provisional or internal names pass.
- `tests/test_api_tiers.py` checks that every public name has exactly one tier,
  that the snapshot records it, and that every stable class and function has a
  docstring.
- `tests/test_docstring_sections.py` runs `scripts/check_docstrings.py`: every
  stable function, method and hand-written constructor lists each parameter
  under a NumPy-style `Parameters` section, and one that returns a value has
  `Returns` (or `Yields`). The scope is read from `tiers.toml` at run time, so a
  name promoted to stable is checked from then on. Problems that predate the
  check are listed in `docs/docstring-baseline.txt`, which only shrinks.
- `tests/test_doors.py` runs `scripts/check_doors.py` on the library's own imports:
  a directory without `__all__`, an import past a directory's door, an underscore
  name taken across a directory boundary, two siblings that import each other and
  a file over 1,000 lines are listed, and the list in `docs/door-baseline.txt` only shrinks (decision 0053).
- Golden numbers (`tests/golden/sections.json`, `blade.json`) catch geometry that
  moves without a changelog entry.
- The docs build runs with `-W`, so a public name whose docstring does not render
  fails CI.

## Currently deprecated

| Name | Use instead | Goes in |
|------|-------------|---------|
| `BladeGeometry(...)` without `trailing_edge` (the pinch, [decision 0030](../decisions/0030-trailing-edge-treatment.md)) | pass `trailing_edge="medial"` (the new default), or `trailing_edge="pinch"` to keep today's mesh | default changes in 0.9.15 |

| The section D renames of the API review: long frame names, frame-id constants, `rR_from_zL_scalars`, `integration.QuadTreeSpec`, `mesh.probe`, `blade.KINDS`, `blade.FOOT_KINDS`, `blade.windio_layer_extents`, the `SECTION_GEOMETRY_*` environment variables | the new names in [MIGRATING](U5_stability/migrating.md) and `[internal]` of `tiers.toml` | 0.9.17 |

| The internal tier of `tiers.toml` (helpers that left `__all__` in 0.9.15) | what `tiers.toml` and [MIGRATING](U5_stability/migrating.md) name for each | 0.9.17 |

A row stays until the release in "Goes in" removes it. Every deprecated path
warns with a `DeprecationWarning` that names that release.

```{toctree}
:hidden:

U5_stability/migrating
U5_stability/changelog
```
