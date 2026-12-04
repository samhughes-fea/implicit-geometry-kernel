# U5 · API stability

The kernel is pre-1.0 and stays on `0.9.x` while the public API settles. Within
that line, these rules hold.

## What is public

- Names in the `__all__` of the top-level package and of each subpackage
  (`blade`, `section`, `structure`, `sdf`, `mesh`, `extract`, `frames`,
  `catalogue`, `contract`, `integration`, `plotting`). These are the names the
  [API reference](../api/index.md) documents.
- Their call signatures, return types and documented behaviour.

Everything else is internal: modules not re-exported by a package, names starting
with `_`, and attributes reached through a package `__getattr__` for tests. They
can change in any release. A monkeypatch of an internal name must target the
module that uses it, which can move.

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
  existing ones, does not.
- Golden numbers (`tests/golden/sections.json`, `blade.json`) catch geometry that
  moves without a changelog entry.
- The docs build runs with `-W`, so a public name whose docstring does not render
  fails CI.

## Currently deprecated

| Name | Use instead | Goes in |
|------|-------------|---------|
| The ruled-strip shell mesher: `shell_mesh(method="ruled")`, a mesh sized by `n_span`, `h_over_c`, `region_h` or `refine` or by no size, and the `"auto"` fallback where the partition mesher refuses; with it the short region names (`cap_su`, `te_su`, `web_0`, ...) | `shell_mesh(geo, h=...)` (the partition mesher) | 0.9.9 |
| `mesh.gmsh.mesh_shell`, `mesh.gmsh.write_shell_msh` (Gmsh over the old template strips) | `mesh.gmsh.mesh_partitions` | 0.9.9 |
| `Airfoil.contour_points`, `to_sdf`, `with_thickness`, `with_te_thickness`, `blend`, `cylinder_to_airfoil`, `interpolate_by_thickness` and `AirfoilSDF.from_airfoil` without `spacing` (uniform in x) | pass `spacing="uniform"` to keep it, or `spacing="cosine"` (the new default) | default changes in 0.9.9 |
| `pivot_fraction` on `SectionSpec`, `SectionSpec.from_kwargs`, `SectionSample` and a `section(z)` mapping; `pivot_fraction=` in the `frames` NACA/S/B transforms, `section.midlines.export` and `plotting.rotated_naca_grid_to_section_plot_axes`; `frames.PIVOT_FRACTION_DEFAULT`; `MultiCellSection(pitch_fraction_of_chord_from_le=)` | `pitch_axis` (`frames.PITCH_AXIS_DEFAULT`) | 0.9.9 |
| `blade.reference_axis_frames` without `frame` (the projected frame) | pass `frame="projected"` to keep it, or `frame="rmf"` (the new default, decision 0024) | default changes in 0.9.9 |
| `write_windio(geo)` without `version` (the windIO 1.x-style `outer_shape_bem` block) | pass `version="2.0"` for a windIO 2.0 document (the new default), or `version="1"` to keep the old block until it goes | default changes in 0.9.10, `"1"` goes then |

A row stays until the release in "Goes in" removes it. Every deprecated path
warns with a `DeprecationWarning` that names that release.

```{toctree}
:hidden:

U5_stability/migrating
U5_stability/changelog
```
