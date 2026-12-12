# U5 · API stability

The kernel is pre-1.0 and stays on `0.9.x` while the public API settles. Within
that line, these rules hold.

## What is public

- Names in the `__all__` of the top-level package and of each subpackage
  (`blade`, `section`, `structure`, `sdf`, `mesh`, `extract`, `frames`,
  `catalogue`, `contract`, `integration`, `plotting`, `tolerance`). These are the names the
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
| `write_windio(geo)` without `version` (the windIO 1.x-style `outer_shape_bem` block) | pass `version="2.0"` for a windIO 2.0 document (the new default), or `version="1"` to keep the old block until it goes | default changes in 0.9.10, `"1"` goes then |
| `BladeGeometry.write_mid_surfaces` | `mesh.write_mid_surfaces(mesh.shell_mesh(geo, h=...), path)` | 0.9.12 |
| `rib_face_polygons`, `rib_face_triangles`, `tip_closure_polygons`, `rib_cell_triangles_from_samples`, `ear_clip_ring` | the `rib` and `tip_closure` elements of `mesh.shell_mesh(geo, h=...)` | 0.9.12 |
| The strip loft: `loft_mapped_strips`, `align_event_polylines`, `LockedLoftPlan`, `resample_locked`, `shell_loft_zones`, `locked_mid_surface_patches`, `loft_signature`, `loftable_runs`, `ZonedShellTopology`, `zone_region_graphs` | `mesh.shell_mesh(geo, h=...)` | 0.9.12 |
| The station network: `station_network`, `station_network_from_meta`, `StationNetwork`, `feature_table_from_walls` | `ShellMesh.skeleton` and the partition names | 0.9.12 |
| Unused helpers: `spanwise_airfoil_label`, `emit_core_polygons`, `resolve_geometry_mode`, `plot_section_polyline`, `section_normal_2d`, `WallRegionGraph.signature_at` | nothing (no caller in the kernel or its consumers); `section_plot_axes` for plotting, `normal_2d_ccw` for a normal | 0.9.12 |
| `BladeGeometry(...)` without `trailing_edge` (the pinch, [decision 0030](../decisions/0030-trailing-edge-treatment.md)) | pass `trailing_edge="medial"` (the new default), or `trailing_edge="pinch"` to keep today's mesh | default changes in 0.9.12 |

A row stays until the release in "Goes in" removes it. Every deprecated path
warns with a `DeprecationWarning` that names that release.

```{toctree}
:hidden:

U5_stability/migrating
U5_stability/changelog
```
