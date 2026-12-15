<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel`, top-level modules

implicit_geometry_kernel — geometry of blade and wing cross-sections.

4 modules, 718 lines, 27 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel`

implicit_geometry_kernel — geometry of blade and wing cross-sections. Package, 112 lines, [source](../../../src/implicit_geometry_kernel/__init__.py).

## `implicit_geometry_kernel._deprecation`

Deprecation shims (renamed arguments, fields and module names, deprecated callables) for one release (standard library only, so any layer may import it). Module, 123 lines, [source](../../../src/implicit_geometry_kernel/_deprecation.py).

| Name | Kind | Summary |
|---|---|---|
| `renamed_argument` | function | Return `new_value`, or `old_value` with a warning when only the old name was given. |
| `renamed_dataclass_field` | function | Accept `old=` in `cls(...)` and read `obj.old`, both warning, for a field renamed to `new`. |
| `renamed_module_attribute` | function | A module `__getattr__` that serves each old name in `renames` with a warning. |
| `deprecated` | function | Mark a function or class as deprecated: calling it (or building the class) warns. |

## `implicit_geometry_kernel.profiling`

Optional section_geometry profiling (`SECTION_GEOMETRY_PROFILE=1`). Module, 421 lines, [source](../../../src/implicit_geometry_kernel/profiling.py).

| Name | Kind | Summary |
|---|---|---|
| `profiling_enabled` | function | Whether `SECTION_GEOMETRY_PROFILE` turns profiling on (`1`, `true` or `yes`). |
| `SdfProfilingStats` | class | Thread-local-friendly counters for section_geometry hot paths. |
| `SdfProfilingStats.to_dict` | method |  |
| `get_stats` | function | This thread's profiling counters, or `None` when profiling is off. |
| `reset_stats` | function | Start fresh counters for this thread and return them, or `None` when profiling is off. |
| `timed_block` | function | Context manager that adds the wall time of its block to the counter `name`. |
| `timed_stage` | function | Time a named stage into `sink` and, when enabled, into profiling extras. |
| `record_grid_eval` | function | Count one SDF grid evaluation of `n_points` points. |
| `record_sdf_polygon` | function | Count one polygon SDF evaluation of `n_points` points taking `elapsed_s` seconds. |
| `StageSlot` | class | Measures recorded before a stage ends. |
| `StageSlot.set` | method |  |
| `StageSlot.snapshot` | method |  |
| `StageReport` | class | One finished stage. |
| `report_stage` | function | Emit one stage report. |
| `stage` | function | Time `name` and report it when the block ends. |
| `StageCollector` | class | Handler that gathers every `blade.stage` report into one list. |
| `StageCollector.emit` | method |  |
| `StageCollector.take` | method | Return the reports gathered so far and clear the list. |
| `collecting` | function | Attach a collector to `blade.stage` for the duration of the block. |
| `fold_reports` | function | One value per stage name. |

## `implicit_geometry_kernel.tolerance`

One tolerance model for the kernel (plan row TM, decision 0041). Module, 62 lines, [source](../../../src/implicit_geometry_kernel/tolerance.py).

| Name | Kind | Summary |
|---|---|---|
| `Tolerances` | class | The kernel's tolerance classes (see the module docstring). |
| `Tolerances.coincident_at` | method | The coincidence tolerance for lengths of order `scale` (metres). |
| `Tolerances.with_` | method | A copy with some classes changed, e.g. `DEFAULT_TOLERANCES.with_(fidelity=1e-4)`. |
