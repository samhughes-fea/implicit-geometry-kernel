<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel`, top-level modules

implicit_geometry_kernel — geometry of blade and wing cross-sections.

7 modules, 1,540 lines, 59 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel`

implicit_geometry_kernel — geometry of blade and wing cross-sections. Package, 99 lines, [source](../../../src/implicit_geometry_kernel/__init__.py).

## `implicit_geometry_kernel._deprecation`

Deprecation shims (renamed arguments, fields and module names, deprecated callables) for one release (standard library only, so any layer may import it). Module, 149 lines, [source](../../../src/implicit_geometry_kernel/_deprecation.py).

| Name | Kind | Summary |
|---|---|---|
| `renamed_argument` | function | Return `new_value`, or `old_value` with a warning when only the old name was given. |
| `renamed_dataclass_field` | function | Accept `old=` in `cls(...)` and read `obj.old`, both warning, for a field renamed to `new`. |
| `renamed_module_attribute` | function | A module `__getattr__` that serves each old name in `renames` with a warning. |
| `deprecated` | function | Mark a function or class as deprecated: calling it (or building the class) warns. |
| `deprecated_exports` | function | A package `__getattr__` serving names that left its `__all__`, each with a warning. |

## `implicit_geometry_kernel._env`

Environment settings of the kernel: `IGK_<NAME>`. Module, 27 lines, [source](../../../src/implicit_geometry_kernel/_env.py).

| Name | Kind | Summary |
|---|---|---|
| `env_source` | function | The variable that sets `name` and its value: `IGK_<name>`, else `None`. |
| `env_setting` | function | The value of `IGK_<name>`, else `default`. |
| `env_flag` | function | Whether `IGK_<name>` is `1`, `true` or `yes`. |

## `implicit_geometry_kernel._numeric`

Exact handling of the degenerate cases of small geometric divisions (decision 0048, plan RB7). Module, 286 lines, [source](../../../src/implicit_geometry_kernel/_numeric.py).

| Name | Kind | Summary |
|---|---|---|
| `segment_param` | function | Foot parameter `num / den` of a point on segments, `0` on a zero-length segment. |
| `unit_rows` | function | Each row of `v` (last axis) divided by its length; a zero-length row raises. |
| `offset_measure` | function | Length or area at offset `q` per unit of the reference: `det(1 - q S)`. |
| `offset_moments` | function | Moments through a layer of the offset measure: `int q^k det(1 - q S) dq`. |
| `parse_number` | function | The finite decimal number `text` spells, or `None` if it spells none. |
| `feet_where_it_stops` | function | The web feet the first and last pair of a cap's bond stand for, `None` where the cap does not stop in a web (BG-317). |
| `only_past_the_foot` | function | Whether a bond runs from a web's foot to the projection of a cap's end that stops in that web: no cap is there (BG-317). |
| `outer_graph` | function | A curve in the plane as a y(x) table: x increasing, one y per x. |

## `implicit_geometry_kernel.profiling`

Optional section_geometry profiling (`IGK_PROFILE=1`). Module, 422 lines, [source](../../../src/implicit_geometry_kernel/profiling.py).

| Name | Kind | Summary |
|---|---|---|
| `profiling_enabled` | function | Whether `IGK_PROFILE` turns profiling on (`1`, `true` or `yes`). |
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

## `implicit_geometry_kernel.provenance`

One provenance record for every kernel product and file (decision 0047). Module, 458 lines, [source](../../../src/implicit_geometry_kernel/provenance.py).

| Name | Kind | Summary |
|---|---|---|
| `ProvenanceEvent` | class | One place where the kernel departed from its input. |
| `ProvenanceEvent.to_dict` | method |  |
| `ProvenanceEvent.from_dict` | method |  |
| `Provenance` | class | What made a kernel result (see the module docstring for each key). |
| `Provenance.to_dict` | method | The record as plain JSON types, keys in the documented order. |
| `Provenance.to_json` | method | `to_dict` as JSON text (`kwargs` go to `json.dumps`). |
| `Provenance.from_dict` | method | Read a record written by `to_dict`. |
| `Provenance.with_details` | method | A copy with `details` extended (later keys win). |
| `kernel_source` | function | `(git_sha, dirty)` of the kernel code that is running. |
| `dependency_versions` | function | Versions of Python, NumPy, SciPy, Shapely, Numba and GEOS (`None`: not installed). |
| `register_dependency` | function | Have every provenance record carry the version of a library a package loads itself. |
| `register_tolerance` | function | Have every provenance record carry a tolerance that a package holds as process state. |
| `environment_settings` | function | Every environment variable named in `ENVIRONMENT_PREFIXES` that is set now. |
| `collect_provenance` | function | A `Provenance` for `product` made now, in this process. |
| `write_sidecar` | function | Write `record` as `<path stem>.provenance.json` beside `path`; return the sidecar path. |
| `windio_comment` | function | The windIO `comments` text that carries `record` (windIO allows no other extra key). |
| `read_provenance` | function | The `Provenance` a kernel file or document carries, or `None` if it has none. |
| `emit_event` | function | Record that the kernel departed from its input (no-op outside `capture_events`). |
| `blade_events` | function | The events met while a blade was read (for example a windIO pitch axis clipped). |
| `capture_events` | function | Collect the events emitted inside the block into the yielded list. |

## `implicit_geometry_kernel.tolerance`

One tolerance model for the kernel (plan row TM, decision 0041). Module, 99 lines, [source](../../../src/implicit_geometry_kernel/tolerance.py).

| Name | Kind | Summary |
|---|---|---|
| `Tolerances` | class | The kernel's tolerance classes (see the module docstring). |
| `Tolerances.coincident_at` | method | The coincidence tolerance for lengths of order `scale` (metres). |
| `Tolerances.with_` | method | A copy with some classes changed, e.g. `DEFAULT_TOLERANCES.with_(fidelity=1e-4)`. |
