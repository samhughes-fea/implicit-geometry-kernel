# Tolerances, profiling and deprecation helpers

↑ [docs](../../README.md) · [module map](../../d/D11_module_map/top_level.md)

Three small modules at the top of the package that every other package may use.

## Tolerances

`implicit_geometry_kernel.tolerance` is the kernel's one tolerance model (plan row TM,
[decision 0041](../../decisions/0041-a-section-is-a-probe-of-one-blade-field.md)).
Every comparison falls in one class, and each class has one value:

| Class | Default | Means |
|---|---|---|
| `coincident` | `1e-9` | two lengths, points or parameters are the same, as a fraction of a length scale |
| `collinear` | `1e-10` | a cross product of unit vectors is zero |
| `parameter` | `1e-9` | two normalised parameters (`t`, `u`, span keys) are the same |
| `solve` | `1e-6` | a Newton or bisection solve has converged |
| `gap` | `1e-4` | a geometric gap is closed (chained runs, merged arc positions) |
| `fidelity` | `1e-3` m | the blade field is within this of the section builder on every structural line |

`DEFAULT_TOLERANCES` is the `Tolerances` the library uses;
`DEFAULT_TOLERANCES.with_(fidelity=1e-4)` makes a changed copy and
`coincident_at(scale)` scales the coincidence class to a length. Older code still has
bare literals; `tests/test_tolerance_model.py` counts them and fails when the count
grows.

## Profiling

`implicit_geometry_kernel.profiling` times the section and blade pipelines without
changing them. `SECTION_GEOMETRY_PROFILE=1` turns on the SDF counters
(`timed_block`, read with `get_stats` as `SdfProfilingStats`, cleared with `reset_stats`). Wall-clock stages report on the
`blade.stage` logger; attach a `StageCollector` to fold them into one record of
seconds, CPU seconds and a few measures per stage. [U6](../U6_limitations_performance.md)
quotes the timings.

## Deprecation helpers

`implicit_geometry_kernel._deprecation` is private: the shims that let a public name
change with one release of warning ([API stability](../U5_stability.md)).
`deprecated` wraps a callable, `renamed_argument` takes an old keyword,
`renamed_dataclass_field` an old field and `renamed_module_attribute` an old module
name. Each warns with a `DeprecationWarning` that names the release removing the old
name. No public name is in a renaming deprecation today, so they are unused until the
next one.
