<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.extract`

In-plane geometry extractors: polylines and feature curves, not meshes.

3 modules, 279 lines, 4 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.extract`

In-plane geometry extractors: polylines and feature curves, not meshes. Package, 24 lines, [source](../../../src/implicit_geometry_kernel/extract/__init__.py).

## `implicit_geometry_kernel.extract.curves`

Spanwise feature-curve locators and trailing-edge classification. Module, 142 lines, [source](../../../src/implicit_geometry_kernel/extract/curves.py).

| Name | Kind | Summary |
|---|---|---|
| `locate_shell_vertex` | function | XYZ of a `ShellVertexId` at each `z`. |
| `feature_curve` | function | Trace a spanwise feature. |
| `classify_trailing_edge` | function | `sharp` if the TE is a point; `blunt` if a finite edge remains. |

## `implicit_geometry_kernel.extract.marching`

Marching squares on an `SDFNode` at fixed `z`, then Newton onto `phi = 0`. Module, 113 lines, [source](../../../src/implicit_geometry_kernel/extract/marching.py).

| Name | Kind | Summary |
|---|---|---|
| `extract_zero_loops` | function | Closed polylines `(M, 3)` of `phi = 0` in `(xmin, xmax, ymin, ymax)` at `z`. |
