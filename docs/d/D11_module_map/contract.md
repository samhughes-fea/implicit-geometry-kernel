<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.contract`

The geometry hand-off types that downstream mesh and section models consume.

5 modules, 303 lines, 8 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.contract`

The geometry hand-off types that downstream mesh and section models consume. Package, 14 lines, [source](../../../src/implicit_geometry_kernel/contract/__init__.py).

## `implicit_geometry_kernel.contract.cell_wall_loop`

CellWallLoop ============ FE-agnostic DTO for one void-cell **wall mid-surface** circuit (skin arc + web closures) produced by `section_geometry`. Module, 60 lines, [source](../../../src/implicit_geometry_kernel/contract/cell_wall_loop.py).

| Name | Kind | Summary |
|---|---|---|
| `CellWallLoop` | class | Closed wall mid-surface loop for one multicell void bay. |
| `CellWallLoop.is_closed` | method |  |

## `implicit_geometry_kernel.contract.errors`

Shared error types for the section geometry/mesh contract. Module, 50 lines, [source](../../../src/implicit_geometry_kernel/contract/errors.py).

| Name | Kind | Summary |
|---|---|---|
| `InfeasibleSectionGeometry` | class | The requested section cannot be realised at these thicknesses. |

## `implicit_geometry_kernel.contract.laminate_offset_region`

Named skin-loop partitions that need a constitutive laminate OFFSET. Module, 34 lines, [source](../../../src/implicit_geometry_kernel/contract/laminate_offset_region.py).

| Name | Kind | Summary |
|---|---|---|
| `LaminateOffsetRegion` | class | Cap (or later doubler) footprint on the conformal skin mid. |
| `LaminateOffsetRegion.id` | property |  |

## `implicit_geometry_kernel.contract.shell_midline_strip`

ShellMidlineStrip ================= FE-agnostic DTO carrying one subcomponent's mid-surface locus and thickness for handoff from `section_geometry` to a shell mesh builder. Module, 145 lines, [source](../../../src/implicit_geometry_kernel/contract/shell_midline_strip.py).

| Name | Kind | Summary |
|---|---|---|
| `StripBond` | class | Where a bonded strip (a spar cap) is attached to a host strip (a skin arc). |
| `ShellMidlineStrip` | class | Mid-surface strip for one SDF subcomponent; FE-kernel-agnostic. |
| `ShellMidlineStrip.arc_length_m` | method | Total polyline arc length in metres (twisted pitch-axis blade frame). |
