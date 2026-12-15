# Contract

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/contract/README.md) ·
[examples](../../../examples/contract/README.md) ·
[tests](../../../tests/contract/README.md)

The small, solver-agnostic records a section hands to the models downstream of the
kernel, and the one error type they all share. Nothing here computes geometry; the
section and blade packages fill these records.

**Import:** `implicit_geometry_kernel.contract` (not on the kernel root). Every
module and name is in the [module map](../../d/D11_module_map/contract.md); field by
field, the records are specified in [U8 · Data contract](../U8_data_contract.md).

| Name | Carries |
|---|---|
| `ShellMidlineStrip` | one subcomponent's mid-surface polyline and thickness (skin arc, cap, web), with its `StripBond`s to the strips it meets |
| `StripBond` | where two strips are joined and how |
| `LaminateOffsetRegion` | a named skin-loop partition whose laminate sits off the mid-surface (cap on skin, [decision 0004](../../decisions/0004-cap-on-skin-mid-surface.md)), with its eccentricity |
| `CellWallLoop` | one closed cell: the wall mid-surface circuit of skin arcs and web closures |
| `InfeasibleSectionGeometry` | raised when a section cannot be built as asked; its message names the check that failed ([R10](../../r/R10_feasibility.md), [feasibility and drops](../U3_how_to/feasibility_and_drops.md)) |

[Example 01](../../../examples/contract/01_three_products_dtos/) builds a section and
reads all three products from it.
