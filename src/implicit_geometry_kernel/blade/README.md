# blade

Airfoils, stations, loft, cuts, shell graph.

**Import:** `implicit_geometry_kernel` (root barrel) or `.blade`.

↑ [package](../README.md) · [docs](../../../docs/u/U7_packages/blade.md) ·
[examples](../../../examples/blade/README.md) · [tests](../../../tests/blade/README.md)

Key types: `Airfoil`, `Station`, `BladeGeometry`, `BladeConcept`, `SectionCut`, `shell_graph`,
`LockedLoftPlan`, `resample_locked`, `shell_loft_zones`.
`section_at(z)` calls `SectionGeometry` and returns a `SectionCut`.
In-memory object graph: [docs/blade](../../../docs/u/U7_packages/blade.md#in-memory-objects).
Names: [glossary](../../../docs/u/U9_glossary.md).
Concepts (`BladeConcept`, LC/LE/PA web positions): [concepts](concepts/).
