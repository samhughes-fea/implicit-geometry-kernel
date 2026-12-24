# Integration

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/integration/README.md) ·
[examples](../../../examples/integration/README.md) ·
[tests](../../../tests/integration/README.md)

Area and second-moment integrals of planar regions. Two backends share the same
products: Green’s theorem (shoelace) on closed polygons, and adaptive quadtree
quadrature on signed-distance solids.

**Import:** `implicit_geometry_kernel.integration`

Inside, the two methods are two directories: `integration/boundary/` (shoelace,
Green's theorem, offset families, thin walls) and `integration/area/` (the
quadtree). Neither imports the other, so a result of one can be checked against
the other; `scripts/check_doors.py` fails if that changes.

The derivations of every integral below, with their limits and checks, are in
[R7 · Section properties by quadtree and shoelace integration](../../r/R7_section_properties.md).
Known defects are in the [integration bug log](../../d/D7_bug_log/integration.md).

Numbered example: [quadtree vs shoelace](../../../examples/integration/01_quadtree_vs_shoelace/).
[Section properties](../../../examples/section/02_section_properties/) and
[signed-distance CSG](../../../examples/sdf/01_signed_distance_csg/) also exercise the
package.

## Paths

| Path | Domain |
|---|---|
| `section_properties_S` / `ring_sums_S` | Closed polygons (Green / shoelace) |
| `build_root_quadtree`, `section_properties_from_quadtree` | SDF solids, adaptive mesh |
| `build_area_mesh_2d` | Debug and visualisation meshes (`retain_mesh`) |

The gated section product `"properties"` uses these backends. Example 09
`csg_mesh/` occupancy and property panels use the same `build_shared_quadtree`
mesh. That is the kernel station/CSG mesh; it is not a shell-mesh product.
Wall strips remain `ShellMidlineStrip`. Optional extra `[mesh]` (`gmsh`) is
unadvertised convenience.

Formulae: [shoelace.md](../../r/R7_section_properties/shoelace.md).

```mermaid
flowchart LR
  Poly[ClosedPolygon] --> Shoe[ring_sums_S]
  SDF[SignedDistance] --> QT[QuadtreeQuadrature]
  Shoe --> Props[area_centroid_I]
  QT --> Props
```

## See also

- [sdf](sdf.md) — fields being integrated (`SDFGrid` is not this product)
- [section](section.md) — gated `properties_map`
