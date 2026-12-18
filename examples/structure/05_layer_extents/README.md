# 05 · Layer extents and sub-partitions

Named plies that stack on a band of one partition, and bands that step a property,
with every node on the one mid-surface
([decisions 0016](../../../docs/decisions/0016-property-only-sub-partitions.md),
[0028](../../../docs/decisions/0028-layer-extents.md) and
[0036](../../../docs/decisions/0036-position-through-the-wall.md)). `LayerExtent` and
`SubPartition` say where; `shell_mesh(..., sub_partitions=...)` puts mesh lines at
their edges; `assign_layer_extents`, `apply_layer_extents` and
`assign_sub_partitions` set the element properties; `point_layers` reads a stack at
points of a cut. The calls are in the [mesh guide](../../../docs/u/U7_packages/mesh.md).
Which material a ply is stays with the ply book.

![Ply windows, the cap's mesh coloured by stack, each ply's footprint and the stack through the wall](figures/layer_extents.png)

```bash
python examples/structure/05_layer_extents/layer_extents.py
```

## Checks

| # | Result | Source | Value |
|---|---|---|---|
| 1 | The plies are valid and drop at the interior span ends | `check_layer_extents`, `drop_stations` | 1.9, 2.6, 3.3, 4.0 m |
| 2 | Ply edges are mesh lines | decision 0028 | 0 of 279 covered elements straddle an edge; 56 on a plain mesh |
| 3 | Innermost-first stacking, outer plies stop first; footprints equal the patch integral | (R8.19) | relative -1.9e-4 to -2.9e-4 at h = 0.15 m |
| 4 | Applied plies keep each skin element's outer face; nodes do not move | decision 0036 | exact |
| 5 | A sub-partition steps thickness inside its window only | decision 0016 | 15 elements at 10 mm, the rest unchanged |

↑ [structure examples](../README.md)
