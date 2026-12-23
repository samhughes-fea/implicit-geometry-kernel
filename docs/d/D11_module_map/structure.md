<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.structure`

Members of a thin-walled structure and how they combine (geometry only).

8 modules, 1,977 lines, 80 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.structure`

Members of a thin-walled structure and how they combine (geometry only). Package, 71 lines, [source](../../../src/implicit_geometry_kernel/structure/__init__.py).

## `implicit_geometry_kernel.structure.assembler`

Combine contributions into one structure. Module, 256 lines, [source](../../../src/implicit_geometry_kernel/structure/assembler.py).

| Name | Kind | Summary |
|---|---|---|
| `StructureError` | class | The contributions do not describe a valid structure. |
| `WallThickness` | class | `T(points)`: the wall thickness at each point. |
| `WallThickness.up_to` | method | Thickness of the wall above stacked layer `n_layers` (0: partitions only). |
| `BranchField` | class | A branch's mid-surface restricted to `mask < 0`. |
| `BranchField.spec` | property |  |
| `Structure` | class | The assembled structure: every field a downstream tool needs. |
| `Structure.member_starts` | property | Stations inside the span where a branch starts. |
| `Structure.member_ends` | property | Stations inside the span where a branch ends. |
| `Structure.events` | property | Stations where the section topology changes: branch starts and ends. |
| `Structure.transverse_stations` | property | Stations of transverse members, in span order. |
| `Structure.forced_stations` | method | Every station a spanwise mesh must contain: events and transverse members. |
| `Structure.members_at` | method | Names of the wall, branch and region members present in the cut at `z`. |
| `StructureAssembler` | class | Runs the builders of a registry and assembles the result. |
| `StructureAssembler.assemble` | method |  |
| `assemble` | function | Combine `contributions` (all made with `ctx.table`) into a `Structure`. |

## `implicit_geometry_kernel.structure.builders`

Extension point: a builder turns design parameters into contributions. Module, 63 lines, [source](../../../src/implicit_geometry_kernel/structure/builders.py).

| Name | Kind | Summary |
|---|---|---|
| `BuildContext` | class | What every builder may use. |
| `MemberBuilder` | class | Builds one kind of member. |
| `MemberBuilder.build` | method | Return this builder's contributions; `prior` holds earlier builders' output. |
| `BuilderRegistry` | class | Builders in the order they run. |
| `BuilderRegistry.register` | method |  |
| `BuilderRegistry.run` | method |  |

## `implicit_geometry_kernel.structure.contributions`

What a structure is made of: four kinds of contribution. Module, 131 lines, [source](../../../src/implicit_geometry_kernel/structure/contributions.py).

| Name | Kind | Summary |
|---|---|---|
| `WallContribution` | class | Part of the wall. |
| `WallContribution.is_base` | property |  |
| `BranchContribution` | class | An internal member: mid-surface `mid` and material `region`. |
| `BranchContribution.present` | method | True when the member exists at station `z`. |
| `RegionContribution` | class | A volume with no mid-surface. |
| `RegionContribution.tag_field` | property |  |
| `TransverseContribution` | class | A member lying in the section plane at station `z` (rib, bulkhead, frame). |

## `implicit_geometry_kernel.structure.fibre_rule`

Fibre rules: how a layer's fibre direction is laid on the surface (decision 0051). Module, 150 lines, [source](../../../src/implicit_geometry_kernel/structure/fibre_rule.py).

| Name | Kind | Summary |
|---|---|---|
| `AlongDirection` | class | The fibre at `offset` radians from a global `direction` projected onto the surface. |
| `GeodesicFrom` | class | Tows that leave span `z0` at `angle` from E's `e1` and follow geodesics. |
| `check_fibre_rule` | function | Raise `TypeError` unless `rule` is `None` or one of the kernel's fibre rules. |
| `wrap_fibre_angle` | function | `angle` (rad) taken into `(-pi/2, pi/2]`: a fibre and its reverse are one direction. |

## `implicit_geometry_kernel.structure.laws`

Span laws: a scalar as a vectorised function of the spanwise coordinate `z`. Module, 680 lines, [source](../../../src/implicit_geometry_kernel/structure/laws.py).

| Name | Kind | Summary |
|---|---|---|
| `SpanLaw` | class | A scalar as a function of `z`. |
| `SpanLaw.at` | method | Value at one station. |
| `ThicknessLaw` | class | Thickness in metres at span `z` and chord fraction `s`. |
| `ThicknessLaw.from_span` | method |  |
| `ConstantLaw` | class | The same value everywhere. |
| `TableLaw` | class | Linear interpolation of knots, held constant beyond the first and last knot. |
| `UnderSampledSpanLaw` | class | PCHIP knots too sparse to resolve the law (decision 0014). |
| `SamplingReport` | class | Leave-one-out check of a PCHIP law's knots. |
| `SamplingReport.ok` | property | True when every leave-one-out error is within the tolerance. |
| `SamplingReport.worst` | property | Index of the knot with the largest leave-one-out error. |
| `SamplingReport.message` | method | One line naming the worst knot, its error and the tolerance. |
| `pchip_slopes` | function | Knot slopes of the Fritsch–Carlson shape-preserving cubic. |
| `spline_slopes` | function | Knot slopes of the C2 cubic spline with not-a-knot ends. |
| `check_pchip_sampling` | function | Leave-one-out test of whether knots are dense enough for PCHIP. |
| `PchipLaw` | class | Shape-preserving cubic (PCHIP) through knots, held constant beyond the ends. |
| `PchipLaw.derivative` | method | First (`order=1`) or second (`order=2`) derivative in z; zero outside the knots. |
| `CubicSplineLaw` | class | C2 cubic spline (not-a-knot ends) through knots, held constant beyond the ends. |
| `CubicSplineLaw.derivative` | method | First (`order=1`) or second (`order=2`) derivative in z; zero outside the knots. |
| `ThicknessField` | class | Thickness in metres over one partition's (t, z) patch (decision 0014). |
| `ThicknessField.from_span` | method | A field constant across the partition, following `law(z)` along the span. |
| `GridThickness` | class | Thickness on a (t, z) grid: linear across t, linear or PCHIP along z. |
| `ScaledLaw` | class | `factor * law(z) + shift`. |
| `SumLaw` | class | `a(z) + b(z)`, for example skin plus cap for a partition's full thickness. |
| `ProductLaw` | class | `a(z) * b(z)`, for example a chord fraction times the chord. |
| `as_law` | function | A law unchanged, or a number as a `ConstantLaw`. |

## `implicit_geometry_kernel.structure.layer_extent`

Layer extents: named layers that stack on a band of one partition (decision 0028 amending 0016). Module, 256 lines, [source](../../../src/implicit_geometry_kernel/structure/layer_extent.py).

| Name | Kind | Summary |
|---|---|---|
| `LayerExtent` | class | One named layer on a band of one host partition. |
| `LayerExtent.band` | property | The extent as a sub-partition band (its mesh lines and window tests). |
| `LayerExtent.varies_in_t` | property | True when an end of `t_range` follows `z` (a span law or an inset). |
| `LayerExtent.has_insets` | property | True when an end of `t_range` is an `Inset` not yet resolved. |
| `LayerExtent.t_window` | method | `(t0, t1)` at span `z`; see `SubPartition.t_window`. |
| `LayerExtent.contains` | method | True where `(t, z)` lies in the extent (edges included). |
| `LayerExtent.thickness_at` | method | Layer thickness in metres at `(t, z)`. |
| `check_layer_extents` | function | Problems with a set of layer extents: duplicate names, and one key twice in one stack. |
| `DropStation` | class | A span position where layer extents start or stop, with their layer keys. |
| `drop_stations` | function |  |
| `drop_stations` | function |  |
| `drop_stations` | function | Sorted span positions where a layer extent starts or stops, strictly inside `(z_min, z_max)`. |

## `implicit_geometry_kernel.structure.subpartition`

Authored sub-partitions: bands of a partition that step properties (decision 0016). Module, 370 lines, [source](../../../src/implicit_geometry_kernel/structure/subpartition.py).

| Name | Kind | Summary |
|---|---|---|
| `Inset` | class | A band edge given in metres along its host, not in normalised arc length (decision 0031). |
| `Inset.t_at` | method | `t` at span `z` on a host of arc length `length` (metres; broadcast with `z`). |
| `resolve_t_range` | function | `t_range` with each `Inset` end turned into a `TableLaw` of `z`. |
| `SubPartition` | class | A band of one host partition with its own thickness and eccentricity. |
| `SubPartition.varies_in_t` | property | True when an end of `t_range` is a `SpanLaw` of `z` or an `Inset`. |
| `SubPartition.has_insets` | property | True when an end of `t_range` is an `Inset` not yet resolved against the geometry. |
| `SubPartition.t_window` | method | `(t0, t1)` at span `z` (broadcast), clipped to `[0, 1]`. |
| `SubPartition.contains` | method | True where `(t, z)` lies in the band (edges included). |
| `SubPartition.overlaps` | method | True when both bands lie on one host and share more than an edge in t and in z. |
| `SubPartition.thickness_at` | method | Band thickness in metres at `(t, z)` (broadcast). |
| `check_sub_partitions` | function | Problems with a set of sub-partitions: duplicate names and overlaps on one host. |
