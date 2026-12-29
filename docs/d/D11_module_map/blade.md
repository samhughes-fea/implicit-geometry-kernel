<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.blade`

Blades and wings: airfoils, spanwise stations, lofting and cut sections.

64 modules, 22,826 lines, 456 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.blade`

Blades and wings: airfoils, spanwise stations, lofting and cut sections. Package, 272 lines, [source](../../../src/implicit_geometry_kernel/blade/__init__.py).

## `implicit_geometry_kernel.blade.airfoil`

Airfoils: chord-normalised upper and lower surfaces. Module, 753 lines, [source](../../../src/implicit_geometry_kernel/blade/airfoil.py).

| Name | Kind | Summary |
|---|---|---|
| `Airfoil` | class | Airfoil from coordinates normalised by the chord (x from 0 at the LE to 1 at the TE). |
| `Airfoil.naca4` | method | NACA 4-digit section (for example `"0018"` or `"2412"`) with cosine spacing. |
| `Airfoil.naca5` | method | NACA 5-digit section (for example `"23012"`). |
| `Airfoil.naca6` | method | NACA 6-series family 63 or 64, thickness as a percent of chord. |
| `Airfoil.cst` | method | Kulfan CST section from upper and lower Bernstein weights (round LE, class `√x(1-x)`). |
| `Airfoil.ellipse` | method | Elliptical section (a circle for `thickness_ratio = 1`), as used at blade roots. |
| `Airfoil.surface` | method | y/c of the `"upper"` or `"lower"` surface at chord fractions `x_c`. |
| `Airfoil.turns_back` | method | Whether the side's x decreases somewhere along it (a nose drawn bending back). |
| `Airfoil.point` | method | `(x/c, y/c)` on the `"upper"` or `"lower"` side at parameter `u`. |
| `Airfoil.thickness` | method | Thickness distribution at chord fractions `x_c`. |
| `Airfoil.with_thickness` | method | Same camber line, thickness scaled about it so max t/c is `t_c`. |
| `Airfoil.with_te_thickness` | method | Flatback: ramp trailing-edge thickness to `te` (chord units) from the LE. |
| `Airfoil.blend` | method | Linear surface blend; `s = 0` is `a` and `s = 1` is `b`. |
| `Airfoil.cylinder_to_airfoil` | method | Named root law: `s = 0` is a circle matching t/c, `s = 1` is `airfoil`. |
| `Airfoil.interpolate_by_thickness` | method | Blend two foils in t/c: surfaces lerp by thickness, then rescale to `t_c`. |
| `Airfoil.from_selig` | method | Read Selig order (TE → upper → LE → lower → TE) from a `.dat` path or text. |
| `Airfoil.from_lednicer` | method | Read Lednicer order (upper LE→TE, then lower LE→TE) from a `.dat` path or text. |
| `Airfoil.contour_points` | method | Closed-contour vertices in Selig order, chord-normalised, shape `(2n - 1, 2)`. |
| `Airfoil.to_sdf` | method | Implicit polygon adapter at `chord` metres, `n` points per side. |
| `Airfoil.max_thickness` | property |  |

## `implicit_geometry_kernel.blade.bends`

The inner corner of a wall that bends more tightly than it is thick (R14 Section 3.2, BG-249). Module, 58 lines, [source](../../../src/implicit_geometry_kernel/blade/bends.py).

| Name | Kind | Summary |
|---|---|---|
| `inner_corner` | function | `(corner, back, ahead)`: where the inner faces of two runs that meet smoothly cross, or `None`. |

## `implicit_geometry_kernel.blade.cad`

Optional STEP export of mid-surface patches (extra `[cad]`, cadquery). Module, 56 lines, [source](../../../src/implicit_geometry_kernel/blade/cad.py).

| Name | Kind | Summary |
|---|---|---|
| `cadquery_available` | function | Whether `cadquery` can be imported (needed for STEP export). |
| `write_mid_surface_step` | function | Write lofted mid-surface patches as a STEP file. |

## `implicit_geometry_kernel.blade.concepts`

Blade concepts: catalogue token plus spanwise scheme, and web anchoring. Package, 42 lines, [source](../../../src/implicit_geometry_kernel/blade/concepts/__init__.py).

## `implicit_geometry_kernel.blade.concepts.concept`

`BladeConcept` / `SpanwiseScheme`: full-blade authoring compiled to loft kwargs. Module, 118 lines, [source](../../../src/implicit_geometry_kernel/blade/concepts/concept.py).

| Name | Kind | Summary |
|---|---|---|
| `catalogue_ribs` | function | `n_ribs` interior rib faces, evenly spaced between the root and the tip. |
| `SpanwiseScheme` | class | Typed list of spanwise extras already modeled on `BladeGeometry`. |
| `BladeConcept` | class | A catalogue token or parametric layout plus a spanwise scheme. |
| `BladeConcept.from_key` | method |  |
| `BladeConcept.to_geometry_kwargs` | method | The concept as `BladeGeometry` keyword arguments. |
| `BladeConcept.region_graph` | method | Compile this concept's layout to a keyed `WallRegionGraph`. |

## `implicit_geometry_kernel.blade.concepts.planform`

Planform CSV in and a windIO document out so a geometry round-trips. Module, 177 lines, [source](../../../src/implicit_geometry_kernel/blade/concepts/planform.py).

| Name | Kind | Summary |
|---|---|---|
| `read_planform_csv` | function | Read `z,chord,twist,pitch_axis,offset_x,offset_y[,airfoil]` rows. |
| `write_windio` | function | The blade's outer shape as a windIO document (a `dict`, ready for `yaml.safe_dump`). |

## `implicit_geometry_kernel.blade.concepts.web_anchoring`

Hard-coded web positions for catalogue LC / LE / PA anchoring. Module, 141 lines, [source](../../../src/implicit_geometry_kernel/blade/concepts/web_anchoring.py).

| Name | Kind | Summary |
|---|---|---|
| `PaRegions` | class | Planform blade-x bands for PA webs (metres from the pitch axis). |
| `PaRegions.primary` | property |  |
| `PaRegions.secondary` | property |  |
| `PaRegions.root_half_width` | property |  |
| `PaRegions.secondary_width` | property |  |
| `chord_fraction_from_pitch` | function | Chord fraction of a point `x_m` metres from the pitch axis, toward the TE. |
| `blade_x_le_te` | function | Blade-x of the chord LE and TE at a station (pitch axis at `x = 0`). |
| `pa_regions` | function | Primary = root LE/TE; secondary = root TE to max-chord TE. |
| `pa_web_x_from_pitch` | function | Uniform PA blade-x list of length `n_webs`. |
| `lc_web_fractions` | function | Authored LC chord fractions (hard-coded; remapped into local chord). |
| `le_web_offsets_m` | function | Authored LE offsets: catalogue fractions times the root chord (metres). |

## `implicit_geometry_kernel.blade.cut`

A cut section in the blade frame: wall midlines, cells and the merged mid-surface. Module, 335 lines, [source](../../../src/implicit_geometry_kernel/blade/cut.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionWall` | class | One wall midline of a cut section, in the kernel's Cartesian order `xyz` (B in swapped order, R1.11). |
| `SectionWall.xy` | property |  |
| `SectionWall.length` | property |  |
| `SectionWall.region` | property | The label without its part suffix: `"skin_suction_surface"` for `"skin_suction_surface:bay_0"`. |
| `SectionWall.lookup_keys` | property | Names a property (a laminate, an element count) is looked up by, most specific first. |
| `CellPolygon` | class | A closed cell of the section: its wall-midline polygon and the walls around it. |
| `SectionCut` | class | The section of a `BladeGeometry` at span position `z`. |
| `SectionCut.wall` | method | The wall with a given label. |
| `SectionCut.thin_wall_strips` | method | The walls as straight strips for `thin_wall_integrals`. |
| `SectionCut.integrals` | method | Thin-wall area, centroid and second moments of the cut's walls (R7.24). |
| `SectionCut.walls_of` | method | The walls of one kind. |
| `SectionCut.to_blade` | method | Blade-frame (x, y) of untwisted section coordinates measured from the pitch axis. |
| `SectionCut.mid_surface` | method | The section's walls as one graph of straight segments on their mid-surfaces. |
| `SectionCut.place_host_xy` | method | Blade-frame polyline of section-frame points on this cut (G9 solids). |
| `SectionCut.shell_graph` | method | Loftable shell: one wall loop (caps as partitions) plus web branches. |
| `SectionCut.solid_regions` | method | The exact solid of this cut as regions keyed by shell-graph partition (decisions 0032, 0040). |
| `SectionCut.key_points` | method | LE, TE, cap-edge vertices and web feet at this station. |

## `implicit_geometry_kernel.blade.cut_layers`

Layer extents on a section cut: the layer keys and thicknesses of each wall segment (decision 0028). Module, 483 lines, [source](../../../src/implicit_geometry_kernel/blade/cut_layers.py).

| Name | Kind | Summary |
|---|---|---|
| `CutLayerAssignment` | class | Per-segment laminate keys of a cut after placing layer extents. |
| `CutLayerAssignment.thickness` | method | Per segment, the sum of its layer thicknesses (0 where uncovered). |
| `CutLayerAssignment.intervals` | method | Per segment, its layers as intervals `(n0, n1)` of `n` through the wall (decision 0036). |
| `LayerShareRate` | class | How fast one layer's share of one segment or element changes with one of its edges. |
| `PointLayers` | class | The layers at points along one wall of a cut (decision 0036, per-point report). |
| `point_layers` | function | Layer keys, thicknesses and `n` intervals at points `t` of one wall of `cut`. |

## `implicit_geometry_kernel.blade.digest`

A content digest of the blade geometry a mesh was built from. Module, 71 lines, [source](../../../src/implicit_geometry_kernel/blade/digest.py).

| Name | Kind | Summary |
|---|---|---|
| `geometry_digest` | function | SHA-256 of the blade's shell graphs, transverse members and tip closure at `zs`. |

## `implicit_geometry_kernel.blade.feasibility`

Feasibility margins of a blade section, signed and in metres (decision 0033, rule 7). Module, 306 lines, [source](../../../src/implicit_geometry_kernel/blade/feasibility.py).

| Name | Kind | Summary |
|---|---|---|
| `FeasibilityMargin` | class | One limit at one span position. |
| `FeasibilityMargin.feasible` | property | True where the margin is not negative. |
| `FeasibilityMargins` | class | The margins of one section (`feasibility_margins`). |
| `FeasibilityMargins.worst` | property | The smallest margin, or `None` when there is none. |
| `FeasibilityMargins.feasible` | property | True when no margin is negative. |
| `FeasibilityMargins.of` | method | The margins of one limit. |
| `FeasibilityMargins.as_array` | method | The margins in order, metres (a design loop's constraint vector). |
| `inscribed_radius` | function | Radius of the largest circle inside the outline, metres. |
| `feasibility_margins` | function | Signed feasibility margins, metres, of the blade's section at span `z`. |
| `check_feasible` | function | `feasibility_margins`, refusing a section with a negative margin. |
| `feasibility_along_span` | function | `feasibility_margins` at each `z` of `zs`. |

## `implicit_geometry_kernel.blade.fibre_paths`

Fibre paths on a partition patch: geodesics and fixed-angle curves (plan W7). Module, 335 lines, [source](../../../src/implicit_geometry_kernel/blade/fibre_paths.py).

| Name | Kind | Summary |
|---|---|---|
| `FibrePath` | class | A sampled curve on a partition patch. |
| `across_station` | function | `u'` of geodesics past a crease along a station, `(n, 2)`, from `u'` before it. |
| `geodesic_path` | function | The geodesic from `(t0, z0)` that starts at `angle_deg` from the projected `axis`. |
| `fixed_angle_path` | function | The curve from `(t0, z0)` that holds `angle_deg` to the projected `axis` (R8.25). |

## `implicit_geometry_kernel.blade.fibre_rules`

Fibre rules evaluated on the blade's surface (decision 0051): one evaluator for the mesh and the section cuts. Module, 129 lines, [source](../../../src/implicit_geometry_kernel/blade/fibre_rules.py).

| Name | Kind | Summary |
|---|---|---|
| `fibre_rule_angles` | function | The fibre angle of `extent`'s rule at places on its host (decision 0051). |

## `implicit_geometry_kernel.blade.field`

The blade field: one 3D description between stations (decision 0041, plan CR7s and CR7). Module, 847 lines, [source](../../../src/implicit_geometry_kernel/blade/field.py).

| Name | Kind | Summary |
|---|---|---|
| `spline_derivatives` | function | Value, first and second `t` derivative of the not-a-knot cubic through `(t, y)` at `tq`. |
| `RunCurve` | class | One run of the shell graph at one station: its points and their arc parameter `t`. |
| `RunCurve.at` | method | `(n, 2)` points of the run at parameters `tq`; the run's own points at their own `t`. |
| `FieldEvent` | class | A topology event found by the field: the runs change between `z0` and `z1`. |
| `FieldEvent.z` | property |  |
| `FieldLocation` | class | Where points sit on the blade field (plan CR13): the inverse map of `X(run, t, z) + n N`. |
| `FieldLocation.distance` | property |  |
| `FieldReport` | class | How the field was built: its stations, the gap to the builder and the cost. |
| `FieldReport.max_gap` | property |  |
| `FieldReport.added` | property | Stations the refinement added to the defining ones. |
| `BladeField` | class | The blade as one field between stations (decision 0041). |
| `BladeField.cut` | method | The builder's cut at `z` (cached). |
| `BladeField.run_names` | method | The runs of the field at `z` (those of the bay holding it). |
| `BladeField.run_stations` | method | The unbroken run of the field's stations round `z` that carry run `name`. |
| `BladeField.events` | method | The topology events the field found (decision 0039), root to tip. |
| `BladeField.point` | method | `(n, 3)` points of run `name` at parameters `t` and span position `z`. |
| `BladeField.point_rate` | method | `(n, 2)` rate `d(x, y)/dz` of run `name` at fixed parameters `t` (decision 0041). |
| `BladeField.point_rate2` | method | `(n, 2)` second rate `d2(x, y)/dz2` of run `name` at fixed parameters `t`. |
| `BladeField.locate` | method | The inverse map of the field (plan CR13): each point's run, `t`, `z`, `s` and `n`. |
| `BladeField.jet_covariance` | method | First-order covariance of the section jet's thin-wall integrals at `s` (decision 0045). |
| `BladeField.region_covariance` | method | First-order covariance of every solid region's properties at `s` (plan CR9, decision 0045). |
| `BladeField.gauge` | method | The wall gauge of run `name` at `z`: linear between the bay's station cuts. |
| `BladeField.wall_distance` | method | Signed distance of 3D points from the blade's walls (plan CR11, decision 0041). |
| `BladeField.reference_frame` | method | The ply-angle reference frame of run `name` at `(t, z)` (decision 0046, plan CR16). |
| `BladeField.fibre_direction` | method | Unit fibre directions `(n, 3)` at `angle` radians from `e1` about `e3` (decision 0046). |
| `BladeField.gap` | method | The largest gap between the field and the builder at `z` over all runs, and its run. |
| `BladeField.bay_gap` | method | The gap measured for the bay holding `z` (the bound a probe at `z` reports). |
| `BladeField.derivative` | method | The field's derivative with respect to a named blade parameter (decision 0045, plan CR15). |
| `FieldDerivative` | class | `dX/dp` of a blade field for one named parameter (decision 0045). |
| `FieldDerivative.point` | method | `(n, 3)` `dX/dp` of run `name` at `(t, z)` (the `z` part is zero). |
| `FieldDerivative.point_error` | method | `(n, 3)` estimated error of `point`: `\|D_h - D_2h\| / 3` per component (R13.7). |
| `FieldDerivative.normal_velocity` | method | `V_n`, the in-plane normal velocity of run `name` at `(t, z)`, and its error (R13.3). |
| `FieldDerivative.jet` | method | Derivatives of the section jet at `s` on `plane` (`"z"` or `"normal"`, plan CR9). |

## `implicit_geometry_kernel.blade.foot_bands`

Sub-partitions at web feet: bond flanges, web feet and wedges (decision 0016). Module, 200 lines, [source](../../../src/implicit_geometry_kernel/blade/foot_bands.py).

| Name | Kind | Summary |
|---|---|---|
| `foot_sub_partitions` | function | Bands of `width` metres at every web foot (see the module docstring). |

## `implicit_geometry_kernel.blade.hosts`

Host widths and metric band edges (decision 0031). Module, 230 lines, [source](../../../src/implicit_geometry_kernel/blade/hosts.py).

| Name | Kind | Summary |
|---|---|---|
| `host_width` | function | Arc length in metres of the shell-graph run `host` at each span `z`. |
| `resolve_insets` | function | `bands` with every `Inset` end resolved at `zs`. |
| `region_of` | function | The region a partition is a piece of: `spar_cap_suction_surface` for `spar_cap_suction_surface:bay_0`. |
| `piece_map` | function | `(a, b)` with `t_region = a + b * t_piece` for `piece` among `runs`, or `None` if it is not there. |
| `extents_on` | function | The extents that reach partition `name`, each with `(a, b)`: its own `t` is `a + b * t` of the partition. |
| `check_rule_on_piece` | function | Raise if `extent`, hosted on a region, has a fibre rule that cannot be read on the region's `piece`. |
| `extents_at` | function | The `extents` whose span window holds `z`, before any inset is resolved (#288). |

## `implicit_geometry_kernel.blade.joints`

Joint angles along each web-to-skin junction (decision 0017). Module, 210 lines, [source](../../../src/implicit_geometry_kernel/blade/joints.py).

| Name | Kind | Summary |
|---|---|---|
| `JointAngles` | class | The angles of one web foot along the span. |
| `joint_angles` | function | In-plane, dihedral and roll angles of every web foot at stations `zs`. |
| `joint_issues` | function | Web feet whose dihedral lies outside `dihedral_range` (degrees), as messages. |

## `implicit_geometry_kernel.blade.loft`

Span loft: BladeGeometry, station interpolation, locked graph zones. Package, 17 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/__init__.py).

## `implicit_geometry_kernel.blade.loft.locked_loft`

Zone-locked loft of `ShellGraph` runs: held counts and shared partition vertices. Module, 54 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/locked_loft.py).

| Name | Kind | Summary |
|---|---|---|
| `arc_resample_open` | function | Open polyline resample that keeps both endpoints (`n >= 2`). |

## `implicit_geometry_kernel.blade.loft.loft`

Spanwise blade geometry: the implicit section geometry lofted between stations. Module, 819 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/loft.py).

| Name | Kind | Summary |
|---|---|---|
| `BladeGeometry` | class | A blade or wing lofted from stations, cut into thin-walled sections on demand. |
| `BladeGeometry.from_section` | method | Loft `section(z)` until the linear loft is within `tolerance` metres. |
| `BladeGeometry.from_concept` | method | Build from a `BladeConcept`. |
| `BladeGeometry.from_windio` | method | Build a blade from a windIO 2.x file or loaded document (decision 0027). |
| `BladeGeometry.concept` | property | Layout plus the spanwise extras already stored on this geometry. |
| `BladeGeometry.region_graph` | property | Authored wall regions and web span windows (`WallRegionGraph`). |
| `BladeGeometry.inputs` | property | The arguments this blade was built from, by name (a copy). |
| `BladeGeometry.with_inputs` | method | A new blade built from this one's arguments with `changes` applied. |
| `BladeGeometry.tip_closure_z` | property | Span position of the tip closure: the last station. |
| `BladeGeometry.tip_closure_thickness` | method | The tip closure's thickness: its own, or the skin thickness law at the tip. |
| `BladeGeometry.forced_stations` | method | Sorted unique member stations (ribs, stringer ends, ply drops and the ends of partial-span webs; mesh hint). |
| `section_at` | function | One-off cut: `BladeGeometry(stations, layout, skin_thickness, **options).section_at(z)`. |

## `implicit_geometry_kernel.blade.loft.loft_cut`

Interpolate, OML polyline and section_at for BladeGeometry. Module, 694 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/loft_cut.py).

| Name | Kind | Summary |
|---|---|---|
| `LoftCutMixin` | class | The section-cut half of `LoftGeometry`: cuts, morphs and span scalars at any `z`. |
| `LoftCutMixin.interpolate` | method | (chord, twist, pitch_axis, offset, (x, upper, lower)) interpolated at z. |
| `LoftCutMixin.interpolate_many` | method | `interpolate` for many `z`. |
| `LoftCutMixin.oml_polylines` | method | Closed outer mould lines at each `z`, shape `(n, p, 3)`. |
| `LoftCutMixin.oml_polyline` | method | Closed outer mould line in the blade frame at `z`, shape `(N, 3)`. |
| `LoftCutMixin.section_at` | method | The wall midlines, thicknesses, labels and cell loops of the section at z. |

## `implicit_geometry_kernel.blade.loft.loft_fields`

SDF oracles, query and size fields for BladeGeometry. Module, 432 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/loft_fields.py).

| Name | Kind | Summary |
|---|---|---|
| `LoftFieldsMixin` | class | The three-dimensional fields of `LoftGeometry`: outer mould line, cavity and wall mid-surface SDFs. |
| `LoftFieldsMixin.oml_sdf` | method | Exact 2-D polygon SDF of `oml_polyline(z)` at each point's own `z`. |
| `LoftFieldsMixin.cavity_sdf` | method | Inner mould line: `oml + T`. |
| `LoftFieldsMixin.wall_mid_sdf` | method | Signed polygon SDF of the `shell_graph` skin loop at each point's `z`. |
| `LoftFieldsMixin.wall_meta` | method | Tagged wall-strip DAG: `evaluate((x,y,z)).meta` is the region at that `z`. |
| `LoftFieldsMixin.thickness_law` | method | `ThicknessLaw` over `(z, s)`. |
| `LoftFieldsMixin.named_edges` | method | Partition edges and ply-drop `s` bounds at `z` (mesher feature curves). |
| `LoftFieldsMixin.size_fields` | method | Distance, thickness and a polyline curvature estimate at 3-D points. |
| `LoftFieldsMixin.thickness_at` | method | Skin thickness at span `z` and chord fraction `s`, plus ply-drop ramps. |
| `LoftFieldsMixin.shell_graph` | method | Loftable shell graph at `z`. |
| `LoftFieldsMixin.key_points` | method | Named points at `z`: LE, TE, cap edges, web feet. |
| `LoftFieldsMixin.query` | method | Batched thickness, owning member, local frame and OML distance at 3-D points. |
| `LoftFieldsMixin.write_oml` | method | Watertight OML as STL or OBJ from a quad grid of span rings. |
| `LoftFieldsMixin.validate` | method | Named station/member checks: span order, thin walls, members outside the OML. |
| `LoftFieldsMixin.snap_oml` | method | Project points onto the OML in each point's own `z`-plane. |
| `LoftFieldsMixin.snap_wall_mid` | method | Project onto the `shell_graph` loop field in each point's `z`-plane. |

## `implicit_geometry_kernel.blade.loft.loft_layout`

Web-anchor and station-layout helpers for BladeGeometry. Module, 325 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/loft_layout.py).

| Name | Kind | Summary |
|---|---|---|
| `LoftLayoutMixin` | class | The layout half of `LoftGeometry`: web and cap positions as laws along the span. |

## `implicit_geometry_kernel.blade.loft.loft_protocol`

Structural host for the loft mixins. Module, 55 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/loft_protocol.py).

| Name | Kind | Summary |
|---|---|---|
| `LoftGeometry` | class | Attributes and methods the loft mixins use on `BladeGeometry`. |
| `LoftGeometry.interpolate` | method |  |
| `LoftGeometry.oml_polyline` | method |  |
| `LoftGeometry.section_at` | method |  |
| `LoftGeometry.oml_sdf` | method |  |
| `LoftGeometry.wall_mid_sdf` | method |  |
| `LoftGeometry.wall_meta` | method |  |
| `LoftGeometry.query` | method |  |
| `LoftGeometry.thickness_at` | method |  |
| `LoftGeometry.tip_closure_thickness` | method |  |

## `implicit_geometry_kernel.blade.loft.loft_tables`

Span tables and airfoil morph helpers for BladeGeometry. Module, 700 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/loft_tables.py).

| Name | Kind | Summary |
|---|---|---|
| `Surfaces` | class | `(x, upper, lower)`: a section's surfaces as y on the chord grid `x`. |
| `ManySurfaces` | class | `interpolate_many`'s 7-tuple, with `sides` as for `Surfaces` (rows per z). |
| `side_curves` | function | `(x_upper, upper, x_lower, lower)` of `interpolate`'s surfaces (or of `interpolate_many`'s whole tuple): each side's own samples (BG-184). |
| `side_on_grid` | function | y of a blended side at chord fractions `x`: itself where its samples are at `x`, otherwise the outermost crossing (`Airfoil.surface`'s rule, BG-184). |
| `side_on_grid_rows` | function |  |
| `PchipMorph` | class | The aerofoil surfaces as a C1 function of span: PCHIP through the stations at each `x`. |
| `PchipMorph.ok` | property | True when every sampling report passes. |
| `PchipMorph.surfaces` | method | `(upper, lower)` as y on the chord grid, each `(len(zs), len(x))`; `order=1` gives their z-derivatives (at fixed parameter where a side turns back, BG-184). |
| `PchipMorph.sides` | method | `(x_upper, upper, x_lower, lower)` at the grid's parameters, each `(len(zs), len(x))`. |
| `thickness_blend_weights` | function | Bay weights whose morph has peak `t/c = (1 - f) t_a + f t_b` (R3.21). |

## `implicit_geometry_kernel.blade.loft.parallel_cuts`

Station cuts built in worker processes for the shell mesher (plan P1e, issue #334). Module, 157 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/parallel_cuts.py).

| Name | Kind | Summary |
|---|---|---|
| `resolve_workers` | function | Worker count: `None` or `1` serial, `-1` every core, otherwise the number given. |
| `shell_graph_at` | function | The wall graph at `z`, prefetched if a pool built it. |
| `ParallelCuts` | class | A process pool that prefetches shell graphs onto `geo` for one meshing call. |
| `ParallelCuts.prefetch` | method | Build the graphs at `zs` that are not cached yet, spread over the pool. |
| `prefetch_shell_graphs` | function | Prefetch the graphs at `zs` if a `ParallelCuts` pool is active on `geo`. |

## `implicit_geometry_kernel.blade.loft.section_callable`

Loft an outer shape given as `section(z)` until a linear loft meets a tolerance. Module, 310 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/section_callable.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionSample` | class | An already-evaluated outer section at one span station. |
| `cosine_x` | function | The chord fractions `interpolate` samples a surface on. |
| `airfoil_from_surfaces` | function | An `Airfoil` whose Selig contour is the given unit-chord surfaces. |
| `placed_oml` | function | Closed outer mould line of `sample` in the blade frame, shape `(N, 2)`. |
| `polyline_gap` | function | Symmetric distance between two polylines: the furthest point of either from the other. |
| `lerp_sample` | function | Linear loft of two samples. |
| `refine_section_samples` | function | Samples of `section` from the first span to the last, including `knots`. |

## `implicit_geometry_kernel.blade.loft.span_place`

Placed outer-mould rings, a vertex-normal skin offset, and chord splits. Module, 205 lines, [source](../../../src/implicit_geometry_kernel/blade/loft/span_place.py).

| Name | Kind | Summary |
|---|---|---|
| `place_oml` | function | Closed outer mould, one row per station. |
| `offset_rings` | function | Move each closed ring along its vertex normals by `distance`. |
| `to_chord_normal` | function | Undo the outer placement: un-offset, un-twist, divide by chord. |
| `place_chord_normal` | function | Place chord-normal coordinates the way `section_at` places a midline. |
| `resample_open_many` | function | Arc-length resample of open polylines that share a vertex count. |

## `implicit_geometry_kernel.blade.normal_cut`

Sections cut normal to the curved reference axis (decision 0024, R8.28). Module, 234 lines, [source](../../../src/implicit_geometry_kernel/blade/normal_cut.py).

| Name | Kind | Summary |
|---|---|---|
| `NormalSectionCut` | class | A section cut normal to the reference axis. |
| `NormalSectionCut.to_blade` | method | Blade-frame points of plane coordinates `(n, 2)` (or the `x, y` columns of `(n, 3)`). |

## `implicit_geometry_kernel.blade.oml`

OML and mid-surface triangle/OBJ writers for `BladeGeometry`. Module, 85 lines, [source](../../../src/implicit_geometry_kernel/blade/oml.py).

| Name | Kind | Summary |
|---|---|---|
| `write_stl_solid` | function | Write one ASCII STL `solid` block of triangles `faces` on `verts` to the open file `fh`. |
| `write_tri_mesh` | function | Write a triangle mesh as OBJ (by suffix) or as one ASCII STL solid named `solid_name`. |
| `write_oml` | function | Watertight OML as STL or OBJ from a quad grid of span rings. |

## `implicit_geometry_kernel.blade.outline`

Points on the chord and the area inside the outer mould line, in the blade frame B. Module, 112 lines, [source](../../../src/implicit_geometry_kernel/blade/outline.py).

| Name | Kind | Summary |
|---|---|---|
| `OmlArea` | class | The area the outer mould line encloses at one `z` and its centroid in B. |
| `chord_point` | function | The point at `fraction` of the chord, placed at span `z`, in B. |
| `oml_area` | function | The area inside the outer mould line at `z` and its centroid in B. |

## `implicit_geometry_kernel.blade.parameters`

Named scalar design parameters of a blade, for shape sensitivities. Module, 139 lines, [source](../../../src/implicit_geometry_kernel/blade/parameters.py).

| Name | Kind | Summary |
|---|---|---|
| `available_parameters` | function | Every parameter name that `parameter_value` accepts on `geo`. |
| `parameter_value` | function | The current value of parameter `name` on `geo`. |
| `with_parameter` | function | A new blade with parameter `name` set to `value` and every other input unchanged. |
| `blade_family` | function | `p -> with_parameter(geo, name, p)`, checked once for `name`. |

## `implicit_geometry_kernel.blade.patch`

Smooth partition patches x(t, z) with analytic derivatives and curvature (decision 0017). Module, 816 lines, [source](../../../src/implicit_geometry_kernel/blade/patch.py).

| Name | Kind | Summary |
|---|---|---|
| `SurfacePoint` | class | Analytic surface data at one (t, z). |
| `PatchDistance` | class | Signed distance from a partition patch with its analytic gradient and Hessian. |
| `SurfaceTensors` | class | The first and second fundamental forms and what follows from them, at many points. |
| `SurfaceTensors.normal_curvature` | method | Normal curvature along tangent `direction` (`(3,)` or `(n, 3)`), 1/m. |
| `SurfaceTensors.area_ratio` | method | Area of the parallel surface at `zeta` per unit area here: `det(1 - zeta S) = 1 - 2 H zeta + K zeta^2`. |
| `SurfaceTensors.offset` | method | The tensors of the parallel surface `x + zeta normal` at the same (t, z). |
| `surface_tensors` | function | `SurfaceTensors` from patch derivatives (the keys of `PartitionPatch.derivatives_many`). |
| `PartitionPatch` | class | One partition (skin run or web) as a smooth surface over (t, z). |
| `PartitionPatch.sampling_ok` | property | True when every t row passed the station-density check. |
| `PartitionPatch.derivatives_many` | method | `derivatives` at many points at once: each value is `(n, 3)`. |
| `PartitionPatch.derivatives` | method | `x`, `x_t`, `x_z`, `x_tt`, `x_tz`, `x_zz` at (t, z), analytic. |
| `PartitionPatch.points` | method | `(len(ts), 3)` points `x(t, z)` at one span position. |
| `PartitionPatch.tensors` | method | `SurfaceTensors` at many (t, z): fundamental forms, shape operator, H, K, area element. |
| `PartitionPatch.area` | method | Surface area of the patch between `z0` and `z1` (default: all of it), m^2. |
| `PartitionPatch.gauss_bonnet` | method | Gauss-Bonnet residual of the patch between `z0` and `z1`, radians. |
| `PartitionPatch.surface_many` | method | Normal, principal curvatures and directions, theta and kind at many points. |
| `PartitionPatch.at` | method | Normal, principal curvatures and directions, and kind at (t, z). |
| `PartitionPatch.closest` | method | Newton projection of `point` onto the patch: `(t, z, signed distance)`. |
| `PartitionPatch.distance` | method | Signed distance from `point` with its gradient and Hessian, all analytic (decision 0017). |

## `implicit_geometry_kernel.blade.probe`

A section is a probe of the blade field; it returns a section jet (decision 0041). Module, 1,010 lines, [source](../../../src/implicit_geometry_kernel/blade/probe.py).

| Name | Kind | Summary |
|---|---|---|
| `JetPlacement` | class | Where the section sits: on the axis at `s` with its frame (decisions 0035, 0044). |
| `JetProvenance` | class | Where the jet's numbers come from. |
| `JetRun` | class | One run of the shell graph in the jet's plane (decision 0037 for `a`). |
| `JetRun.length` | property |  |
| `JetCell` | class | A closed cell of the section: its wall-loop polygon on the field and its walls. |
| `JetRegion` | class | One solid region of the jet's section, with its own section properties (decisions 0040, 0042). |
| `RunRates` | class | Span rates of one run at its points, per metre of axis arc (decision 0041, plan CR10). |
| `JetRates` | class | Span rates of a section jet, per metre of axis arc (decisions 0035, 0041). |
| `JetTopology` | class | The topology around `s` (decision 0039). |
| `PointRecord` | class | Points of one run of a section jet, with what a wall model needs there (decision 0036, plan CR8). |
| `PointRecord.metric` | method | `1 - n κ`: length of the parallel curve at `n` per unit length of the run. |
| `PointRecord.band_area` | method | Area per unit `a` between `n0` and `n1`: `∫ (1 - n κ) dn`, exact for the metric. |
| `PointRecord.layer_areas` | method | Per point, the area per unit `a` of each layer interval (needs `intervals`). |
| `SectionJet` | class | The section of the blade field at `s` (decision 0041). |
| `SectionJet.mid_surface` | method | The walls as one graph of mid-surface segments, every vertex on the field. |
| `SectionJet.wall` | method | The wall `label` (kind, thickness, side) as the builder gives it at `z`. |
| `SectionJet.walls` | property |  |
| `SectionJet.to_blade` | method | Blade-frame points `(n, 3)` of plane coordinates `xy`. |
| `SectionJet.rates` | method | Span rates of the section per metre of axis arc (plan CR10, CR10b). |
| `SectionJet.layer_assignment` | method | Each mid-surface segment's layers and thicknesses from `extents` (decision 0036). |
| `SectionJet.layer_share_rates` | method | `blade.LayerShareRate` entries: how fast `layer_assignment`'s shares change with each layer edge (R9.47). |
| `SectionJet.point_layers` | method | The layers at points `t` along run `host` (`blade.point_layers`). |
| `SectionJet.point_record` | method | Points `t` of run `host` with arc length, frame, curvature and layers (plan CR8). |
| `SectionJet.regions` | method | The section's solid regions by partition, with their properties (plan CR9, decision 0042). |
| `SectionJet.thin_wall_strips` | method | The jet's layers as straight strips for `thin_wall_integrals`. |
| `SectionJet.integrals` | method | Thin-wall area, centroid and second moments of the jet's walls (R11.12, R7.24). |
| `probe` | function | The section of the blade field at arc length `s` from the root (decision 0041). |

## `implicit_geometry_kernel.blade.reach`

Global reach of an offset: medial radii of an oriented point sample (decision 0048, plan RB9). Module, 231 lines, [source](../../../src/implicit_geometry_kernel/blade/reach.py).

| Name | Kind | Summary |
|---|---|---|
| `MedialRadii` | class | Medial-ball radii on both sides of an oriented point sample. |
| `MedialRadii.reach` | property | The smallest radius on either side, the largest offset safe everywhere, in metres. |
| `MedialRadii.offset_ok` | method | Whether the offset `x + zeta n` stays inside the medial ball at each sample. |
| `MedialRadii.check_offset` | method | Raise if the offset `x + zeta n` is not one-to-one. |
| `medial_radii` | function | Medial-ball radii on both sides of every sample of an oriented surface (R11.22). |

## `implicit_geometry_kernel.blade.reference_axis`

The blade reference axis: its curve, arc length and frames (decision 0024). Module, 768 lines, [source](../../../src/implicit_geometry_kernel/blade/reference_axis.py).

| Name | Kind | Summary |
|---|---|---|
| `AxisFrames` | class | Frames and Darboux vectors along the reference axis. |
| `ReferenceAxis` | class | The reference axis of a blade: curve, arc length, rotation-minimising frames. |
| `ReferenceAxis.analytic` | property | True when the offsets are laws the kernel differentiates itself. |
| `ReferenceAxis.point` | method | Axis points `r(z)`, `(n, 3)`. |
| `ReferenceAxis.derivative` | method | `d^order r / dz^order`, `(n, 3)`; `order` is 1 or 2. |
| `ReferenceAxis.tangent` | method | Unit tangent `e3`, `(n, 3)`. |
| `ReferenceAxis.ds_dz` | method | Arc length per unit z, `\|r'(z)\|`. |
| `ReferenceAxis.curvature` | method | Curvature `\|r' x r''\| / \|r'\|^3` (1/m). |
| `ReferenceAxis.slope_deg` | method | Angle between the tangent and `+z`, degrees. |
| `ReferenceAxis.kinks` | method | `(z, angle in degrees)` at every interior knot where the tangent jumps. |
| `ReferenceAxis.is_c1` | property | True for a C1 axis, False when it has kinks, None for a callable offset. |
| `ReferenceAxis.arc_length` | method | Axis arc length from the root, `s(z)`. |
| `ReferenceAxis.z_at` | method | The span position at arc length `s` from the root (inverse of `arc_length`). |
| `ReferenceAxis.rmf` | method | Untwisted rotation-minimising frames, rows `u1`, `u2`, `e3`, `(n, 3, 3)` (R8.26). |
| `ReferenceAxis.placed_twist` | method | The placed twist `tau` in radians (nose up positive; `twist_sense` applied). |
| `ReferenceAxis.section_twist` | method | The section twist in radians: the chord line's angle in the plane normal to the axis (decision 0035). |
| `ReferenceAxis.section_twist_rate` | method | d(`section_twist`)/ds in rad per metre of axis arc (decision 0035). |
| `ReferenceAxis.frames` | method | Rotation-minimising frames turned by the section twist, with the analytic Darboux vector (R8.27). |
| `reference_axis` | function | The blade's reference axis (decision 0024). |
| `reference_axis_frames` | function | Frames and Darboux vectors of the blade reference axis at `zs`. |

## `implicit_geometry_kernel.blade.section_curves`

Smooth curves through a section's mid-lines (decision 0017, R9.18). Module, 31 lines, [source](../../../src/implicit_geometry_kernel/blade/section_curves.py).

| Name | Kind | Summary |
|---|---|---|
| `ring_curve` | function | The skin loop at one station as a closed smooth curve; `s / length` is the ring's `u`. |
| `member_curve` | function | A web or stringer mid-line as an open smooth curve, continued along its end tangents. |
| `foot_on_both` | function | The point on both `ring` and `member` nearest `start` (Newton on the two distance fields). |

## `implicit_geometry_kernel.blade.shell_graph`

Loftable shell graph, mid-surface partitions and topology events. Module, 735 lines, [source](../../../src/implicit_geometry_kernel/blade/shell_graph.py).

| Name | Kind | Summary |
|---|---|---|
| `MidSegment` | class | One straight piece of a wall mid-surface: point indices, name and wall layers (inside first). |
| `MidSurface` | class | The walls of a `SectionCut` as a graph of oriented mid-surface segments. |
| `MidSurface.length` | property |  |
| `ShellRun` | class | One loftable run of the shell graph (a partition on the wall, or a web). |
| `PartitionEdge` | class | Feature line between two adjacent loop partitions at one station. |
| `ShellGraph` | class | Loftable shell: one skin loop of partitions, web branches, and rib faces. |
| `ShellGraph.runs` | method | Every run of the graph: loop, webs and solids. |
| `ShellGraph.skeleton` | method | Tagged skeleton nodes of this station (junctions, partition boundaries, free edges). |
| `ShellGraph.cap_sub_partitions` | method | The stacked cap runs of this station as `SubPartition` bands. |
| `ShellGraph.arc_intervals` | method | Each run's interval `(a0, a1)` of arc length in metres (decision 0037). |
| `ShellGraph.partition_edges` | method | `(z, name_a, name_b) → xy` where two loop runs share an endpoint. |
| `ShellGraph.edge` | method | The partition edge between two loop runs. |
| `ShellGraph.closed_loop_chain` | method | Ordered `(name, xy, reversed)` ring, or `None` if partitions do not meet. |
| `ShellGraph.loop_polygon` | method | Closed `(N, 2)` mid-loop from ordered partitions (the snap/query contour). |
| `ShellGraph.with_web_feet_on_loop` | method | Check the shared-node contract: every web end is a vertex of the loop. |
| `ShellGraph.offset_regions` | method | Loop partitions that need constitutive eccentricity (cap footprints). |
| `TopologyEvent` | class | A run present on only one of two stations: no label lerp across the gap. |
| `TopologyDiff` | class | Shared loft names plus events when two station signatures differ. |
| `shared_loft_names` | function | Names to loft between stations: intersection, order of `names_a`. |
| `topology_diff` | function | Compare two shell graphs. |
| `topology_signature` | function | The names of a station's runs, faces and branches: its topology (decision 0039). |
| `topology_events` | function | Topology events along the span, each at the position where it happens (decision 0039). |
| `shell_strips_from_graph` | function | Shell hand-off: one `ShellMidlineStrip` per loftable run (caps as partitions). |
| `shell_graph` | function | Loftable shell graph: skin partitions, web branches, rib faces and stringers. |
| `partition_edge_curve` | function | Spanwise polyline of a named partition edge (graph vertices, not Newton). |

## `implicit_geometry_kernel.blade.shell_graph_build`

Build mid-surface runs, rib faces and solid runs for ShellGraph. Module, 532 lines, [source](../../../src/implicit_geometry_kernel/blade/shell_graph_build.py).

| Name | Kind | Summary |
|---|---|---|
| `outer_surface_loop` | function | Move skin runs onto the outer mould line, keeping every junction shared. |

## `implicit_geometry_kernel.blade.skeleton`

The shell skeleton: tagged curves where partitions and members meet (decision 0015). Module, 332 lines, [source](../../../src/implicit_geometry_kernel/blade/skeleton.py).

| Name | Kind | Summary |
|---|---|---|
| `field_runs` | function | The runs of a shell graph the blade field carries: the loop, the webs and the stringers. |
| `run_t` | function | Normalised arc length in [0, 1] at each point of a run (0 at the first point). |
| `run_point_at` | function | Point at normalised arc length `t` along a run (linear between its points). |
| `SkeletonNode` | class | One point of the skeleton at one station. |
| `SectionSkeleton` | class | The skeleton nodes of one station. |
| `SectionSkeleton.of_class` | method | Nodes carrying class `name`. |
| `SectionSkeleton.by_key` | method | `{key: node}`. |
| `SkeletonCurve` | class | One skeleton node followed along the span. |
| `section_skeleton` | function | Tagged skeleton nodes of one `ShellGraph` (one station). |
| `blade_skeleton` | function | Skeleton curves of a blade, followed through stations `zs` (increasing). |
| `phi_issues` | function | Junctions whose web-to-skin angle lies outside `phi_range` (degrees). |

## `implicit_geometry_kernel.blade.solid_regions`

The exact solid regions of a section cut, keyed by shell-graph partition (decision 0032, 0040). Module, 782 lines, [source](../../../src/implicit_geometry_kernel/blade/solid_regions.py).

| Name | Kind | Summary |
|---|---|---|
| `SolidRegion` | class | One region of a cut's exact solid, in the blade frame, metres. |
| `SolidRegion.area` | property | Area in m². |
| `SolidRegion.rings` | method | Each part's outer ring then its holes, `(n, 2)` in blade metres. |
| `constructive_polygons` | function | The cut's constructive polygons (skins, caps, webs, cores) in blade `(x, y)`, by label. |
| `solid_regions` | function | The cut's exact solid as regions keyed by shell-graph partition. |

## `implicit_geometry_kernel.blade.stations`

Blade definition: spanwise stations, skin regions and shear webs. Module, 233 lines, [source](../../../src/implicit_geometry_kernel/blade/stations.py).

| Name | Kind | Summary |
|---|---|---|
| `Station` | class | A spanwise station: position `z`, chord, twist (degrees about +z) and airfoil. |
| `TransverseMember` | class | A rib, bulkhead or frame lying in the section plane at one span station. |
| `TipClosure` | class | The face that closes the skin shell at the blade tip (z/L = 1). |
| `SkinRegion` | class | Skin between chord fractions `start` and `end` on both surfaces, with `n` elements. |
| `ShearWeb` | class | A shear web joining the surfaces at chord fraction `position`, meshed with `n` shell elements. |
| `Stringer` | class | A free-end or through branch standing off one skin, optionally over part of the span. |
| `PlyDrop` | class | Geometry-only ply-drop ramp: extra thickness inside a (z, s) window. |
| `PlyDrop.extra` | method |  |
| `PlyDrop.extra_many` | method | Vectorised `extra` for broadcastable `z` and `s`. |

## `implicit_geometry_kernel.blade.topology`

Authored wall-region graph and mapped loft: named regions keep their identity along the span. Package, 74 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/__init__.py).

## `implicit_geometry_kernel.blade.topology.crossings`

Span events: where the section's topology changes along the span. Module, 419 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/crossings.py).

| Name | Kind | Summary |
|---|---|---|
| `key_crossing_stations` | function | Spans between consecutive `zs` where two skin keys swap order, to `rel_tol` of the span. |
| `ShellEvent` | class | A span constraint with feature identity and, when sampled, its bracket. |
| `unique_z` | function | Sorted stations merged when closer than `abs_tol` (metres). |
| `web_events` | function | Locate geometric web entries and exits between the blade's defining cuts. |
| `closure_events` | function | Find cap/closure contacts before regular meshing rows are chosen. |
| `shell_events` | function | Inventory of authored and observed shell constraints used to place rows. |
| `crossing_events` | function | Keep the identities and sides of keys that exchange order. |
| `anchor_stations` | function | Spanwise stations the section sample (`defining=True`) or the mesh must contain. |

## `implicit_geometry_kernel.blade.topology.fields`

Spanwise SDF DAG on a blade: OML offset, wall mid-surface, tagged wall_meta. Module, 301 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/fields.py).

| Name | Kind | Summary |
|---|---|---|
| `windio_stack_layup` | function | `(z, run_name) -> metres` from a windIO stack. |
| `StackThickness` | class | Skin thickness everywhere, plus cap thickness inside cap footprints. |
| `StackThickness.from_layup` | method | Real thickness per wall from `layup(z, run_name)` or a name mapping. |
| `StackThickness.from_windio` | method | Real thickness per wall from the windIO layer stack (ply sums). |
| `span_thickness` | function | Lift `f(z) -> float` to `(N, 3) -> (N,)`. |
| `CutWallMetaSDF` | class | `wall_meta` at each point's `z` from `section_at`, cached per station. |

## `implicit_geometry_kernel.blade.topology.graph`

Authored wall-region graph (anchors, named loop regions, webs). Module, 445 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/graph.py).

| Name | Kind | Summary |
|---|---|---|
| `Anchor` | class | A feature line on the skin-mid loop, as chord fraction from the LE. |
| `Anchor.at` | method | The chord fraction at `z`. |
| `Anchor.active` | method | Whether the line exists at `z`. |
| `Region` | class | Coverage between two anchors on one skin side (or the TE wrap). |
| `WebMember` | class | A shear web: published index, chord-fraction law, optional span window. |
| `WebMember.at` | method | The chord fraction at `z`. |
| `WebMember.active` | method | Whether the line exists at `z`. |
| `WallRegionGraph` | class | Authored feature lines for one blade / concept instance. |
| `WallRegionGraph.evaluate_anchors` | method | Active anchors at `z`, TE-merged and `min_gap` regularised. |
| `WallRegionGraph.regions_at` | method | Authored regions (constant names). |
| `WallRegionGraph.webs_at` | method | The webs present at `z`. |
| `WallRegionGraph.from_section_layout` | method |  |
| `WallRegionGraph.from_windio_structure` | method | The file's webs and cap edges as anchors. |
| `live_cap_windows` | function | Cap chord windows at `z`: per-web pads, live box, or authored band. |
| `cap_windows_from_fracs` | function | Live `cap_lo`/`cap_hi` or indexed `cap_{i}_lo`/`cap_{i}_hi` pairs. |

## `implicit_geometry_kernel.blade.topology.layout_compile`

Compile a `SectionLayout` into authored loft anchors and regions. Module, 331 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/layout_compile.py).

| Name | Kind | Summary |
|---|---|---|
| `coerce_section_layout` | function | Normalise catalogue keys and specs to `SectionLayout`. |
| `layout_parts` | function | Anchors, regions, webs, windows, resolved cap rule, and pad. |
| `graph_from_section_layout` | function | The `WallRegionGraph` of a section layout (token, spec or `SectionLayout`): its webs, cap windows and placement rule. |
| `graph_from_windio_structure` | function | The `WallRegionGraph` of a windIO `structure` block; with `geo`, its arcs are placed on the blade's own sections. |

## `implicit_geometry_kernel.blade.topology.map`

Sample authored regions at a station and map loft strips between stations. Module, 451 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/map.py).

| Name | Kind | Summary |
|---|---|---|
| `station_key_points` | function | LE, TE, cap-edge vertices and web feet at this station. |
| `place_station_keys` | function | Project authored anchors onto the TE-started skin-mid loop. |
| `sample_region_polylines` | function | Resample authored regions as walks between shared loop keys. |

## `implicit_geometry_kernel.blade.topology.map_walk`

Station walks and TE wrap for mapped loft. Module, 376 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/map_walk.py).

| Name | Kind | Summary |
|---|---|---|
| `te_blunt_eps` | function | Opening above `2 t + 0.005 c` is a finite TE edge, not a point TE plus skin offset. |
| `te_opening` | function | Distance between suction and pressure TE corners on the skin-mid loop. |
| `te_is_blunt` | function | True when the midline has a finite TE edge, not a single ridge vertex. |
| `te_blunt_of_cut` | function | `te_is_blunt` on the cut's skin-mid loop. |
| `hold_te_blunt` | function | Hysteresis along a span sample: leave blunt when opening ≤ ε; enter when > ε. |
| `te_blunt_flags_for_cuts` | function | Held blunt flags for a station sequence; `None` cuts stay `None`. |
| `te_face_open` | function | True while the two aft corners are distinct, so the trailing face is still a strip. |
| `te_ridge_point` | function | The one point a sharp trailing edge shares. |

## `implicit_geometry_kernel.blade.topology.network`

Station wall network: labelled midlines with integer feature ids. Module, 56 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/network.py).

| Name | Kind | Summary |
|---|---|---|
| `WallBranch` | class | One wall of the station network (a loftable midline). |
| `WallBranch.label` | property |  |
| `WallBranch.feature_id` | property |  |
| `wall_meta_from_cut` | function | Tagged bands of the shell graph: one wall loop plus webs, no nested cap strip. |

## `implicit_geometry_kernel.blade.topology.ribs`

Rib faces from mapped loft samples. Module, 244 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/ribs.py).

| Name | Kind | Summary |
|---|---|---|
| `rib_cell_polygons_from_samples` | function | One n-gon per web-bounded cell from loft skin/web nodes (no Steiner vertices). |
| `section_cut_near` | function | `section_at(z)`, or a neighbour if that station is infeasible. |
| `templates_along` | function | The shell topology template of the cut nearest each `z` in `zs` (cuts that do not exist are skipped). |

## `implicit_geometry_kernel.blade.topology.signatures`

Paint-stable loop roles for spanwise template compatibility. Module, 56 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/signatures.py).

| Name | Kind | Summary |
|---|---|---|
| `role_atom` | function | Paint-stable role for compatibility (cap flicker shares a cap atom). |
| `signatures_compatible` | function | True if role atoms match after TE wrap / cap-paint flicker. |

## `implicit_geometry_kernel.blade.topology.sizing`

In-plane size field `h` on skin-mid / web polylines (CSG viz first). Module, 163 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/sizing.py).

| Name | Kind | Summary |
|---|---|---|
| `station_live_thickness` | function | Thinnest live skin or web gauge at the station (caps are partitions). |
| `size_field_h` | function | `h = max(h_min, min(h_max, sagitta))` at each sample. |
| `polyline_kappa` | function | Discrete curvature `\|dθ\|/ds` at vertices of an open polyline. |
| `window_kappa` | function | Curvature at each point as the tangent turn over `window` metres of arc, divided by it. |
| `graded_edge` | function | Target edge at each point of an open run: `h`, or the sagitta edge where shorter, graded. |
| `edge_measure` | function | `W` at each point: how many `graded_edge` edges fit from the run start to it. |
| `resample_open_h` | function | Arc-length resample with local spacing `≈ h`. |

## `implicit_geometry_kernel.blade.topology.template`

Station shell-topology templates and compatible span zones. Module, 216 lines, [source](../../../src/implicit_geometry_kernel/blade/topology/template.py).

| Name | Kind | Summary |
|---|---|---|
| `LoopBranch` | class | One branch of the skin loop between two key vertices: its name, ends, element count and side. |
| `WebBranch` | class | Web midline chord. |
| `ShellTopologyTemplate` | class | Station template: loop branches = regions; webs = members active at z. |
| `ShellTopologyTemplate.from_region_graph` | method | Station template from the region graph at `z`. |
| `ShellTopologyTemplate.map_vertex` | method |  |

## `implicit_geometry_kernel.blade.tows`

Geodesic tows round the skin loop: a band of tows marched along the span (decision 0051). Module, 460 lines, [source](../../../src/implicit_geometry_kernel/blade/tows.py).

| Name | Kind | Summary |
|---|---|---|
| `tow_angles` | function | Angles of the geodesic tows from `z0` at places `(t, z)` on `host`, NaN where no tow passes. |

## `implicit_geometry_kernel.blade.trailing_edge`

Trailing-edge measures of a section (decision 0030, plan TE1, R6 Section 3.9). Module, 789 lines, [source](../../../src/implicit_geometry_kernel/blade/trailing_edge.py).

| Name | Kind | Summary |
|---|---|---|
| `TrailingEdgeMeasures` | class | Trailing-edge measures of one section (R6.18 to R6.21). |
| `TrailingEdgeMeasures.truncated` | property | The structure ends ahead of the OML on a flat edge of height `min_thickness`. |
| `TrailingEdgeMeasures.regime` | property | `"closure"` or `"bond"`, for reports; the measures are what count. |
| `TrailingEdgeMeasures.structure_shape` | property | Shape of the trailing-edge structure (decision 0030, amendment 1; R6.23). |
| `trailing_edge_measures_of_surfaces` | function | Trailing-edge measures from two chord-normalised surfaces. |
| `trailing_edge_measures` | function | Trailing-edge measures of the blade's section at span `z` (R6.18 to R6.21). |
| `structural_min_thickness` | function | `2 t_ply` of a blade: the thinnest structure resolved at its trailing edge. |
| `trailing_edge_crossings` | function | Span positions where the trailing edge changes between closure and bond. |
| `measures_for_cut` | function | Measures of a cut from its interpolated surfaces (`BladeGeometry.section_at`). |
| `apply_trailing_edge` | function | The shell graph of `trailing_edge="medial"` (decision 0030, plan TE2). |

## `implicit_geometry_kernel.blade.windio`

Cap windows and transverse members from windIO structure. Module, 274 lines, [source](../../../src/implicit_geometry_kernel/blade/windio.py).

| Name | Kind | Summary |
|---|---|---|
| `cap_chord_windows_from_windio_structure` | function | Span-median chord windows for layers whose names look like spar caps. |
| `cap_window_table_from_windio_structure` | function | Union chord window as `(z, values)` with `values` shape `(n, 2)` (lo, hi). |
| `web_span_windows_from_windio_structure` | function | Per-web span windows in z, ordered LE→TE like `web_position_table_from_windio_structure`. |
| `transverse_members_from_windio` | function | The YAML `ribs` / `bulkheads` / `transverse` rows as interior ribs. |

## `implicit_geometry_kernel.blade.windio_arc`

windIO arc positions placed on the blade's own sections. Module, 921 lines, [source](../../../src/implicit_geometry_kernel/blade/windio_arc.py).

| Name | Kind | Summary |
|---|---|---|
| `section_arc_loop` | function | The unit-chord OML as an open polyline TE (suction) -> LE -> TE (pressure). |
| `widest_base` | function | `(z, base in metres, share of the arc)` of the open trailing edge that is the largest share of its section's arc, among the blade's own stations. |
| `ArcConventionEvidence` | class | Which arc convention a windIO `structure` uses, and the evidence for it. |
| `detect_arc_convention` | function | Which arc convention a windIO `structure` measures its arcs in (decision 0033). |
| `resolve_arc_widths` | function | `structure` with each anchor arc that a width in metres defines, as an arc table. |
| `arc_point` | function | `(x, y, side)` of the unit-chord OML point at arc fraction `s`. |
| `section_arc_map` | function | `f(z, s) -> (chord fraction, side)` of arc fraction `s` on `geo`'s section. |
| `web_feet_series_from_windio_structure` | function | Per web, in file order: `(name, z, feet, window)`. |
| `web_midpoint_laws_from_windio_structure` | function | One `(name, f(z) -> chord fraction, window)` per web, file order. |
| `web_feet_fn_from_windio_structure` | function | `f(z) ->` the `(suction, pressure)` chord fractions of each web live at z, LE to TE (`BladeGeometry(web_positions=...)`). |
| `cap_side_series_from_windio_structure` | function | Per spar-cap layer (by name, as `windio.cap_window_table_from_windio_structure`): `(side, z, rows)` with `rows` the `(lo, hi)` chord fractions of the layer's arcs placed on `geo`'s section at each grid point. |
| `cap_layer_sides_from_windio_structure` | function | `{layer name: "suction" \| "pressure"}` for the layers `cap_id` keeps as spar caps, as `cap_side_series_from_windio_structure` chooses them. |
| `cap_side_windows_fn_from_windio_structure` | function | `f(z) -> {"suction": (lo, hi), "pressure": (lo, hi)}` (`BladeGeometry (cap_windows=...)`): each side's cap window, the union of that side's cap layers live at z, their arcs interpolated to z and placed on the section … |
| `cap_union_table_from_windio_structure` | function | `(z, values)`, values `(n, 2)`: the union of both sides' cap windows at each cap grid point where both sides have a cap (the wall-region graph's cap anchors). |

## `implicit_geometry_kernel.blade.windio_blade`

A whole blade from a windIO 2.x file: its outer shape, then its structure. Module, 929 lines, [source](../../../src/implicit_geometry_kernel/blade/windio_blade.py).

| Name | Kind | Summary |
|---|---|---|
| `WindIOOuterShape` | class | The outer shape of a windIO blade, on the kernel's span coordinate `z`. |
| `WindIOOuterShape.span_tables` | method | The span tables as `BladeGeometry` keyword arguments. |
| `read_windio_document` | function | The windIO document at `source` (a path), or `source` itself (a mapping). |
| `windio_version` | function | The document's windIO version, refusing anything but 2.x. |
| `read_windio_outer_shape` | function | Stations and span tables of a windIO 2.x blade's outer shape. |
| `windio_gauges` | function | Skin, spar-cap and shear-web thickness laws of `z` from a windIO `structure`. |
| `blade_from_windio` | function | A `BladeGeometry` from a windIO 2.x file (see `BladeGeometry.from_windio`). |
| `layer_extents_from_windio` | function | The file's skin, cap and web layers placed on `geo` as layer extents, and the layers skipped. |

## `implicit_geometry_kernel.blade.windio_layers`

windIO layers placed on the blade as layer extents (decision 0028). Module, 686 lines, [source](../../../src/implicit_geometry_kernel/blade/windio_layers.py).

| Name | Kind | Summary |
|---|---|---|
| `windio_layer_extents` | function | The layers of a windIO `structure` as layer extents on `geo`'s loop and web partitions. |

## `implicit_geometry_kernel.blade.windio_nd`

Read windIO `structure` anchors into kernel chord fractions. Module, 610 lines, [source](../../../src/implicit_geometry_kernel/blade/windio_nd.py).

| Name | Kind | Summary |
|---|---|---|
| `nd_arc_to_chord_frac` | function | Map windIO `nd_arc` to chord fraction from the leading edge. |
| `resolve_nd_arc_table` | function | Inline `grid`/`values`, or `anchor.name` + `handle` into `anchors`. |
| `web_span_extent` | function | Span window of a web in windIO grid units, or `None` for the whole blade. |
| `end_webs_with_their_layers` | function | `structure` with each web's span narrowed to where its layers have thickness. |
| `web_positions_from_windio_structure` | function | LE→TE span-median chord fractions for `structure.webs`, or `None` if unusable. |
| `web_position_table_from_windio_structure` | function | Span table `(z, values)` with `values` shape `(n, n_webs)`, LE→TE columns. |
| `web_positions_fn_from_windio_structure` | function | `f(z) →` increasing chord fractions of webs whose span window covers `z`. |

## `implicit_geometry_kernel.blade.windio_planes`

A windIO file's planes: the arcs they define, and whether its web tables describe the same webs. Module, 308 lines, [source](../../../src/implicit_geometry_kernel/blade/windio_planes.py).

| Name | Kind | Summary |
|---|---|---|
| `WebPlaneEvidence` | class | How far a windIO file's web tables lean from its web planes, as read and read otherwise. |
| `WebPlaneEvidence.best` | property | The reading with the smallest misfit. |
| `WebPlaneEvidence.disagrees` | property | Whether another reading fits the planes better than the tables as read, beyond rows and blend. |
| `web_plane_evidence` | function | Compare the web tables of `structure` with its web planes on each of `blades`, the blends to allow for. |
| `arcs_from_planes` | function | `structure` with the arcs of every anchor, web and layer that has a `plane_intersection` taken from it. |
| `names_without_plane` | function | The webs, and those of `layers` (names), that no plane places: `anchor_source="planes"` leaves them on their arcs. |

## `implicit_geometry_kernel.blade.windio_report`

What the windIO blade reader converts in a file: conventions, aerofoil point orders and bases (decision 0033). Module, 146 lines, [source](../../../src/implicit_geometry_kernel/blade/windio_report.py).

| Name | Kind | Summary |
|---|---|---|
| `AirfoilImportNote` | class | How one aerofoil of a windIO file is given, as the reader found it. |
| `WindIOImportReport` | class | What the windIO reader converted, and why (decision 0033, rule 2). |
| `WindIOImportReport.notes` | method | One line for each convention converted or worth knowing; empty when none. |
| `windio_import_report` | function | What `blade_from_windio` converts in this file, and why (decision 0033). |
