<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.section`

One structural cross-section built from an aerofoil, a layout and wall gauges.

81 modules, 14,286 lines, 378 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.section`

One structural cross-section built from an aerofoil, a layout and wall gauges. Package, 54 lines, [source](../../../src/implicit_geometry_kernel/section/__init__.py).

## `implicit_geometry_kernel.section.assembly`

Section builders — assemble host only (G-ASSEMBLE). Package, 44 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/__init__.py).

| Name | Kind | Summary |
|---|---|---|
| `__getattr__` | function |  |
| `__dir__` | function |  |

## `implicit_geometry_kernel.section.assembly.build_spar_caps`

Build spar-cap wall recipes and SDF projections from CapPlacementRule. Module, 387 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/build_spar_caps.py).

| Name | Kind | Summary |
|---|---|---|
| `build_spar_caps` | function | Return (cap_upper, cap_lower, unrotated_SparCap, CapWall recipes). |

## `implicit_geometry_kernel.section.assembly.build_spar_caps_pads`

per_web_pads spar-cap branch (peeled from build_spar_caps). Module, 309 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/build_spar_caps_pads.py).

| Name | Kind | Summary |
|---|---|---|
| `snap_cap_height_at_most` | function | Greatest on-grid height that does not exceed `height_m`. |
| `snap_cap_heights` | function | Snap a suction/pressure pair after feasibility clamp. |
| `fill_per_web_pads` | function | Build the spar-cap pads web by web (one pair per web anchor) and return the upper and lower cap expressions. |

## `implicit_geometry_kernel.section.assembly.cap_feasibility`

Clamp spar-cap heights / chordwise extent so upper and lower caps never meet. Module, 358 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/cap_feasibility.py).

| Name | Kind | Summary |
|---|---|---|
| `default_camber_clip_n_samples` | function | Sample count so cavity-midline chord error stays within the solid-clip budget. |
| `cap_feasibility_clamp` | function | Clamp cap heights / chordwise extent so the caps never meet. |

## `implicit_geometry_kernel.section.assembly.clip_algebra`

Typed clip algebra for section subcomponents (IR + constructive polygons). Module, 201 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/clip_algebra.py).

| Name | Kind | Summary |
|---|---|---|
| `flapwise_strip_params` | function | Kwargs mirroring a `_parallel_web_strip_clip` for the Shapely emitter. |
| `HalfPlaneClip` | class | Clip to the half-plane `nx x + ny y + d <= 0`. |
| `ChordBand` | class | Clip to the chordwise band `x_start <= x <= x_end`. |
| `FlapwiseStrip` | class | Clip to a strip between two lines of normal `(nx, ny)`, or to one side of one line. |
| `CamberSide` | class | Clip to the upper or lower side of the camber line. |
| `camber_side_field` | function | Signed split at the cavity midline: negative on the cap's / skin's own side. |
| `to_ir` | function | Map a typed clip to SDF IR using existing `clips` helpers where possible. |
| `apply_clip` | function | Apply `clip` to a constructive polygon. |

## `implicit_geometry_kernel.section.assembly.clips`

Private clip IR helpers — import via `clip_algebra` in production code. Module, 248 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/clips.py).

| Name | Kind | Summary |
|---|---|---|
| `airfoil_expr` | function | Return polygon IR for AirfoilSDF-like inputs, else None. |
| `chordwise_clip_expr` | function | SDF expression of the chordwise band `x_start <= x <= x_end`. |
| `upper_half_plane_expr` | function | SDF expression of the half-plane `y >= 0`. |
| `lower_half_plane_expr` | function | SDF expression of the half-plane `y <= 0`. |
| `strip_clip_expr` | function | Wrap a callable strip clip as IR (non-shared geometry only). |
| `flapwise_web_normal` | function | Unit normal **n** (in chord frame) for lines parallel to flapwise web run. |
| `web_station_projection` | function | Scalar n·p at a web chord station (mid-thickness point on the web axis). |

## `implicit_geometry_kernel.section.assembly.from_layout`

Build `MultiCellSection` from parametric `SectionLayout`. Module, 275 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/from_layout.py).

| Name | Kind | Summary |
|---|---|---|
| `build_section_view` | function | Assemble a `MultiCellSection` for property reporting and plots. |
| `fixed_cap_anchor_from_layout` | function | Map layout spar-cap positioning onto MultiCell `fixed_cap_anchor`. |
| `as_section_layout` | function | Normalise catalogue specs to the parametric layout SoT. |
| `multicell_from_section_layout` | function | Assemble from parametric `SectionLayout` (catalogue key optional). |
| `multicell_from_layout` | function | Assemble a sized `MultiCellSection`. |

## `implicit_geometry_kernel.section.assembly.labels`

Canonical component label enum. Module, 18 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/labels.py).

| Name | Kind | Summary |
|---|---|---|
| `ComponentLabel` | class | Canonical string labels for section subcomponents. |

## `implicit_geometry_kernel.section.assembly.members`

Section member builders: skin, shear webs, spar caps, sandwich cores, edge inserts. Module, 404 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/members.py).

| Name | Kind | Summary |
|---|---|---|
| `members_of` | function | The section members of the contributions whose feature kind is `kind`. |
| `wall_type_for_label` | function | The registered builder whose labels match `label`, or `None`. |
| `wall_cell_face` | function | The cell-face kind of the wall a label belongs to, or `None` when it is not a wall. |
| `zone_kind_for_id` | function | Wall kind for a zone-gauge id such as `skin:suction` or `web:0`. |
| `SkinBuilder` | class | Suction and pressure skins (camber-upper and camber-lower half annuli). |
| `SkinBuilder.build` | method |  |
| `WebBuilder` | class | One shear web per anchored station. |
| `WebBuilder.build` | method |  |
| `CapBuilder` | class | Suction and pressure spar caps under the skin, placed by the cap rule. |
| `CapBuilder.canonical_surface_label` | method |  |
| `CapBuilder.matches_surface` | method |  |
| `CapBuilder.build` | method |  |
| `CoreBuilder` | class | One sandwich core per bay between webs, excluding the webs and caps. |
| `CoreBuilder.build` | method |  |
| `InsertBuilder` | class | Trailing-edge and leading-edge inserts, when requested. |
| `InsertBuilder.build` | method |  |
| `BondlineBuilder` | class | Adhesive bondline region at the trailing or leading edge. |
| `BondlineBuilder.build` | method |  |

## `implicit_geometry_kernel.section.assembly.multicell`

MultiCellSection: an N-web blade section with N+1 bays. Module, 274 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/multicell.py).

| Name | Kind | Summary |
|---|---|---|
| `section_registry` | function | A registry of the default section builders (skin, webs, caps, cores, inserts). |
| `MultiCellSection` | class | N-web generalised blade section (N+1 structural bays, N+1 foam cores when enabled). |
| `MultiCellSection.structure` | property | The assembled member model, in the chord frame (before twist). |
| `MultiCellSection.labels` | property |  |
| `MultiCellSection.airfoil` | property |  |
| `MultiCellSection.twist_rad` | property | Section twist angle in radians (S → B frame). |
| `MultiCellSection.underlying_section` | property | Concrete section graph host (self for `MultiCellSection`). |
| `MultiCellSection.components` | property | Active (possibly twisted) labelled component map. |
| `MultiCellSection.components_unrotated` | property | Public chord-frame skin/web/core map (`SectionMidlineHost`). |
| `MultiCellSection.spar_cap_components_unrotated` | property | Public chord-frame spar-cap map (`SectionMidlineHost`). |
| `MultiCellSection.wall_recipes` | property | Frozen wall recipes keyed by label (assemble-time SoT). |
| `MultiCellSection.spar_cap_wall_recipes` | property | Frozen discrete spar-cap recipes (chord frame; midline SoT). |
| `MultiCellSection.structural_family` | property | Catalogue family letter echo (not assemble control flow). |
| `MultiCellSection.cap_placement` | property | Effective `CapPlacementRule` used at assemble. |
| `MultiCellSection.eval` | method |  |
| `MultiCellSection.eval_union` | method |  |
| `MultiCellSection.d_spar` | method | Single-web section with caps (catalogue 1C / per_web_pads). |
| `MultiCellSection.twin_web` | method |  |
| `MultiCellSection.torsion_box` | method |  |
| `MultiCellSection.n_webs` | property |  |
| `MultiCellSection.n_cells` | property |  |

## `implicit_geometry_kernel.section.assembly.plan`

Everything decided before a section's members are built. Module, 387 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/plan.py).

| Name | Kind | Summary |
|---|---|---|
| `WallType` | class | One registered wall kind: labels, solids, midlines, and stage hooks. |
| `WallType.build` | method |  |
| `WallTypeMixin` | class | Shared label matching and stage flags for section member builders. |
| `WallTypeMixin.matches_label` | method |  |
| `WallTypeMixin.matches_zone_id` | method |  |
| `WallTypeMixin.format_label` | method |  |
| `WallTypeMixin.matches_surface` | method |  |
| `WallTypeMixin.canonical_surface_label` | method |  |
| `WallTypeMixin.midline` | method |  |
| `WallTypeMixin.junctions` | method |  |
| `SectionMember` | class | What a section builder attaches to each contribution as its `source`. |
| `SectionPlan` | class | Resolved inputs for one section (chord frame, metres, radians). |
| `SectionPlan.n_webs` | property |  |
| `SectionPlan.all_flapwise` | property |  |
| `SectionPlan.flapwise_stations` | method | `(nx, ny, c_station)` for all-flapwise webs, else `(None, None, None)`. |
| `plan_section` | function | Validate and resolve the inputs of `MultiCellSection` (same arguments). |
| `b_frame_web_search` | function | `(phi_inner_b, y_search_b)` for flapwise webs on a twisted section, else `(None, y_search)`. |

## `implicit_geometry_kernel.section.assembly.web_layout`

Web anchor geometry helpers for MultiCellSection. Module, 332 lines, [source](../../../src/implicit_geometry_kernel/section/assembly/web_layout.py).

| Name | Kind | Summary |
|---|---|---|
| `inner_y_at_x` | function | Estimate the upper and lower inner-skin y-coordinates at a given x. |
| `inner_y_at_xs` | function | Batch `inner_y_at_x` over many `x` with one shared φ grid eval. |
| `resolve_web_anchors` | function | Resolve `(x, y_top, y_bot)` for each web; drop those that do not fit. |
| `flapwise_web_sframe_inputs` | function | Compute S-frame capsule endpoints for a flapwise web at twist. |

## `implicit_geometry_kernel.section.boundary`

The section's one gateway to kernel polygons and GEOS (see `.polygons`). Package, 8 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/__init__.py).

## `implicit_geometry_kernel.section.boundary.clip_geom`

Clip polygons and capsules used by constructive emitters. Module, 157 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/clip_geom.py).

| Name | Kind | Summary |
|---|---|---|
| `stadium_polygon` | function | Capsule / stadium as a buffered line segment. |
| `half_plane_clip` | function | Clip to y>=0 (upper) or y<=0 (lower) in the chord frame. |
| `chordwise_box` | function | A box covering `geom` in height and spanning `x_start` to `x_end` in chord. |
| `flapwise_bay_clip` | function | Bay clip for flapwise webs: half_lt / half_gt / strip on n·p. |
| `cavity_polygon` | function | Inner-skin cavity: Offset(airfoil, -skin_thickness). |

## `implicit_geometry_kernel.section.boundary.cores`

Exact core and insert polygons, and the combined constructive polygon set. Module, 204 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/cores.py).

| Name | Kind | Summary |
|---|---|---|
| `emit_constructive_polygons` | function | Emit all constructive property carriers: wall solids + sandwich cores. |

## `implicit_geometry_kernel.section.boundary.emitters`

Recipe-faithful constructive polygons for wall-solid subcomponents. Module, 357 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/emitters.py).

| Name | Kind | Summary |
|---|---|---|
| `emit_outer_skin_polygon` | function | Skin annulus grown inward: airfoil polygon minus inner(−t) offset. |
| `emit_shear_web_polygon` | function | Stadium capsule clipped to the interior of the inner skin. |
| `emit_spar_cap_polygon` | function | Slab against inner skin, camber/half-plane + chord/strip clipped, local twist applied. |
| `emit_inner_cavity_polygon` | function | Interior of the inner skin: Offset(airfoil, -skin). |
| `emit_sandwich_core_polygon` | function | Core bay: (inner cavity − wall solids) ∩ bay clip. |
| `emit_trailing_edge_insert_polygon` | function | TE insert: Offset(airfoil, -skin) ∩ {x >= x_start}. |
| `emit_leading_edge_insert_polygon` | function | LE insert: Offset(airfoil, -skin) ∩ {x <= x_end} ∩ Circle(le, r). |

## `implicit_geometry_kernel.section.boundary.labels`

Wall-solid / core / residual label classification for hybrid properties. Module, 81 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/labels.py).

| Name | Kind | Summary |
|---|---|---|
| `is_core_label` | function | True for sandwich-core bay labels (constructive polygon path). |
| `is_insert_label` | function | True for LE/TE insert labels. |
| `is_residual_label` | function | True for LE/TE inserts on the residual φ path. |
| `is_skin_label` | function | True for outer-skin wall labels (full or suction/pressure). |
| `is_wall_solid_label` | function | True for skin / web / spar-cap / constructive-insert wall solids. |
| `is_constructive_label` | function | True for any label integrated via constructive polygons (walls + cores). |
| `classify_property_labels` | function | Split section labels into (constructive_labels, residual_labels). |

## `implicit_geometry_kernel.section.boundary.polygon_ops`

PolygonOps protocol: constructive Booleans and offsets behind one seam. Module, 68 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/polygon_ops.py).

| Name | Kind | Summary |
|---|---|---|
| `PolygonOps` | class | The polygon operations the section builder needs (offset, buffer, overlay), so the backend can be swapped. |
| `PolygonOps.offset_inward` | method |  |
| `PolygonOps.buffer` | method |  |
| `PolygonOps.intersection` | method |  |
| `PolygonOps.difference` | method |  |
| `PolygonOps.distance` | method |  |
| `PolygonOps.union` | method |  |
| `PolygonOps.make_valid` | method |  |
| `PolygonOps.rotate` | method |  |
| `PolygonOps.envelope` | method |  |
| `PolygonOps.orient` | method |  |
| `PolygonOps.translate` | method |  |
| `oriented_rings` | function | Exterior then holes as numpy rings (CCW exterior). |

## `implicit_geometry_kernel.section.boundary.polygons`

Constructive polygon helpers; GEOS algorithms go through `implicit_geometry_kernel.geos`. Module, 391 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/polygons.py).

| Name | Kind | Summary |
|---|---|---|
| `GeosPolygonOps` | class | GEOS buffer and overlay via `lib`. |
| `GeosPolygonOps.buffer` | method |  |
| `GeosPolygonOps.offset_inward` | method |  |
| `GeosPolygonOps.intersection` | method |  |
| `GeosPolygonOps.difference` | method |  |
| `GeosPolygonOps.distance` | method |  |
| `GeosPolygonOps.union` | method |  |
| `GeosPolygonOps.make_valid` | method |  |
| `GeosPolygonOps.rotate` | method |  |
| `GeosPolygonOps.envelope` | method |  |
| `GeosPolygonOps.orient` | method |  |
| `GeosPolygonOps.translate` | method |  |
| `GeosPolygonOps.explain_validity` | method |  |
| `KernelPolygonOps` | class | Numpy affine maps; offset and overlay stay GEOS. |
| `envelope` | function | The rectangle `(minx, miny, maxx, maxy)` as a polygon. |
| `record_offsets` | function | Record every `offset_polygon_inward` call made inside the block. |
| `offset_polygon_inward` | function | Inward normal offset of `poly` by `depth`, the one offset operator. |
| `airfoil_polygon` | function | The aerofoil's vertices as a valid polygon. |
| `airfoil_offset_ring` | function | Vertices of the inward **normal**-offset locus `phi_airfoil = -depth`. |
| `locus_at_depth` | function | The ring at inward depth `depth` from the aerofoil surface. |
| `validate_and_orient_polygon` | function | Validate and CCW-orient a polygon. |
| `unary_union` | function | Union of `geoms` with the active polygon backend. |
| `ensure_polygon` | function | `geom` as a valid polygon or multipolygon, repaired when needed; empty raises unless `allow_empty`. |
| `rotate_geom` | function | Rotate geometry about (cx, cy) by `angle_rad` (radians, CCW). |

## `implicit_geometry_kernel.section.boundary.walls`

Exact wall-solid polygons (skin, webs, caps) for a section. Module, 370 lines, [source](../../../src/implicit_geometry_kernel/section/boundary/walls.py).

| Name | Kind | Summary |
|---|---|---|
| `emit_wall_solid_polygons` | function | Emit constructive polygons for wall-solid labels (skin / webs / caps). |

## `implicit_geometry_kernel.section.cells`

cell_wall_loops — closed mid-surface circuits around empty multicell bays. Package, 5 lines, [source](../../../src/implicit_geometry_kernel/section/cells/__init__.py).

## `implicit_geometry_kernel.section.cells.builders`

Build void-cell wall loops as the faces of the labelled wall graph. Module, 353 lines, [source](../../../src/implicit_geometry_kernel/section/cells/builders.py).

| Name | Kind | Summary |
|---|---|---|
| `build_cell_wall_loops` | function | Build the void-cell wall loops of a station from its midline strips. |

## `implicit_geometry_kernel.section.cells.geom`

Skin-ring helpers for the void-cell wall loops: ordering, closure, area. Module, 196 lines, [source](../../../src/implicit_geometry_kernel/section/cells/geom.py).

| Name | Kind | Summary |
|---|---|---|
| `shoelace_area` | function | Signed shoelace area of the open ring `pts` (positive when anticlockwise). |
| `drop_closing_vertex` | function | `pts` without its last vertex when that repeats the first within `tol`. |
| `stitch_skin_ring` | function | Chain one or more skin strips into a single closed (open-vertex) ring. |

## `implicit_geometry_kernel.section.cells.loops`

cell_wall_loops =============== Constructive cell-wall mid-surface loops from skin + web midlines. Module, 16 lines, [source](../../../src/implicit_geometry_kernel/section/cells/loops.py).

## `implicit_geometry_kernel.section.junctions`

junction_preparation home for section_geometry. Package, 10 lines, [source](../../../src/implicit_geometry_kernel/section/junctions/__init__.py).

## `implicit_geometry_kernel.section.junctions.cap_skin_bonds`

Bond every spar cap to the skin arcs it lies on (thin_wall_section TW-001). Module, 319 lines, [source](../../../src/implicit_geometry_kernel/section/junctions/cap_skin_bonds.py).

| Name | Kind | Summary |
|---|---|---|
| `bond_caps_to_skin` | function | Pair every cap with its skin, inserting correspondence vertices; emit the bonds. |

## `implicit_geometry_kernel.section.junctions.cap_web_junctions`

Insert cap midline vertices at web T-junctions. Module, 300 lines, [source](../../../src/implicit_geometry_kernel/section/junctions/cap_web_junctions.py).

| Name | Kind | Summary |
|---|---|---|
| `insert_cap_web_interior_junctions` | function | Give cap **and** web a shared node at every interior cap-web T-junction. |

## `implicit_geometry_kernel.section.junctions.prepare`

Shell midline junction preparation for strips (B-frame). Module, 99 lines, [source](../../../src/implicit_geometry_kernel/section/junctions/prepare.py).

| Name | Kind | Summary |
|---|---|---|
| `ShellMidlineJunctionPreparationOptions` | class | Options for `prepare_shell_midline_junctions`. |
| `prepare_shell_midline_junctions` | function | Prepare strip junctions for shell meshing. |

## `implicit_geometry_kernel.section.layout`

Core types for blade section geometry. Package, 11 lines, [source](../../../src/implicit_geometry_kernel/section/layout/__init__.py).

## `implicit_geometry_kernel.section.layout.anchoring`

Map placement construction strings onto wall-normal offsets (WP3 D3.1 / D3.2). Module, 177 lines, [source](../../../src/implicit_geometry_kernel/section/layout/anchoring.py).

| Name | Kind | Summary |
|---|---|---|
| `AnchoredWallGeometry` | class | Physical faces and midsurface of one wall relative to its reference face. |
| `midsurface_offset_from_reference_m` | function | Signed depth of the wall midsurface from the fixed reference face. |
| `physical_face_offsets_from_reference_m` | function | `(reference, free[, second_free])` offsets from the fixed reference face. |
| `anchored_wall_geometry` | function | Derive face and midsurface offsets for a placement construction. |
| `anchored_wall_geometry_from_policy` | function | Duck-typed entry for a layup `PlyPlacementPolicy` (or any object with the fields). |
| `default_construction_for_kind` | function | `(reference_face, build_direction, policy_id)` for a strip kind. |
| `airfoil_inward_depth_for_midsurface` | function | Depth from the authoring OML to the wall midsurface (airfoil SDF convention). |

## `implicit_geometry_kernel.section.layout.cap_placement`

Declarative spar-cap placement rules for parametric SectionLayout. Module, 107 lines, [source](../../../src/implicit_geometry_kernel/section/layout/cap_placement.py).

| Name | Kind | Summary |
|---|---|---|
| `CapPlacementRule` | class | Cap placement policy (additive; SystemLayoutSpec remains catalogue truth). |
| `CapPlacementRule.none` | method |  |
| `CapPlacementRule.fixed_band` | method |  |
| `CapPlacementRule.per_web_pads` | method |  |
| `CapPlacementRule.continuous_box` | method |  |
| `CapPlacementRule.from_chord_windows` | method | Family-B band from published chord windows `((lo, hi), ...)`. |
| `CapPlacementRule.from_side_windows` | method | Family-B caps with their own chord window on each side (fractions from the LE). |
| `CapPlacementRule.from_structural_family` | method |  |

## `implicit_geometry_kernel.section.layout.collision`

Placement collision checks — raise, do not repair (WP3 D3.3). Module, 123 lines, [source](../../../src/implicit_geometry_kernel/section/layout/collision.py).

| Name | Kind | Summary |
|---|---|---|
| `PlacementGeometryError` | class | A placement realisation is geometrically invalid. |
| `PlacementCollision` | class | One detected collision / inversion under a placement change. |
| `assert_anchored_wall_feasible` | function | Refuse non-positive thickness or inverted free-face offsets. |
| `find_placement_collisions` | function | Detect cap/skin intrusion, negative cavity, and wall inversions. |
| `raise_on_placement_collisions` | function | Raise `PlacementGeometryError` when any collision is found. |

## `implicit_geometry_kernel.section.layout.handoff`

Stamp placement identity onto `ShellMidlineStrip` (WP3 D3.4). Module, 130 lines, [source](../../../src/implicit_geometry_kernel/section/layout/handoff.py).

| Name | Kind | Summary |
|---|---|---|
| `placement_stamp_for_kind` | function | Default placement stamp fields for a strip `kind` (policy id + reference). |
| `require_placement_stamp` | function | Refuse a partial placement claim (policy without digest/face). |
| `stamp_strip_placement_fields` | function | Return `strip` with the three placement fields populated. |
| `stamp_strip_placement` | function | Stamp defaults for `kind`, optionally overriding with explicit fields. |
| `stamp_strips_placement` | function | Stamp strips when a per-kind placement digest is provided. |

## `implicit_geometry_kernel.section.layout.section_axes`

Chord-frame reference stations for structural family B (single-band caps). Module, 31 lines, [source](../../../src/implicit_geometry_kernel/section/layout/section_axes.py).

| Name | Kind | Summary |
|---|---|---|
| `pitch_axis_x_from_le` | function | Chordwise x at `fraction * chord` measured from the leading edge. |
| `max_thickness_chord_x` | function | Chord station where `thickness_distribution` is maximal (sampled). |

## `implicit_geometry_kernel.section.layout.section_layout`

Parametric SectionLayout facade over the SystemType catalogue. Module, 109 lines, [source](../../../src/implicit_geometry_kernel/section/layout/section_layout.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionLayout` | class | Parametric layout: web fractions + orientation + cap placement. |
| `SectionLayout.n_webs` | property |  |
| `SectionLayout.key` | property | Catalogue preset id when this layout came from (or re-attached to) the registry. |
| `SectionLayout.has_spar_caps` | property | True when cap placement is not `none` (or the catalogue flag is set). |
| `SectionLayout.web_orientation` | property | Alias for `orientation` (SystemLayoutSpec vocabulary). |
| `SectionLayout.from_catalogue_key` | method |  |
| `SectionLayout.from_system_layout_spec` | method | Lift a catalogue preset into the parametric `SectionLayout` SoT. |
| `SectionLayout.to_system_layout_spec` | method | Best-effort catalogue round-trip when `catalogue_key` is set. |

## `implicit_geometry_kernel.section.layout.spar_cap_runout`

Spar-cap run-out: terminate caps when they cannot be built at gauge. Module, 264 lines, [source](../../../src/implicit_geometry_kernel/section/layout/spar_cap_runout.py).

| Name | Kind | Summary |
|---|---|---|
| `max_spar_from_cavity` | function | Upper bound on each spar cap so upper/lower never meet [m]. |
| `apply_spar_cap_runout` | function | Return resolution, possibly stepped to `layout_without_spar_caps`. |

## `implicit_geometry_kernel.section.layout.structural`

Structural family labels and fixed-cap anchors for station assembly. Module, 32 lines, [source](../../../src/implicit_geometry_kernel/section/layout/structural.py).

| Name | Kind | Summary |
|---|---|---|
| `parse_fixed_cap_anchor` | function | Normalise a fixed cap anchor to `"pitching"` or `"max_thickness"`; anything else is a `ValueError`. |

## `implicit_geometry_kernel.section.layout.thickness_limits`

Realistic lower bounds (m) on explicit SDF wall-solid thickness. Module, 30 lines, [source](../../../src/implicit_geometry_kernel/section/layout/thickness_limits.py).

| Name | Kind | Summary |
|---|---|---|
| `clamp_skin_thickness_m` | function | Skin thickness raised to the smallest realistic skin wall. |
| `clamp_web_thickness_m` | function | Web thickness raised to the smallest realistic web wall. |
| `clamp_spar_thickness_m` | function | Spar-cap thickness raised to the smallest realistic cap wall. |

## `implicit_geometry_kernel.section.layout.types`

Core public types for section geometry workflows. Module, 7 lines, [source](../../../src/implicit_geometry_kernel/section/layout/types.py).

## `implicit_geometry_kernel.section.midlines`

midlines home for section_geometry. Package, 1 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/__init__.py).

## `implicit_geometry_kernel.section.midlines.cap_skin_ray_resample`

Resample cap interiors via inward rays from the skin master ring. Module, 368 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/cap_skin_ray_resample.py).

| Name | Kind | Summary |
|---|---|---|
| `concat_skin_ring_vertices` | function | Concatenate all skin `midline_twisted_pitch_axis_blade_frame` strips in list order; dedupe shared joints. |
| `skin_ring_vertex_tangents` | function | Unit tangent at each ring vertex; ring treated closed (last → first edge). |
| `pick_inward_ray_direction` | function | Choose `+/- n_ccw` so the ray points generally toward the cap interior. |
| `resample_cap_interiors_from_skin_rays` | function | Replace interior vertices of each cap using inward rays from skin master ring. |

## `implicit_geometry_kernel.section.midlines.export`

shell_midline_export ==================== Export `section_geometry` subcomponent midlines as FE-agnostic `ShellMidlineStrip` records in the blade (B) frame. Module, 270 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/export.py).

| Name | Kind | Summary |
|---|---|---|
| `build_shell_midline_strips` | function | Extract per-subcomponent midline strips from a `SectionMidlineHost`. |
| `build_solid_cap_strips` | function | Cap recipe midlines for stacked **solids** on `cut.walls`. |

## `implicit_geometry_kernel.section.midlines.host`

Public section host Protocol for midline / mesh export (C++-portable seam). Module, 123 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/host.py).

| Name | Kind | Summary |
|---|---|---|
| `ShellComponentLike` | class | Chord-frame shell solid that can emit a midline polyline. |
| `ShellComponentLike.midline_polyline` | method |  |
| `SkinShellComponentLike` | class | Outer-skin solid ABI: closed midline + wall thickness. |
| `SkinShellComponentLike.midline_polyline` | method |  |
| `WebShellComponentLike` | class | Shear-web solid ABI: open midline + thickness + alignment. |
| `WebShellComponentLike.midline_polyline` | method |  |
| `CapShellComponentLike` | class | Spar-cap solid ABI: open midline + `cap_height` + `surface`. |
| `CapShellComponentLike.midline_polyline` | method |  |
| `SectionMidlineHost` | class | Section objects that can emit FE-agnostic midline strips. |
| `SectionMidlineHost.airfoil` | property | Airfoil SDF / outline carrier used for LE/TE and chord. |
| `SectionMidlineHost.twist_rad` | property | Section twist angle in radians (S → B frame). |
| `SectionMidlineHost.components_unrotated` | property | Chord-frame skin + web (+ core) components keyed by label. |
| `SectionMidlineHost.spar_cap_components_unrotated` | property | Chord-frame spar-cap components keyed by label (may be empty). |
| `SectionMidlineHost.components` | property | Active labelled component map. |
| `SectionMidlineHost.labels` | property | Component labels in map order. |
| `resolve_section_host` | function | Unwrap wrappers that expose `underlying_section` when present. |

## `implicit_geometry_kernel.section.midlines.junction_primitives`

Analytic junction primitives (axis × offset locus / final cap polyline). Module, 153 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/junction_primitives.py).

| Name | Kind | Summary |
|---|---|---|
| `intersect_axis_offset_ring` | function | Intersect a 2-point axis with the offset locus at `depth`. |
| `solve_web_foot_on_skin_mid` | function | Web-foot candidates: axis × skin mid-surface (offset depth = t/2). |
| `intersect_axis_cap_polyline` | function | Production interior detector: web axis × final cap polyline. |
| `solve_interior_cap_web_hits` | function | Interior crossings for topology. |

## `implicit_geometry_kernel.section.midlines.offset_ring`

Midline-facing offset-ring helpers (sibling `offset_math`). Module, 17 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/offset_ring.py).

## `implicit_geometry_kernel.section.midlines.ring_geometry`

Closed-ring and open-polyline geometry helpers for shell strip topology. Module, 407 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/ring_geometry.py).

| Name | Kind | Summary |
|---|---|---|
| `closed_ring_edge_data` | function | Per-edge length, arc offset at each vertex start, and perimeter `L`. |
| `merge_sorted_s_values` | function | Sorted arc positions with any closer than `tol_m` to the previous kept one dropped. |
| `nearest_on_closed_polyline` | function | Closest point on a closed polygonal ring; returns `(s, yz)` with `s` in `[0, L)`. |
| `nearest_on_closed_polyline_many` | function | Batch closest points on a closed ring; returns `(s[M], yz[M,2])`. |
| `yz_at_s_on_closed_ring` | function | The point at arc length `s` (taken modulo the perimeter `L`) on a closed ring. |
| `arc_polyline_no_wrap` | function | Polyline samples from `s_lo` to `s_hi` along the ring (`s_lo < s_hi`). |
| `arc_polyline_wrap` | function | Arc from `s_lo` forward through `L` and `0` to `s_hi` (`s_lo > s_hi` on the circle). |
| `open_polyline_prefix_lengths` | function | Cumulative distance along open polyline `pts`; `prefix[i]` = arc to vertex `i`. |
| `intersect_open_segments_2d` | function | Strict-interior intersection of segment `a0a1` with `b0b1`; `ta,tb` in `(0,1)`. |
| `intersect_open_polylines_2d` | function | All strict-interior edge×edge intersections of two open polylines. |
| `intersect_web_axis_open_polyline_2d` | function | Interior hits of the web axis (`web[0]→web[-1]`) against an open polyline. |
| `open_polyline_min_segment_length` | function | Shortest segment of an open polyline; infinite with fewer than two points. |
| `point_to_open_polyline_nearest` | function | Nearest distance and point from 2-D point `p` to open polyline `w`. |
| `points_to_open_polyline_distances` | function | Nearest distance from each 2-D point to open polyline `w`, in one vectorised pass. |
| `normal_2d_ccw` | function | Unit normal: 90° CCW rotation of a 2-D tangent (same convention as MITC4 assembly). |

## `implicit_geometry_kernel.section.midlines.skin_split`

Split outer skin midlines into hierarchical suction/pressure × LE/bay/TE arcs. Module, 354 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/skin_split.py).

| Name | Kind | Summary |
|---|---|---|
| `split_skin_at_junctions` | function | Snap web/cap feet and panelise skin into suction/pressure × LE/bay/TE arcs. |

## `implicit_geometry_kernel.section.midlines.skin_split_footprints`

Split host skins at cap-footprint ends (loop-run uniqueness). Module, 144 lines, [source](../../../src/implicit_geometry_kernel/section/midlines/skin_split_footprints.py).

| Name | Kind | Summary |
|---|---|---|
| `split_skin_at_cap_footprints` | function | Split host skins at cap-footprint ends so loop run names stay unique. |

## `implicit_geometry_kernel.section.properties`

Home for gated `properties_map`. Package, 1 lines, [source](../../../src/implicit_geometry_kernel/section/properties/__init__.py).

## `implicit_geometry_kernel.section.properties.area_mesh`

Thin adapter: section SDF components → shared 2-D quadtree area mesh. Module, 176 lines, [source](../../../src/implicit_geometry_kernel/section/properties/area_mesh.py).

| Name | Kind | Summary |
|---|---|---|
| `section_phi_samplers` | function | Build φ samplers for each labelled SDF component on `section`. |
| `build_shared_section_quadtree` | function | One quadtree refined to the union of all subcomponent boundaries. |
| `section_properties_via_quadtree` | function | Compute component section properties on a shared adaptive quadtree. |
| `build_section_area_meshes` | function | Per-component quadtree meshes (legacy helper; prefer shared mesh for properties). |

## `implicit_geometry_kernel.section.properties.backend`

Property backend configuration for section_geometry. Module, 93 lines, [source](../../../src/implicit_geometry_kernel/section/properties/backend.py).

| Name | Kind | Summary |
|---|---|---|
| `props_backend_from_env` | function | The property backend named by `SECTION_GEOMETRY_PROPS_BACKEND` (aliases accepted), else `default`. |
| `quadtree_spec_for_airfoil` | function | Default `QuadtreeSpec` sized to an airfoil bounding box. |
| `quadtree_spec_to_dict` | function | A `QuadtreeSpec` as a plain dict, for reports and JSON. |

## `implicit_geometry_kernel.section.properties.compute`

Section property backend wiring for SectionPropertiesReport. Module, 236 lines, [source](../../../src/implicit_geometry_kernel/section/properties/compute.py).

| Name | Kind | Summary |
|---|---|---|
| `compute_section_properties` | function | Compute section properties for all labels using grid, quadtree, hybrid or green. |

## `implicit_geometry_kernel.section.properties.eval_cache`

Station-local cache for grid-evaluated component SDF fields. Module, 109 lines, [source](../../../src/implicit_geometry_kernel/section/properties/eval_cache.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionEvalCache` | class | Memoize grid IR evaluation outputs by `(grid_id, label)`. |
| `SectionEvalCache.get` | method |  |
| `SectionEvalCache.set` | method |  |
| `SectionEvalCache.get_or_eval` | method |  |
| `SectionEvalCache.get_or_eval_with_owner` | method |  |
| `SectionEvalCache.clear` | method |  |

## `implicit_geometry_kernel.section.properties.export`

interface.export ================ Data export utilities for section geometry. Module, 16 lines, [source](../../../src/implicit_geometry_kernel/section/properties/export.py).

## `implicit_geometry_kernel.section.properties.export_section_json`

Full section JSON export (properties, boundaries, optional medial axes). Module, 297 lines, [source](../../../src/implicit_geometry_kernel/section/properties/export_section_json.py).

| Name | Kind | Summary |
|---|---|---|
| `export_section_json` | function | Export a complete section description to JSON. |

## `implicit_geometry_kernel.section.properties.green`

Green's-theorem section properties per label (backend `"green"`) and their shape sensitivities. Module, 227 lines, [source](../../../src/implicit_geometry_kernel/section/properties/green.py).

| Name | Kind | Summary |
|---|---|---|
| `label_boundary_paths` | function | Each constructive label's boundary as tagged paths, in the section frame. |
| `green_section_properties` | function | Per-label properties of the constructive labels by Green's theorem on tagged boundaries. |
| `section_property_sensitivity` | function | Derivatives of each label's area, centroid and second moments with respect to `p`. |

## `implicit_geometry_kernel.section.properties.handoff`

Peer handoffs from geometry → `section_properties`. Module, 143 lines, [source](../../../src/implicit_geometry_kernel/section/properties/handoff.py).

| Name | Kind | Summary |
|---|---|---|
| `fiber_extents_from_outline` | function | OML AABB half-extents about `(Cx, Cy)` for section moduli `W_x, W_y`. |
| `fiber_extents_from_airfoil` | function | Fiber extents from an airfoil OML (`vertices`) about `(Cx, Cy)`. |
| `outer_polygon_from_airfoil` | function | Kernel polygon of the airfoil OML in geometry/NACA frame (warping `Jt`). |
| `topology_for_section_properties` | function | Pack `topology=` for `compute_station_section_properties`. |

## `implicit_geometry_kernel.section.properties.polygons`

Shoelace section properties from constructive wall-solid polygons. Module, 92 lines, [source](../../../src/implicit_geometry_kernel/section/properties/polygons.py).

| Name | Kind | Summary |
|---|---|---|
| `section_properties_from_polygons` | function | Compute per-label section properties matching the quadtree report schema. |

## `implicit_geometry_kernel.section.properties.properties_report`

Section properties report container and tabular outputs. Module, 200 lines, [source](../../../src/implicit_geometry_kernel/section/properties/properties_report.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionPropertiesReport` | class | Compute and collect section properties for all subcomponents. |
| `SectionPropertiesReport.from_precomputed` | method | Wrap already-computed properties / mesh (skip rebuild in export). |
| `SectionPropertiesReport.backend_meta` | property | Backend metadata (quadtree stats, grid size, profiling counters). |
| `SectionPropertiesReport.mesh` | property | Shared quadtree mesh (`QuadTreeMesh`) for the quadtree backend, else None. |
| `SectionPropertiesReport.summary` | method | Return a formatted string summary. |
| `SectionPropertiesReport.to_dict` | method | Return all properties as a plain dict. |
| `SectionPropertiesReport.to_json` | method | Serialise to JSON file. |
| `SectionPropertiesReport.to_csv` | method | Write properties to a flat CSV file. |
| `SectionPropertiesReport.to_dataframe` | method | Return a pandas DataFrame (requires pandas). |

## `implicit_geometry_kernel.section.properties.section_evaluator`

Section-level IR evaluator with shared subtree memoization. Module, 148 lines, [source](../../../src/implicit_geometry_kernel/section/properties/section_evaluator.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionFieldEvaluator` | class | Evaluate labelled section components with shared IR memo per point batch. |
| `SectionFieldEvaluator.from_section` | method |  |
| `SectionFieldEvaluator.labels` | property |  |
| `SectionFieldEvaluator.exprs_for` | method | Return the IR expressions for `labels` that are registered. |
| `SectionFieldEvaluator.eval_labels` | method | Evaluate multiple labels on the same point batch with one shared memo. |
| `SectionFieldEvaluator.eval` | method |  |
| `SectionFieldEvaluator.sample` | method |  |
| `SectionFieldEvaluator.eval_union` | method |  |
| `SectionFieldEvaluator.make_multi_sampler` | method | Return a callable that evaluates all labels on one point batch. |
| `SectionFieldEvaluator.make_sampler` | method |  |
| `SectionFieldEvaluator.make_samplers` | method |  |

## `implicit_geometry_kernel.section.properties.tolerance`

Tolerance propagation: covariance of section properties from covariance of the parameters. Module, 359 lines, [source](../../../src/implicit_geometry_kernel/section/properties/tolerance.py).

| Name | Kind | Summary |
|---|---|---|
| `tolerance_std` | function | Standard deviation of a parameter stated as a symmetric tolerance `±half_width`. |
| `parameter_covariance` | function | Covariance matrix `D R D` from standard deviations and a correlation matrix. |
| `propagate_covariance` | function | First-order covariance `J cov J^T` of quantities with Jacobian `J` (`(m, n)`). |
| `SectionPropertyJacobian` | class | Derivatives of every label's properties with respect to a vector of parameters. |
| `SectionPropertyJacobian.index` | method | Row of `quantity` of `label`. |
| `SectionPropertyJacobian.row` | method | Gradient of one quantity of one label, `(len(parameters),)`. |
| `SectionPropertyJacobian.linearised` | method | First-order prediction of `values` at another parameter vector. |
| `section_property_jacobian` | function | Jacobian of each label's area, centroid and second moments in a vector of parameters. |
| `SectionPropertyCovariance` | class | First-order covariance of every label's properties (R7.22). |
| `SectionPropertyCovariance.labels` | property | Labels, in row order. |
| `SectionPropertyCovariance.value` | method | Nominal value (the first-order mean). |
| `SectionPropertyCovariance.variance` | method | Variance of one quantity of one label. |
| `SectionPropertyCovariance.std` | method | Standard deviation of one quantity of one label. |
| `SectionPropertyCovariance.cov` | method | Covariance of two quantities, of the same label or of two labels. |
| `SectionPropertyCovariance.correlation` | method | Correlation coefficient of two quantities (`nan` if either is exact). |
| `SectionPropertyCovariance.block` | method | `(6, 6)` covariance of one label's quantities, in `QUANTITIES` order. |
| `SectionPropertyCovariance.band` | method | `value ± k std`. |
| `SectionPropertyCovariance.variance_shares` | method | Share of one quantity's variance owed to each parameter. |
| `SectionPropertyCovariance.summary` | method | `{label: {quantity: {"value", "std"}}}`. |
| `section_property_covariance` | function | First-order covariance of each label's area, centroid and second moments (R7.22). |

## `implicit_geometry_kernel.section.spec`

Section input types and the geometry worker (validation, resolve, build). Package, 49 lines, [source](../../../src/implicit_geometry_kernel/section/spec/__init__.py).

## `implicit_geometry_kernel.section.spec.build`

Geometry worker entry: assemble a section and emit gated carriers. Module, 238 lines, [source](../../../src/implicit_geometry_kernel/section/spec/build.py).

| Name | Kind | Summary |
|---|---|---|
| `build_section_geometry` | function | Geometry worker entry: assemble section and emit gated carriers. |

## `implicit_geometry_kernel.section.spec.layout_resolution`

Station layout resolution: drop webs that do not fit, then step the layout down. Module, 318 lines, [source](../../../src/implicit_geometry_kernel/section/spec/layout_resolution.py).

| Name | Kind | Summary |
|---|---|---|
| `resolve_web_x_positions` | function | Web chordwise positions in metres for one section. |
| `StationLayoutResolution` | class | What a station actually builds, once webs that do not fit are dropped. |
| `StationLayoutResolution.concept_key` | property | Authored catalogue token. |
| `StationLayoutResolution.stepped_down` | property |  |
| `resolve_station_layout` | function | Resolve the layout a station can actually carry, before building anything. |

## `implicit_geometry_kernel.section.spec.options`

Computational choices for building a section. Module, 82 lines, [source](../../../src/implicit_geometry_kernel/section/spec/options.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionOptions` | class | Outputs, props backend, quadtree settings and sample counts. |
| `SectionOptions.from_kwargs` | method |  |

## `implicit_geometry_kernel.section.spec.prep`

Prep helpers and sized-section assembly for the geometry worker. Module, 231 lines, [source](../../../src/implicit_geometry_kernel/section/spec/prep.py).

| Name | Kind | Summary |
|---|---|---|
| `section_geometry_prep_key` | function | Stable cache key for a geometry worker call (layout + airfoil + DVs + gates). |
| `build_section_with_thicknesses` | function | Build sized implicit section geometry for a layout and free DVs. |

## `implicit_geometry_kernel.section.spec.results`

Section geometry worker result dataclasses. Module, 167 lines, [source](../../../src/implicit_geometry_kernel/section/spec/results.py).

| Name | Kind | Summary |
|---|---|---|
| `normalize_output_gates` | function | Validate `outputs` gate names. |
| `DroppedWeb` | class | Web dropped while resolving spanwise anchors at a station. |
| `SectionPropertiesMeta` | class | Frozen bag of property-backend metadata from `compute_section_properties`. |
| `SectionPropertiesMeta.from_mapping` | method |  |
| `SectionGeometryResult` | class | Stable worker output; gated carriers are `None` when not requested. |

## `implicit_geometry_kernel.section.spec.runner`

Geometry worker runner: layout resolution + section build. Module, 184 lines, [source](../../../src/implicit_geometry_kernel/section/spec/runner.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionGeometry` | class | Resolve the effective station layout, then build the section geometry. |
| `SectionGeometry.resolve` | method | Resolve the effective layout **without building geometry**. |

## `implicit_geometry_kernel.section.spec.runner_lifecycle`

Execute / results lifecycle for SectionGeometry. Module, 136 lines, [source](../../../src/implicit_geometry_kernel/section/spec/runner_lifecycle.py).

| Name | Kind | Summary |
|---|---|---|
| `RunnerLifecycleMixin` | class | The run half of `SectionGeometry`: resolve the layout, assemble, step down webs when infeasible, and cache the result. |
| `RunnerLifecycleMixin.execute` | method | Resolve layout then build geometry. |
| `RunnerLifecycleMixin.get_results` | method | Return the built `SectionGeometryResult`. |
| `RunnerLifecycleMixin.get_layout_resolution` | method | Return the effective layout (anchored webs, drops). |
| `RunnerLifecycleMixin.prep_key` | property | Cache key for this station's geometry inputs. |

## `implicit_geometry_kernel.section.spec.section_spec`

Frozen geometry input for one station: layout, airfoil, twist, gauges, webs. Module, 338 lines, [source](../../../src/implicit_geometry_kernel/section/spec/section_spec.py).

| Name | Kind | Summary |
|---|---|---|
| `resolve_skin_gauges` | function | Return `(suction_surface, pressure_surface)` gauges [m]. |
| `resolve_skin_thickness` | function | Scalar skin thickness for cavity / anchor probes (`max(SS, PS)`). |
| `resolve_spar_cap_thickness` | function | Scalar, or `(suction, pressure)` when the two caps differ. |
| `resolve_shear_web_thickness` | function | Scalar or per-web list of shear-web thicknesses [m]. |
| `resolve_twist_rad` | function | Canonical twist [rad]. |
| `Gauges` | class | Wall thicknesses in metres: skin suction/pressure, spar cap, shear web. |
| `Gauges.skin` | property |  |
| `Gauges.skin_max` | property |  |
| `Gauges.web_arg` | property |  |
| `SectionSpec` | class | One name per geometry quantity. |
| `SectionSpec.from_kwargs` | method | Build a spec from the historical keyword form. |

## `implicit_geometry_kernel.section.spec.worker`

Use-case-agnostic section geometry worker facade. Module, 45 lines, [source](../../../src/implicit_geometry_kernel/section/spec/worker.py).

## `implicit_geometry_kernel.section.walls`

Dual-emission wall recipes. Package, 24 lines, [source](../../../src/implicit_geometry_kernel/section/walls/__init__.py).

## `implicit_geometry_kernel.section.walls.base`

Base class for IR-backed section subcomponents. Module, 52 lines, [source](../../../src/implicit_geometry_kernel/section/walls/base.py).

| Name | Kind | Summary |
|---|---|---|
| `expr_callable` | function | Standalone callable wrapper for a single IR subtree. |
| `SectionComponent` | class | IR-backed SDF component; `__call__` evaluates `self.expr`. |
| `SectionComponent.with_expr` | method | Same component type with a replaced IR subtree. |
| `SectionComponent.twisted` | method | Rotate `expr` into the B-frame; preserve the concrete subclass. |
| `twist_component` | function | Return a component whose expr is rotated into the B-frame. |

## `implicit_geometry_kernel.section.walls.inserts`

Leading- and trailing-edge insert subcomponents. Module, 105 lines, [source](../../../src/implicit_geometry_kernel/section/walls/inserts.py).

| Name | Kind | Summary |
|---|---|---|
| `TEInsert` | class | Trailing-edge reinforcement zone. |
| `LEInsert` | class | Leading-edge nose insert (solid glass or carbon nose block). |

## `implicit_geometry_kernel.section.walls.outer_skin`

Outer skin subcomponent (full annulus or SS/PS half-annulus). Module, 264 lines, [source](../../../src/implicit_geometry_kernel/section/walls/outer_skin.py).

| Name | Kind | Summary |
|---|---|---|
| `split_closed_ring_ss_ps` | function | Split a closed mid-ring into open SS (TE→LE) and PS (LE→TE) polylines. |
| `OuterSkin` | class | Skin wall of uniform thickness grown from a fixed reference face. |
| `OuterSkin.midline_polyline` | method | Return the skin mid-surface polyline. |

## `implicit_geometry_kernel.section.walls.sandwich_core`

Sandwich core subcomponent. Module, 92 lines, [source](../../../src/implicit_geometry_kernel/section/walls/sandwich_core.py).

| Name | Kind | Summary |
|---|---|---|
| `SandwichCore` | class | Foam/balsa core infill: inside inner skin, outside all wall solids. |

## `implicit_geometry_kernel.section.walls.shear_web`

Shear web subcomponent. Module, 217 lines, [source](../../../src/implicit_geometry_kernel/section/walls/shear_web.py).

| Name | Kind | Summary |
|---|---|---|
| `ShearWebComponent` | class | Constant-thickness shear web as a shell around a capsule axis. |
| `ShearWebComponent.midline_polyline` | method |  |

## `implicit_geometry_kernel.section.walls.spar_cap`

Spar cap subcomponent. Module, 165 lines, [source](../../../src/implicit_geometry_kernel/section/walls/spar_cap.py).

| Name | Kind | Summary |
|---|---|---|
| `SparCap` | class | Constant-thickness spar cap flush against the inner skin surface. |
| `SparCap.midline_polyline` | method |  |

## `implicit_geometry_kernel.section.walls.tagged`

Stamp `FeatureTable` ids onto section wall solids (recipes and IR). Module, 26 lines, [source](../../../src/implicit_geometry_kernel/section/walls/tagged.py).

| Name | Kind | Summary |
|---|---|---|
| `kind_from_label` | function | The wall kind (skin, cap, web, …) of a section label. |
| `tagged_component` | function | Wrap a recipe component as a tagged `SDFNode` (`phi` from its IR `expr`). |

## `implicit_geometry_kernel.section.walls.walls`

Frozen wall recipes that delegate polygon emission to constructive emitters. Module, 373 lines, [source](../../../src/implicit_geometry_kernel/section/walls/walls.py).

| Name | Kind | Summary |
|---|---|---|
| `SkinWall` | class | Outer-skin annulus recipe (constructive polygon emission). |
| `SkinWall.to_sdf_component` | method | Return the existing `OuterSkin` instance for this recipe. |
| `SkinWall.to_boundary_polygon` | method |  |
| `SkinWall.to_midline` | method |  |
| `SkinWall.to_sdf_expr` | method |  |
| `WebWall` | class | Shear-web stadium recipe (constructive polygon emission). |
| `WebWall.to_sdf_component` | method |  |
| `WebWall.to_boundary_polygon` | method |  |
| `WebWall.to_midline` | method |  |
| `WebWall.to_sdf_expr` | method |  |
| `StiffenerWall` | class | Branch stiffener recipe. |
| `CapWall` | class | Spar-cap slab recipe (constructive polygon emission). |
| `CapWall.to_sdf_component` | method |  |
| `CapWall.to_boundary_polygon` | method |  |
| `CapWall.to_midline` | method |  |
| `CapWall.to_sdf_expr` | method |  |
| `InsertWall` | class | LE/TE insert recipe — constructive by default once parity is locked. |
| `InsertWall.to_sdf_component` | method | Build the existing LE/TE insert component (SDF / IR path). |
| `InsertWall.to_boundary_polygon` | method |  |
| `InsertWall.to_midline` | method |  |
| `InsertWall.to_sdf_expr` | method |  |
| `CoreWall` | class | Sandwich-core bay recipe (constructive polygon emission). |
| `CoreWall.to_sdf_component` | method |  |
| `CoreWall.to_boundary_polygon` | method |  |
| `CoreWall.to_midline` | method |  |
| `CoreWall.to_sdf_expr` | method |  |
