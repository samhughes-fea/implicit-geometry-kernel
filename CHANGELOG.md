# Changelog

## [Unreleased]

- CI runs the test suites in parallel (#477). Every `pytest` job of `tests.yml` spreads the tests over one worker per core with pytest-xdist (`-n auto --dist worksteal`, now in the `dev` extra and `requirements/ci.txt`), with one BLAS thread per worker, and stops after 90 minutes. The 3.13 coverage run is split over two `coverage shard` jobs by whole test files (new `pytest --shard K/N`, balanced by the per-file times in `tests/shard_weights.json`, written by `scripts/shard_weights.py`); the job named `pytest (3.13)` combines their data and applies the same floors, so the required checks keep their names. The anisotropic-section-model consumer check runs with pytest-xdist too. The tests workflow went from 61 to 125 minutes to about 25. Pull requests run only the fast tier: lint, mypy, build, `core-install` and the tests not marked slow on Python 3.11, about five minutes. `tests/slow_tests.txt` (new; replaces the list in `tests/conftest.py`) marks every test of 2 s or more, about 760 of 3,580. The full tier (every test on 3.11 and 3.12, the coverage shards, the examples) runs on every push to `main`, weekly, by hand, and on a pull request labelled `full-ci`; the consumers' suites move to the new `consumers.yml`, on every push to `main` and with `full-ci`. No library change. (#478)
- **Fixed:** the shell mesh of a layout whose aft web starts close to the root no longer has an inverted quad there (decision 0052 rule 4, plan row SS5, #448). The partition mesher's ring started at the trailing-edge closure's first node, which jumps where a web starts and its cap takes one side of the closure (0.21 m round the root of `4D-F-PA-10R` in a bay 26 mm long); it now starts at the ring's trailing-edge vertex, which moves smoothly along the span, and the closure holds the ring's first segments, its last, or both (R9 Section 3.18). Rows beside a bay shorter than half the target edge are graded so two neighbouring bays differ by at most a factor of two (R9.31); other gaps keep their equal bays. Lines that stand on one another meet a third line together, and a closure boundary that is there does not meet the ring start. A triangle of a bay where the closure covers a strip at one station only is the closure's (it took the other station's panel, which the strict check refuses). All eighteen gallery layouts now build, with scaled Jacobian at least 0.36 and the row rule met; nine meet the whole sizing contract and nine hold between 1 and 23 quads thinner than a tenth of the asked edge. Node numbering round the ring changes on blades with a trailing-edge closure (#472).
- The two integration methods are two directories that do not import each other (decision 0053, plan row DL5b, #455). `integration/boundary/` holds the integrals taken round the boundary (`shoelace`, `green`, `offset_boundary`, `thin_wall`) and `integration/area/` the ones taken over the area (the quadtree with `spec`, `types`, `build` and `contour`; `integration/quadtree/` is folded into it). Each has a door, the `integration` door is built on the two, and every caller outside imports from it. `scripts/check_doors.py` has a sixth kind of problem, `dependent`, which fails if one of the two ever imports the other, so each method stays a check on the other. Eight names that `section` and `plotting` already used are now at the `integration` door as provisional: `SupportBox`, `label_boundary_segments`, `label_fill_polygons`, `leaf_bounds`, `moment_sensitivity`, `polygon_path`, `raw_moments`, `tensor_sensitivity`. The public names are unchanged and old public names still warn as before; module paths under `integration` changed. No behaviour changes; the golden numbers are unchanged. (#471)
- `section/curves/`, the second of the twelve directories of `section` (decision 0053, plan row DL6b, #455). `ring_geometry` (arc length, nearest point and intersection on closed rings and open polylines) moves from `section/midlines/` to `section/curves/`, behind a door, and the mid-lines, the junctions and the walls import it from there. The constant `_MIN_SEGMENT_LENGTH_M` is now `MIN_SEGMENT_LENGTH_M`, since another directory reads it. No behaviour changes; the golden numbers are unchanged. (#470)
- **Changed:** two shell mesh lines that come within a tenth of a local edge of each other along part of the span meet there (decision 0052 rule 1, plan row SS4c, #448): they share a node at those stations, the strip between them ends in a triangle in the bay where they part, and `check_shell_mesh` admits a skin triangle outside the trailing-edge closure only at such a meeting (R9.30). Each pair of lines is one `clamp` event. Applies with `counts="width"`. (#467)
- **Fixed:** the trailing-edge closure may cover a different set of mesh lines at each station (plan row SS4b, #448). `4D-F-PA-10R` and `5D-F-PA-10R` on the gallery blade stopped with "the trailing-edge closure covers other mesh lines at z=... than at z=0"; they now build. (#467)
- The two integration methods are named on the objects (plan row TW5, #462). `integration.INTEGRATION_METHODS` is `("boundary", "area")`: boundary integration goes round a region's outline (the shoelace sums, the smooth-curve integrals, the strip integrals) and area integration sums over cells that fill it (the quadtree, the grid). They share no code, so each can check the other. `ThinWallIntegrals` and `JetRegion` carry `method = "boundary"`; the meta of `compute_section_properties` carries `method` beside `backend` (`hybrid` and `green` are `"boundary"`, with `residual_method = "area"` for the labels they send to the quadtree; `quadtree` and `grid` are `"area"`), from the new `section.properties.backend.BACKEND_METHOD`. The shared shoelace routine is named for its side: `boundary_polygon_sums`, `boundary_polygon_centroid`, `BOUNDARY_POLYGON_SUMS`. Golden numbers unchanged. (#463)
- One law for a layer offset from a curve or a surface (plan row TW4, #462). The length or area at offset `q` along the normal is `det(1 - q S) = 1 - q tr S + q^2 det S` of the reference's (R7.24), with `tr S` the curvature of a curve or twice the mean curvature of a surface and `det S` zero or the Gaussian curvature. New `_numeric.offset_measure` and `_numeric.offset_moments` (its moments through a layer, in closed form) are now the one evaluation: the strip integral, `PointRecord.band_area`, `SurfaceTensors.area_ratio` and the node records' `area_ratio` and `band_area` call them where each had its own polynomial. No value changes; golden numbers unchanged. (#463)
- One point-in-polygon test, exact (plan row TW3, decision 0048, #462). New `geos.points_in_edges`, `points_in_ring` and `point_in_ring` decide the even-odd rule from exact orientation signs, and `geos.orientations` gives those signs for arrays (the floating determinant where it is larger than its round-off bound, the exact predicate elsewhere). The jet's cell and skin-side tests (`blade/probe.py`, two copies) and the rib fill (`mesh.fill.points_in_ring`) decided crossings by a floating-point division; they, the GEOS gateway's `Polygon.contains` and the solid section mesher now call the one test. `mesh.fill.points_in_ring` still also counts a point within the coincident tolerance of the ring. A point further from every edge than rounding is classed as before; golden numbers unchanged. (#463)
- One shoelace routine (plan row TW2, #462). New `boundary_polygon_sums(xy)` gives the area and the raw first and second moments of a polygon, or of a batch of polygons, about the origin (R7.1 to R7.5), and `boundary_polygon_centroid(xy)` its centroid; both are at the `integration` door (provisional) and live in `geos`, the lowest geometric layer, so every layer can share them. `ring_sums_S`, the strip integral, `SectionJet.regions()`, the polygon centroid of the GEOS gateway and the rib fill's cell centroid now call it, and the six private copies of the signed area (`mesh.fill`, `mesh.gmsh`, `section.cells`, the jet's cells) call `geos.signed_area`, now at the `geos` door. The quadtree keeps its own cut-leaf moments: area integration is a separate method from boundary integration, so that each can check the other. A ring without area has the mean of its vertices as centroid by an exact test for zero, where two copies used a threshold of `1e-18`. Golden numbers unchanged. (#463)
- One thin-wall integral for a mid-line, a section cut and a section jet (plan row TW1, #462). New `integration.thin_wall_integrals(source, thickness=None, *, depth=0.0, ...)` integrates a strip of thickness `t(s)` at depth `e(s)` from a reference curve with the area element `(1 - q kappa) dq ds` (R7.24), so the centre-line term, the strip's own `t^3/12` and the curvature term come from one expression; `integration.strip_integrals(a, b, thickness, start_face=, end_face=)` is the same for straight strips, each an exact quadrilateral, with a mitre where two strips of one thickness share an end point. `SectionCut.integrals()` (new) and `SectionJet.integrals()` both call it and return one record, `integration.ThinWallIntegrals`, which also has `ixx_origin`, `iyy_origin`, `ixy_origin`, `tensor` and, for one closed mid-line, `enclosed_area`, `ds_over_t` and `bredt` (R7.25). `SectionCut.thin_wall_strips()` and `SectionJet.thin_wall_strips()` give the strips. **Fixed (IN-002):** all three former integrals left out the curvature of the wall across its thickness, which on a ring is twice the `t^3/12` term they kept; the jet's layers now also end on their true faces (a cap on the web's face, a web on the skin's inner face, a cap that stops between webs square to the chord). **Changed values:** `SectionJet.integrals()` moves at order `(t/c)^2`: on six layouts at 4 mm skins `Ixx` moves by up to 5e-5 and is now within 6e-6 of the exact regions (was 2.5e-5 to 5e-5); the area is unchanged; what is left is the trailing-edge wedge (area 1.5e-5, `Iyy` 1.1e-4). `integrals(eccentric=False)` is unchanged. **Deprecated, removed in 0.9.19:** `geometric_integrals` and `GeometricIntegrals` (root and `blade`; use `SectionCut.integrals()`, which adds the through-thickness terms: `Ixx` of a 4 mm skin section +3e-4), `blade.JetIntegrals` (use `integration.ThinWallIntegrals`), `integration.thin_wall_tensors` and `ThinWallTensors` (use `thin_wall_integrals(midline, thickness)`; `.tensor` gives the `SecondMomentTensor`, `.bredt` the torsion constant). The old functions return what they did. `_deprecation.deprecated_exports` takes a release per name. Golden numbers unchanged. (#463)
- `section/inputs/`, the first of the twelve directories of `section` (decision 0053, plan row DL6a, #455). The component labels (`ComponentLabel`, from `section/assembly/labels`) and the protocols a section host and its shell components satisfy (`SectionMidlineHost`, from `section/midlines/host`) now sit in `section/inputs/`, which imports no other part of the kernel, behind a door. Every module of `section` that read them imports from that door. The public door of `section` is unchanged. No behaviour changes; the golden numbers are unchanged. (#469)
- The doors of `frames` (decision 0053, plan row DL5a, #455). The loose modules of `frames` are now in three directories, each with a door: `frames/ids/` (`frame_ids`, `frame_tags`), `frames/transforms/` (`geometry`, `point_transforms`, `span`, `swapped`, `rotations`) and `frames/tensors/` (which gains `typed`). So `implicit_geometry_kernel.frames.typed` is now `implicit_geometry_kernel.frames.tensors.typed`, `frames.rotations` is `frames.transforms.rotations`, and so on for the other six. Every name at the `frames` door is where it was, and `frames/facade.py` (`CoordinateFrameTransforms`) has not moved. The three callers in the library that reached past the door now use it. `docs/door-baseline.txt` goes from 290 lines to 287, with no line left for `frames`. Golden numbers unchanged. (#466)
- Each CSG shape of `sdf` gives its own bounding box (decision 0053, plan row DL4b, #455). `Circle`, `Box`, `RoundedBox`, `OrientedBox`, `Capsule`, `Polygon`, `Union`, `Intersect`, `Subtract`, `Offset`, `Rotate`, `Shell` and `Slab` each define `bbox()`; before, the base class imported `sdf/nodes/bbox.py` inside the method, and that module imported every shape and chose by type, so the three modules formed a ring. `sdf/nodes/bbox.py` is now the box type and its algebra (`box_union`, `box_intersect`, `box_expand`, `box_rotate`) and names no shape; `expr_bbox(expr)` still works and calls `expr.bbox()`. A shape of your own that subclasses `Expr` is unbounded (`None`) until it defines `bbox()`, as before. Boxes and golden numbers unchanged. (#465)
- The doors of `sdf` (decision 0053, plan row DL4, #455). `sdf/kernels` and `sdf/nodes` now have doors with an explicit `__all__` (the star imports are gone), and `distance`, `gradient`, `solve` and `sensitivity` are in the new directory `sdf/analysis/`: `implicit_geometry_kernel.sdf.solve` is now `implicit_geometry_kernel.sdf.analysis.solve`, and so on for the other three. Every name at the `sdf` door is where it was. The door itself holds no code: the `SDFCallable` protocol moved to `sdf/kernels/protocol.py`. Every import in the library that reached past a door of `sdf` now uses the door, and for that the `sdf` door gains 14 provisional names that `structure`, `section` and `blade` build on: `EvalCache`, `FieldOffsetNode`, `TrimNode`, `CallableSDF`, `PolylineBandSDF`, `expr_bbox`, `chord_stations`, `resolve_spacing`, the four NACA vertex and thickness functions, `sdf_polyline_unsigned_numba` and `shape_velocity`. `section` no longer calls the deprecated `compile_expr`. `docs/door-baseline.txt` goes from 380 lines to 290, with no line left for `sdf`. Golden numbers unchanged. (#464)
- **Changed:** the shell mesh's column counts follow the width of each segment along the span (decision 0052 rule 2, plan row SS4, #448). The partition mesher gave a segment between two mesh lines one count for the whole span, the largest any station needed, so on a tapering blade its columns thinned towards the tip; at `h` = 120 mm every gallery layout had 8 to 27 % of its quads with an edge under a tenth of `h`. Each skin segment and web segment now has a count per station, of one parity along the span, and a bay between two counts is quads only: a three-to-one pattern with two nodes inside the bay, placed on the section at their span position (R9.28, R9.29). `ShellMesh.node_origin` has the new value `"transition"` for those nodes, which are not on a station, and `element_quality` has the new column `target_edge`, the local edge the sizing rule asked for. Lines of a member that has ended keep at least half an edge from their neighbours. Node and element counts and numbering of every partition-meshed blade change. The layered solid carries the shell's columns through the wall, so it needs the same columns at every station: the new `mesh.column_shell_mesh` (provisional) is `shell_mesh` with one count along the span, as before this change; `layered_solid_mesh(geo, h=, zs=)` builds its shell with it, and given a shell whose counts change it raises `TopologyChangeError` naming `column_shell_mesh` (plan row SR13). `partition_mesh` takes `counts="width"` (the default) or `"span"`. Nine of the eighteen gallery layouts now meet the whole sizing contract. A skin segment's count at a station is raised until every chord is within the chordal tolerance of the section there, so the tolerance holds station by station, and a station may take up to a tenth more columns than its width needs, so a width that wavers about a whole number of edges keeps one count (a twisted blade of one section has no count change); examples `blade/21_mesh_refinement` and `blade/34_shell_mesh_outputs` state their quality and tolerance checks accordingly (#457).
- The doors of `contract`, `catalogue`, `structure` and `geos` are the only way in (decision 0053, plan row DL3, #455). Every import in the library that reached past them now imports from the door (69 lines of the baseline, and the one two-way pair between `geos` and the modules beside the packages); `geos` gains `incircle`, `orient2d` and `signed_area` at its door and `structure` gains `pchip_slopes` (provisional). `geos.wkb` is now the byte codec only (`dumps`, `decode`) and names no geometry class; `loads` lives in `geos.geom` and is still at the `geos` door, so `from implicit_geometry_kernel.geos.wkb import loads` no longer works (the `geos` package is not part of the public API). `provenance` no longer imports `geos`: `geos` registers its version and its precision grid through the new `provenance.register_dependency` and `provenance.register_tolerance` (provisional), and a record reads the same keys as before. A new test holds that the modules beside the packages import no package. `scripts/check_doors.py` takes a module that a door lists by name (`geos.lib`) as entered through the door. `docs/door-baseline.txt` goes from 450 lines to 380. Golden numbers unchanged. (#461)

## [0.9.17] - 2026-12-23

- **Changed:** the removals announced for 0.9.17 move to 0.9.18 (maintainer decision of 22 Dec, #453): the AF3 old names, the AF4 internal-tier helpers, the `SECTION_GEOMETRY_*` environment variables and `extract.classify_trailing_edge` still warn in 0.9.17, and their messages and U5 now say 0.9.18. No name is removed in this release. The release carries one labelled break of a stable name: the default `axis` of `mesh.reference_frames` (decision 0044, #440; MIGRATING, "0.9.16 to 0.9.17").
- The stacking map of the library (decision 0053 amendment 1, plan row DL2, #455): `docs/internal/STACKING_MAP.md` gives each of the 249 modules a group and a level, states six stacking rules and seven tiers, and sets the target tree and the order in which directory doors are frozen. `scripts/check_doors.py` now also reports `long-file` for a file over 1,000 lines, not counting comment-only lines; the six files over it today join `docs/door-baseline.txt`. No library module changes. (#460)
- Decision 0054: a blade is built from one definition record (plan row BD1, #458). A frozen `BladeDefinition` is to stand between every input and the loft: the windIO reader, the planform CSV reader, a `BladeConcept` and keyword authoring each return it, `BladeGeometry(definition)` builds from it, `write_windio` becomes the reader's inverse, and the archive, the recipe digest and provenance store it. The keyword form of `BladeGeometry(...)` stays and compiles to the record; `from_windio` and `from_concept` become aliases for one release when row BD4 lands. No code changes in this pull request; plan rows BD2 to BD6 follow, each with golden numbers unchanged. (#459)
- Mesh lines closer than `e h` are one line (decision 0052 rule 1, plan row SS3, #448). In the partition mesher a partition boundary that stays within `Tolerances.mesh_line` times `h` of another line at every station where it is real now stands on that line (R9.27): the two share a node, no column lies between them, both keep their keys in `ShellMesh.skeleton`, and a `clamp` event gives the boundary's largest move. On the 2D-F-PA gallery layout three boundaries 4 to 7 µm from one web foot gave quads of aspect ratio 15,789; the worst is now 242 and the shortest edge 0.45 mm. Web feet, boundaries of the trailing-edge closure and sub-partition band edges do not move, and lines that are close along part of the span only wait for the count change of SS4, because joining them there would put triangles on the skin. A blade whose lines are all further apart than `e h` is meshed as before; golden numbers unchanged (#452).
- Decision 0053: every directory of the library has a door (its `__all__`), code outside a directory imports from the door, underscore names stay in their directory and siblings have one order (plan row DL1, #455). `scripts/check_doors.py` reads the source and lists every breach; `tests/test_doors.py` holds the list to `docs/door-baseline.txt`, which only shrinks (5 directories without a door, 396 imports past a door, 28 underscore names across a boundary, 15 two-way sibling pairs today). No library module changes. Plan row DL2 first maps the whole library into groups and levels (the target tree); rows DL3 to DL9 then take the list to zero one package at a time. (#456)
- A web's shell column that nears another of the web's lines along a chunk, in the layered solid (decision 0050 rule 7, plan SR7, #357): on a taper a web gets shorter, and a shell column between its feet can come within the merge distance of a cap's row line across the web (or of the web's end) at one station and not at the next. The section mesher makes the two one line there, so the column was a line of the mesh at some stations only and `mesh.layered_solid_mesh` refused the chunk with `TopologyChangeError`. Such a column is now a column of the solid at no station (R14 section 3.5). A chunk whose webs keep the same shell columns at every station is meshed as before (#451).

- Every span event is a row of the shell mesh (decision 0052 rule 3, plan row SS2, #448). `mesh_stations` and `shell_mesh` now place rows from one inventory of span events: besides the authored ones (root, tip, ribs, the ends of span windows), a web that enters or leaves the section anywhere along the span (before, only a web dropped toward the tip was found), a spar cap that meets or leaves the trailing-edge closure, and key crossings, each located by bisection with its bracket kept (R9.3). With automatic stations, an observed event within `e h` of another row takes that row in place of its own (R9.26), reported as a `clamp` event with the distance; the web's strip reaches the shared row. `e` is the new tolerance class `Tolerances.mesh_line` (0.1), carried in every provenance record. On the 3D-F-PA gallery layout a web end 3 mm inboard of a rib no longer makes a 3 mm row beside a 109 mm one, so that layout now meets the row-pitch check of the sizing contract. Parallel shell-graph prefetch asks for the wall graph without the solid regions, as the serial path does. Golden numbers unchanged; the four- and five-web layouts still do not build (SS4) (#450).
- Decision 0052, the shell mesh sizing contract (#448): every skin and web quad of `shell_mesh` is to be sized against `h` by one rule on every layout (mesh lines closer than a fraction of `h` are one line, column counts follow bay width, every topology event is a row, span pitch graded 2 to 1). Nothing in the mesher changes yet. `tests/mesh/test_shell_sizing_contract.py` measures the contract on the 18 gallery layouts and records what each fails today, a list that may only shrink; the defect is logged as BG-128 and the work is plan rows SS1 to SS6. Decision 0018 carries the amendment note (#449).
- **Changed:** the laminate frame E of the shell mesh takes `e1` from the blade's reference axis tangent `d3`, projected onto the element (decision 0044, #438). `mesh.reference_frames` and `mesh.element_axes` now default to `axis=None`, which is the axis tangent at each point's `z`; they used to project global `+z`. A given `axis=` is still one fixed direction, and ribs and the tip closure keep the section chord. The fibre-rule angles (`ShellMesh.layer_angles`, decision 0051) are measured from the same `e1`, and a `GeodesicFrom` tow starts at its angle from `e1` at `z0`. On a straight axis the tangent is `+z` exactly and nothing changes: golden numbers unchanged. On a prebent or swept blade `e1`, `edge_angle` and the layer angles turn by the axis's lean, so the mesh's 0-degree direction is now `BladeField.reference_frame`'s (decision 0046). New `mesh.axis_directions(geo, z)` gives the tangents, and `mesh.element_axes` and `mesh.ElementAxes` are now at the `mesh` door, so a consumer can read E without a deep import (provisional, U5). The bent-axis closure check of `tests/canonical/test_span_position.py` passes without `xfail`. MIGRATING has the note for consumers (#440).
- A shell column that the trailing-edge wedge takes in along a chunk, in the layered solid (decision 0050 rule 7, plan SR7, #357): the wedge's length is set by the wall stacks, so on a taper a shell column can stand outside it at one station and inside it at the next, where the section mesher pairs the two skins' columns and drops the shell's on the second skin. `mesh.layered_solid_mesh` refused such a chunk with `TopologyChangeError`. A shell column the wedge takes in at some stations only is now a column of the solid at none, and columns of the mesher's own stand in their place at equal shares between the wedge and the next column out, the same number at every station (R14.12). A chunk whose wedge holds the same shell columns at every station is meshed as before, node for node. Still refused: a chunk in which the wedge takes in the place of a web that has ended, and a web whose shell columns between its feet change in number along the chunk (R14 Limit 6) (#447).
- New example `blade/37_web_end_in_the_solid` (#357): the layered solid of a five-web chunk across the end of its aft web, drawn before the event and at the event's station, with checks on the webs in each bay, the event on the provenance record and the caps' volumes either side (#446).
- A cap that steps in width at a station in the layered solid (decision 0050 rule 7, plan SR7, #357): where a cap's end face stands at one place up to a station and at another from it on, `mesh.layered_solid_mesh` joined the two as one slanted line, so the step was a ramp one bay long with the wrong cap volume in that bay. Both faces are now columns at every station: on the narrow side the cap's rows run on to the wide side's face as lines of the mesh (the cavity's there), so the two sides share every node and each bay has its own side's cap. Found from the geometry in the middle of the bay; a step inside a bay goes on the nearer station with a `clamp` event. Shell columns beside the step keep their places at the wide station nearest it. A face that leaves or reaches a web's foot at the step is joined too (the web keeps its lines). A face that steps twice is refused with `TopologyChangeError`. R14 section 3.6, Limit 6 (#445).
- A cap where a web ends in the layered solid (decision 0050 rule 7, plan SR7, #357): a chunk across the end of a web, where the section thins the caps to a sliver, the cap's part past the web's place stops and the rest of the cap is at its full thickness again, was refused with `TopologyChangeError`. It is now one mesh on shared nodes (R14.11): the cap is two sub-layers, the thin side's closing on the first station past the event and the thick side's starting there with the cavity beside its end face; the part that stops is rows of no thickness past the event and the wall under it takes the section's own regions; the web that ends is lines of the mesh in the cavity. A `clamp` event gives the distance from the event to that station and the sliver's thickness. A cap's parts are followed along the span by where they are, so a section that numbers them in another order no longer reads as a face that steps. Refused by name: a part that ends at its full thickness, and a chunk that runs on to where the trailing-edge wedge takes in the ended web's place (R14 Limit 6) (#445).
- A sub-layer that starts or stops at a step of the geometry in the layered solid (decision 0050 rule 7, plan SR7, #357): where a layer is thicker from one station on with no ramp before it, `mesh.layered_solid_mesh(..., layers=)` now fills the space beside the sub-layer's end face with the core's elements instead of leaving a ramp's pocket, so the bay is filled and the cavity keeps its shape up to the step. The mesher tells a step from a ramp by the layer's thickness in the middle of the bay. Only a sub-layer next to the cavity can step; another is refused with `TopologyChangeError`. First stage of joining a cap that changes where a web ends (#437).
- **Fixed:** a `SectionCut` copied with `dataclasses.replace` lost its trailing-edge treatment and wall reference, so its shell graph was a pinched one on the wall mid-line (BG-125). A consumer that copies cuts to report its own wall stacks then failed in `shell_mesh(sub_partitions=)` on a medial blade with `sub-partition hosts not in the shell graph: ['trailing_edge_closure']`. The three are now fields of the cut and a copy keeps them. Golden numbers unchanged.
- **Fixed:** just past the station where a trailing-edge closure becomes a bond, the bond left the mid ring at a corner of the ring's remaining aft face, up to 0.9 mm off the mid-line (BG-115). The ring's two trailing-edge runs are now split where that face crosses the mid-line, so the bond's root, and the shell mesh's three-wall node there, is on the mid-line. A ring that ends on an apex, a closure and `trailing_edge="pinch"` are unchanged. Golden numbers unchanged.
- **Fixed:** the blade field left out stringers that `topology_events` reports (BG-118): a stringer is now a run of the field inside its span extent (new `blade.field.field_runs`), its two ends are `field.events()` located to `Tolerances.gap`, and a jet there has its run, arc length and rates. A blade without stringers is unchanged. `integrals()` and `regions()` still describe the closed section's walls (R11 Limit 9). Golden numbers unchanged.
- API tiers: `archive` and `provenance` (decision 0047) are public packages in `docs/u/U5_stability/tiers.toml`, every name provisional, and the API snapshot records their signatures. Example `blade/33` imports their names publicly; the ceiling of internal imports in examples falls from 88 to 86.
- **Fixed:** `SectionJet.integrals()` missed the exact regions by O(t) on a section with spar caps and webs (`Ixx` +11 % at 4 mm skins), not the O((t/c)^2) R11 states (BG-116): every layer was summed on the skin's mid-line and the webs ran foot to foot. Each layer is now a strip at its own depth (a cap half the skin and half its own gauge inside), a web stops at the inner face of the wall it stands on, a layer that ends on a web stops at the web's face, and each strip carries its own second moment through the thickness (R11.12). On six layouts area and second moments are within 2e-4 of the exact regions at 4 mm skins. **Changed values:** `integrals()` of a section with caps or webs moves by the amounts above, and of a skin-only section by the `t^2/12` term (`Ixx` 2e-4 at 4 mm); `integrals(eccentric=False)` gives the former sums on the mid-surface, for a consumer that carries the cap eccentricity in its own laminate (decision 0004). `field.derivative` and `jet_covariance` follow the new integrals. Golden numbers unchanged.
- **Fixed:** `with_parameter` re-ran the `span_interp="auto"` choice on the changed knots, so a design step could flip a span law between PCHIP and linear and `field.derivative`, `node_position_jacobian` and `morph_mesh` depended on the step (BG-117). `BladeGeometry` takes a new optional `span_law_kinds=`, a mapping of law name to `"linear"`, `"pchip"` or `"cubic"` as `span_law_interp` records it, and `with_parameter` passes the nominal blade's choices there, so the changed blade keeps each law's kind; a smooth law whose moved knots fail the sampling check is built and reported in `span_sampling_reports`. A blade built directly is unchanged; golden numbers unchanged (R13 Limit 6).
- **Fixed:** the shell graph's core runs (`ShellGraph.solids`, kind `core`) were in the host frame, with the chord along y, outside the skin (BG-119): they are now the exteriors of the constructive polygons in blade `(x, y)`, the ones `solid_regions` splits. Loop, web and branch runs, the shell mesh and golden numbers are unchanged.
- **Fixed:** a `SectionJet` loaded from an archive raised `AttributeError` in `integrals()` and `rates()` (BG-120): a jet now keeps its wall gauges, the archive saves them, and a loaded jet's `integrals()` equals the original's; `rates()` and `regions()`, which read the field, raise `ValueError` naming `Archive.reprobe(i)`. An archive written before this still loads; its jets' `integrals()` raise the same `ValueError`. Golden numbers unchanged.
- **Fixed:** `frames.so3_log` lost accuracy as 1/(pi - theta)^2 just short of a half turn (2e-5 at pi - 1e-5) and was 1e-7 off inside its half-turn branch (CF-006): the angle is now `atan2(|v|/2, c)` with the sine read from the skew part, and past a quarter turn the axis comes from the symmetric part `sym(R) - c I = (1 - c) k k^T` (R12.2, R12.3). The round trip is exact to 1e-15 at every angle. Golden numbers unchanged.

## [0.9.16] - 2026-12-18

- **Changed:** the removals announced for 0.9.16 move to 0.9.17 (maintainer decision of 18 Dec, #428): the AF3 old names, the AF4 internal-tier helpers, the `SECTION_GEOMETRY_*` environment variables and `extract.classify_trailing_edge` still warn in 0.9.16, and their messages and U5 now say 0.9.17. No name is removed in this release.
- D7 bug log brought up to date with the issues: BG-111 marked Fixed in the blade index (#418), index rows added for BG-112 to BG-115, BG-121 and BG-122, the BG and CF counts take in BG-116 to BG-120 and CF-006, new entry BG-123 (Open: windIO layer extents stop at the last positive thickness sample, #281), and BG-080 and BG-091 now name their issues (#232, #254). The open-defects list names BG-115 and BG-123 in place of BG-111. **Fixed BG-124:** `test_planform_csv_roundtrip_windio` compared two `write_windio` documents whose provenance `created` stamps could differ by a second; it now blanks `created` before comparing (#431).


- A web's layer that stops along the span in the layered solid (decision 0050 rule 7, plan SR7, #357): `mesh.layered_solid_mesh(..., layers=)` now takes a web's layer key too. The web stays on its mid-line and both its faces move (a skin or cap keeps its outer mould line): sub-layers that stop at one station, such as one on each face, share the geometry's ramp in proportion to their thicknesses, and one inside the web leaves the pocket between the two parts. The strip of skin between the feet of two row lines that close shuts with them (wedges over the ramp). A web whose mid-line would pass into another sub-layer is refused with `TopologyChangeError`; a web's layer used to be refused with `NotImplementedError`. R14 gains (R14.10) and Limit 7; new example `blade/36_ply_drops_in_the_solid` meshes a skin, a cap and a web ply that stop at one station and draws a strip through each. Logs BG-121 (open): a web's junction row line is up to 0.3 mm off its mid-line (#434).
- New worked examples for the blade field (#422, #430): `blade/28_blade_field_probe` (Figure R11.1) refines a `BladeField`, probes `SectionJet`s and compares the thin-wall integrals with the exact regions; `blade/29_curved_axis_sections` (Figure R11.2) probes a prebent blade on the plane of constant z and on the plane normal to the axis. `blade/30_design_derivatives` (Figure R13.1) checks `field.derivative` against rebuilt blades, the Richardson estimate's fall by four per halving, `jet_covariance`, `node_position_jacobian` against `morph_mesh` (order 2) and `shell_karhunen_loeve`. `blade/31_topology_along_the_span` (Figure R11.3) rebuilds the signature from `topology_events`, follows `blade_skeleton` and checks `joint_angles`. `blade/32_fibre_paths` (Figure R8.2) checks geodesics (helix, Clairaut), fixed-angle steering, the Darboux frame against Euler, the surface tensors and `fibre_direction`. `structure/05_layer_extents` checks drop stations, mesh lines at ply edges, ply footprints against the patch integral, the kept outer face and a property-only sub-partition. `frames/03_rotations_and_typed_tensors` (Figure R12.1) checks SO(3) round trips, geodesic frames and screws against the axis frames, the typed Darboux vector, rigid and shape rates and second moments as a typed tensor. `blade/33_provenance_and_archive` checks the records on products and files, a clamp event's path, the tolerance set and the `.igk` round trip. `blade/34_shell_mesh_outputs` checks curved elements against the chordal tolerance, node-record frames, reference frames, the VTU round trip and node standard deviations from `node_position_covariance`. `blade/35_manufactured_and_independent` (V7) checks a self-similar blade against its closed-form field, integrals and derivative, and every region of three layouts against a NumPy Green integrator. Logs BG-116 (open): with spar caps and webs a jet's thin-wall integrals differ from the exact regions by O(t) (`Ixx` +11 % at 4 mm skins), not the O((t/c)^2) R11 states. Logs BG-117 (open): `with_parameter` re-runs the PCHIP sampling check, so a derivative step can flip a span law between PCHIP and linear (R13 Limit 6). Logs BG-118 (open): the field and its jets leave out stringers that `topology_events` reports; BG-119 (open): the shell graph's core runs are in the host frame, not the section's. Logs CF-006 (open): `so3_log` loses accuracy as 1/(pi - theta)^2 just outside its half-turn branch. Logs BG-120 (open): a jet loaded from an archive fails with `AttributeError` in `integrals()` and `rates()`.

- **Fixed:** the layered solid refused a skin sub-layer that stops, as a change of topology, on some machines and test orders (BG-122, #432): two row lines at one depth had two fractions of the stack in the section mesher's row matching, and round-off chose between them, so the strip beside the trailing edge could take two triangles for a quadrilateral at one station. The fractions are now counted over the distinct row lines. `TopologyChangeError` names the new nodes when none is missing (#433).
- Fibre rules on layer extents (decision 0051, issue #289, plan W7): `LayerExtent` takes an optional `fibre=`, one of the new `structure.AlongDirection(direction, offset)` (the fibre at a fixed angle from a global direction projected on the surface) and `structure.GeodesicFrom(angle, z0=, n_tows=)` (tows from a start station that follow geodesics of the host's patch, both ways along the span). `apply_layer_extents` evaluates them and the mesh gets `ShellMesh.layer_angles`: per element, one angle per layer in radians about the element normal from E's `e1`, in `(-pi/2, pi/2]`, NaN for a layer with no rule (`QuadraticShellMesh.layer_angles` and `MeshSegment.layer_angles` pass it on; `LayerAssignment.layer_angles` too). A geodesic ply on a cone reports Clairaut's angle to 1e-3 degrees; an element a tow does not reach raises. With no rule nothing changes: `layer_angles` is empty. Provisional (U5); golden numbers unchanged (#421).

- Examples catalogue (#422): `examples/README.md` now lists blade 15, 16 and 21 to 27 and integration 03, and new `tests/test_examples_catalogue.py` fails when a numbered example is missing from it or from its package README, or commits a figure its README does not show. `blade/06_blade_queries` draws the ply-drop thickness field and `blade/07_mid_surfaces` the shell mesh's mid-surfaces; `blade/04`, `structure/01` and `structure/02` embed the figures they already committed; the blade README names public functions only. Export provenance sidecars (`*.provenance.json`) under `examples/**/figures/` are git-ignored like the exports (#427).

- Examples import the public API (#422): new `tests/test_example_imports.py` checks that numbered examples and teaching scripts import only names in a tiered package's `__all__` (or the `plotting` and `profiling` toolkits). 24 scripts now import from the package instead of a module inside it; the R and V check examples that verify an implementation mark those imports `# internal: <what it checks>` (86 names, a ceiling that only falls). `blade/09_blade_concepts` no longer calls the deprecated `te_blunt_flags_for_cuts` or private rib helpers: its windows read span positions and its debug dump takes the shell mesh's own rib cells (#425).

- A layer that stops along the span in the layered solid (decision 0050 rule 7, plan SR7, #357): `mesh.layered_solid_mesh(..., layers={layer key: [SpanLayer(thickness, z_range), ...]})` splits a layer of the geometry into sub-layers along the span. Where a sub-layer stops, its elements end on a face at that station, the sub-layers inside it follow the geometry's own thickness law back onto the ones outside it (the outer mould line does not move), the wedge between them is left open, and past the ramp the two share their nodes (R14.8, R14.9). The ramp's length is the geometry's, not the mesh's. Joined for the skin's layers and a cap's, from the inside, the middle or the outside of the stack, with linear and quadratic elements. Where a cap's sub-layer stops, the row of the web or the core beside it closes with it: the web's quadrilaterals sweep to wedges over the ramp, and a core triangle on the closing row to a wedge with one edge shut to a node, flagged in the new `LayeredSolidMesh.collapsed` (its Jacobian is positive inside and zero on that edge; no new element kinds). A web's layer, a drop that is not at a station and sub-layers that do not add up to the geometry are refused with the reason and the margin. Every station keeps one topology: a row line that has closed onto its neighbour keeps its name. New `mesh.SpanLayer`. Provisional (U5); golden numbers unchanged. (#426)
- Examples: every example and demo now runs in CI (the `SKIP` list of `scripts/run_examples.py` is empty). `demos/section/le_te_insert_residual_demo.py` is removed: leading- and trailing-edge inserts are constructive by default, so the residual quadtree it drew no longer exists. `demos/section/quadtree_union_mesh.py` renders two layouts by default (`--all` for all 120 keys) and its two figures are committed (#423).
- `SectionSolidMesh.thickness_velocities(key, sublayer=j)` gives the node velocities for the thickness of one sub-layer of a split layer, the others' staying (decision 0036, decision 0050 rule 10, plan SR10, #357): a consumer's ply through one wall key. The convention is the layer's: a skin or cap keeps its outer mould line and grows inward, a web grows about its mid-line. The sub-layer gains area at the rate of its own length and the other sub-layers only shift; weighted by their shares, the sub-layers' velocities add up to the layer's. Without `sublayer` the result is unchanged. Provisional (U5); golden numbers unchanged. (#424)
- Error orders of the solid mesh's constructions and an independent volume check (decisions 0048 and 0050 rules 9 and 12, plan SR9 and SR12, #357): new R14 derives the column, the mitre of two runs and the medial depth of the trailing-edge wedge with the error of each (the mitre is exact for straight runs and `kappa n^2 tan^2(theta/2) / 2` off the offsets of curved ones; the medial node follows the outer ring's chord error and does not depend on the element size) and the order of the mesh's area error (second with straight edges, fourth with mid-side nodes; observed 1.8 and 4.2). `tests/mesh/test_solid_constructions.py` checks each against a closed form. `tests/validation/test_occ_layered_solid.py` compares the layered solid's region volumes with OpenCascade's ruled solids: 2e-6 to 2e-4 for every skin, cap, web and core region (V7). New worked example `examples/blade/27_solid_mesh_on_the_field` (design velocities, span rates and the VTU file of a layered solid). No API change (#417).
- The layered solid keeps one topology where columns come near each other (decision 0050 rules 7 and 8, decision 0018, plan SR7, #357). On a plain tapered blade 13 of the 40 catalogue layouts were refused as a topology change with no event between the stations, because a cap's end face, a web row line's foot, a run end and a shell column were merged by distance station by station. Now: columns within the merge distance at any station of the chunk are one column at every station (a merge plan over all stations; a group whose members stand more than an element apart at some station is refused with the distance and its margin); the run end at a web's junction is always a row line of the web, read from the shell graph; a cap's corners on a web's two faces are paired by order along the web; a run end is named by the web that ends on it or by the two runs it parts, so it keeps its name where a web's end renumbers the bays. A core keeps the triangles of the middle station, not the first, and a mesh with an element inside out is refused with the element and its Jacobian instead of returned. All 40 layouts now build with positive Jacobians. Provisional (U5); golden numbers unchanged. (#417)
- The layered solid reads the field and writes to VTU (decision 0050 rules 1, 10 and 11, plan SR10 and SR11, #357): `LayeredSolidMesh.node_positions(field, reference=None)` carries the nodes onto the blade field by their stations' records, so a bay's spanwise mid-side nodes follow the twist and taper between two stations (on the outer mould line seven times nearer the true outline at mid-bay than the chords' middles), and with `reference` the whole mesh follows a changed design of the same topology; `node_velocities(derivative)` and `span_rates(field)` give design velocities and first and second span rates at fixed records. Every move is the difference of two readings of one record, so what a record cannot place exactly (a slanted cap end face, a trailing-edge tip) cancels. The mesh keeps each station's section mesh (`stations`, `station_node`). New `mesh.write_solid_vtu(mesh, path, cell_data=)` writes a `SectionSolidMesh` or a `LayeredSolidMesh` (VTK cells 5, 9, 22, 23 and 12, 13, 25, 26) with region, region kind and layer codes, frames, bay and section element per cell, station and shell node (or `a` and `n`) per point, and the provenance and legends in the file's comment; VTK reads the cells the right way round and gives a linear mesh's volume to round-off. Provisional (U5); golden numbers unchanged. (#417)
- The section solid mesh reads the jet on the normal plane (decision 0050 rule 1, plan SR1, #357): `section_solid_mesh(probe(field, s, plane="normal"))` now meshes the jet's own runs, the points where the plane meets the field's runs, and stacks the layers along the in-plane normals. It used to mesh the `z` cut and project it along the axis tangent, which thinned the walls facing a bend by the cosine of the axis slope and left the mid-line off the jet's runs (0.2 mm on a blade with 0.17 rad of prebend slope). On a straight axis the mesh is unchanged. The cores and the trailing-edge bond are still placed by projection. Provisional (U5); golden numbers unchanged. (#417)

## [0.9.15] - 2026-12-18

- **Changed:** `trailing_edge="medial"` is the default (decision 0030, point 7; plan TE5): `BladeGeometry(...)` without `trailing_edge=` builds the medial trailing edge and no longer warns; `trailing_edge="pinch"` keeps the 0.9.14 mesh. Shell meshes gain the surface `trailing_edge_bond` where the mid ring pinches and the partition `trailing_edge_closure` on aft-facing faces, and the skeleton a `junction` line at the bond's root. Golden numbers unchanged (section properties and lofted surfaces do not depend on the shell topology). MIGRATING says what a caller sees change.
- **Fixed:** a medial section at a high twist raised "the loop does not start and end at the trailing edge": the loop builder can list a sliver cap run first, so the trailing-edge runs are now found as the junction furthest aft (BG-111). The bond carried the two skins' layer names but no layer thicknesses; it now carries both stacks scaled to its thickness (BG-112). Mesh health counted the bond's aft edge, free by design, as an open edge off the root, and the joint angles and foot bands treated the bond's root as a web foot, giving NaN dihedrals; branch strips' free edges and the bond's root are left out (BG-113). `probe_mesh` left the bond out of the mesh's section, and a member that starts at a station (the bond past the changeover, a web at its first station) out of that station's section; both are in now (BG-114).
- **Added:** example `blade/26_trailing_edge_mesh_sections`: the shell mesh cut at a section over the outer mould line for a root cylinder, a round edge, a flatback, a 2 % and a 0.4 % face and a sharp aerofoil, and through the station where a closing face changes from closure to bond. It logs BG-115 (open): just past the changeover the bond's root sits up to 0.9 mm off the mid-line.
- Layered solid of a blade (decisions 0049 and 0050 rule 7, plan SR7, #357): new `mesh.layered_solid_mesh(geo, shell, order=, rows_per_layer=)` sweeps the section solid mesh along the span on the stations and columns of the shell mesh, into `Hex8`/`Hex20` and `Wedge6`/`Wedge15` elements with every layer interface a mesh surface. Stations are joined by node names, not coordinates (`SectionSolidMesh.node_ident`); a web that starts or ends inside the span keeps its foot columns, and its elements are the core's where it is absent; any other topology change is refused with `TopologyChangeError` naming the two stations. `LayeredSolidMesh` carries per element its bay, section element, region, layer and frame E, per node its station and the shell node it lies under (`node_shell`), `volumes()`, `min_jacobian()`, `region_volumes()`, `shell_closure(shell)` and its provenance. `section_solid_mesh` gains `columns=` and `web_columns=` to put its columns on given positions. A web's extra row lines (from a run end or a cap's end face inside its foot) are now paired across its two ends by order, never by distance: the section mesh no longer has a web row a fraction of a millimetre wide between the two skins' partition boundaries, and a web's row count cannot change along the span. New worked examples `blade/24_section_solid_mesh` and `blade/25_layered_solid_mesh`. Provisional (U5); golden numbers unchanged.
- **Fixed:** `mesh.node_parameters` gave skin nodes at a shell mesh's last station no host, or a wrong arc position, when a web ended in the last bay: the nodes were looked up only under the lower station's partition names. A skin node that lies on none of its named runs now takes the loop run it lies on (BG-110, #414).
- Trailing-edge shapes and the V check of every regime (decision 0030, plan TE5): new `TrailingEdgeMeasures.structure_shape` names the structure's trailing edge `"cylindrical"`, `"blunt"` (round), `"truncated"` (a flat face, of the OML or of the cut at `2 t_ply`) or, only for measures at `t_ply = 0`, `"point"` (R6.23). The medial shell graph is checked against the exact solid on a root cylinder, a round trailing edge, a flatback, a 2 % and a 0.4 % face and a sharp NACA 2418 with 4 to 20 mm skins: area and both second moments within 0.09 % (the pinch is up to 0.53 % off on the thin face). The structure lost behind the truncation point is `t_min^2 / (4 tan a)` (R6.24, measured within 1 %), and against the solid without it the shell agrees to 1e-5. New example `blade/23_trailing_edge_shapes` (Figure R6.2), V1 rows. Golden numbers unchanged (Refs #223).
- **Deprecated** (plan TE5): `extract.classify_trailing_edge` (use `blade.trailing_edge_measures(geo, z).structure_shape`; its "blunt" is "truncated" there) and the pinch's blunt-flag helpers in `blade.topology` (`te_blunt_eps`, `te_is_blunt`, `te_blunt_of_cut`, `te_blunt_flags_for_cuts`, `hold_te_blunt`) left `__all__` and warn until 0.9.16; the opt-in pinch still uses the flag internally. MIGRATING lists them.
- Correlated random fields (decision 0048, plan RB13): uncertainty was carried only over named inputs (`node_position_covariance`, R9.22), so every node moved with a few scalars. New `mesh.karhunen_loeve(points, weights, sigma=, length=, kernel=)` gives the Karhunen-Loeve expansion of a field of covariance `sigma^2 rho(|x - y| / l)` (exponential, squared-exponential or Matern 5/2) by the Nystrom method with lumped areas as weights (R9.25): modes orthonormal in area, cut where they reach a share `energy` of the total variance (reported as `variance_fraction`). `KarhunenLoeve.sample(xi)` draws fields, `covariance` and `variance` give the truncated field's moments, and `offset_covariance(normals)` the position covariance of a field of normal offsets. `mesh.shell_karhunen_loeve(mesh, ...)` runs it on a shell mesh's chosen sheets. Distances are straight lines (R9 Limit 10). New R9 Section 3.20. Additive; golden numbers unchanged (#411).
- High-order cut leaves for the area method (decision 0048, plan RB12): new `QuadtreeSpec(cut_rule="saye", cut_order=q)` integrates each cut quadtree leaf by Saye's dimension reduction (R7.23) instead of the polygon through its edge crossings: Gauss points on the pieces of lines between the roots of `phi`, the base split where the boundary meets the leaf's faces, so the error falls as `h^{2q}` instead of `h^2` (circle at `h = 0.01`: 7e-9 for `q = 2`, round-off for `q = 4`). Roots come from values of `phi` with the field's Lipschitz constant excluding the rest, and leaves are classed by the Lipschitz bound at their centre, so a boundary passing between two corners of one sign is integrated. On a 2D-F NACA 2412 section the area method now matches the exact polygon sums to about 1e-5 instead of 1e-3, at about eight times the cost. Opt-in; default and golden numbers unchanged (#409).
- Units on typed values (decision 0048, plan RB11): `TypedVectors`, `TypedTensors` and `VoigtVectors` take an optional `unit` (powers of the metre and the radian, such as `"m"`, `"m^4"`, `"1/m"`, `"rad"`, `"1"`), which a frame change keeps and `cross` multiplies. Every field a kernel output declares in `FIELD_FRAMES` now states its unit, scalars included (`"index"` for ids, counts and flags, `"mixed"` for patch-parameter components such as a first form in `(t, z)`), `typed_field` passes it on, and new `frames.field_unit(output, name)` and `frames.parse_unit` read it. `check_field_frames` requires `(frame, kind, unit)` declarations. Additive; golden numbers unchanged (#407).
- Darboux frame of fibre paths (decision 0048, plan RB10): `FibrePath` gains `normal_curvature` (`kappa_n = II(T, T)`, the tow's bending out of the tangent plane) and `geodesic_torsion` (`tau_g = II(T, n x T)`, the twist of the surface normal about the tow), R8.30. The tangent and `geodesic_curvature` now come from the patch's analytic derivatives at each sample instead of differences of the samples: on a geodesic `kappa_g` is zero to round-off (it was about 1e-4 of difference noise), and on a fixed-angle path it is the closed form R8.31, which agrees with the old differences to 1e-6. Golden numbers unchanged (#405).
- Global reach of offsets (decision 0048, plan RB9): `SurfaceTensors.offset` only checks that an offset stays inside every radius of curvature, which misses two parts of the blade that are far apart along the surface but close in space. New `blade.medial_radii(points, normals, k1=, k2=)` gives each sample the radius of the largest ball tangent to it on each side that holds no other sample (R11.22, by the shrinking-ball iteration on a k-d tree, exact for the sample), capped by the focal distance of its curvatures, and names the sample that bounds it; `MedialRadii.check_offset(zeta)` raises where an offset is not one-to-one. New `mesh.shell_medial_radii(mesh, geo, surfaces=("skin",))` runs it on a shell mesh with each node's laminate normal: on a pinched trailing edge the other skin bounds the inside and the reach falls with the mesh size, as it should for a sharp edge. New R11 Section 3.17 and Limit 8. Additive; golden numbers unchanged (#403).
- No silent exception fallbacks (decision 0048, plan RB7, last step): 22 places that caught a `ValueError` and carried on (a part dropped, a cavity left empty, a patch missing, a Gmsh failure filled by a fan, a fibre path stopped at its patch edge) now leave a provenance event (`kind="fallback"`, or `"stop"` for the fibre path) with the error, so a result built around a failure says so. Seven parsers of aerofoil files and member names test explicitly whether a token is a number (`_numeric.parse_number`) instead of catching `ValueError`. The ratchet no longer counts an `except` that re-raises or reports. Ten deliberate ones are left: five matplotlib layout fallbacks in `plotting`, two optional metadata reads in `provenance`, two parameter-availability probes and one Gmsh cleanup. No result changes; golden numbers unchanged. Ratchet: broad excepts 50 to 10 (#401).
- Every loose test tolerance says why (decision 0048, plan RB7, sixth step): the 98 test tolerances of `1e-4` or more that the measurement of #399 showed are needed now cite, on their line, the R section whose discretisation sets them (quadtree against grid R7.8, a sampled outline R2.7, central differences R13.4, a mesh against its smooth surface R8.10, and so on), and a new test checks that each cited section exists in the R manual. Three plot-limit checks with 0.12 to 0.15 slack now check the limits exactly (the grid's span shifted to the pitch axis). Tests only. Ratchet: loose test tolerances 101 to 0 (#400).
- Test tolerances that were far looser than the results (decision 0048, plan RB7, fifth step): each test tolerance of `1e-4` or more was measured by re-running its test with the tolerance cut to 1e-6, 1e-4 and 1e-2 of its value. 84 that passed at 1/100 or less are now 10 times the measured passing value, rounded up to a power of ten, and pass with AVX-512 on and off. The 101 left are discretisation errors that need an R citation of their bound; they come next. Tests only; golden numbers unchanged. Ratchet: loose test tolerances 168 to 101 (#399).
- Round-off slack reads the tolerance model (decision 0048, plan RB7, fourth step; decision 0041): the 39 inclusive range tests that added a bare `1e-12` or `1e-15` (`z <= hi + 1e-12`) now use the `coincident` class for lengths and the `parameter` class for normalised parameters, both 1e-9. One was not a tolerance: the symmetric spar-cap pad was found by bisecting its half-width to 1e-15, and is now its closed form: it reaches up to, never onto, the nearest infeasible sample (the largest such half-width in floating point; the bisection stopped about 1e-15 short). A last division guard in `polyline_kappa` goes. Golden numbers unchanged. Ratchet: guards 40 to 0; bare tolerance literals 722 to 555 (#398).
- No epsilon guards in divisions (decision 0048, plan RB7, third step): 51 places that divided by `max(den, 1e-30)` or `den + 1e-30` now handle the degenerate case exactly. A zero-length segment's closest point is its start (new private `_numeric.segment_param`); a zero blend radius in `smooth_union` / `smooth_intersect` is the sharp operation; a zero-length edge, tangent or normal raises `ValueError` naming it (`_numeric.unit_rows`), as do a non-positive size-field length and a windIO chord of zero where the pitch axis is placed. None of the degenerate cases occurs in the test suite, so no result changes; golden numbers unchanged. Ratchet: guards 91 to 40 (the rest are round-off slack in interval tests, next) (#397).
- No broad exception handlers where nothing can fail (decision 0048, plan RB7, second step): 16 `except Exception` blocks are removed or narrowed to the error they meant (`ImportError`, `QhullError`, an attribute check). None of them fired anywhere in the test suite, so no result changes, but a real failure in shell graph assembly, Delaunay fill, section clipping, JSON export or plotting now surfaces instead of being skipped. The two `validate_and_orient_polygon` functions and `outer_polygon_from_airfoil` now leave a `repair` provenance event when they mend an invalid polygon with `buffer(0)`. The ratchet sees `OPS.buffer(poly, 0.0)` as a repair and no longer counts text in strings or comments: broad excepts 66 to 50, silent repairs stay 0. Golden numbers unchanged (#396).
- Section fields say what they are (decision 0048, RB4 follow-up): the camber split of skins and spar caps (`+-(y - cam(x))`, a vertical offset, not a distance) declares its Lipschitz constant `sqrt(1 + s^2)`, and the parallel-web strip and half-plane clips declare themselves exact distances, so every section component now has a known Lipschitz constant (it was unknown for about two thirds of them; at most 1.004 across the catalogue). The quadtree checks it before refining: a field steeper than `refine_band_scale` raises, because its refine test could skip a boundary, and a field with no declared constant leaves an `unverified` provenance event. No field values change; golden numbers unchanged (#393).
- **Fixed:** no silent geometry repairs (decision 0048, plan RB7, first step): `ensure_polygon` no longer swallows every exception around GEOS `make_valid`; an invalid polygon is still repaired, and the repair is now a provenance event (`kind="repair"`, with the area before and after). The old `except Exception: pass` also hid an `AttributeError` on geometry collections, which are now split into their polygonal parts as intended. The no-masking ratchet counts a repair that emits an event as reported: silent repairs 4 to 0, broad excepts 67 to 66. Golden numbers unchanged (SG-046, #391).
- Objectivity tests of the surface tensors (decision 0048, plan RB8): a rigid motion changes no form, curvature or area and rotates every vector; an increasing change of `t` leaves the curvatures and normal unchanged and changes the first form by its Jacobian; reversing `t` flips the normal and the sign of `H`; moving the pitch axis of an untwisted blade translates its patches and changes no tensor. Decision 0048 gains a note: pointwise Gauss and Codazzi residuals hold identically when built from one set of derivatives, so `gauss_bonnet` stays the consistency check. Tests and docs only; golden numbers unchanged (#389).
- No-masking ratchet (decision 0048, plan RB6): `tests/test_no_masking.py` counts epsilon guards (`np.maximum(..., 1e-N)` and like forms), broad `except Exception`, silent geometry repairs (`buffer(0)`, `make_valid`) and test tolerances looser than `1e-4` with no R citation, and fails if any count rises above its ceiling (91, 67, 4 and 168 on 16 Dec). Ceilings only fall; `python tests/test_no_masking.py` lists every hit. Tests only; golden numbers unchanged (#387).
- Analytic SDF gradients (decision 0048, plan RB5): new `sdf.field_gradient(node, points)` returns `phi` and its in-plane gradient from closed forms for every node type, and raises `GradientUnavailable` for an opaque callable until `sdf.declare_gradient` gives it one. `GeometrySolver` now uses analytic gradients by default (`gradient_method="difference"` keeps central differences for opaque fields, and `SolveResult.gradient_method` says which ran); a point with a zero or undefined gradient is left unconverged instead of being divided by `1e-24`. `shape_velocity` uses the analytic gradient for nodes and raises where the boundary has no normal instead of dividing by `1e-300`. Golden numbers unchanged (#385).
- SDF exactness record (decision 0048, plan RB4): new `sdf.distance_record(node)` returns a `DistanceRecord`, the sides on which a field tree is an exact signed distance (`both`, `outside`, `inside`, `none`) and its Lipschitz constant, following the CSG rules of R4 Limits 1 to 3; opaque callable leaves are unknown until declared with `sdf.declare_distance`. Each rule is tested against brute-force distances. No field values change; golden numbers unchanged (#383).
- Silent clamps and thresholds now leave structured provenance events (decision 0047, API review G4): the spar-cap feasibility clamp (heights scaled, extent trimmed, pad run out), the windIO pitch-axis clip to `[0.05, 0.95]` of chord, and a trailing-edge face too low for a closure. A rule that fires often is listed `EVENTS_PER_RULE` (50) times, then counted in one `summary` event; events met while reading a windIO blade reach its mesh's and jets' records. Golden numbers unchanged (#370).
- Faster shell meshing, part 3 (plan P1d, P1e, #334): new `workers=` on `shell_mesh` and `partition_mesh` builds the station cuts in a process pool (`-1` for every core; default serial). The cuts are independent, so the mesh, its digest and its provenance events are identical for any count; on the 4 m test blade at h = 0.04 m four workers build its 103 cuts in about half the time. Workers start with `spawn` (scripts need an `if __name__ == "__main__":` guard); a blade that does not pickle (a lambda gauge, say) is cut serially with a `RuntimeWarning`. To make that possible `BladeGeometry` pickles without its cut caches, and its internal span-table lookups are module-level classes instead of closures. Every Numba kernel already caches to disk (`cache=True`), now guarded by a test; U1 and U6 say where the cache lives and how to keep it between CI runs. Golden numbers and mesh digests unchanged (#368).
- API freeze check (API review step 5, plan AF5): the `api-freeze` workflow fails a pull request that removes, changes incompatibly or demotes a stable name unless it carries the `breaking` label (`scripts/api_freeze.py`, U5). CI only.
- **Deprecated** (API review step 2, plan AF4): the 40 names of the internal tier left `__all__` and warn with a `DeprecationWarning` until 0.9.16: the root re-exports of `sdf` names and `wall_meta_from_cut` (import them from `sdf` and `blade`), the windIO table helpers in `blade` (`*_from_windio_structure` of `blade.windio` and `blade.windio_nd`, `nd_arc_to_chord_frac`), `refine_section_samples`, `place_station_keys`, `sample_region_polylines`, `shared_loft_names`, `rib_cell_polygons_from_samples`, quadtree internals in `integration`, the mesh table check helpers, three cell-wall drawing helpers and `LOOP_STYLES` in `plotting`, and `compile_expr`, `intersect_expr`, `flapwise_aligned_web_angle` in `sdf`. MIGRATING lists each with what to use. Golden numbers unchanged.
- GEOS precision model (decision 0048, plan RB3): new tolerance class `Tolerances.geos_grid` (0 m, GEOS's floating model, by default) and `geos.lib.set_precision_grid(h)` / `precision_grid()`. With a positive grid every overlay uses GEOS snap rounding on it and every offset result is snapped to it; every provenance record carries the grid in force (`tolerances["geos_grid"]`). Default behaviour unchanged; golden numbers unchanged (#380).
- **Fixed:** `SectionCut.solid_regions()` could return an invalid region on CPUs without AVX-512: a zero-area sliver hole from the overlay was kept after the outer ring's repeated vertex was dropped, and touched it. Collapsed rings are now dropped too, so the trailing-edge region test no longer fails at random on CI (BG-108, #373). Areas and golden numbers unchanged.
- Docstring check for the stable tier (API review G5, #330): `scripts/check_docstrings.py` and `tests/test_docstring_sections.py` require a NumPy `Parameters` entry for every parameter and a `Returns` section for every stable function and method that returns a value, with the scope read from `docs/u/U5_stability/tiers.toml`; about 400 problems found on 15 Dec are fixed, and the 11 left, all on the deprecated long `frames` names that go in 0.9.16, are in `docs/docstring-baseline.txt`, which only shrinks. Docs only; golden numbers unchanged (#375).
- **Deprecated** (API review section D, plan AF3b): the environment variables are now `IGK_PROFILE`, `IGK_PROPS_BACKEND`, `IGK_QT_DEPTH`, `IGK_QT_MAX_CELLS`, `IGK_QT_BAND_SCALE` and `IGK_REDISTANCE`; the old `SECTION_GEOMETRY_*` names are still read with a `DeprecationWarning` and ignored from 0.9.16 (U4 lists them). The plotting palette's internal `region_color` is now `region_colour`, the spelling of the public `panel_colour`. Golden numbers unchanged.
- U8 rewritten as the data contracts consumers read: the section-jet protocol (every member's shape, units, frame and sign, and the version history) and the `ShellMesh` arrays and mesh records (`NodeRecords`, `LayerAssignment`, `MeshSection`), with the 0.2 strip records as a short legacy section. New U7 guide to the blade field and probe. Docs only (#365).
- New V8, Limitations: scope, approximations with their size, fixed thresholds, open gaps and what to report with a result. Docs only (#365)
- New `mesh.shell.fields.geometric_error(mesh, geo)` (API review G4): each element's distance from the mid-surface it replaces, estimated from the curvature tensor and the element's edges (R9.23, a sizing guide), or measured exactly against the blade field with `field=` by locating each element centroid (R9.24). Golden numbers unchanged (#365).
- **Deprecated** (API review section D, plan AF3): `frames` long rotation names (use `naca_to_S`, `S_to_naca`, `rotate_S_to_B`, `rotate_B_to_S`, `rotate_S_to_B_swapped_order`, `chord_to_blade`, `blade_to_chord`), the frame-id constants `ZERO_TWIST_PITCH_AXIS_STATION_FRAME`, `ZERO_TWIST_CENTROID_AXIS_STATION_FRAME`, `TWISTED_PITCH_AXIS_BLADE_FRAME` (use `FRAME_ID_BY_LETTER`), `frames.rR_from_zL_scalars` (new `r_over_R_from_z_over_L`), `integration.QuadTreeSpec` (`QuadtreeSpec`), `mesh.probe` (new `probe_mesh`, so it is not confused with `blade.probe`), `blade.KINDS` (new `CURVATURE_KINDS`), `blade.FOOT_KINDS` (new `FOOT_BAND_KINDS`) and `blade.windio_layer_extents` (use `layer_extents_from_windio`, which gains `outer_first=`). The old names left `__all__`, warn with a `DeprecationWarning` and go in 0.9.16; MIGRATING lists each. New helper `_deprecation.deprecated_exports` serves them, and the API snapshot keeps them with tier `internal`. Golden numbers unchanged.
- `SectionSolidMesh` gains 3D wall frames (decision 0050 rule 6, decisions 0044 and 0046): `e1`, `e3` in `xyz`, `basis` (the frame E) and `fibre_directions(angle)`, read from `BladeField.reference_frame` at each element's run and `t` (`element_run`, `element_t`). `section_solid_mesh` takes `field=`; a jet brings its own. On a twisted or tapered blade `e1` leaves the section plane, which is the fibre tilt a section model needs (#357, #372).
- `SectionSolidMesh` derivatives from the blade field (decision 0050 rule 10, decision 0045, BG-105): node records (`node_run`, `node_t`, `node_stack`, `node_entry`, `node_fraction`, `node_scale`, `stacks`, `feet`) and `node_positions(field, z)` place the wall nodes on the field; `thickness_velocities(key)` gives the node velocity per layer thickness, `node_velocities(derivative)` per design parameter and `span_rates(field)` the first and second span rates, all at a fixed topology (no differencing of two meshes). Web feet slide along their web lines; nodes the field does not place are extended harmonically (#357, #372).
- **Fixed:** `ShellGraph.arc_intervals` ordered the loop runs by list position, which is not the chain on the pressure-aligned B layouts, so `a` jumped about 0.10 m between two suction bays. The order now comes from `closed_loop_chain()` (BG-107, #362). Golden numbers unchanged (#364).
- `SectionSolidMesh` gains `row` (each element's row within its layer) and `provenance()` / `provenance_record()` (decision 0047): the digest of the section's shell graph, the options, and a `clamp` event with its margin for each cap end face the mesher moves onto a run end (decision 0050 rules 3, 8 and 11) (#364).
- **Changed:** `solid_regions` now gives the regions the solid mesh meshes (decision 0050 rule 2): a loop partition ends on the column through each run end (the mitre of the two runs' normals, or the run's own normal where a trailing-edge bond starts), the trailing-edge wedge is split on the medial axis of the two skins' outer mould lines, a cap part belongs whole to the partition whose stack holds it, and the bond runs out to the tip. Each region's mesh area now matches its polygon to 0.23 % or better on every catalogue layout (the wedge was up to 50 % off). Also fixed: a ring that ran out and back along one line with legs of unequal length was left uncleaned and made the region union fail on 2A-F-LC, 2B-F-LC and 2D-CN-LC; round-off slivers are dropped. New `SolidRegion.partials`: the layers present over part of a region (a spar cap between its end faces), as `(layer key, polygon)`; the solid mesher takes its cap faces from them and reads no constructive polygon or label prefix (decision 0050 rules 2 and 5). Total areas and golden numbers unchanged (#364).
- New `mesh.section_solid_mesh` and `mesh.SectionSolidMesh` (provisional; decision 0049, BG-106, FD-009): the partition-conformal solid mesh of a section cut or section jet, in the section plane. Layered `Q8` (or `Q4`) columns through each wall's layer stack, with cap faces, web feet and layer interfaces as mesh lines, so walls conform with no ties. The trailing-edge wedge is split on its medial axis, with a bond region at a medial trailing edge, and cores are filled with `T6` (or `T3`). Each element carries its region, layer key, stack position and sub-layer, and each node its host run, `a` and `n`. Options: `element_size`, `rows_per_layer`, `order`, `split` (sub-layers of a layer key) and `regions="walls"`. New `blade.solid_regions.constructive_polygons(cut)`, the polygons the regions are split from. Fibre frames, layer-thickness velocities, span rates and the layered 3D solid follow. Golden numbers unchanged (#357) (#364).
- Decision 0050: solids and solid meshes follow the generalisation rules (0033, 0035 to 0048). The section-plane solid mesh and the layered blade solid read the field at `s`, mesh one region set, keep layer interfaces as mesh lines with node and element records, use one arc length, typed frames, topology bays and persistent lines, no thresholds, exact predicates, field derivatives and provenance. Plan rows SR1 to SR12 record where the section-plane mesher's work in progress already holds. Docs only (#360).
- New `implicit_geometry_kernel.archive` (decision 0047, API review G2): `save(path, blade=, field=, mesh=, jets=, fields=, notes=)` writes a versioned `.igk` zip (JSON manifest with schema version, provenance and digests, plus `.npy` arrays without pickle) and `load(path)` reads it back: the blade rebuilt from its recipe (a windIO blade from its document) and checked against its geometry digest, the field on the same stations, the mesh as built, jets as data (`Archive.reprobe` probes again), named arrays. `recipe_digest(blade)` hashes a blade's inputs. Schema page in U8. Golden numbers unchanged (#354).

- Faster shell meshing, part 2 (plan P1b, P1c, #334): the cap feasibility clamp evaluates its inner-surface grid exactly only near the zero level, screening the other rows by the distance bound of the offset field (the crossings and their interpolation are bit-identical to the full grid); polygon validity is cached on the kernel's immutable polygons, an already-oriented polygon is returned as it is, the shoelace area drops `np.roll`, and a shell graph computes its arc intervals once. About a fifth off a warm `shell_mesh` on the benchmark blade. Golden numbers and mesh digests unchanged (#352).
- Exact in-circle (decision 0048, plan RB2): new compiled `geos.predicates.orient2d` and `incircle` give exact signs inside numba code (Shewchuk's error-bound filters, then exact floating-point expansions). The numba Bowyer–Watson fill, which Qhull's refusals of degenerate seed sets fall back to, now decides its cavities with them instead of a floating determinant compared with `1e-18`; on near-cocircular points its triangulation is now Delaunay by exact arithmetic. Golden numbers unchanged (#367).
- Decision 0048 (accepted): exact decisions, accurate constructions, no masking. Every combinatorial decision uses a robust predicate, every construction states its error order, SDF nodes say whether they are an exact distance or a Lipschitz bound, and degenerate input raises or is reported instead of being guarded or repaired silently. Plan rows RB0 to RB8 (#348).
- Exact orientation (decision 0048, plan RB1): new `geos.orientation(a, b, c)` returns the exact sign of a turn for any finite doubles (Shewchuk's floating filter, rational arithmetic for the rare near-degenerate call), and `geos.segments_cross`. The web-crossing check of the cell builder, the Delaunay fill's boundary recovery and the GEOS wrapper's point-in-ring test use it instead of floating determinants compared with zero (the point-in-ring test also loses its `1e-30` division guard). Unused copies of the test in `mesh/fill/polygon.py` and `blade/topology/ribs.py` removed. Golden numbers unchanged (#348).
- Derivative error control (API review G4): `BladeField.derivative(p, richardson=True)` also cuts the blades at `p ± 2h` and returns the Richardson extrapolation of the two central differences, with an error estimate: new `FieldDerivative.point_error`, `FieldDerivative.normal_velocity` (the in-plane normal velocity `V_n` of a run, the geometric part of a point derivative, with its own error), and an `"error"` entry in `FieldDerivative.jet` of the same shape as the derivatives. Default behaviour unchanged. New R13, *Design sensitivities and uncertainty*, derives the frozen-field derivative, why only the normal part of a point derivative is geometric, the step error with noise, Richardson extrapolation and its estimate (measured on a test blade), the jet's derivatives and the first-order covariance. Golden numbers unchanged (#351).
- New R12, *Frames and rates on SO(3) and SE(3)*: the exponential and logarithm (with the small-angle and half-turn branches), geodesic interpolation of frames, the screw of a placement and its Darboux vector, the constant screw between two placements, and the rigid and shape rates of a section jet on the constant-`z` and normal planes, with the error of the normal-plane difference. R1 and R11 link to it. Docs only (#351).
- `mesh` exports the frozen-topology morph and node tolerances that R9 derives (docs-coverage findings D1 and D2, #327): `morph_mesh`, `node_jacobian` (R9.19), `node_position_jacobian`, `NodePositionJacobian`, `node_position_covariance`, `NodePositionCovariance` (R9.22). They were only reachable by importing `mesh.shell.morph` and `mesh.shell.tolerance`, which still works. The internal, never-called placement collision checks (`section/layout/collision.py`, findings D6) are removed. Golden numbers unchanged.
- **Removed:** `write_windio(geo, version="1")` and the windIO 1.x-style `outer_shape_bem` output, deprecated since 0.9.9 and due in 0.9.10 (decision 0027). `version="2.0"` is now the default, so `write_windio(geo)` returns a windIO 2.0 document; `version="1"` raises a `ValueError` (MIGRATING). Golden numbers unchanged.
- Decision 0049: the kernel ships a partition-conformal solid mesh beside the shell mesh, the section-plane mesh of a section and the layered blade solid, with keys, frames, node parameters and derivatives; amends 0032 and `SCOPE.md`. Docs only (#357) (#358).
- Logged BG-106, a modelling gap: the kernel has no native solid mesh of a section, so a section model meshes the solid regions and layers itself; the fix (a partition-conformal solid mesher beside the shell mesher) needs a decision amending 0032 first. Plan gap G35 (#357). Docs only (#358).
- Each GitHub release now carries its manual: a new `docs-archive` workflow builds the tag's docs site after `release` and attaches `implicit-geometry-kernel-docs-v0.9.N.zip` (plan row RR9). README and U0 say how to cite a release (`CITATION.cff`, the release's Zenodo DOI once the repository is switched on, the archived manual, the release's dependency record); D4 describes both archives. CI and docs only (#371).
- Logged BG-105, a modelling gap: span rates exist only for run mid-surface points, so a tapered section model has no kernel rate for its other mesh nodes (ply interfaces, through-thickness nodes, junctions, trailing-edge fill) (#355). Docs only (#356).
- Second span rates of a section jet (plan CR10c; section-jet protocol 0.8): `SectionJet.rates()` gives each run's `RunRates.second`, `d2(x, y)/ds2` of each point at fixed `t` per square metre of axis arc, `shape_second`, the same with the axis frames' rigid motion taken out to second order, and `thickness_second`, the second rate of the run's wall gauge; new `BladeField.point_rate2`, the field's analytic second span derivative. On the `z` plane `second` is analytic; on the normal plane, and for the rigid part and the gauges, it is a second difference inside one bay (one-sided at a station). A section model reads `shape` and `shape_second` as its nodes' rates and accelerations, so a second-order taper needs no second cut. Golden numbers unchanged (#350).
- Validation for research use (plan rows RR4 to RR7, V7): manufactured solutions (a self-similar blade whose field, jet rates, integrals, design derivatives and inverse map are known in closed form, reproduced to round-off), property tests over random generic blades (region tiling, probe closure, run orientation, reference-frame orthonormality, inverse map, digest stability), and section regions checked against OpenCascade (`tests/validation/`, `cad` extra). New `fuzz` workflow runs the long Hypothesis runs on a fixed seed and the OpenCascade checks on `main` and weekly. Coverage now counts lines and branches with floors in total and per package (`scripts/coverage_gate.py`). Tests, CI and docs only; golden numbers unchanged (#359).
- **Fixed:** `SectionCut.solid_regions()` returned rings with zero-width spikes (`p, q, p`) and repeated vertices from the GEOS overlays at a pinched trailing edge; GEOS read them right, OpenCascade integrated one region 8 % small. Rings are now cleaned of both (BG-104, #344). Areas and golden numbers unchanged.
- New `implicit_geometry_kernel.provenance` (decision 0047, API review G1): one `Provenance` record (schema `igk.provenance/1`: kernel version, git commit and dirty flag, Python, NumPy, SciPy, Shapely, Numba and GEOS C versions, platform, tolerance set, every `SECTION_GEOMETRY_*` / `IGK_*` variable set, inputs digest, details, events, UTC time) on `ShellMesh.provenance_record()`, `SectionJet.provenance.record` (with the probe key `s`, `z`, `plane`) and `SectionGeometryResult.provenance`, and in every file: VTU header, VTK/OBJ/STL/STEP sidecar `<stem>.provenance.json`, mesh tables, section JSON and the windIO 2.0 `comments` text; `read_provenance` reads any of them back. `ShellMesh.provenance()` keeps its flat keys. Environment settings and silent fallbacks (an unknown `SECTION_GEOMETRY_PROPS_BACKEND`, failed re-distancing, re-anchored or dropped webs) emit structured events (`emit_event`, `capture_events`). New `geos.lib.geos_version()`. Golden numbers unchanged (#343).
- **Fixed:** the mesh provenance named the removed `ruled` mesher for a mesh it could not classify; `ShellMesh.mesher` now says `partition`, `gmsh`, `mixed` or `unknown` (BG-103, #340) (#343).
- Faster shell meshing, part 1 (plan P1a, #334): the GEOS WKB reader takes each ring with one `np.frombuffer` instead of two `struct.unpack` calls per point, and the skin-split footprint test measures point-to-polyline distances in one vectorised pass (new internal `points_to_open_polyline_distances`). About 20 % off a warm `shell_mesh` on the benchmark blade. Golden numbers and mesh digests unchanged (#339).
- New R11, *Blade field and section probe*: derives the field across and along each run, refinement to the fidelity tolerance, topology events, span rates, the probe's planes and placement, run curves, thin-wall integrals, solid regions on the normal plane, the through-thickness metric, the inverse map, wall distance and the ply-angle reference field (decisions 0041 to 0046), with the function for each equation and its test. Docs only (#335).
- **Fixed:** the geometry no longer depends on whether SciPy is installed. SciPy is now a runtime dependency: the aerofoil spline always runs (without SciPy the surface was the polyline through the input points), and the Delaunay and Voronoi fills always take their Qhull engines. The `[splines]` extra stays as an alias. Golden numbers unchanged (BG-102, #329).
- `python scripts/figures.py` regenerates every committed figure (all examples and demos, the full blade concept gallery) and compares each with the committed copy; `--check` reports moved, new and unproduced figures with their changed-pixel fraction and restores the tree. A weekly `figures` workflow runs it as a report (plan row RR3). Scripts and CI only (#333).
- Reproducibility checks (plan row RR2): `tests/reproducibility/test_seeds.py` refuses any random generator in `src/` without a fixed integer seed (the Delaunay fill's is the only one), and `test_numba_cache.py` runs a probe twice on one Numba cache and checks that the cached run gives the same SDF, Delaunay and shell-mesh numbers, bit for bit, as the run that compiled. U4 says so. Tests and docs only; golden numbers unchanged (#333).
- Each release records the exact dependency set its CI tested and the GEOS version it loaded, in `requirements/releases/0.9.N.txt` (written by `scripts/release_env.py` in the release PR, checked by `tests/test_release_env.py`); install with `pip install -c` to reproduce a release (U1). New `geos.lib.geos_version()` and `geos.lib.library_path()`. The 0.9.14 record is added now. Plan row RR1. Golden numbers unchanged (#333).
- Internal code with no caller removed (docs-coverage findings A, #327): `mesh/shell/section_blend.py` (the ruled-strip mesher's section blending, imported by nothing since 0.9.9), `blade/topology/region_counts.py` (the strip loft's node counts), `section/layout/handoff.py`, `span_place.web_lines` and `split_at_arc`, `map_walk.te_wrap_for_mesh`, the lazy forwards in `mesh/fill/polygon.py` (`mesh.fill` now imports the Voronoi fills directly, so `mesh.polygon_mesh_ring` shows its real signature) and the duplicate `plotting.plot_section_axes.fit_square_section_axes`. No public name changes; the tests of the removed helpers go with them. About 1,500 lines. Golden numbers unchanged.
- Module map on the docs site (D11, #327): every module and public class, function and method, with the first sentence of its docstring, one page per package, and the package dependency table. `scripts/module_map.py` writes it from the source and `tests/test_module_map.py` fails when it falls behind; the shared documentation audit's coverage goes from 36 % to 100 % of public names. Docs only.
- Package guides for `mesh`, `contract`, `plotting`, `geos` and the top-level utilities (tolerances, profiling, deprecation helpers) in U7; one-line docstrings for the 85 public functions and classes that had none, and package docstrings that read as a summary; U6 lists the open defects (BG-096, BG-097, SG-043) instead of saying none are open; R9 names `mesh.shell.morph.morph_mesh` where it moved (#327). Docs only.
- API tiers (API review step 1, plan AF1): every public name is stable, provisional or internal, listed in `docs/u/U5_stability/tiers.toml` and recorded in the API snapshot; U5 says what each tier promises. Moving a stable name to a lower tier now fails the snapshot check. No behaviour change; golden numbers unchanged (#337).
- Public doors (API review step 3, plan AF2): names downstream packages imported from internal modules are now public in their package. `mesh`: `reference_frames`, `ReferenceFrames`, `chord_directions`, `element_curvature`, `orient_shell_elements` (the public form of the private `_oriented`), `read_vtu_arrays`. `blade`: `read_windio_document`, `chord_fraction_from_pitch`, and (provisional) `section_arc_map` with the windIO arc readers `cap_layer_sides_from_windio_structure`, `cap_side_series_from_windio_structure`, `cap_side_windows_fn_from_windio_structure`, `web_feet_fn_from_windio_structure`, `web_feet_series_from_windio_structure`. `section`: `CapPlacementRule`. Features that had no public door (docs coverage findings D3, D4), provisional: `mesh.curvature_metric` and `CurvatureMetric`, `section.section_property_jacobian`, `SectionPropertyJacobian` and `SectionPropertyCovariance`. `blade.PartitionPatch`, `mesh.assign_sub_partitions` and `section.SectionLayout` were already public. Additive; golden numbers unchanged.

## [0.9.14] - 2026-12-15

- Release of the CR17 removals (#324, which also fixes #288) and the CR9 section-jet sensitivities (#322); the plan's field rows TM to CR17 are all shipped. The `trailing_edge="medial"` default stays due in 0.9.15, tied to TE5 (#326).
- **Removed:** `blade.section_normal_at`, `BladeGeometry.section_normal_at` and `blade.cut_layer_assignment`, deprecated in 0.9.13 (#314); use `blade.probe(field, s, plane="normal")` and `SectionJet.layer_assignment(extents)` (plan CR17, decision 0041, MIGRATING). The builder's normal cut stays private as the independent measure of the section twist (decision 0035). (#324)
- **Fixed:** the layer report raised on an `Inset` extent whose span window misses the section; extents outside the window are now left out before insets are resolved (BG-101, #288). Golden numbers unchanged (#324).
- Section-jet sensitivities (plan CR9, decision 0045): `FieldDerivative.jet(s, plane=)` works on the normal plane too and gives each run's point derivatives at fixed `t` (`runs`), mid-surface vertex derivatives that are never `None`, and each solid region's area, centroid and second-moment derivatives (`regions`); a step that changes the region names is refused. New `BladeField.region_covariance(s, parameters, cov, plane=)`, and `jet_covariance` takes `plane=`. Golden numbers unchanged (#322).

## [0.9.13] - 2026-12-15

- Decisions 0045 (design derivatives of the field) and 0046 (ply-angle reference field) are Accepted; they were Proposed with #305 and accepted with the plan of 12 Dec. Docs only (#320).
- **Deprecation schedule:** `section_normal_at` and `cut_layer_assignment` (#314) go in 0.9.14, the release after this one, instead of 0.9.16, as every deprecation is removed in the release after it ships; the warnings, MIGRATING and the tests say 0.9.14. The `trailing_edge="medial"` default (decision 0030, plan TE5) moves from 0.9.13 to 0.9.15, after the removals, because TE5's V check, examples and `classify_trailing_edge` are not done; the warning, MIGRATING and the stability table say 0.9.15 (#320).
- Plan: the next releases (0.9.13, then CR17 removals in 0.9.14), the CR9 sensitivity scope, and CR12 marked done in the consumers. Docs only (#318).
- New `SectionJet.regions()` and `JetRegion` (plan CR9, decisions 0040 and 0042; section-jet protocol 0.7): the section's exact solid regions by shell-graph partition, with their layer keys, area, centroid and second moments about their own centroid (boundary integrals of their rings), in plane coordinates on the `z` or normal plane. The regions tile the material, so their totals are the whole section's. Golden numbers unchanged (#316).
- **Deprecated:** `blade.section_normal_at` and `BladeGeometry.section_normal_at` (use `blade.probe(field, s, plane="normal")`, which reads the blade field) and `blade.cut_layer_assignment` (use `SectionJet.layer_assignment(extents)`) warn with a `DeprecationWarning` and go in 0.9.14 (plan CR9 and CR17, decision 0041). `section_at` stays as the builder cut the field is built through. Golden numbers unchanged (#314).
- **Fixed:** the kernel's GEOS validity check always said a polygon was valid (`GEOSisValid_r` returns one byte, and `bool` of any byte string is True), so `ensure_polygon` never repaired a ring. Twisted spar caps and cores were passed on self-intersecting, and Booleans on them were unreliable (SG-045, #286). Golden numbers unchanged (#309).
- New `SectionCut.solid_regions()` and `blade.solid_regions(cut)` (plan CR6 and L10, decisions 0032 and 0040): the cut's exact solid (the constructive polygons) in the blade frame, as `SolidRegion`s keyed by shell-graph partition with its layer keys. The skin and cap material is split among the loop partitions and the trailing-edge bond by bands square to each mid-line; webs, cores and inserts are their own regions. The regions tile the section's material with no gap or overlap, and a trailing-edge closure or bond is a region of its own meeting both trailing-edge skins (closure check in `tests/canonical/test_trailing_edge_regions.py`). Golden numbers unchanged (#310).
- New `BladeField.jet_covariance(s, parameters, cov)` (plan CR15, decision 0045): the first-order covariance of a section jet's thin-wall integrals from the field's own design derivative, so a tolerance study reads the same `dX/dp` as an optimiser. Golden numbers unchanged (#312).
- New `BladeField.wall_distance(points)` and `BladeField.gauge(run, z)` (plan CR11, decision 0041): the 3D signed distance of the shell walls from the blade field, `|n| - g/2` from the inverse map, negative inside a wall and zero on its faces. Golden numbers unchanged (#312).
- `RunRates.thickness` (plan CR10, gap G33; section-jet protocol 0.6): `SectionJet.rates()` gives the rate of each run's wall gauge per metre of axis arc, one-sided at a station, so a section model reads the taper of its walls from the jet instead of differencing two cuts. Golden numbers unchanged (#312).

## [0.9.12] - 2026-12-12

- Release of the blade field and its section probe (plan rows TM, CR7s, CR7 to CR16: #297, #298, #300, #302, #305), the flapwise end-bay core fix (#306) and the strip-loft removal (#303). The `trailing_edge="medial"` default moves to 0.9.13 (#303) (#308).
- Typed vectors and tensors (plan CR14, gaps G16 and G7): new `frames.TypedVectors`, `TypedTensors`, `VoigtVectors`, `FrameAtlas` and `typed_field`. A typed value carries its frame, its kind (`"point"`, `"vector"` or `"pseudo"`, decision 0025) and the twist or bases its frame needs, so `.to(frame)` takes nothing else from the caller; a symmetric tensor's `.voigt(order, shear)` column remembers its order and shear factor (R1.30 to R1.33). `FrameTag` gains `D`, the axis section frame of decision 0035 (`AxisFrames.kappa` is in it), and `xyz`, the swapped Cartesian order cuts and meshes are built in (`SectionCut.FRAME`, `ShellMesh.FRAME`). `AxisFrames`, `JetPlacement` (its docstring said B; its rows are in `xyz` and `kappa` in D), `RunCurve`, `SurfaceTensors`, `PatchDistance`, `ReferenceFrames`, `ElementAxes` (new `basis`, the per-element E), `CurvatureMetric`, `SecondMomentTensor`, `SectionWall`, `CellPolygon` and `ShellMesh` declare each array's frame in `FIELD_FRAMES`; the curvature and node-frame dicts in `mesh.shell.fields.CURVATURE_FIELD_FRAMES` and `NODE_FRAME_FIELD_FRAMES`. Maps into M (ply material) and R (rotor) are refused: a ply angle and the turbine are not geometry. R1 now says the Darboux vector is in D, not `xyz`. Closure checks in `tests/canonical/test_typed_tensors.py`. Additive; golden numbers unchanged (#295).
- `mesh.probe` cuts a `QuadraticShellMesh` through its corner mesh (`mesh.linear`, same node ids) instead of reading its corner-then-mid-side element rows as a loop, which gave wrong cuts (#305).
- New `BladeField.derivative(parameter)` and `FieldDerivative` (plan CR15, decision 0045, Proposed): the design derivative `dX/dp` of the blade field for any named blade parameter, read the same way by points of runs and by a section jet's points and thin-wall integrals. The neighbouring blades are cut at the field's own stations so the topology stays frozen; a step that changes it is refused. Chained derivatives equal central differences of rebuilt blades to 0.2%. Golden numbers unchanged (#305).
- New `BladeField.reference_frame(run, t, z)` and `BladeField.fibre_direction(run, t, z, angle)` (plan CR16, decision 0046, Proposed): the ply-angle reference frame of the blade field, `e1` the reference axis tangent projected onto the surface (the mesh laminate frame E's `e1`), `e3` the field normal, and fibre directions at a given angle about it. The angle is required: the kernel has no default ply angle. Golden numbers unchanged (#305).
- **Fixed:** in every `F` layout (cores in the bays, flapwise webs) the cores fore of the first web and aft of the last web took the wrong side of their web, so with two or more webs they also covered the middle bays and section properties counted those cores two or three times (SG-044, #285). The SDF and polygon routes now read the bay half-planes the same way. Golden numbers moved on purpose: the core entries of the 19 `F` layouts, nothing else. The 0042 check that region areas add up now passes untwisted and twisted, so its strict `xfail` marks are gone (#306).
- New `BladeField.locate(points)` (plan CR13, decision 0041): the inverse map of the blade field. Each 3D point gets the run of the shell graph it lies nearest, its arc parameter `t`, span position `z`, axis arc length `s`, its foot on the field and its signed distance `n` along the unit normal `x_t × x_z` (`FieldLocation`), choosing the run itself, for mapping loads, sensors or another mesh onto the blade. Points built as `X(run, t, z) + n N` come back with their parameters to 1e-7 and `n` to 1e-9 m. Golden numbers unchanged (#302).
- New `SectionJet.point_record(host, t, extents=None)` and `PointRecord` (plan CR8, decision 0036; section-jet protocol 0.4): points of a run of a section jet with their arc length `a`, axis arc length `s`, plane and blade positions, unit tangent and laminate normal (out of the section on skins), signed curvature and layer intervals, and the through-thickness metric `1 - n κ` that turns layer intervals into areas (`band_area`, `layer_areas`). Layer bands built as parallel curves have the metric's area to 2e-4. `mesh.node_records(mesh, geo)` and `NodeRecords` give every shell node the same record: host and arc position (decision 0038), `s`, the laminate frame E, mean and Gaussian curvature, and `area_ratio(n) = det(1 - n S)`. Golden numbers unchanged (#302).
- `SectionJet.rates()` now works on the normal plane too (plan CR10b; section-jet protocol 0.5): the rate of each run point's plane coordinates as the plane slides along the axis, in the moving rotation-minimising basis, with the twist rate as its rigid part. On a straight axis it equals the z-plane rates to 1e-9; on a prebent constant section the bend carries no rate. Golden numbers unchanged (#302).
- New `mesh.probe(mesh, z)` (or `origin=`, `normal=` for any plane; plan CR11, decision 0041): the section of a shell mesh, one `MeshSegment` per skin or web element the plane crosses, with the element id, partition, surface, thickness, eccentricity and layers, and for each end the mesh edge it lies on and its weight along it, so `segment.interpolate(nodal)` reads any nodal field on the section without a search. At a mesh station the section is the station nodes exactly and each station is cut once (`MeshSection.at_station`); between stations it is the plane through the mesh's elements. Ribs and the tip closure are left out. The 0041 closure check now passes: at a mesh station every mesh-probe point lies on the field's runs. Golden numbers unchanged (#302).
- Span rates of a section (plan CR10, decisions 0035 and 0041; jet protocol 0.3): `SectionJet.rates()` gives, per metre of axis arc, each run point's analytic span rate at fixed `t` (`BladeField.point_rate`, the slope of the field's span interpolation), its normal part (what no reparametrisation changes) and tangential part (how `t` slides), its shape rate after the rigid motion of the section's frame, and each partition's end velocities, with the placement's screw (angular velocity in B, whose frame components are the Darboux vector, and the axis velocity). New `frames.so3_exp`, `so3_log`, `interpolate_frames` (frames joined on SO(3), at a constant turning rate about one axis), `Screw` and `screw_between`. On a prismatic aerofoil twisting 20 degrees the skins' shape rates are below 1 % of their speed while the webs, which stay square to B's x axis as the chord turns, roll against the section. Normal-plane and wall-thickness rates follow (CR10b). Golden numbers unchanged (#302).
- `blade.probe(field, s, plane)` returns the fuller section jet (plan CR9, decision 0041; protocol 0.2). `plane="normal"` cuts the field normal to the reference axis: each run meets the plane by a secant solve along the span, so the section is the field's and its points are coordinates along the plane's rotation-minimising basis from the axis point, as `section_normal_at`'s are (`SectionJet.to_blade` places them). New on the jet: `runs` (`JetRun`, each run's points, `t`, arc length `a` in metres, unit tangent, signed curvature and span position), `cells` (`JetCell`, the closed wall loops on the field), `integrals()` (`JetIntegrals`, thin-wall area, centroid and second moments of the jet's own walls), `layer_assignment(extents)` and `point_layers(...)` (decision 0036), and `topology` (`JetTopology`: the runs, the nearest events either side, inside a bracket or not). On a straight axis the two planes give the same section. Golden numbers unchanged (#302).
- `blade.BladeField` crosses topology events (plan CR7, decisions 0039 and 0041): a bay whose stations carry different runs is bisected until its two stations are within `Tolerances.gap` (0.1 mm) of span, and the event is reported there (`FieldReport.events`, new `FieldEvent` with the runs gained and lost). Runs are interpolated only through the stations of their own interval of constant topology, so no patch crosses an event; a position inside an event's bracket is read on the nearer side. On a 10 m test blade whose aft web runs out, the field finds the event to 0.08 mm with 36 builder cuts (4.2 s) and every probe along the span is within 1 mm of the builder. Golden numbers unchanged (#302).
- New `blade.BladeField` and `blade.probe` (plan CR7s, decision 0041, the thin slice). The field is the blade between stations as one description: every shell-graph run is splined through the builder's own points at each station, so it is the builder there exactly, and stations are added at bay middles until every run (its ends and its curve) is within `Tolerances.fidelity` (1 mm) of the builder, up to `max_stations`; `FieldReport` gives the stations, each bay's gap, the cuts made and the build time. `probe(field, s)` reads it at arc length `s` on the authored `z` plane and returns a `SectionJet`: its placement (axis point, frame, Darboux vector, `ds/dz`), the mid-surface graph a section model reads with every vertex on the field, `wall(label)`, and its provenance (gap bound, bay, unmatched vertices). Bays across a topology event and the normal plane are refused for now (CR7, CR9). On a 6 m three-station test blade the field takes 12 stations and 2.3 s; without refinement it is 24 mm off the builder. Golden numbers unchanged (#300).
- New `implicit_geometry_kernel.tolerance` (plan row TM, decision 0041): one tolerance model, `Tolerances` with six classes (`coincident` 1e-9, `collinear` 1e-10, `parameter` 1e-9, `solve` 1e-6, `gap` 1e-4, `fidelity` 1e-3 m, the `eps` of decision 0041) and `DEFAULT_TOLERANCES`. The library's twelve named tolerance constants now take their values from it, unchanged; a matching window (the windIO web arc window) is marked as one. `tests/test_tolerance_model.py` stops the bare literals (722 today) from growing. Golden numbers unchanged (#300).
- **Removed** the strip-loft machinery deprecated in 0.9.10 (#236), and the unused helpers deprecated with it (#248). Gone: `BladeGeometry.write_mid_surfaces` (use `mesh.write_mid_surfaces(mesh.shell_mesh(geo, h=...), path)`), `rib_face_polygons`, `rib_face_triangles`, `tip_closure_polygons`, `rib_cell_triangles_from_samples`, `ear_clip_ring` (the `rib` and `tip_closure` elements of the shell mesh), `loft_mapped_strips`, `align_event_polylines` and the module `blade.topology.map_loft`, `LockedLoftPlan`, `resample_locked`, `shell_loft_zones`, `locked_mid_surface_patches`, `loft_signature`, `loftable_runs`, `ZonedShellTopology`, `zone_region_graphs`, `station_network`, `station_network_from_meta`, `StationNetwork`, `feature_table_from_walls`, `spanwise_airfoil_label`, `emit_core_polygons`, `resolve_geometry_mode`, `plotting.frames.plot_section_polyline`, `plotting.frames.section_normal_2d` and `WallRegionGraph.signature_at`; about 1,600 lines of source with their tests. Examples 11 (station network) and 12 (locked loft zones) are removed; example 09 and structure 04 draw the shell mesh, and example 19 drops its locked-resampling check. MIGRATING has the table. Golden numbers unchanged (#303).
- **Deprecation schedule:** the `trailing_edge="medial"` default (decision 0030, plan TE5) moves from 0.9.12 to 0.9.13, because TE5's examples and `classify_trailing_edge` are not done; the warning, MIGRATING and the stability table say 0.9.13 (#303).
- Decisions 0041 to 0044, accepted (a section is a probe of one blade field, section regions tile the section, members are records, the span position is `s`), with closure checks in `tests/canonical/`, strict `xfail` until their plan rows land. The plan block CR7 to CR17 starts with a thin slice through one consumer and a tolerance model, gates every row on runtime, consumer regression and the reference catalogue, groups rows by release with a removal row, and adds the position and tensor work: a whole-field inverse map, the through-thickness metric on layers, design derivatives of the field, a reference direction field for ply angles, rotations on SO(3)/SE(3) and typed tensors. R7 and the plan state the two property integration methods: Green's theorem on boundaries (backends `"hybrid"`, `"green"`) and area integration on the SDF (`"quadtree"`, `"grid"`). Docs and tests only; golden numbers unchanged (#293).
- New `blade.topology_events(geo, zs, tol=)` and `blade.topology_signature(graph)` (plan CR5, decision 0039): a station's topology is the set of its run, face and branch names, a step function of span, and each change between sampled stations is located by bisection and reported as a `TopologyEvent` with its span position `z` (new field, `None` from `topology_diff`). Applying the events in order from the root rebuilds every sampled station's signature. Ply drops are not topology events: `structure.drop_stations(extents, z_min, z_max, keys=True)` now gives each drop station as a `DropStation` with the layer keys that start and stop there, so every drop a ply book defines is at a drop station with its key (without `keys` it still returns the positions). Golden numbers unchanged (#297).
- `ShellMesh` carries each node's parameters (plan CR4, decision 0038): `node_host` (`"loop"` for a skin-loop node, the web's name for a node on a web only, `""` inside a rib or the tip) and `node_arc`, its arc position in metres on that host at its station (the loop coordinate of `ShellGraph.arc_intervals`). `shell_mesh` fills them through the new `mesh.node_parameters(mesh, geo)`; every skin and web node is rebuilt from them to round-off. Additive fields; `shell_mesh` takes about 10 % longer. Golden numbers unchanged (#296).
- New `ShellGraph.arc_intervals()` (plan CR3, decision 0037): each run's interval of arc length in metres. Loop partitions share one coordinate along the skin loop's mid-line, from the start of the first loop run in the runs' own point order, and tile it with no gap or overlap; a web or branch has its own `(0, length)`. A partition's `t` and a metric inset are both derived from it, and the closure checks in `tests/canonical/test_wall_coordinate.py` show they are. Golden numbers unchanged (#292).
- New `blade.point_layers(cut, geo, extents, host, t)` (plan CR2, decision 0036, the per-point layer report): the layer keys, thicknesses and `n` intervals at points along one wall of a cut, so a laminate may vary within a wall. Where the layers are uniform along a segment it equals `cut_layer_assignment`'s report for that segment. Golden numbers unchanged (#291).
- New `mesh.layer_intervals(mesh)` and `CutLayerAssignment.intervals(cut)` (plan CR2, decision 0036): each element's or cut segment's layers as intervals `(n0, n1)` of `n` through the wall, innermost first, tiling the wall. A skin stack ends on the outer mould line and a web stack is centred, so the stored `eccentricity` is the stack's offset, derived from it. The mesh and the cut give the same intervals for the same layers. Golden numbers unchanged (#287).
- **Fixed BG-100 (plan CR1, decision 0035):** `ReferenceAxis.frames` and `reference_axis_frames(..., frame="rmf")` turn the rotation-minimising frame by the section twist, the chord line's angle in the plane normal to the axis, which `section_normal_at` measures, and `kappa[:, 2]` is minus its rate along the arc, taken analytically through where the chord line's rulings meet the moving plane (R8.29). Before, both used the authored twist about `z`, so on a bent axis the frame and the normal cut disagreed (0.5 to 1.1 deg at 17 deg slope on a test blade) and `k3` was off by 5 to 10 %. New `ReferenceAxis.section_twist(z)` and `section_twist_rate(z)`; `placed_twist` is unchanged. Straight axes are unchanged; MIGRATING says what moves on a bent one. The closure checks in `tests/canonical/test_twist_and_frames.py` are no longer `xfail`. Golden numbers unchanged (#284).
- `mypy` is clean again: a variable in the partition mesher's band-alias loop (#280) is renamed, so its node id is no longer typed `int | None`. No behaviour change (#283).
- Decisions 0035 to 0040, accepted, (canonical representations: one twist and exchange frame, position through and around the wall, mesh node parameters, topology along the span, trailing-edge regions), each with closure checks in `tests/canonical/` (plan rows CR1 to CR6). Bug log: BG-100 (open), the frame twist and `k3` on a bent axis are the authored twist, not the twist the normal cut measures; its two checks are strict `xfail`. Golden numbers unchanged (#282, #283).
- **Fixed BG-099:** the partition mesher meshes two layer edges that part at one station and meet at another: tied lines keep the order they have where they part, and the segment between them zips to nothing with a row of triangles, as the trailing-edge closure does (#277).
- `tests/integration/test_green_moments.py` no longer calls `np.trapezoid` (numpy 2 only) while the package allows numpy 1.22; the D7 index lists the open defects BG-096, BG-097 and SG-043 and its counts run to BG-098 and CF-005 (#181).
- **Fixed BG-093, BG-094, BG-095:** the partition mesher could not mesh windIO layer extents on most reference designs. Loop partitions now always run clockwise round the section, so a host's `t` keeps its sense along the span (a spar cap partition used to reverse partway out). Band edges that stay within 1 % of the chord of a web foot, a partition boundary or another band edge are merged into that line instead of crossing it by a hair. Absent web feet are held among all lines, and a band edge on its host's end waits just inside it. The order error now names the two lines that swap. Some designs still fail further out (BG-097, #277); the cap-band offset BG-096 (#268) is logged. Golden numbers unchanged.
- **Fixed BG-092:** `blade.windio_layer_extents` read a layer window of zero width (`start_nd_arc == end_nd_arc`, a cap that closes at the root) as a wrap of the whole loop and raised on repeated knots; it now places nothing there (#273).
- `mesh.write_vtu(mesh, path, cell_data=...)` writes the caller's own per-element fields (floats, integers, booleans, or `(n_cells, k)` rows) into the same `.vtu` as the mesh, so a study stores its mesh and its results in one file. Names that are not words, or that are the mesh's own fields, are refused. The API snapshot also catches up with #261 and `write_mid_surfaces`. Golden numbers unchanged (#271).
- `SCOPE.md` names related work: BladeSDF, a learned signed-distance model of outer blade shapes, and how the kernel differs from it (parametric, with internal structure and a shell mesh). Docs only.
- **Fixed BG-091:** `mesh.apply_layer_extents` doubled the cap offset on capped skin elements (#255). A skin element's nodes are the skin mid-surface, half the skin's own gauge (`ShellMesh.thickness`, the cap left out) inside the outer mould line, so a covered skin element's eccentricity is now `(t - thickness) / 2` for a stack of total `t` and its `thickness` stays the skin gauge; before, a 12 mm cap band on a 2.8 mm skin gave 12 mm instead of 6 mm, and a cap-partition element outside the band kept the cap's 6 mm instead of 0. Webs take `t` and stay centred, as before. Applying the same extents twice changes nothing. `ShellMesh.thickness` is now documented. Golden numbers unchanged (#266, #267).

## [0.9.11] - 2026-12-09

- **Deprecation schedule:** the removals announced for 0.9.11 (the strip-loft machinery of #236, the unused helpers of #248) and the `trailing_edge="medial"` default flip (decision 0030, plan TE5) move to 0.9.12, so this release carries only the windIO reader fixes. The warnings, MIGRATING, the stability table and the examples say 0.9.12.
- **Fixed BG-090:** `windio_gauges` (and so `blade_from_windio`) raised every wall thinner than its floor to the floor (`SKIN_FLOOR` 2.5 mm, `CAP_FLOOR` 5 mm, `WEB_FLOOR` 4 mm), so a 2 mm skin had its mid-line placed for 2.5 mm. The floors now stand in only where the file gives the wall no layer, as documented. Blades whose layers are all thicker than the floors build as before; golden numbers unchanged (#262, #263).
- Bug log: SG-043 (open), a spar cap's bond spills 0.52 mm onto the skin panel past the aft web foot at 81 and 161 aerofoil points (#242) (#229).
- Decision 0032: solid geometry is exported only to benchmark the shell mesh, and Gmsh meshes it; the shell mesh and the reduced-order products stay the kernel's products (extends 0019). `SCOPE.md` and plan row L10 follow (#229).
- `blade_from_windio` chooses caps and the skin gauge by rule as well as by name (plan G34). New `cap_id=` (`None`, the name rule, by default; `"between_webs"`, which also keeps a one-sided band between the outer web feet; or a list of layer names) sets the cap gauge, the cap windows, the region graph and the layout's cap placement from the same layers, so a file whose caps are named by place (`box_ud_suction`) gets caps. With it the cap gauge is the thicker side's cap layers summed, not both sides. New `skin_id="whole_loop"` takes the skin gauge from every non-web, non-core, non-cap layer where its arcs cover the whole loop (gelcoat, veils and linings included), or a list of names. Also `windio_gauges(skin_id=, cap_sides=)`, `WallRegionGraph.from_windio_structure(cap_id=)` (`"between_webs"` needs `geo`), `cap_window_table_from_windio_structure(cap_id=)` and `windio_arc.cap_layer_sides_from_windio_structure`. Defaults are unchanged; golden numbers unchanged (#256, #261).

## [0.9.10] - 2026-12-09

- **Fixed:** `mesh.apply_layer_extents` now moves `eccentricity` with the new thickness (plan G30, decision 0028). A covered skin element keeps its outer face on the outer mould line (`thickness/2 - eccentricity` is unchanged), so its stack mid-plane sits half the summed layers inside it; web elements stay centred, and elements no extent covers are unchanged. Before, the input eccentricity was kept, so a consumer offsetting the laminate by it put the stack off the mould line. Golden numbers unchanged (#254, #255).
- New `blade.cut_layer_assignment(cut, geo, extents)` (`CutLayerAssignment`): the layer keys and thicknesses of each mid-surface segment of a section cut, innermost first, from the same layer extents the mesh takes (plan G30, decision 0028), so a section model can bind each wall segment to its laminate. A segment lies on the nearest shell-graph run of its kind (webs on webs, skins and merged caps on the loop); each extent covers the share of the segment's `t` interval its window overlaps, and the segment carries the layer's thickness times that share, so its areal mass matches a cut split at every extent edge. `straddles` marks a segment an `mesh_lines="all"` edge falls inside, and `Inset` ends are resolved at the cut. On the test blade the cut and the mesh give each host the same keys, and a cap ply's area on the cut is within 2 % of its band. Golden numbers unchanged (#252, #253).
- `blade.windio_layer_extents` places web layers (plan G30). A layer with `web: <name>` becomes an extent on that web's partition, covering it whole: at each sample the file's web is the section's shear-web run whose two ends lie nearest, in arc fraction, to the web's `start_nd_arc` and `end_nd_arc`, within 0.02 (a match lands within about 1e-3; two webs sit a tenth of the arc or more apart). A web the file does not list, or that the section does not have at any sample, leaves its layers skipped, so a layer is never put on a neighbouring web. Web elements of a mesh now carry their web's layer keys and thicknesses. Golden numbers unchanged (#250, #251).
- New `plotting.blade` (extra `[plots]`): the blade figure tree the examples drew from `examples/_shared/blade_viz.py` is now in the package, so a blade catalogue's worked examples can draw the same figures from a released kernel. `figure_section_grid` (4 by 4 span cuts and one page per cut), `figure_csg_mesh` (constructive polygons, `wall_meta` occupancy, property quadtree, bays, mesh nodes), `figure_planforms` with `figure_planform_axes` and `figure_planform_structure`, `sample_planform`, `landmarks` (root, transition, max chord, 70 % span, tip), `span_section_zs`, `live_web_fracs`, `draw_shell`, `draw_cap_solids`, `save_fig` and the folder names in `VIZ_DIRS`; `repo=` and `caption=` are now optional. Example 08 (published blades) moved to the private data repository's worked examples, because its 380 committed figures were computed from published-blade files (guidelines G-0026, G-0028); its windIO lookup and reader stay for the kernel's tests and examples 15, 16 and 22 in `examples/_shared/private_data.py`. The README and docs landing figure is now a blade concept from example 09. Golden numbers unchanged.
- **Deprecated, and cleanups** from the 9 Dec review (#248): `spanwise_airfoil_label`, `emit_core_polygons`, `resolve_geometry_mode`, `plotting.frames.plot_section_polyline`, `plotting.frames.section_normal_2d` and `WallRegionGraph.signature_at` have no caller in the kernel or its consumers; they warn and go in 0.9.11. Six uncalled private quadtree helpers are deleted (`integration/quadtree/tree.py`). `tests/test_removed_names.py` replaces `test_deprecated_aliases.py` and `test_flat_mesh_paths.py`; checks for names removed before 0.9.0 are dropped. Golden numbers unchanged (#249).
- **Deprecated:** the strip-loft machinery left behind by the ruled-strip mesher, for removal in 0.9.11 (#236). New `mesh.write_mid_surfaces(mesh, path, members=None)` (also `mesh.export.write_mid_surfaces`, with `mid_surface_groups`) writes a shell mesh's own elements, one OBJ group, STL solid or STEP shell per region (quads kept in OBJ, split in STL; warped quads as two planar triangles in STEP), so an exported mid-surface is the mesh a solver sees. `BladeGeometry.write_mid_surfaces`, which lofted template strips between sampled stations, now warns; so do `loft_mapped_strips`, `align_event_polylines`, `LockedLoftPlan`, `resample_locked`, `shell_loft_zones`, `locked_mid_surface_patches`, `loft_signature`, `loftable_runs`, `station_network`, `station_network_from_meta`, `StationNetwork`, `feature_table_from_walls`, `ZonedShellTopology`, `zone_region_graphs`, `rib_face_polygons`, `rib_face_triangles`, `tip_closure_polygons`, `rib_cell_triangles_from_samples` and `ear_clip_ring`. None is called by the shell mesher or by any consumer. A deprecated call that makes another warns once (new `_deprecation.deprecated`). Example 07 writes the mesh; examples 08, 09, 11, 12, 19 and structure 04 say what they lose in 0.9.11. [MIGRATING](docs/u/U5_stability/migrating.md) has the table. Golden numbers unchanged (#237).
- **Fixed BG-081:** with `trailing_edge="medial"`, a blunt face taller than one skin but lower than the two together is a closure, not a bond (decision 0030, amendment 2). The margin of `TrailingEdgeMeasures` (R6.20) is now `face_height - required_depth / 2`, the height of the aft segment the skins' mid ring keeps, so the bond starts only where that ring pinches. Before, the face was counted twice (the skin run kept the ring's aft segment and the bond started from its corner): on a 40 mm face with 20 mm to 30 mm skins, +1.8 % to +2.5 % edgewise EI against the exact solid, now within 0.1 %, and within 0.8 % at the changeover. A permanent V check of the medial shell against the exact solid is in the tests. The changeover along a blade's span moves outboard; default `"pinch"` blades and golden numbers are unchanged.
- **Fixed SG-042:** the skin under a spar cap took the cap's own mid-line vertices from the cap-skin bond pass, so a capped section carried sliver segments (down to 41 µm between 3.3 mm ones at 161 aerofoil points), which broke a thin-wall consumer's distortion modes. The skin now keeps its own vertices plus the two footprint ends, and the cap runs through their partners (the cap is an eccentric laminate on the skin mid-surface, decision 0004). **Golden numbers change on purpose:** the skin `bay_0` and cap walls in `tests/golden/blade.json` have fewer vertices; cells and the OML are unchanged (#227).
- **Fixed BG-072:** the reference axis's curvature was a sawtooth on a blade whose offsets are PCHIP (the IEA 15 MW from its windIO file: jumps of 3.3e-3 1/m at the grid points against a peak of 4.0e-3 1/m), because PCHIP is only C1. Offsets that would be PCHIP are now `structure.CubicSplineLaw`, the C2 not-a-knot cubic spline through the same knots (decision 0034), and `span_law_interp` records `"cubic"` for them; chord, twist, pitch axis and thickness keep PCHIP. On the IEA 15 MW the axis moves by at most 0.28 mm. Golden numbers unchanged (#220).
- Plan: consumer gap G33, exact span rates of a section cut, so a section model can drop its two-cut taper difference (decision 0017 already gives the analytic x_z). Docs only; golden numbers unchanged (#244).
- **Deprecated:** `BladeGeometry(...)` without `trailing_edge=` warns with a `DeprecationWarning` and still uses the pinch; the default becomes `trailing_edge="medial"` in 0.9.11, as decision 0030 (point 7) set out. Pass `trailing_edge="pinch"` to keep today's mesh. The pinch is what folds curved trailing-edge skin elements on blunt and flatback sections (#239). The windIO reader's own outer-shape helper blade passes the value; the test suite ignores the notice until the flip, and its own test asks for it ([MIGRATING](docs/u/U5_stability/migrating.md)). Golden numbers unchanged (#240).
- A curved mesh that folds is no longer handed back silently (decision 0033, rule 7; plan F4). `quadratic_shell_mesh` without `strict` now warns `mesh.FoldedElementsWarning` when any curved element's scaled Jacobian is at or below 0, carrying the folded `elements`, their `bays` and `min_scaled_jacobian` (the signed margin), and naming `trailing_edge="medial"` where the folds are on the trailing edge; `strict=True` still refuses. Over 32 blades (root cylinder or flatback to sharp or thin blunt tips, 3 m and 4 m, h 0.3 and 0.5) every fold came from the default pinch on the trailing-edge skin, in every flatback bay whatever h is, and the medial trailing edge (decision 0030) gave none; the pinch therefore needs the default flip of plan TE5, not bay refinement. Meshes are unchanged (#239).
- Feasibility margins (decision 0033, rule 7; plan F4). New `blade.feasibility_margins(geo, z)` gives each limit the section builder refuses on as a signed margin in metres, measured on the outer mould line and the blade's gauges without building the cut, so it exists (negative) where `section_at` refuses: `skin_closure` (largest inscribed circle less the skin gauge; negative: the skin closes the section), `web_intercept` per live web (the web's shorter face between the two skin inner faces; negative: the web does not fit and the layout drops it or refuses) and `web_gap` per pair of neighbouring webs (clear distance between their faces). `FeasibilityMargins` gives `worst`, `feasible`, `of(limit)` and `as_array()` (a design loop's constraint vector); `check_feasible(geo, z)` raises `InfeasibleSectionGeometry` naming the worst limit, which now carries `limit`, `margin_m`, `where` and `z`; `feasibility_along_span` and `inscribed_radius` are public. On a NACA 0012 blade the web margin changes sign between the chord positions where the section keeps and drops an aft web. Measures only: no section, mesh or golden number changes; refusing a mesh bay that would fold is the next step of F4 (#238).

## [0.9.9] - 2026-12-09

- **Fixed BG-080:** windIO arcs on a blunt trailing edge are read in the file's own convention (decision 0033, rules 1 and 2). windIO 2 measures `nd_arc` from the mid-point of an open trailing edge, so the base halves count; the reader counted the surface only, which put the IEA 22 MW flatback webs and caps 0.3 m to 1.0 m off their planes. Every windIO arc helper, `windio_layer_extents`, `WallRegionGraph.from_windio_structure` and `BladeGeometry.from_windio` take `arc_convention="surface"` or `"with_base"`; the reader's default `"auto"` takes the one the file's anchor widths fit (new `blade.detect_arc_convention`, `ArcConventionEvidence`) and falls back to `"surface"`, saying why, where the file gives no evidence. New `blade.windio_import_report(source)` (`WindIOImportReport`, `AirfoilImportNote`) records that choice and, per aerofoil, the point order, the x range and whether the loft rescaled it, and whether the trailing edge is open, closed or drawn as a base. Files measured on the surface (IEA 15 MW, 10 MW, the test files) build as before. Golden numbers unchanged (#235).
- [Decision 0033](docs/decisions/0033-one-blade-two-doors.md) (maintainer, 9 Dec): reference blades and new designs share one blade behind two doors (readers and authored inputs) and eight rules: conventions converted at the door and reported, the outer shape kept as given, metres on the surface, no thresholds, smoothness that matches what is consumed, margins instead of folds, one invariant set with two verification ladders. Plan rows F0 to F7; no code in `src/` changed. Golden numbers unchanged (#234).
- No trailing-edge structure thinner than two plies (decision 0030, amendment 1, plan TE3a, R6.22). A trailing edge is cylindrical, blunt (round) or truncated (a flat face); a sharp outer mould line is kept as given, but the structure resolved on it is truncated. New `BladeGeometry(trailing_edge_ply_thickness=)`, metres, default 1 mm: with `trailing_edge="medial"` the bond stops where the section, measured across the camber line, is `2 t_ply` thick (`TrailingEdgeMeasures.truncation_point`, `truncation_ends`, `truncated`, `min_thickness`), ending on a cut normal to the camber line and `2 t_ply` long, and a face lower than `2 t_ply` is no closure. `trailing_edge_measures_of_surfaces(min_thickness=)` takes the floor directly (default 0, the bond to the point). The default `"pinch"` blades and golden numbers are unchanged (#231).
- The partition mesher meshes `trailing_edge="medial"` blades (decision 0030, plan TE3, R9 Section 3.18). The `trailing_edge_closure` partition is meshed on the skin loop with its own element count at each station, so a root cylinder's aft arc grades down to one element on the face near the changeover; where the count drops, and in the one changeover bay per span crossing where the closure ends on the trailing-edge vertex, the bay has a row of triangles (the only skin triangles). The `trailing_edge_bond` branch is meshed from the bay after the changeover as an all-quad strip with a free edge, new mesh surface `trailing_edge_bond` (added to `mesh.shell.SURFACES`), each element with the mean section thickness at its nodes. `check_shell_mesh` adds three rules on such meshes: no bay holds both, skin triangles only in the closure, every bond row meets the skin (the Y junction). The curved mesh keeps the narrow bond from folding by moving its edges with its junction. A fuzzer over cylinder, flatback, blunt, thin blunt and sharp trailing edges runs the gate. Default `"pinch"` blades are meshed as before; golden numbers unchanged.
- Metric layer edges, host widths and layers carried in part (decision 0031, amends 0028; plan G32). Either end of a `SubPartition` or `LayerExtent` `t_range` may be a new `structure.Inset(edge, metres)`: metres in from the host's `"start"` or `"end"`, or from a reference `t`, a number or a span law. The partition mesher, `assign_layer_extents` and `assign_sub_partitions` resolve it through the host's width at the mesh's stations (`blade.resolve_insets`, `structure.resolve_t_range`), so a ply staggered a fixed distance in from a cap edge stays that distance in as the cap narrows. New `blade.host_width(geo, host, z)` gives a loop partition's, web's or stringer's arc length in metres (NaN where absent). New `LayerExtent(mesh_lines="span")` keeps the extent's span ends as stations but puts no line on its `t` edges: an element an edge crosses carries the layer at the share of its width covered (new `LayerAssignment.layer_shares`), so a stagger of many plies needs no line per ply; on the test cap eight staggered plies keep their volume to 0.03 % with 518 elements instead of 780. `mesh_lines="all"` (the default) is unchanged. Golden numbers unchanged (#217).
- Trailing edge on the shell graph, opt in (decision 0030, plan TE2). `BladeGeometry(..., trailing_edge="medial")` attaches each cut's trailing-edge measures and changes `shell_graph()`: a section whose aft-facing face is taller than the stacks beside it gets the face as a `trailing_edge_closure` partition on the same mid ring; any other section gets a `trailing_edge_bond` branch from the ring's trailing-edge vertex along the mid-line to the outer mould line, with the local section thickness at each node (new `ShellRun.node_thickness_m`). The two trailing-edge skin runs get `ShellRun.available_depth_m`, the depth a stack laid from the mould line can take before it meets the other side's. `trailing_edge_depth=` gives the stack depths (default: the skin gauges). The shell and partition meshers refuse such a blade until plan TE3. The default stays `"pinch"` (today's graph; [MIGRATING](docs/u/U5_stability/migrating.md)). Golden numbers unchanged (#210).
- Trailing-edge measures (decision 0030, plan TE1, R6.18 to R6.21). New `blade.trailing_edge_measures(geo, z, t_suction=None, t_pressure=None)` and `trailing_edge_measures_of_surfaces(...)` describe a section's trailing edge by continuous measures of its outer mould line and the depth of the stacks on its two sides: the aft-facing arc (outward normal within 45 degrees of the chord; a flatback face, the aft quarter of a cylinder, a round trailing edge), its height, the depth the stacks need there, the margin between them (positive: a closure), and otherwise the meeting point of the stacks and the bond along the mid-line to the trailing edge with the local thickness. `trailing_edge_crossings(geo, zs)` gives the span positions where the margin changes sign. On a wedge of half-angle a the stacks meet T/sin(a) ahead of the point to 1e-9. On IEA 15 MW with its skin gauges the change from closure to bond falls at 74 % span. Measures only: the shell graph, the mesh and `te_blunt_eps` are unchanged (TE2, TE3). Golden numbers unchanged (#209).
- CI: the `consumers` job reads its list from the committed `.github/consumers.json` instead of the `CONSUMER_REPOS` repository variable, and no longer reads a `CONSUMER_TOKEN` secret (every consumer is public, so `github.token` checks them out). No entry holds a version pin: each `setup` installs the consumer's own requirements files (shell-fem#59, anisotropic-section-model#79), so the stale laminate-constitutive-model pin that failed `consumer (anisotropic-section-model)` is gone (#188).
- [Decision 0030](docs/decisions/0030-trailing-edge-treatment.md) (maintainer, 5 Dec): one trailing-edge treatment from root cylinder to sharp tip (a medial bond behind the point where the two sides' stacks meet, a named `trailing_edge_closure` on aft-facing faces, continuous per-station measures in place of the blunt flag, one changeover bay per span crossing, the exact solid as the reference). Measured by `scripts/prototypes/trailing_edge_treatment.py`: on sharp sections with a TE stack today's pinch counts the overlapping stacks twice (+3.8 % to +7.9 % edgewise EI against the exact solid), PreComp likewise (+4.5 % to +8.4 %), the medial bond is within 0.13 %; IEA 15 MW and 22 MW have open trailing edges at every span, which the blunt flag pinches shut outboard of 65 % to 70 %. No code in `src/` changed; plan rows TE1 to TE5. Golden numbers unchanged (#206).
- `SCOPE.md`: layer extents are owned here; the suite diagram lists who imports what, by layer (#203).
- Tolerance propagation for shell-mesh node positions (plan W6, R9.22). New `mesh.shell.tolerance`: `node_position_covariance(mesh, geo, names, cov)` takes named blade inputs (`blade.parameters`: thicknesses, one station's chord, twist, pitch axis, span position or offset) and their covariance, and gives the first-order covariance of every node of a partition mesh as `J_k cov J_l^T`, with each column of `J` the frozen-topology node Jacobian (R9.19) in one input. `NodePositionCovariance` gives per-node `cov` blocks (and cross blocks between two nodes), `covariances`, coordinate `std`, `radial_std`, `std_along` one direction per node (a surface normal, say), `correlation`, `variance_shares` and `full(nodes)` for the stacked covariance of chosen nodes, without forming the whole `(3N)^2` matrix; `node_position_jacobian` and `NodePositionJacobian` (`column`, `flat`, `linearised`) are public too. `morph_mesh` now cuts the original blade once per plan (`node_jacobian` and the new Jacobian reuse it), with unchanged results. On a 4 m 2D-F blade with skin thickness, root chord and tip twist drawn, morphed meshes and the linearised nodes agree to 0.1 % of the largest move and their spreads to 0.2 %. Geometry only. Golden numbers unchanged (#207).
- Tests: `test_import_boundary.py` forbids every other tool of the suite, adding `onedfem`, `plybook`, `bem` and `rotor_dynamics` (the kernel is in the bottom layer of the guidelines' `repos.yml`) (#215).
- **README badges.** The README carries the standard badge set: tests, CodeQL, docs, docs audit, release, Python, licence and Ruff. The Python and licence badges read `pyproject.toml` and `LICENSE`, so they cannot drift.
- **The legacy pages are in the manuals.** The pages that sat outside U, R, V and D moved in: the tutorial is U2, the section guides are U3 how-to guides, API stability with migrating and the changelog is U5, the package guides (`section`, `blade`, `structure`, `sdf`, `integration`, `frames`, `extract`, `catalogue`) are U7, the data contract U8, the glossary U9, the blade concepts and taxonomy U10 and the structural systems gallery U11; the section-frames and shoelace notes support R1 and R7; architecture is D1, contributing with the conventions D2, releasing with security and conduct D4, and the five bug logs are under D7. Module notes, the G-row matrix, the zero-web ADR (re-encoded from UTF-16) and the frames inventory moved to `docs/internal/`; the eleven "moved" stub pages are gone and links that named them go to their targets. Every link, test path and source comment that named an old path follows. The site builds with `-W -n` and no warnings (#193).
- **Docs build checks.** `docs.yml` builds with every cross-reference resolved (`-n`); the 108 references that do not resolve today are listed in `docs/nitpick-baseline.txt`, which only shrinks. It also runs the docstring examples (the one in `transform_moments_B_to_S` now runs and shows its result), runs a separate link check, weekly as well as on each change, and publishes only from pushes and manual runs. The install commands pin v0.9.7 (they still said v0.9.5), and `tests/test_install_pins.py` keeps them equal to `__version__`.
- **Changed:** private blade data has generic public names, as the guidelines' [data and security](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/data-and-security.md#private-data) standard requires: the checkout is found through `PRIVATE_DATA_DIR` or a git-ignored `private_data/` folder (the old variable, folder and sibling-folder fallbacks are gone), tests that need it carry the `private_data` marker (was `reference`), example 08 is `08_published_blades`, example 22 is `22_published_planforms` and V5 is `V5_published_blades`. No public file names or links the private data repository. A maintainer with a checkout sets `PRIVATE_DATA_DIR` or moves it to `private_data/`. Golden numbers unchanged.
- windIO 2.x blades in the library (decision 0027, plan G26). New `read_windio_outer_shape(source)` reads a windIO file or loaded document's outer shape into stations and chord, twist, pitch-axis and offset span tables over `z` (`WindIOOuterShape`), and `BladeGeometry.from_windio(source, concept=None, **kwargs)` (also `blade.blade_from_windio`) builds the blade: with the file's structure (layout, web feet and cap windows placed on the blade's own sections, wall regions, transverse members, skin, cap and web gauges, as example 08 did), or with a `BladeConcept` inside the file's outer mould line. It reads windIO 2.x only, refuses a 1.x file, and refuses an aerofoil named without coordinates or a file with fewer than two aerofoil positions, naming what is missing. `write_windio(geo, version="2.0")` writes a windIO 2.0 document (reference axis, outer shape, aerofoil coordinates) that the reader takes back. Examples 08 and 22 use the library; on the private blade catalogue nine windIO files build and five stubs are refused with the reason. **Deprecated:** `write_windio(geo)` without `version` writes the old `outer_shape_bem` block with a `DeprecationWarning`; the default becomes `"2.0"` in 0.9.10 ([MIGRATING](docs/u/U5_stability/migrating.md)). Golden numbers unchanged (#196).
- Curvature contract for shell elements (decision 0029, plan G31). `mesh.shell.fields.element_curvature` and `node_curvature` take `orient="patch"` (default, unchanged) or `"mesh"`, which measures the signs against each element's own normal, the sense a shell element's local frame uses; where the normal turns, `k1` and `k2` change sign and swap places so `k1 <= k2` holds. Both now also return `d1` (the first principal direction as a 3D unit vector, along increasing `t`; the unit `x_t` where flat or umbilic), `d2 = normal x d1`, `normal` and `b`, the curvature tensor `k1 d1 d1^T + k2 d2 d2^T` in the blade frame, so a shallow-shell element reads `R^T b R` in its own frame. `theta` names the same line as before but now always lies in `(-pi/2, pi/2]`. On a cylinder of mid radius r the skin gives `-1/r` against an outward element normal to 0.5 % inside each run; on a zone of a sphere both curvatures have that sign and the ring direction gives `1/r` to 0.5 %. Golden numbers unchanged (#205).
- Documentation: `SCOPE.md` opens with the repository's type (tool) and its layer in the suite, as the guidelines' repository-types standard asks (#201).
- windIO layers as layer extents (decision 0028, plan G30). New `blade.windio_layer_extents(structure, geo, z_of_s)` and `blade.layer_extents_from_windio(source, geo)` place each skin and cap layer of a windIO `structure.layers` table on the blade's loop partitions: each sampled section maps a partition's mid-line points to the arc fraction of their nearest outer-mould-line point, so the layer's `[start_nd_arc, end_nd_arc]` becomes a `t` window on every partition it covers (one extent per partition, same layer key), with the layer's thickness and its span window where that thickness is positive. Arc 0 and 1 are both the trailing edge, so a window reaching either takes in a run's points at the seam. windIO lists layers from the outer mould line inwards, so the stack position is the reverse. Web layers are returned as skipped for now. Only the geometric half of the table is read; material and fibre orientation stay with the caller's ply book. Golden numbers unchanged; the API snapshot also records `write_windio(version=)` from #196 (#199).
- Chord points and the outer-mould-line area in B. New `blade.chord_point(geo, z, fraction=0.5)` gives the point at a chord fraction (0 leading edge, 1 trailing edge) of the section as placed at `z` (pitch axis, twist, offset), and `blade.oml_area(geo, z)` the area the outer mould line encloses and its centroid (`OmlArea`), both in B (decision 0025), from the same interpolation and placement as `oml_polyline`. Consumers put a fluid's added mass at the mid-chord, a hydrodynamic load at the quarter chord and a buoyancy at the area centroid with them, instead of rebuilding the placement; no density or load is computed here. The chord from `chord_point(0)` to `chord_point(1)` is `chord_directions` read in B; a NACA 00xx area is 0.685 t c² to 1 %. Golden numbers unchanged.
- Layer extents (decision 0028, amends 0016; plan G30). A caller hands the kernel named layers as `structure.LayerExtent` (host partition, `t` window whose ends may follow a span law, span window, thickness, stack position, layer key); unlike sub-partitions they may overlap and stack, innermost first by position. Passed as `sub_partitions` to the partition mesher they get a mesh line on every edge and a station at every span end (`structure.drop_stations`), so no element straddles a drop. `mesh.assign_layer_extents` gives each element's ordered layer keys and thicknesses (and flags elements that straddle an edge on a mesh built without the lines), and `mesh.apply_layer_extents` writes them into `layers`, `layer_thicknesses` and `thickness` where an extent covers the element. `structure.check_layer_extents` refuses duplicate names and a key that overlaps itself. Geometry only: which ply or material a key names stays with the caller. Golden numbers unchanged (#197).
- Mesh tags and material axes for consumers that write solver decks (plan G27 to G29). `ShellMesh.side` gives each element's skin side, `suction_surface` or `pressure_surface` on the skin and `""` on webs, ribs and the tip closure (partition mesher and `mesh.gmsh.mesh_partitions`; empty from the ruled-strip mesher, which goes in 0.9.9); `check_shell_mesh` flags a side on a non-skin element or an entry of the wrong length. `ShellMesh.station_nodes(index)` gives the node ids on a mesh station, so `station_nodes(0)` is the root ring a consumer clamps and `station_nodes(-1)` the tip. New `mesh.shell.frames.element_axes(mesh, geo)` gives every element's reference axis (span `+z` projected, or the twisted chord where `+z` is normal, as `reference_frames`, decision 0026), its normal, and the angle of that axis from the element's first edge about the normal, the angle a solver needs to orient a shell element's material axes. Geometry only; golden numbers unchanged (#197).
- **Fixed BG-071:** example 08's windIO reader placed windIO's twist nose up, mirroring it (windIO's twist is the kernel's $\theta$, R1.3). `BladeGeometry.from_windio` builds with `twist_sense="nose_down"`; example 22's twist check now compares with $-\tau$ of the cut, and its figure is unchanged. Golden numbers unchanged (#196).
- Labels follow the shared standard's single source: the `area:` labels come from this repository's scopes in the guidelines' `repos.yml`, so `.github/labels.yml` is removed; `label-sync` also runs weekly and deletes labels made by hand; the PR check asks for exactly one type label; the gap form sets `consumer-gap` (#198).
- Documentation: the shared rules block in `AGENTS.md` is the standard's current one (fourteen rules, with "commit as the owner" and "log a bug when you find it"); this repository's own hard rules are renumbered from 15 (#202).
- **Removed: the ruled-strip shell mesher** (deprecated in 0.9.7, decision 0015; this also clears plan row D3, the folded curved caps the ruled mesh gave). `shell_mesh(geo, h=...)` is the partition mesher and `h` is required; `n_span`, `h_over_c`, `n_chord`, `region_h` and `refine` are gone (a `TypeError`), `method="ruled"` is a `ValueError`, and a blade the partition mesher refuses raises `PartitionMeshError` instead of falling back. `mesh.gmsh.mesh_shell` and `write_shell_msh` are removed (`mesh.gmsh.mesh_partitions` is the Gmsh benchmark). Private code only the ruled mesher used is deleted. Example 21 and Figure V3.1 now show the partition mesher only (V3 keeps the 0.9.7 ruled rows); example 15 meshes its published blades with h = 5 % of the tip chord; example 08 drops its Gmsh strip probe. `scripts/bench_shell_mesh.py` has no `ruled` row (#208).
- **Removed** (deprecated in 0.9.8, see `docs/u/U5_stability/migrating.md`): every old name for the pitch axis. `SectionSpec`, `SectionSpec.from_kwargs`, `SectionSample` and a `section(z)` mapping take only `pitch_axis` (`pivot_fraction` is a `TypeError`; `from_kwargs` and the mapping refuse it rather than ignore it); the `frames` NACA/S/B transforms, `build_shell_midline_strips`, `build_solid_cap_strips` and `rotated_naca_grid_to_section_plot_axes` lose `pivot_fraction=`; `frames.PIVOT_FRACTION_DEFAULT` is gone (use `PITCH_AXIS_DEFAULT`); `MultiCellSection` loses `pitch_fraction_of_chord_from_le=`. Golden numbers unchanged.
- **Changed default** (announced in 0.9.8, decision 0024): `blade.reference_axis_frames(geo, zs)` without `frame=` returns the rotation-minimising frame turned by the placed twist (`frame="rmf"`) and no longer warns; pass `frame="projected"` for the 0.9.8 frames. Identical on a straight axis; `e1` moves by 0.008° at most on IEA 15 MW and 0.11° on IEA 22 MW.
- **Changed default** (announced in 0.9.7): an aerofoil outline sampled without `spacing=` (`Airfoil.contour_points`, `to_sdf`, `with_thickness`, `with_te_thickness`, `blend`, `cylinder_to_airfoil`, `interpolate_by_thickness`, `AirfoilSDF.from_airfoil`) is cosine-spaced and no longer warns; pass `spacing="uniform"` for the 0.9.8 points. Blade lofts were already cosine-spaced. Golden numbers unchanged (they name their spacing); a section built from a default outline moves by up to about 1e-3 relative at 161 points.

- Shared standard re-pinned: AGENTS rules 14 (log a bug when you find it) and 15 (open an issue first) with the `conventional / bug-log` and `conventional / issue` checks; this repository's own rules now number from 16 (#213).

## [0.9.8] - 2026-12-04

- **Fixed (plan D2):** the rib and tip fill closed the dense leading-edge ring nodes (spaced by the sagitta edge, far closer than the fill size) as flat ears of three ring nodes, scaled Jacobian 0.35 linear and 0.03 curved on the blade of example 21. Each ring node whose edges are shorter than 0.62 times the fill size now sends interior points inward along its bisector, graded by 1.5 from an equilateral apex up to the fill size (R9.12), so the worst rib or tip triangle is 0.52 to 0.58, linear and curved, at h = 0.12 to 0.03 m (V3 3.4). Rib and tip cells with a dense ring get more interior nodes and triangles; skin and web nodes and elements, and golden numbers, are unchanged (#187).
- Element Jacobian quality (direction review idea 4, R9.21). New `mesh.quality.linear_jacobian_quality` and `curved_jacobian_quality` give each element's scaled Jacobian and condition number of the target-normalised Jacobian $J W^{-1}$, so both are 1 for the ideal element of its kind: corners of 3- and 4-node elements (Verdict's 2D measures), the fan from the vertex mean for rib and tip polygons, and nodes, centre and Gauss points of the curved 8- and 6-node elements (a 6-node triangle in all three corner frames). `element_quality` gains the columns `scaled_jacobian` and `condition` (in `elements.csv` and the VTK export) and `MeshRunQuality` the fields `scaled_jacobian_min` and `condition_max`; `jacobian_min` is unchanged and now documented as the corner Jacobian ratio it always was. The strict gate refuses any element with a scaled Jacobian at or below 0 (`check_shell_mesh(min_scaled_jacobian=0.0)`), and new `check_quadratic_shell_mesh` / `assert_quadratic_shell_mesh` / `quadratic_shell_mesh(strict=True)` check the curved mesh: linear gate, shared mid-side nodes, and no curved element folding inside while its corners look fine. The fuzzer runs the curved gate on every partition mesh it builds, `scripts/bench_shell_mesh.py` reports `scaled_jacobian_min` and `condition_max` for every mesher including Gmsh, and V3 documents the thresholds. Golden numbers unchanged (#177).
- **Fixed BG-070:** a blade with a per-web `shear_web_thickness` and a web outside its span window raised at that station (`web_thickness must be scalar or length 1`), from #173's BG-066 fix. Each live web now takes its own thickness, following the layout resolution's `web_indices`. Golden numbers unchanged (#185).
- Sections cut normal to a curved reference axis, opt in (plan C2, decision 0024, R8.28). New `BladeGeometry.section_normal_at(z)` (also `blade.section_normal_at(geo, z, axis=)`) cuts the loft in the plane through the axis point normal to its tangent: it re-slices each chordwise ruling of the outer mould line in that plane, turns the outline back into chord, twist, pitch axis and surfaces, and runs the same builder as `section_at` with the thicknesses, webs and caps of `z`. It returns a `NormalSectionCut` whose `cut` is an ordinary `SectionCut` in plane coordinates along the rotation-minimising basis, with the axis point, frame, arc length, slope, the `z` range the plane spans and `to_blade` for plane points. On a straight axis it equals `section_at` less the offset to 1e-12; on a prism leaning 8 degrees the outline is foreshortened by `cos(theta)` to 1e-12. It refuses a linear (kinked) axis, a plane that leaves the blade and a ruling it meets twice. `section_at` is unchanged (its builder is now `_build_cut`); golden numbers unchanged.
- **Changed (decision 0026):** `mesh.shell.frames.reference_frames` falls back to the twisted chord of the section at each point's $z$ (new `chord_directions`, $(\cos\tau, -\sin\tau, 0)$ with $\tau$ the placement twist) where the reference axis is normal to the surface, as $+z$ is on ribs and the tip closure. It was the untwisted $+x$. `fallback=` still overrides it, and with no geometry it is $+x$. Rib and tip-closure frames (and ply angles a consumer builds from them) turn by the local twist; skin, cap and web frames are unchanged.
- **Fixed (CF-005, decision 0025):** R1 left the handedness of B open ($M_X=\pm Y F_z$ in (R1.15)). B, S and S′ are now right-handed by definition, with the sign the code and tests already used, and R1 names the Cartesian order of cuts and meshes ($x$ towards the trailing edge, $y$ towards the suction side, $z$ towards the tip) as B in swapped order, a reflection: vectors swap their first two components, moments, rotations and twist rates also change sign (R1.27)–(R1.29). New `frames.transform_vectors_swapped_to_B` and `transform_vectors_B_to_swapped` (`pseudo=True` for pseudo-vectors) and `SWAPPED_TO_B_VECTOR`, `SWAPPED_TO_B_PSEUDO`, `SWAPPED_TO_B_WRENCH` for consumers that exchange vectors in B. No existing result changes; golden numbers unchanged.
- The blade reference axis as an object (plan C1, decision 0024). New `blade.reference_axis(geo)` returns a `ReferenceAxis`: points, first and second derivatives in z from the offset laws' own derivatives (PCHIP or linear; central differences only for an offset given as a callable), tangent, curvature, slope, arc length `s(z)` and its inverse `z_at(s)`, the `kinks()` of a linear offset law and `is_c1`, the rotation-minimising frame `rmf(z)` (double reflection from the root) and `frames(z)`, that frame turned by the placed twist with its Darboux vector in closed form (R8.26, R8.27). On a helix the frame turns against the Frenet frame at minus the torsion to 1e-8. `reference_axis_frames(..., frame="rmf")` returns it, and `AxisFrames` gains `s` and `kind`. Span tables built by `BladeGeometry` now keep their laws on the lookup (`span_laws`); evaluation is unchanged. **Deprecated:** `reference_axis_frames` without `frame` returns the projected frame with a `DeprecationWarning`; the default becomes `"rmf"` in 0.9.9 ([MIGRATING](docs/u/U5_stability/migrating.md)). On a bent axis the projected frame shortens the twist to `atan(cos(theta) tan(tau))` (0.008 degrees at most on IEA 15 MW, 0.11 on IEA 22 MW). Golden numbers unchanged.
- [Decision 0024](docs/decisions/0024-sections-normal-to-a-curved-axis.md) (maintainer, 3 Dec): an opt-in section cut normal to a curved reference axis beside the default constant-`z` cut, rotation-minimising frames plus the twist law, and SO(3) interpolation only for frame-valued inputs. Measured by `scripts/prototypes/curved_axis_cuts.py` on IEA 15 MW, IEA 22 MW and a swept variant (the `z` cut overstates thin-wall flap moment by up to 1.0 % and 3.2 % at 95 % span). No code in `src/` changed; plan rows C1 to C3. Golden numbers unchanged (#176).
- **Fixed BG-066** (#168, consumer gap G22): a web's span window on `geo.region_graph` (`WebMember(z0=, z1=)`) is now part of the section. `section_at(z)` leaves out a web whose window does not cover `z` (dropped with the reason `"outside_span_window"`; the other webs keep their indices and names), and a station where every web is absent builds no web and no spar cap instead of raising, so the partition mesher meshes a partial-span web over its window only. New `SectionGeometry(absent_webs=)` and `resolve_station_layout(absent_webs=)`. Setting `geo.region_graph` clears the cached sections. Golden numbers unchanged.
- **Changed:** the ruled-strip shell mesher, `mesh.gmsh.mesh_shell` and `write_shell_msh` now go in 0.9.9, not 0.9.8 (maintainer, 2026-12-03), so a blade with a partial-span web can move to the partition mesher first.
- **Changed (BG-069, plan G24, #175; maintainer decision 2026-12-03):** a defining station is no longer a mesh anchor unless something starts or stops there. Mesh stations are anchored on the root, the tip and the topology events (forced stations, ribs, region ends, web drops, key crossings), and the span sagitta check (R9.15) adds a station wherever the loft bows past the budget. Both meshers follow this; the section sample still keeps every defining station. A loft sampled at many stations now meshes like the same loft sampled at few: on the 3 m test taper at `h = 0.5`, 7 stations whether it is given by 2 or by 31 defining stations (was 7 and 31).
- **Fixed (BG-068, plan G24, #175):** the ruled-strip mesher took the sagitta edge of a skin region's sharpest point (the nose, or the mid ring's turn near the trailing edge) for the whole region, so its mesh hardly coarsened with `h`. Each skin region's count is now its graded edge measure and its nodes sit at equal steps of it, the rule the partition mesher uses, and both meshers now share the rule as `blade.topology.sizing.graded_edge`, `edge_measure` and `GRADING`. On the 6 m NACA 2418 example blade at `h = 0.5` the skin ring falls from 40 to 26 elements (partition mesher: 23) and the mesh from 718 to 450 elements. The partition mesher is unchanged.
- Docs: logged BG-066 (the partition mesher meshes a web over the whole span when `region_graph` gives it a span window, #168) and BG-067 (an element's stack and eccentricity come from different stations across a thickness step, #169), BG-066 open and BG-067 fixed by #174, and added them to the plan as consumer gaps G22 and G23 (#170).
- **Fixed (BG-067, plan G23, #169):** a partition-mesh element's `thickness` and `eccentricity` were the mean of the two stations of its bay while its `layers` and `layer_thicknesses` were the root station's, so across a thickness step the offset did not belong to the stack (a 30 mm cap layer got a 14 mm eccentricity). Every shell field of an element now comes from one station, the bay root for a skin or web quad and the station itself for a rib or tip triangle, and the new `ShellMesh.owner_z` records it (also in the element CSV and VTU as `owner_z`; carried by `mesh.gmsh.mesh_partitions`; `check_shell_mesh` and `strict=True` flag an owning station outside the element's bay). In a bay where the thickness changes, elements now carry the root station's thickness, not the mean; the per-node thickness field is unchanged. The ruled-strip mesher's tie rule now keeps a mid-bay quad on the root station as documented, instead of deciding by rounding; it does not record `owner_z` (it is removed in 0.9.9).
- Tolerance propagation for section properties (direction review idea 5). New `section.properties.tolerance`: `section_property_covariance(section_at, p, cov)` takes a vector of parameters that rebuild the section (thicknesses, web positions, the twist) and their covariance, and gives the first-order covariance of every wall and core label's area, centroid and `Ixx`, `Iyy`, `Ixy`, cross-label terms included, as `J cov J^T` with `J` from the section-property sensitivities (R7.22). The boundary is tagged once and shared by every parameter, so the cost is one section plus two per parameter. `SectionPropertyCovariance` gives `std`, `cov`, `correlation`, `band`, per-label `block` and `variance_shares` (which tolerance drives a quantity); `section_property_jacobian`, `propagate_covariance`, `parameter_covariance` (standard deviations and a correlation) and `tolerance_std` (a `±` band read as k sigma or uniform) are public too. Geometry only: consumers carry the covariance into stiffness. On the 2 m NACA 2418 2D-F section with five tolerances (skin, cap and web thickness ±10 %, both web positions ±5 mm, read as 3 sigma), 400 Monte Carlo sections of the green backend give standard deviations 0.95 to 1.07 times the first-order ones (the spread of 400 samples), and the total wall area's 2.40e-3 m² against 2.37e-3; on the same draws the first-order model takes the spread of every area and second moment to 0.5 % and of every centroid to 5.3 % (V2). Golden numbers unchanged (#178).
- Docs (plan W3): SCOPE.md and the README state the kernel's role in one line (the geometry and discretisation source of truth, from parameters to a verified shell mesh, with its errors and derivatives stated) and what it is not; SCOPE.md draws the dependencies as a hub (each consumer imports the kernel directly; the materials package does not) and adds three boundary rules (keys not stacks, derivatives as geometry, public names only). The README no longer says the kernel has no mesh, and its install lines pin v0.9.7.
- Fibre paths on the loft (plan W7, R8.24, R8.25). New `blade.geodesic_path(patch, t0, z0, angle_deg)` integrates the geodesic equation on a `PartitionPatch` with its Christoffel symbols from the fundamental forms, and `blade.fixed_angle_path` the curve that holds a ply angle to a reference axis projected onto the surface; both return a `FibrePath` with points, tangents, arc length, the angle to the axis and the geodesic curvature (the steering a tow needs; zero on a geodesic). On a cylinder both give the helix to 2e-5 m; on a tapered patch the fixed-angle path needs steering and the geodesic's angle drifts. Drape mechanics stay downstream; golden numbers unchanged.
- The public-API snapshot covers every public subpackage (`blade`, `catalogue`, `contract`, `extract`, `frames`, `integration`, `mesh`, `plotting`, `sdf`, `section`, `structure` and the root: 378 names, was 72), so a removed or changed signature anywhere in the public API fails `tests/test_snapshots.py`. Adding an optional parameter after the existing ones no longer counts as a change (`snapshots.signature_extends`), and a function default no longer prints its memory address into the snapshot (plan W2).
- Follows the shared development standard 0.2.1, which lives only in the development guidelines: the copy in `docs/conventions/standard/`, `.github/repo.yml` and `.github/labels.base.yml` are gone, and `pr-title`, `label-sync`, `codeql` and `release` call the shared workflows pinned to a commit. The docs link the standard instead (#172).
- Cosine sampling of aerofoil outlines, opt in (maintainer decision, 3 Dec). `Airfoil.contour_points`, `Airfoil.to_sdf`, `AirfoilSDF.from_airfoil` and the shape operators `with_thickness`, `with_te_thickness`, `blend`, `cylinder_to_airfoil` and `interpolate_by_thickness` take `spacing="uniform"` (today's points, evenly in x) or `spacing="cosine"` (clustered at the leading and trailing edges, as the loft already samples its stations) (R2.23); new `sdf.shapes.airfoil.chord_stations`. Uniform sampling leaves the leading edge under-resolved: on the 2 m NACA 2418 2D-F section at 161 points per side, cosine takes the hybrid backend's worst wall area error from 8.4e-4 to 1.0e-4 and its `Iyy` error from 2.9e-3 to 1.6e-4. **Deprecated:** leaving `spacing` out samples uniformly with a `DeprecationWarning`; the default becomes `"cosine"` in 0.9.9 ([MIGRATING](docs/u/U5_stability/migrating.md)). Tests, examples and docs pass `spacing="uniform"`, so golden numbers are unchanged (#167).
- The green backend's spline corner angle is now 75 degrees (was 45): a NACA section sampled uniformly in x turns by about 47 degrees at its leading edge at 81 points per side, which 45 took for a corner, so the spline overshot it. At 81 points the worst wall area error on the 2 m NACA 2418 2D-F section falls from 1.7e-2 to 1.1e-3 (hybrid 2.4e-3); at 161 points and above nothing changes. `green_section_properties`, `label_boundary_paths` and `section_property_sensitivity` keep `corner_deg=` to choose another. Golden numbers unchanged (#166).
- Section-property sensitivities through clipped labels (plan T4 follow-up). `section.properties.green.section_property_sensitivity(section_at, p)` gives each wall and core label's derivatives of area, centroid and `Ixx`, `Iyy`, `Ixy` with respect to any parameter that rebuilds the section (a thickness, the twist, a web position): Hadamard's formula on the green backend's tagged boundaries, with the normal velocity from a central difference of the label's own field, so nothing is clipped again or remeshed (R7.21). On the 2D-F section the thickness derivatives meet central differences of the green backend to 2e-4 of the largest derivative in area and second moments. Golden numbers unchanged (#165).
- Green's-theorem section properties (plan T3 follow-up, decision 0023). New backend `"green"` beside the quadtree (`SectionOptions(props_backend="green")`, or `SECTION_GEOMETRY_PROPS_BACKEND=green`, alias `boundary`): the walls and cores are emitted as for `"hybrid"`, but each edge of a label's ring that lies on the aerofoil polygon or on one of its inward offsets is integrated on the section-curve spline and its parallel curve at the offset's nominal depth, and only the cuts stay straight (R7.20); inserts stay on the quadtree. On the 2 m NACA 2418 2D-F section the worst area error over the walls falls from 8.3e-4 to 2.1e-4 at 161 points per side and from 9.7e-5 to 2.1e-5 at 641 (cores from 8.3e-4 to 2.3e-6), at about three times the hybrid's time. New `integration.offset_boundary` (`OffsetFamily`, `BoundaryTagger`, `BoundaryPath`, `polygon_path`), `section.properties.green` (`green_section_properties`, `label_boundary_paths`), `section.boundary.record_offsets`, and `emit_constructive_polygons(chord_frame=True)`. `"hybrid"` stays the default; golden numbers unchanged (#164).
- **Removed** (deprecated in 0.9.7 or earlier, see `docs/MIGRATING.md`): `BladeGeometry(pivot_fraction=)` and `apply_spar_cap_runout(pitch_fraction=)` (use `pitch_axis`); the fallback that tested a fixed band anchored on the pitch axis at 0.5c when `apply_spar_cap_runout` had no `pitch_axis` (now a `ValueError`, SG-041); the pre-0.9.2 `TransverseMember("tip_closure")` form (use `tip_closure=TipClosure(...)`); the 24 topology-helper and strip names that still imported from the package root with a warning (import them from `blade`).
- **Deprecated** (goes in 0.9.9, see `docs/MIGRATING.md`): every remaining old name for the pitch axis. `SectionSpec`, `SectionSpec.from_kwargs` and `SectionSample` take and expose `pitch_axis` (`pivot_fraction=` and `.pivot_fraction` warn), as does a `section(z)` mapping; the `frames` NACA/S/B transforms, `build_shell_midline_strips`, `build_solid_cap_strips` and `rotated_naca_grid_to_section_plot_axes` take `pitch_axis=` (`pivot_fraction=` warns, positions unchanged); `frames.PIVOT_FRACTION_DEFAULT` is now `PITCH_AXIS_DEFAULT`; `MultiCellSection(pitch_fraction_of_chord_from_le=)` is `pitch_axis=` in the same position. Golden numbers unchanged.
- **Changed:** `mesh.shell.fields.node_frame` defaults to `orient="mesh"` (the element sense), as announced in 0.9.7 (#156); pass `orient="patch"` for the old frames.

## [0.9.7] - 2026-12-03

- Named blade parameters (plan T4 follow-up). `BladeGeometry.inputs` gives the arguments a blade was built from and `with_inputs(**changes)` rebuilds it with some changed. New `blade.parameters`: `available_parameters(geo)`, `parameter_value(geo, name)`, `with_parameter(geo, name, value)` and `blade_family(geo, name)` for the constant thicknesses (`skin_thickness`, `spar_cap_thickness`, `shear_web_thickness`) and each station's `chord[i]`, `twist[i]`, `pitch_axis[i]`, `z[i]`, `offset_x[i]`, `offset_y[i]`; inputs with no single value (a span law, a per-web list, a station field overridden by a span table) are refused. `blade_family` plugs into `mesh.shell.node_jacobian`: skin nodes move by half a skin-thickness change, as the mid-surface sits t/2 inside the outer mould line (R9.19). Golden numbers unchanged (#157).
- **Deprecated:** calling `mesh.shell.fields.node_frame` without `orient` now gives a `DeprecationWarning`; it still returns the patch sense (`"patch"`), whose normals point against the mesh's element normals on every partition of the test blades. The default becomes `"mesh"` (the element sense) in 0.9.8; pass `orient` to keep either (plan T2 follow-up) (#156).
- Curvature metric sizing (plan T5). `mesh.shell.sizing.curvature_metric(tensors, eps=, h_max=)` turns surface tensors into the chordal-error metric $\lambda_i = \max(|k_i|/8\varepsilon, 1/h_\mathrm{max}^2)$ along the principal directions, with optional `h_min` and aspect bound; `metric_quality(mesh, geo, eps=, h_max=)` measures every skin, web and stringer element's edges in it (R9.20). On the benchmark blade at h = 0.1 and eps = 0.1 mm the partition mesh's metric aspect is 3.3 at most against Gmsh's 6.3, while its raw aspect is 8.1 against 3.4: its long leading-edge elements are long where the surface is straight. Golden numbers unchanged (#155).
- Shape sensitivities (plan T4). `sdf.sensitivity.shape_velocity(field_at, p, points)` gives the outward normal velocity of a moving implicit boundary from the field alone, `-(dphi/dp) / |grad phi|`; `integration.green.moment_sensitivity` applies Hadamard's formula to give the derivatives of area and first and second moments without remeshing, and `tensor_sensitivity` the derivatives of area, centroid and the second-moment tensor (R7.19): an ellipse meets its closed forms to 1e-7, a NACA 0018 SDF meets central differences in t/c to 1e-6. `mesh.shell.morph_mesh(mesh, geo, new_geo)` moves a partition mesh onto a changed blade of the same layout with the same node ids (each sheet node keeps its station and run fraction; rib and tip interior nodes follow by inverse-distance weights), and `node_jacobian(mesh, geo_at, p)` gives dX/dp of every node by central differences with the topology frozen (R9.19). Golden numbers unchanged (#153).
- Exact section tensors (plan T3). New `integration.green`: `ClosedSpline` (C2 cubic through a loop's points, built on the section-curve `sdf.SmoothCurve` and split at corners, so a sharp trailing edge stays sharp), `raw_moments` (area, first and second moments by Green's theorem, exact on cubic segments with six-point Gauss-Legendre), `exact_second_moments(loops, smooth=True)` (holes clockwise) and `SecondMomentTensor` (centroidal tensor with `principal`, `axes`, `angle`, `rotated`, and the kernel's `Ixx`, `Iyy`, `Ixy` names) (R7.15 to R7.17); `thin_wall_tensors(midline, thickness)` gives the wall's tensor with its own bending term, the enclosed area, the line integral of ds/t and the homogeneous Bredt constant (R7.18). On an ellipse the spline's second moment is 260 to 3,600 times closer to the closed form than the polygon's at 40 to 160 points (fourth order against second). `sdf.SmoothCurve.segments()` gives every cubic segment of a section curve. The section-property backends are unchanged: an `exact` backend needs each label's boundary to say which edges are true curves and which are cut lines, which the polygon clips do not record. Golden numbers unchanged (#152).
- Geometric frames (plan T2). New `mesh.shell.frames`: `element_normals(mesh)` (Newell); `reference_frames(mesh, geo, partition=..., axis=(0, 0, 1), at="nodes" | "centroids" | "gauss")` gives a rotation per point with `e3` the patch normal turned to the mesh's element sense, `e1` the reference axis projected onto the tangent plane (a fallback axis where it is nearly normal, flagged, as `+z` on ribs) and the angle from the partition's own t direction (R8.22); `nodal_directors` gives one director per node per partition, shared by every element there; `check_seams` reports the director jump along every skin partition boundary of the skeleton (0.36 degrees at the leading-edge seam of the benchmark blade at h = 0.05 m). `node_frame(..., orient="mesh")` turns the patch normal to the element sense (the patch normal points against the element normals on the skin and webs of the test blades); the default stays `"patch"`. New `blade.reference_axis_frames(geo, zs)` gives the frame of the pitch-axis line (prebend and sweep offsets, placed chord direction) and its Darboux vector, the initial curvature and twist rate of a geometrically exact beam (R8.23). Geometry only: no ply or fibre is named. Golden numbers unchanged (#151).
- Surface tensors on the loft (plan T1, decision 0017). `PartitionPatch.tensors(t, z)` returns `SurfaceTensors` at many points: the first and second fundamental forms, the shape operator, principal curvatures and directions (not rounded), mean and Gaussian curvature and the area element (R8.19), plus `normal_curvature(direction)`. `SurfaceTensors.offset(zeta)` gives the parallel surface `x + zeta n` through the shifter `1 - zeta S` (outer mould line, a cap stack's mid-plane) and `area_ratio(zeta) = 1 - 2 H zeta + K zeta^2` (R8.20); nodes never move. `PartitionPatch.area(z0, z1)` integrates the true area and `PartitionPatch.gauss_bonnet(z0, z1)` the Gauss-Bonnet residual, which checks that the patch's first and second derivatives agree (below 1e-12 rad on cylinder and twisted skin, cap and web patches) (R8.21). On a shell mesh, `mesh.shell.fields.surface_tensors(mesh, geo, partition=..., at="nodes" | "centroids" | "gauss")` samples them at nodes, element centroids or the Gauss points of each element (with the area each point stands for), and `area_report(mesh, geo)` compares each partition's mesh area with its patch area (flat 4-node facets fall 0.07 to 0.09 % short on a cylinder at h = 0.1 m). Golden numbers unchanged (#150).
- Faster partition patches (plan T0). `PartitionPatch` evaluates many points at once: new `derivatives_many(t, z)` and `surface_many(t, z)` (vectorised `derivatives` and `at`, each value an array over the points), with the not-a-knot spline across the partition applied as one precomputed operator and the PCHIP rows along the span evaluated together. `derivatives`, `at` and `points` now go through them and agree with the old path to about 1e-11. `SectionCut.shell_graph()` builds its graph once per cut and option and reuses it. `element_curvature`, `node_curvature` and `node_frame` evaluate each partition in one call. On the benchmark blade (`scripts/bench_shell_mesh.py`, h = 0.05 m) `element_curvature` falls from 95 s to 12 s, `node_curvature` plus `node_frame` on every skin and web partition from 217 s to 5 s, and one `at` call from 10 ms to 0.5 ms; 10,000 points through `surface_many` take 0.13 s. Golden numbers unchanged (#148).
- Smooth section curves from the signed-distance Hessian (plan L4b, decision 0017, R4.32–R4.34, R9.18). New `sdf.SmoothCurve`: a C2 cubic spline through a polyline's own vertices by chord length, ignoring points a cut inserted on a straight segment and split only at corners, with point, tangent, normal and curvature (arrays in, arrays out), Newton closest point, and the signed distance with its analytic gradient and Hessian (`distance`, `distances`); `sdf.distance_hessian` (the Hessian from the principal curvatures at the foot, for curves and surfaces), `sdf.line_field`, and `sdf.intersect_fields`, a Newton solve of two stacked distance fields with analytic gradients. `CurveSampling` is the leave-one-out check of a curve's knots, the section analogue of the span-law check. `PartitionPatch.distance` returns the patch's signed distance, gradient and Hessian. Opt in: `partition_mesh(..., section_curve="spline")` (and `shell_mesh`) puts station nodes on the smooth skin loop and member curves and moves each web foot to where the two curves meet, by Newton on their two distance fields; nodes, elements and skeleton keep their count and order and move by at most the polyline's sagitta (on a circle the radial node error falls from 2.4e-5 m to 2.4e-7 m), `check_junctions` measures against the same curves, a too-sparse loop raises `UnderSampledSection` (`section_sampling="flag"` warns), and `MeshRecipe.section_curve` and the provenance record the choice. The default `"polyline"` mesh and golden numbers are unchanged (#147).
- The private-name check in `tests/test_consumer_names.py` holds only SHA-256 hashes of the names it bans and hashes each word it reads, so the public test no longer spells out the names it guards.
- Deprecations now name the release that removes them: the root-imported topology helpers, `TransverseMember("tip_closure")` and `apply_spar_cap_runout` without `pitch_fraction` for a pitch-anchored band all go in 0.9.8, and all three are in the "Currently deprecated" table of [API stability](docs/u/U5_stability.md). New [naming conventions](docs/d/D2_contributing/naming.md) page (words, units, kinds of name, frame notation, one class per layer) and [decision 0022](docs/decisions/0022-frame-maps-of-vectors-are-geometry.md): frame maps of force and moment vectors stay in `frames.tensors` as geometry. Older changelog headings use the `## [X.Y.Z] - date` form.
- Internal tidy-up, no public name changed: 18 private functions with no caller removed (among them `_te_frac_drop`, which its docstring already called deprecated); private `_` names no longer listed in any `__all__` (53 names, mostly in `integration.quadtree`); the `__getattr__` shims in `mesh.shell`, `mesh.fill`, `mesh.quality` and `mesh.tables` that handed out private helpers are gone, and code and tests import each helper from the module that defines it. Tests import the topology helpers from `blade`, and pytest turns any `DeprecationWarning` into an error, so the kernel cannot quietly use its own deprecated paths.
- Deprecations that go in 0.9.8 ([MIGRATING](docs/u/U5_stability/migrating.md)): `BladeGeometry(pivot_fraction=)` and `apply_spar_cap_runout(pitch_fraction=)` warn, `pitch_axis` is the one name for the pitch axis (maintainer, 2026-12-03); the ruled-strip shell mesher warns on every call that ends in it, including `shell_mesh(geo)` with no size, so size meshes by `h`; `mesh.gmsh.mesh_shell` and `write_shell_msh` warn (use `mesh_partitions`); `LockedLoftPlan`, `StationNetwork`, `WallRegionGraph`, `loft_mapped_strips`, `resample_locked`, `shell_loft_zones` and `station_network` leave the root barrel (import them from `blade`). New: `mesh.assign_sub_partitions` and `mesh.SubPartitionAssignment` at the package level, and `libgeos_c` is found in an installed Shapely wheel when no other GEOS is (CI no longer sets `GEOS_LIBRARY_PATH`). Golden numbers unchanged.

## [0.9.6] - 2026-12-02

- **Breaking (removal after deprecation):** the flat mesh module paths
  `implicit_geometry_kernel.mesh.shell_mesh` (the module), `mesh.vtk`,
  `mesh.polygon`, `mesh.polygon_voronoi` and `mesh.delaunay`, deprecated with a
  warning in 0.9.5, are removed; importing one raises `ModuleNotFoundError`. Use
  `mesh.shell`, `mesh.export` and `mesh.fill`, or import from `mesh` itself.
  `mesh.shell_mesh` read from the package is still the shell mesh function
  (`docs/MIGRATING.md`) (#146).
- Decision 0020: shell mesh regions keep one naming scheme, the partition names; the kernel adds no ruled short names (`cap_su`, `web_0`, ...) and no map, and consumers move to the partition names (plan row G21 closed; shell-fem#33). V6 gives the `CONSUMER_REPOS` value that turns the `consumers` CI job on, with a dry run of each entry (#140).
- Curved second-order shell mesh (plan G20, decision 0021, new). `mesh.quadratic_shell_mesh(mesh, geo)` adds one shared mid-side node to every element edge of a shell mesh: skin and web quads become 8-node serendipity quads and rib and tip triangles 6-node triangles, in the S8R / Gmsh / VTK node order. Corners, node ids, element order, skeleton and per-element fields are the linear mesh's. A skin, web or stringer mid-side node lies on its partition's smooth `PartitionPatch` at the mean (t, z) of its corners, a junction edge's on the web's patch; where a corner is off its partition's mid-line (many nodes of the ruled mesh) the node goes on the cut's mid-line instead; rib and tip edges stay straight. `QuadraticShellMesh` records how each node was placed and how far it moved off the straight edge; `scaled_jacobians` gives each element's worst scaled Jacobian. `write_vtu` writes it with VTK quadratic cells (22, 23) and its provenance carries `order = 2` and both digests. New `PartitionPatch.points(ts, z)` evaluates many points at one span. On a prismatic NACA 0018 blade the skin area error falls from 6.9e-4 (4-node) to 6.6e-6 (8-node). The linear mesh and golden numbers are unchanged (#145).
- Gmsh benchmark on the partition mesher's own partitions (plan L9, decision 0019). `mesh.gmsh.mesh_partitions(geo, h=...)` takes the partition mesh's station rings and web rows, split at its skeleton lines (`mesh.gmsh.station_rows`), lofts each partition piece between two rib (or tip, or member end) stations through its station curves, adds the rib and tip faces, glues them with an OCC fragment and lets Gmsh mesh them at the same `h` (recombined quads on skin and webs, triangles on ribs and the tip). It returns a `ShellMesh` whose elements carry the nearest native element's partition, thickness and layers, so `mesh_check`, `check_shell_mesh` and the writers run on it; `constructor` is the new `gmsh` (appended to `CONSTRUCTORS`) and `provenance()` reports `mesher="gmsh"`. `scripts/bench_shell_mesh.py` adds a `gmsh` row when Gmsh is installed, and every row now gives quad and triangle counts, worst and median aspect, worst skew and the minimum scaled Jacobian. The Gmsh calls restore Gmsh's default options before and after, since they outlive `gmsh.finalize()` (#141).
- Fixes from the V manual (BG-063 to BG-065). **BG-065**: the ruled-strip mesher (the default for `shell_mesh(geo)` and any mesh sized by `n_span`, `h_over_c`, `region_h` or `refine`) put station nodes on chords of a nine-node sample of each skin region, up to 1.74 mm (0.12 % of chord) inside the skin mid ring at the nose, at every size; it now sizes each region from the mid ring itself and moves interior station nodes onto it, so they lie on the ring to round-off and the chord-to-arc height is within $\varepsilon$ (0.84$\varepsilon$ on the V3 blade, was 1.31$\varepsilon$). The sagitta edge of `region_counts` measures curvature as the tangent turn over 0.02 c of arc (`blade.topology.sizing.window_kappa`, the partition mesher's rule, moved there). **BG-063**: `detect_sheet_intersection` tests crossings exactly (an edge of one triangle through the interior of the other; touches at shared nodes are not crossings) and, with no `region_pairs` (now `None` by default), pairs the suction and pressure trailing-edge sheets by partition or region name, so it runs on partition meshes too. **BG-064**: `detect_mid_surface_fold` skips the trailing-edge ridge, a corner of the geometry. Example `blade/21_mesh_refinement` now asserts both meshers' fidelity and no health hit on either; regression tests in `tests/test_mesh_fidelity_bg063_065.py`.
- Smooth aerofoil along the span (decision 0014, closes #95). `BladeGeometry(airfoil_morph="pchip")` interpolates the aerofoil surfaces through all stations at once with a shape-preserving cubic (PCHIP) at each chord sample, so the blade surface is C1 in `z` across stations where the bay rules (`auto`, `linear`, `thickness`, `smoothstep`) are only C0; each station aerofoil is reproduced exactly and no surface value passes its neighbouring stations' (R3.20). The station `t/c` peaks and TE gaps must pass the leave-one-out check under the blade's `span_rtol`: sparse stations raise `UnderSampledSpanLaw`, or with `span_sampling="flag"` show in `validate()`. Two stations give the linear blend. `span_law_interp["airfoil"]` records it. Opt-in, so golden numbers do not move. The partition mesher now applies the span sagitta check (R9.15) when it chooses its own stations, as the ruled mesher does: a bay whose leading or trailing edge bows past the chord-height budget is split, so a smooth planform or aerofoil is sampled finely enough along the span (R9 Limit 2; meshes of the test blades are unchanged, as their `h`-sized bays already hold the budget) (#144).
- Stepped sub-partitions on the partition mesh (decision 0016, closes #97). A `SubPartition`'s `t_range` ends may now be span laws of `z` (`SubPartition.t_window(z)`, `varies_in_t`), so a band can keep a width in metres as its host's length changes; `check_sub_partitions` tests moving windows over their shared span. The partition mesher makes every end of a band's span window inside the blade a mesh station and holds the band's lines outside the window (decision 0018), so a band's thickness and eccentricity step only on element edges: `assign_sub_partitions` reports no straddles. New `blade.foot_sub_partitions(geo, kind, width, thickness, ...)` builds bands at every web or stringer foot: `"bond_flange"` on the skin either side (or one side), `"wedge"` on the acute side of a leaning web, `"web_foot"` on the web from each foot, sized in metres along the host mid-line, split per host where the foot's partition changes along the span, with a vector eccentricity carried as data (R9.17). Meshes without sub-partitions and golden numbers are unchanged (#143).
- Junction refinement on the partition mesher. `shell_mesh(geo, h=..., junction_refine=r)` (and `partition_mesh`) caps the chordwise edge at every web and stringer foot at `r h max(|sin phi|, 0.25)`, where `phi` is the foot's in-plane joint angle at that station (`mesh.shell.partition_mesh.junction_edge`), and grades it back to `h` at 0.25 per metre of arc, on the skin either side of the foot and on the web from its foot (R9.16). A web leaning onto the skin gets a finer junction than a square one; `phi` and `180 - phi` give the same edge. Span bays are unchanged, so junction quads are longer in span than across. Off by default (`None`), so meshes and golden numbers do not move; the ratio is recorded in `MeshRecipe.junction_refine` and `provenance()`. Like `sub_partitions`, it needs the partition mesher: `method="ruled"` or a size only the ruled mesher takes raises, and `"auto"` raises instead of falling back (#139).
- Geometry digest and provenance in every export. `blade.geometry_digest(geo, zs)` is a SHA-256 of what a mesher reads from the blade at its stations (every skin, web and stringer run with its mid-line points, thickness, eccentricity and layers, plus the transverse members and tip closure; values rounded to 12 decimals). Both meshers store it as `ShellMesh.geometry_digest`, and `provenance()` now carries it beside the mesh `digest`, so a result traces to its blade input as well as its mesh. `write_vtk` writes `<stem>.provenance.json` and `write_mesh_tables` writes `provenance.json`; the VTU already carried it (#135).
- Docs: the D manual. D1 (a traced call from `Station` to the shell mesh: the functions each step reaches, in order, and the R result behind each), D3 (testing: the layers of checking, every CI workflow and which checks are required, running the checks locally, scripts, writing a test), D7 (one index of the five bug logs, the open defects, how to log a defect), D9 (feature development log, FD-001 to FD-008) and D10 (the tracker, written from GitHub Issues by the new `scripts/tracker.py` before each docs build; the committed page is kept when GitHub cannot be reached). Completes the U, R, V, D manual (#90) (#136).
- Docs: the U manual. U0 (introduction: what the kernel makes and does not, the packages built on it, how to cite), U1 (installation: requirements, release pins, extras, GEOS on each platform, published blades), U4 numerical defaults and errors (every default with where to change it and the R result behind it; every exception, when it is raised and what to do), U6 (the limitations a caller meets, open defects with workarounds, times from the V studies) and a how-to guide, choose a shell mesher (which `shell_mesh` call gets which mesher, how they differ, region names) (#134).
- Per-node surface frame (decision 0017). `mesh.shell.fields.node_frame(mesh, geo, partition=...)` gives each node of a partition an orthonormal right-handed frame (`e1` across the partition, `normal` from x_t x x_z, `e2 = normal x e1`) from the analytic `PartitionPatch` at the node's own (t, z), so a boundary node takes its own side's frame; rib and tip-closure nodes get the exact `+x`, `+y`, `+z` frame (#133).
- Docs: the V manual. V1 (analytic checks) is the register of every check of R1 to R10: the closed form or independent computation, the largest error measured, the bound CI asserts, and the example check or test; the R documents' verification tables moved there. V2 (integration convergence): quadtree against shoelace on the nine walls of a 2D-F section, second order from a 4 mm leaf down, $2\times10^{-3}$ at the default leaf, and R7 Limit 3 measured. V3 (mesh convergence and element quality): both shell meshers at four sizes. V4 (golden numbers), V5 (five windIO published blades against their files) and V6 (consumer compatibility: the sibling packages' tests against `main`; one shell-fem test fails because `shell_mesh(geo, h=...)` returns the partition mesher's region names since #113, plan row G21). New examples `integration/03_section_convergence`, `blade/21_mesh_refinement` and `blade/22_published_planforms` (Figures V2.1, V3.1, V5.1). Logged while validating, for a separate fix: BG-063 (`sheet_intersection` false positives; never runs on partition meshes), BG-064 (`mid_surface_fold` flags the trailing-edge ridge), BG-065 (ruled-strip mesh nodes off the skin mid ring at the nose; its error does not fall with $h$) (#131).
- Joint angles along each web-to-skin junction (decision 0017). `blade.joint_angles(geo, zs)` gives, at each station and for every web or stringer foot on the skin, the in-plane web-to-skin angle `phi_deg` (as on the skeleton), the 3D `dihedral_deg` between the two surfaces in the plane normal to the junction line, from the analytic `PartitionPatch` tangents, and the web's `roll_deg` about the span axis from the chord normal. On a prismatic blade the dihedral equals `phi_deg`; taper, twist and sweep make the junction oblique and the two differ. Keys match the mesh skeleton (`("junction", member, end)`), so passing `mesh.stations` lines the values up with `ShellMesh.skeleton`. `joint_issues` flags dihedrals outside 30 to 150 degrees. Finding: an untilted web stays square to the blade frame, not to the chord, so against the chord it rolls by the local twist (#132).
- Tagged skeleton on the shell mesh (decision 0015). A partition mesh now carries `ShellMesh.skeleton`: one `SkeletonLine` per web foot (`junction`), partition boundary, sub-partition band edge, free member edge (a stringer's or a web's end off the skin), the loop seam (`ring_start`) and each line across a web (`web_line`), with its stable key, the member it belongs to, its node id at every mesh station (`-1` where its member is absent) and whether it is held there (decision 0018); `terminates` says whether the feature starts or stops inside the span. Consumers find junctions and boundaries by node id instead of matching coordinates. `mesh.shell.check_skeleton` checks that each line is a mesh line (nodes at their stations, joined by element edges, on the skin, on their member) and runs inside `check_shell_mesh`, so `shell_mesh(strict=True)` and the property fuzzer cover it. The mesh tables gain `skeleton.csv`. The ruled-strip mesher leaves `skeleton` empty. Nodes, elements and golden numbers are unchanged (#130).
- Gmsh benchmark wrapper (decision 0019, new). `mesh.gmsh` is a supported optional wrapper (extra `[mesh]`) for benchmarking the native shell mesher against Gmsh, no longer deprecated: its functions stop raising `DeprecationWarning`. It is never the production mesh; decision 0005 stands for consumers. `SCOPE.md`, `AGENTS.md` rule 13 and the plan doc (new row L9: mesh the partition mesher's own partitions with Gmsh for a like-for-like benchmark) say so. New consumer gap G20: an optional higher-order (curved) shell mesh, which a consumer still needs its own blade mesher for.
- Junction invariant (decision 0017). `mesh.shell.check_junctions(mesh, geo)` reports station nodes shared by the skin and a web or stringer that are off either mid-line of the section at their span; `junction_offsets` gives each distance. `assert_shell_mesh(..., geo=...)` includes it, `shell_mesh(strict=True)` runs it on partition meshes, and the property fuzzer checks it. Partition-mesh feet lie on both mid-lines to about 1e-15 m, because every node row is a station cut, so no Newton solve is needed until nodes move onto smooth section curves (now plan row L4b). Ruled-strip feet sit micrometres off the cut and are not checked (#127).
- Partition mesher: stringers, the last fallback layouts, and BG-062. Stringers (`SpanwiseScheme` branches) are now meshed as quad strips from their foot on the skin to a free edge, with the new surface kind `stringer` (appended to `SURFACES`, so VTK surface codes 0 to 3 are unchanged; `check_shell_mesh` allows free edges on stringers as on webs); the ruled mesher never meshed them, so a blade with stringers gains elements under `method="auto"`. Held mesh lines are carried one station at a time from their neighbours, so a held line keeps its place among lines born after its feature ends, and a held line near the ring end no longer snaps onto the ring start; where lines meet is decided at stations where both are real. All 234 feasible catalogue layouts on the two test blades now mesh with the partition mesher and pass `check_shell_mesh`. Rib and tip slivers are dropped by a test relative to the triangle size. Fix BG-062: `shell_graph()` no longer fails just before a web leaves the section, as a spar cap whose window has closed is not a wall (#126).
- Fix IN-001: quadtree interior leaves now carry the exact product moment, $A(x_0+x_1)(y_0+y_1)/4$; `Ixy` from the quadtree backend and from inserts was wrong for any section off the axes. Fix BG-058: a thin-walled loft cut built at scale k now scales the layout's metre fields (`web_stations_m`, `web_axes_m`, a fixed cap half-width) too. Fix BG-059: cap edges given on the outer surface move along the inward normal on both sides, including a pressure surface above the chord line. Fix BG-060: `offset_rings` orients each ring by its signed area, so no vertex moves outward on thin cambered sections. BG-061: the `_tilted_feet` comment and the `web_tilt_deg` docstring state the tilt sense the code implements. Fix SG-038: `resolve_web_anchors` pads its probe window by the thickness, not the chord, so shallow cavities that exist are kept. Fix SG-039: `max_spar_from_cavity` documents `h_local` as the mid-surface depth and keeps the cap clamp's void, max(gap_min, 0.15 d); the default `gap_min` is now 1 mm, and callers passing 2 mm get a stricter gate in deep cavities. Fix SG-040: `resolve_station_layout` floors the skin before probing, so a skin under 1.25 mm no longer raises. Fix SG-041: the run-out gate tests the band the build clamps; `apply_spar_cap_runout` gains `pitch_fraction` and `pad_half_width`, and without `pitch_fraction` a pitch-anchored band is tested at 0.5c as before with a `DeprecationWarning` (#124).
- Docs: R7 (section properties: the shoelace moments of a polygon with holes and parts, the reduction to the centroid, the polygon error for a curved boundary, the quadtree leaves, their refinement and convergence, and the hybrid backend), R8 (the loft and spanwise members: placement, similarity scaling of thin walls, tilted webs, metre anchors, cap edges on the outer surface, forced stations, loft zones and resampling, the not-a-knot spline and partition patches, vertex-normal offsets), R9 (the shell mesh: span stations, sagitta edge and grading, the edge measure and node counts, held lines, span grading, quad data, the rib fill, orientation and the hard invariants) and R10 (feasibility: thickness floors, the intercept probe and the cavities it can miss, drop reasons and step-down, the cap allowance, pad extent, height scalings and run-out, family D, the run-out gate and the failure modes that raise), derived equation by equation, with Figures R7.1 to R10.1 from the new examples `integration/02_property_quadrature`, `blade/19_loft_checks`, `blade/20_shell_mesh_checks` and `section/06_feasibility_checks`. New integration bug log. Logged while deriving and fixed in the following entry: IN-001 (`_rectangle_moments` cross term), BG-058 to BG-061 (loft scale-up leaves metre anchors and cap half-widths unscaled, outer-fraction normal oriented toward the chord midpoint, `offset_rings` orientation, `_tilted_feet` comment), SG-038 (probe window padded by the chord), SG-039 (run-out gate void rule), SG-040 (anchors resolved at the unfloored skin; a skin under 1.25 mm raises) and SG-041 (run-out gate tests the wrong band) (#123).
- Partition mesher on blades whose skin partitions change along the span (decision 0018, new): every partition boundary and band edge, like every web foot, is a mesh line at every station, held between its neighbours where its feature is absent, so caps and skin bays that appear, vanish or renumber need no transition elements. Boundaries are followed by partition kind and by the web-foot line they follow, so a cap edge that crosses a web foot starts a new line instead of crossing one. Of the 234 feasible catalogue layouts on two test blades (taper 0.7 and 0.35), 230 now mesh with the partition mesher and pass `check_shell_mesh`, up from 150; the other 4 still fall back to the ruled mesh under `method="auto"`. Logged BG-062 (`shell_graph()` fails just before a web leaves the section on `3C-F-LE`), which the mesher steps around (#125).
- Fix SD-001: `sdf_ellipse` is now the exact signed distance (root of (R4.10) by bisection, axis cases closed-form); it was wrong by up to the semi-major axis. Fix SD-002: the box of an empty intersection keeps the gap between the two boxes, so an `Offset` or `Shell` of two close disjoint shapes is no longer culled. Fix SD-003: `extract_zero_loops` emits both segments of a four-crossing cell, paired by the asymptotic decider, so close boundaries no longer break into fragments. Fix SD-004: `LoftedPolygonSDF(accelerate=True)` no longer builds an edge grid it never read; the accel dict holds the edge arrays and box only (`nx`, `ny`, `offsets`, `flat` removed), and the flag is documented as caching them. No kernel geometry path called `sdf_ellipse`; golden numbers unchanged (#122).
- Docs: R4 (signed distance fields and CSG: exact fields of the primitives, offsets and slabs, union, intersection and difference as exact on one side and bounds on the other, the smooth minimum, rigid motions and scaling, Newton projection, zero-level extraction), R5 (section layout: the WX-Y-Z-NR catalogue and its counts, step-down, the skin, cap and web fields, web axes and feet, cap bands of families B, C and D, LC, LE and PA anchoring along the span) and R6 (mid-surfaces and cells: the skin mid ring as an exact offset locus, its length and area laws and the band identity A = t L_m, the trailing-edge retreat, the thin-wall second moment and its O(t^2) error, the cap eccentricity h/2, web feet and their reach past the inner skin, n + 1 cells by Euler's formula and the area identity), derived equation by equation, with Figures R4.1, R5.1 and R6.1 from the new examples `sdf/03_distance_and_csg`, `section/04_layout_construction` and `section/05_midsurfaces_cells`. New sdf bug log in the D manual; logged while deriving: SD-001 (`sdf_ellipse` is not the distance), SD-002 (`expr_bbox` collapses a disjoint intersection), SD-003 (`extract_zero_loops` drops segments in saddle cells) and SD-004 (`LoftedPolygonSDF(accelerate=True)` builds buckets it never reads), all open.
- Partition mesher on blades whose webs end inside the span. The skin loop is meshed as one ring from the trailing edge, and every web foot is a mesh line at every station (held between its neighbouring lines where the web is absent), so a web that starts or stops is an all-quad strip on its end station with no count transitions on the skin; a cap edge that moves to the next web where a web ends moves between two existing lines, and each skin quad takes its partition from the lower station of its bay. The leading-edge layouts (`5D-F-LE-0R`, `3D-F-LE-10R`) now mesh with the partition mesher and pass `check_shell_mesh`, so `method="auto"` no longer falls back to the ruled mesh on them (#120).
- Partition mesher on three-web and pitch-axis layouts. A skin partition stored against the loop direction (as on the 3D/4D/5D layouts) is walked reversed, with its skeleton and band `t` mirrored, instead of the blade being refused; `shell_mesh(method="auto")` now uses the partition mesher on those blades. Web normals take the trailing edge from the loft, as the ruled mesher does: the old guess (the loop point farthest from the loop's mean) picked the leading edge on thick sections dense near the nose and flipped some web elements, which `check_shell_mesh` caught on `2D-F-PA-10R` (#117).
- Follow the shared development standard 0.1.1: the bug form asks for the system libraries the package loads (GEOS) and where they came from; synced file headers name 0.1.1 (#116).
- Fix BG-055: NACA 5-digit mean lines now follow Abbott and von Doenhoff (position of maximum camber from the second digit, published `r` and `k1`, `Q = 1` selects the reflexed line); `Airfoil.naca5("23012")` peaks at 0.0184 instead of 0.0017, so any section built from a 5-digit code changes. Fix BG-056: `Airfoil.naca6` keeps the reference section's camber and scales only its thickness, and is named after it (`naca6(64, 18)` is `NACA 64-218`). Fix BG-057: the smoothstep airfoil morph moves the trailing-edge gap with its own weight. R2 and R3 updated; golden numbers unchanged (#118).
- Docs: R2 (aerofoil parametrisation and families: surface storage, NACA 4-digit, 5-digit and 6-series, CST, the ellipse and the shape operators) and R3 (planform and span laws: linear tables, PCHIP with its slopes, monotonicity and leave-one-out check, the airfoil morph, ply-drop ramps), derived equation by equation, with Figures R2.1 and R3.1 from the new examples `blade/17_aerofoil_construction` and `blade/18_pchip_span_laws`. Logged while deriving: BG-055 (NACA 5-digit mean line about ten times too flat), BG-056 (`naca6` scales the camber with the thickness) and BG-057 (smoothstep morph moves the trailing-edge point with the wrong weight), all open. R3 shows that the leave-one-out error at a smooth maximum is half the curvature times the spacing squared, so chord laws need stations much closer near their maximum to pass (#115).
- Partition mesher: skin node spacing follows curvature. Along each skin run the local edge is the shorter of `h` and the sagitta edge `sqrt(8 EPS_OVER_C c / kappa)` (the ruled mesher's region rule), graded to grow at most 0.25 per metre of arc, and nodes sit at equal steps of the resulting edge measure; curvature is the tangent turn over 2 % of chord, so a kinked midline vertex does not shrink the mesh. Span stations are split so a bay is at most 1.25 times the station's mean skin edge but never under h / 2, as the ruled mesher does. On a tapered NACA 0018 blade at h = 0.08 m the nose curvature check (node mean against element centroid) goes from 22 % to 11 % median error, quad skew stays under 0.09 and nose aspect is at most about 5. Webs stay uniform at `h`; explicit `zs` are kept as given (#114).
- **Default switch (decisions 0014, 0015; behaviour change).** `BladeGeometry(span_interp=...)` now defaults to `"auto"`: each station scalar and span table (chord, twist, offset, pivot fraction) uses PCHIP where its knots pass the leave-one-out sampling check and stays linear where they do not, so sparse stations never invent curvature; `span_law_interp` records the choice per law, and a linear fallback is not a `validate()` issue. Pass `span_interp="linear"` for the loft before 0.9.6 and for tabulated inputs (windIO, CSV, stations read from a file); `from_section` defaults to it. `shell_mesh(method=...)` now defaults to `"auto"`: the partition mesher when the mesh is sized by `h` alone and the blade suits it, the ruled-strip mesher otherwise (`n_span`, `h_over_c`, `region_h` or `refine`, or a blade the partition mesher refuses); pass `method="ruled"` for the old mesh, which is kept for one more release. `method="partition"` now honours `polygon_size`, and partition meshes carry the same `recipe`, `element_quality`, per-partition `quality` and assembled edge and corner tables as ruled ones, so `mesh_check` and the mesh tables work on the default mesh. At a coarse `h` the partition mesher keeps at least 8 edges round the skin loop, so the tip closure and ribs always have a ring to fill. The partition mesher spaces `t` evenly where the ruled mesher's leading-edge counts follow curvature, so at the same `h` it resolves a tight nose less finely. The golden numbers did not move: the golden blade's chord is too sparse for PCHIP and its twist is linear, and the golden files hold no shell mesh (#113).
- Follow the shared development standard 0.1.0. Synced: the standard in `docs/conventions/standard/`, `release.yml` (now reading `.github/repo.yml`, with build provenance), `pr-title.yml` (scopes from `.github/repo.yml`), `label-sync.yml` (shared `labels.base.yml` plus local area labels; adds `breaking`), `codeql.yml`, Dependabot, issue forms (new: decision request, gap in a lower package, release plan; blank issues off), the shared blocks of `AGENTS.md`, `SECURITY.md` and the PR template, and `CODE_OF_CONDUCT.md`. The kernel's `COMMITS.md`, `WORKFLOW.md` and `LABELS.md` are replaced by the standard's pages; `RELEASING.md` keeps only kernel specifics. Changelog headings from 0.9.6 are `## [Unreleased]` and `## [0.9.N] - YYYY-MM-DD` (#108).
- Strict invariant gate and property fuzzer. `mesh.shell.check_shell_mesh` lists every broken hard invariant of a shell mesh (field lengths, index range, finite values, positive thickness, known surfaces, unused or coincident nodes, duplicate or zero-area elements, inconsistent normals, free edges away from the root other than web ends); `assert_shell_mesh` and `shell_mesh(..., strict=True)` raise `ShellMeshInvariantError`. A Hypothesis fuzzer over generic NACA blades runs both meshers through the gate (`IGK_FUZZ=1` for the long run). It found two bugs, fixed here: rib and tip fill nodes were welded by rounding, so a fill node could sit unshared on a skin or web node (now welded by distance), and `section_at` rounded a z on the tip just past the blade and raised (now clamped to the stations). Golden numbers unchanged. `hypothesis` joins the `dev` extra (#111).
- Junction mode B: `BladeGeometry(web_tilt_anchor=...)`. With `"suction"` or `"pressure"` a tilted web keeps that foot at its chord fraction on that surface and finds the other foot along the tilted line, so a web is given by one foot and an angle. The default `"chord"` keeps today's pivot on the chord line (#110).
- Binary VTU export and a mesher benchmark. `mesh.write_vtu` writes the shell mesh as a binary XML VTK `UnstructuredGrid` (base64, UInt64 headers) with thickness, eccentricity and surface, partition and constructor codes, plus the legends and `ShellMesh.provenance()` as JSON in a leading comment; `mesh.export.read_vtu_arrays` reads it back. `scripts/bench_shell_mesh.py` times both meshers and both writers on a public NACA blade and prints JSON. `CONSTRUCTORS` gains `partition` (appended, existing codes unchanged) (#109).
- Mesh provenance. `ShellMesh.digest()` is a SHA-256 of the mesh content (nodes, connectivity, surfaces, partitions, thickness, eccentricity; values rounded to 12 decimals), and `ShellMesh.provenance()` a JSON-ready record of the kernel version, mesher (`ruled` or `partition`), size controls, stations, counts and digest, so a consumer can tell which mesh a result came from (#107).
- `shell_mesh(method="auto", h=...)` uses the partition mesher where it applies (constant shell topology, closed loop, no branches) and the ruled-strip mesher otherwise; skin and web `constructor` is `"partition"` when the partition mesher built the mesh. The default stays `"ruled"` (#106).
- Partition mesher ribs and tip closure, nodal curvature (decisions 0015, 0017). `partition_mesh` adds the rib stations to its stations and closes each rib face and the tip closure with triangle cells cut by the webs, whose boundary nodes are that station's skin and web nodes. `mesh.shell.fields.node_curvature(mesh, geo, partition=...)` gives k1, k2, theta and kind at each node of one partition from its own (t, z) on the patch, so a boundary node is not averaged across partitions; rib and tip nodes are `FLAT` with exact zeros (#105).
- Partition mesher, first step (decision 0015). `mesh.shell.partition_mesh` (also `shell_mesh(method="partition", h=...)`) meshes each skin and web partition as a structured (t, z) quad grid at the mesh stations. Nodes are shared by skeleton identity (partition boundaries, web feet), not welded by coordinate; mesh lines pass through every web foot and every sub-partition band edge (`sub_partitions=`), so property steps lie on element edges. It handles blades with the same shell topology at every station, a closed loop and no branches (otherwise `PartitionMeshError`), and builds skin and webs only. The ruled-strip mesher stays the default. `assign_sub_partitions` now flags only elements with nodes strictly on both sides of a band (#104).
- Sub-partitions (decision 0016). `structure.SubPartition` is a band of one shell-graph partition, given as a window in the partition's `t` and optionally in `z`, with its own thickness (number, span law or (t, z) field), eccentricity `(normal, tangential)` and layers; `check_sub_partitions` reports duplicate names and overlaps. `ShellGraph.cap_sub_partitions()` gives the stacked caps as whole-run bands. `mesh.shell.fields.assign_sub_partitions` applies bands to a shell mesh by element centroid and flags elements whose nodes straddle a band edge. Properties only: node positions and golden numbers are unchanged (#103).
- Smooth partition patches (decision 0017). `blade.PartitionPatch(geo, partition, zs)` gives each skin or web partition a surface x(t, z): a not-a-knot cubic spline in t through the run's own vertices, PCHIP (with the station-density check) or linear along the span, matching the blade's `span_interp`. `derivatives`, `at` and `closest` return analytic x_t, x_z, second derivatives, the unit normal, principal curvatures k1 <= k2, the angle from t to the first principal direction, a kind tag (`FLAT`, `SINGLY`, `DOUBLY`, `UMBILIC`, with exact zeros below `curvature_tol`) and a Newton closest-point projection with signed distance. `mesh.shell.fields.element_curvature` evaluates these at every element centroid; ribs and the tip closure are `FLAT` with exactly zero curvature. Geometry and golden numbers are unchanged (#102).
- Shell skeleton and partition fields (decisions 0014, 0015). `blade.section_skeleton` / `ShellGraph.skeleton()` tag every point where runs meet as `junction`, `partition_boundary` or `free_edge`, with each run's normalised arc length `t` in [0, 1] (`run_t`) and the in-plane web-to-skin angle `phi_deg` at each web foot; `blade_skeleton` follows the nodes along the span and marks curves that start or stop inside it as `termination`. `validate()` flags web-to-skin angles outside 30 to 150 degrees. `structure.ThicknessField` and `GridThickness` (linear across, linear or sampling-checked PCHIP along the span) describe thickness over a partition's (t, z) patch; `mesh.shell.fields` places elements on their patch (`element_tz`), applies fields (`sample_thickness`) and gives each node a thickness (`node_thickness`, per partition so a step is not averaged). Properties only: node positions and golden numbers are unchanged (#101).
- PCHIP span laws, opt-in (decision 0014). `structure.PchipLaw` is a shape-preserving C1 cubic with analytic first and second derivatives. `BladeGeometry(span_interp="pchip")` uses it for station chord, twist, offset and `(z, values)` span tables; linear stays the default and golden numbers are unchanged. PCHIP needs denser stations, so every PCHIP law is checked by a leave-one-out test (`check_pchip_sampling`, default tolerance 0.5 % of the quantity's range): too-sparse knots raise `UnderSampledSpanLaw` naming the quantity and station, or with `span_sampling="flag"` are listed by `validate()` (#100).
- Decisions: 0014 smooth authored span laws (PCHIP, with a station-density check; tables stay linear; thickness as t = f(s, z)), 0015 the shell mesh built per partition on a (t, z) patch from a shared skeleton, 0016 sub-partitions step properties, never geometry, and 0017 analytic surface derivatives and curvature. The plan doc gains rows L1 to L7 (#99).
- **Breaking fix (CF-004):** ``transform_moments_S_to_B`` and
  ``transform_moments_B_to_S`` rotated bending moments by the opposite twist to
  points, forces and second moments. They now rotate moments exactly like
  ``rotate_S_to_B`` rotates points (R1, (R1.16)). Signatures and the ``(M_Y, M_X)``
  argument order are unchanged; results change for any non-zero twist. Callers
  that negated the twist to compensate must stop. ``transform_forces_*`` results
  are unchanged (#93).
- Docs: the site is now four manuals, U (use), R (reference theory), V
  (validation) and D (development), with an index page each. New R0 (notation
  and bibliography, ``sphinxcontrib-bibtex``) and R1 (coordinate frames and
  twist, derived equation by equation, with Figure R1.1 from the new example
  ``examples/frames/02_frame_triad``). Inline ``\(…\)`` maths, which reached the
  site as plain text, now renders (``docs/_ext/inline_math.py``). The frames
  page is a short signpost to R1 and its stale quick start is gone. Logged
  CF-004: the moment transforms rotate by the opposite twist to points and
  forces, fixed in #93 (#91).
- Docs: two docstrings, one test note and the bug log no longer describe the
  size or kind of a private blade.
- Releases: merging a release PR (``chore(release): prepare 0.9.N``) now makes
  the release. ``release.yml`` runs on pushes to ``main``, checks the version,
  dated changelog heading and that the tag is new, then creates the annotated
  ``v0.9.N`` tag and the GitHub release with ``GITHUB_TOKEN``. It refuses any
  version outside ``0.9.x`` (no ``v1.0.0``), does nothing if the tag exists, and
  can be run by hand on an untagged release-PR merge. Tags are no longer
  maintainer-only (decision 0013); ``RELEASING.md``, ``AGENTS.md`` and
  ``CONTRIBUTING.md`` describe the new flow (#87, #88).
- Release workflow fixes (#89): a later push to ``main`` can no longer cancel
  a release run that is waiting (concurrency is per tag and job, not
  workflow-wide); every commit in a push is checked for a release PR, not only
  the head, and a ``Merge pull request`` commit is read by its PR title; a hand
  run on a commit whose tag already exists finishes its GitHub release and PyPI
  upload instead of stopping. ``RELEASING.md`` documents both recovery paths.
- A flapwise web within 1 degree of the chord (a section twisted 90 degrees)
  raises ``InfeasibleSectionGeometry`` naming the web and pointing to a
  chord-normal layout, instead of a web-foot or open-ring error deep in the
  build (SG-033).
- ``key_points()`` takes LE and TE by chord fraction in the section frame; under
  twist they were the smallest and largest blade-frame x, 1.7 % of chord off at
  30 degrees (SG-034).
- Bug log: SG-018 now classifies all 51 nearest / ``argmin`` sites.
- Web feet are no longer moved to the nearest skin vertex (SG-035). With
  ``wall_reference="oml"`` the skin is offset as one loop, so partition ends
  and web feet share one point, and each web reaches the outer skin along its
  own line; before, every junction split by up to 19 mm. The locked loft keeps
  a web foot inside a skin run as a vertex of the resample, and the mapped mesh
  keeps each foot on the region end it started on (it moved up to 47 mm on one
  reference mesh). Each old snap is now a check that raises ``ValueError``
  (#94).
- ``wall_reference="oml"``: the outer skin no longer zig-zags; the offset read
  tangents from points it had already moved (SG-037, #94).
- ``integration.section_properties_S`` (and ``section_properties_Sprime``) on a
  ``MultiPolygon``: second moments are the sum of the parts' origin moments; they
  dropped each part's offset from the combined centroid (SG-036). Section
  properties were not affected: they sum parts separately.
- ``sdf.kernels.csg.union_all`` / ``intersect_all`` accept a mix of scalar and
  array fields.
- Tests: closed-form tests for the shoelace properties and SDF CSG kernels, the
  spar-cap run-out gate and placement collision checks (previously 0 to 46 %
  covered).
- Typing: ``integration`` is strict; ``sdf``, ``section`` and ``blade`` have
  checked bodies and no stale ignores. ``compute_section_properties`` is typed
  ``tuple[Any, ...]``: it returns two items, or three with ``with_mesh=True``.

## [0.9.5] - 2026-11-21

- Release note: the ``v0.9.4`` tag and GitHub release point at the 0.9.3
  commit, so they carry 0.9.3 code. 0.9.5 is the first release with the
  changes listed under 0.9.4 below as well as these. Tags never move
  (``docs/conventions/RELEASING.md``), so ``v0.9.4`` stays as it is; pin
  ``v0.9.5``.
- The flat ``mesh.*`` deprecation shims are removed in 0.9.6, not 0.9.5, so
  they ship in one tagged release first.
- Docs site: new landing page with logo, cards and grouped sidebar (Getting
  started, User guide, Reference, Project); ``ARCHITECTURE.md`` (data flow,
  package layering, where to look) and a five-step tutorial that a test runs;
  project files (changelog, contributing, scope, rules, security, conduct)
  rendered on the site; copy buttons on code; repository links resolve to
  GitHub; version shown from ``__version__``.
- Releases: a tag now also makes a GitHub release with its changelog section
  and the sdist and wheel attached (release candidates as pre-releases).
- CI: CodeQL scanning (Python and workflows); dev and docs installs pinned by
  ``requirements/ci.txt``; ``interrogate`` docstring coverage gate; tests of 4 s
  or more marked ``slow`` so pull requests run fast tests on 3.11 and 3.12 and
  the full suite on 3.13.
- Actions: third-party actions are pinned to commit SHAs (with the version in a
  comment, kept current by Dependabot); GitHub's own actions stay on major tags.
- Typing: strict mypy on ``structure``, ``contract``, ``frames``, ``catalogue``
  and ``extract``; roadmap in ``docs/conventions/TYPING.md``. The API snapshot
  was regenerated because ``InfeasibleSectionGeometry`` gained annotations
  (no behaviour change).
- Workflow: issue-first traceability rules in ``docs/conventions/WORKFLOW.md``;
  the PR template asks for ``Closes #N``.

## [0.9.4] - 2026-11-21

The v0.9.4 tag carries the 0.9.3 code; see 0.9.5.

- Commits: Conventional Commits on ``main`` (``docs/conventions/COMMITS.md``,
  decision 0012); PRs are squash-merged on their title and ``pr-title.yml``
  checks it; ``pre-commit`` has a ``commit-msg`` hook.
- Labels: ``.github/labels.yml`` defines a type / area / flag scheme, synced by
  ``label-sync.yml`` from ``main``; rules in ``docs/conventions/LABELS.md``.
- Tags: [Tags and releases](docs/d/D4_releases.md) formalises them
  (``v0.9.N`` / ``v0.9.NrcM`` only, on a ``main`` merge commit, never moved or
  deleted, no working tags, maintainer only). ``release.yml`` now refuses a tag
  with another name, on a commit not on ``main``, or without a changelog heading.
- Rules and scope: ``AGENTS.md`` (with a ``CLAUDE.md`` pointer), ``SCOPE.md``,
  ``docs/decisions/`` (ten decision records), ``CODEOWNERS``,
  ``CODE_OF_CONDUCT.md`` and ``.editorconfig``.
- Release readiness: ``CITATION.cff``, ``CONTRIBUTING.md``, ``SECURITY.md``,
  issue and pull-request templates, Dependabot (monthly, actions and pip; the
  pinned ruff and mypy stay with ``tool-drift.yml``), a ``pre-commit`` config
  (ruff, link check, whitespace), README badges and a tag-pinned install, CI
  coverage, and an [API stability](docs/u/U5_stability.md) page that
  says what is public and how a public name is retired.
- Docs site: ``docs/api/`` documents each package's ``__all__`` with autodoc
  (furo theme); ``docs.yml`` builds the site on every PR with warnings as
  errors and publishes it to GitHub Pages from ``main``. A few docstrings were
  fixed so they render.
- ``mesh/shell/shell_mesh.py`` is split into ``stations``, ``spanwise``,
  ``section_blend`` and ``orient`` beside it, and ``mesh/tables/tables.py``
  into ``records``, ``geometry``, ``checks`` and ``dump``. No behaviour change:
  ``shell_mesh`` and ``tables`` still expose every helper they had, but a
  monkeypatch of a module-level name must now target the module that uses it.
- ``classify_trailing_edge`` no longer assumes the chord lies along +x: a
  twisted flatback classified ``sharp`` (SG-032). The trailing edge is now the
  sharpest convex-hull corner, blunt when a neighbouring hull corner is also a
  corner. The WP6 park on this helper is closed. A section twisted exactly 90
  degrees cannot place its web feet; logged as SG-033.
- Figures: ``plotting.figure_io.write_png`` renders to memory and rewrites a PNG
  only when more than 0.5 % of its pixels change (``IGK_WRITE_FIGURES=always``
  forces it); the examples save through it. Example mesh exports (STL / OBJ /
  VTK) are no longer committed.
- mypy checks the bodies of unannotated functions in ``mesh/`` and flags unused
  ``type: ignore`` comments there.
- Docs: the stub pages left at the old report paths (``docs/REFACTOR_PLAN.md``,
  ``docs/FORK.md``, ``docs/section/reports/*``, ``docs/blade/reports/*``) are
  removed; links point into ``docs/internal/``. Public docs outside
  ``docs/internal/FORK.md`` no longer name the fork source. The private-name
  test also bans the private rotor's name.
- Release note missing from 0.9.3: ``shell_mesh`` meshes rib and tip-closure
  cells as triangles (unstructured fill with boundary recovery), not as one
  polygon of five or more nodes per cell. A consumer that fanned polygons must
  take a 3-node cell as it is. A test now checks that the triangles at each
  station plane neither fold nor overlap (G19).
- CI: relative Markdown links are checked (``scripts/check_links.py``); a
  ``consumers`` job runs downstream test suites against the PR's kernel when
  the ``CONSUMER_REPOS`` repository variable lists them; actions move to the
  Node 24 releases (``checkout@v5``, ``setup-python@v6``).
- ``release.yml``: a ``v*`` tag must equal ``v`` + ``__version__``, then the
  sdist and wheel are built. Upload to PyPI (trusted publishing) runs only when
  the ``PYPI_PUBLISH`` variable is ``true``.
- The 0.9.2 flat mesh paths import again, with a ``DeprecationWarning`` on each
  name read, until 0.9.5: ``mesh.shell_mesh``, ``mesh.vtk``, ``mesh.polygon``,
  ``mesh.polygon_voronoi`` and ``mesh.delaunay``. 0.9.3 removed them without the
  release of warnings that the versioning rule asks for. ``mesh.shell_mesh`` the
  function is unchanged.

## [0.9.3] - 2026-11-21

- A web foot whose frozen ``web_y`` was resolved at a thinner skin raises
  ``InfeasibleSectionGeometry`` before the foot search, not after it. The
  message gives the distance outboard of the mid-surface and says to
  re-resolve: pass the web x positions without ``web_y_coords``, or run
  ``resolve_station_layout`` at this skin (SG-031). The raise itself is
  unchanged.
- CI is green again on the 0.9.3 tree: two unused imports, the typing of the
  split ``mesh/`` packages (``mesh.shell``, ``mesh.tables``, ``mesh.health``,
  ``mesh.quality``, ``mesh.fill``, ``mesh.export``) and the example runner,
  which now treats ``15_shell_mesh/compare_studies.py`` as a command-line tool
  and not an example to run.
- ``ShellMesh`` per-element fields (``elements``, ``name``, ``surface``,
  ``partition``, ``layers``, ``layer_thicknesses``, ``bay``, ``z0``, ``z1``,
  ``constructor``, ``n0``, ``n1``, ``flipped``, ``node_origin``, ``counts``,
  ``strips``) are tuples, as the dataclass declares. ``shell_mesh`` built them
  as lists. Values are unchanged.
- Region counts: the size ceiling ``h`` wins over the fan budget of a run that
  opens or closes. A fan count that would put any station's edges over ``h`` is
  refused and the run keeps the block count (``test_shell_layers`` checks both
  rules).
- Relative links in the docs and package READMEs resolve again after the move
  to ``docs/internal/``.
- K5: top-level ``__all__`` drops rare topology helpers
  (``TopologyDiff``, ``ShellTopologyTemplate``, ``PartitionEdge``,
  ``shell_strips_from_graph``, …). They remain on ``blade`` /
  ``blade.topology``; a root import still resolves with
  ``DeprecationWarning`` for one 0.9.x window. Flat mesh module shims were
  already removed. Stay on 0.9.x (no 1.0). See ``docs/MIGRATING.md``.
- G-ACC: editable pin + thin adapter + landmark/mesh/property gates green via
  ``scripts/check_consumer.py``; reference ``shell_mesh`` conforming and
  default 5% chord edge gates green. Rename-gap loft absorb keeps station
  edges covered when a panel dies without a meet-set apex.
- Field profile gate: under an example-15-like load, ``StackThickness`` is no
  longer hotter than ``cavity_sdf`` / ``wall_meta`` after the numba polyline
  path; nearest-of-runs batching stays parked.
- ``StackThickness`` is continuous at cap/skin partition vertices: the field
  ramps across each thickness jump instead of stepping. Interiors keep the
  nearest-run value (skin, plus cap inside footprints).
- ``BondlineBuilder`` emits a trailing-edge or leading-edge adhesive region
  when ``trailing_edge_bond_x_m`` / ``leading_edge_bond_x_m`` is set on
  ``MultiCellSection``. Catalogue layouts still have no bondline.
- Sandwich cores sit on the default ``shell_graph`` (``ShellGraph.solids``).
  They stay off the loftable loop. Pass ``include_solids=False`` to omit them.
  ``shell_strips_from_graph`` still returns loop and web runs only.
- ``shell_mesh`` reports aspect ratio and scaled Jacobian per partition
  (``ShellMesh.quality``).
- The blunt trailing-edge wrap stops at the flatback. Its corners were the
  farthest pair inside the trailing band, so on a thick flatback the wrap
  walked onto the pressure skin and back (about 2 cm on the IEA 15 MW near
  16 % span) and the loft length jumped between stations (SG-030, BG-035).
  The shared mitre offset is unchanged.
- ``geometric_integrals`` returns the wall area, centroid and second moments
  at a station. Spar caps stay on their own mid-line, so the cap offset is in
  the moments. No elastic centre, shear centre, principal axes, mass centre
  or warping.
- ``StackThickness.from_layup`` and ``StackThickness.from_windio`` report the
  real thickness of each wall from a layup or a windIO ply stack. A missing
  run keeps the geometric sum. This is thickness, not a stiffness centre (G17).
- windIO caps can be chosen by more than a name containing ``spar`` or ``cap``.
  ``cap_id="between_webs"`` keeps a non-web layer whose band sits between the
  outermost web feet. ``cap_id`` may also be an explicit list of layer names.
  The default name rule is unchanged (BG-041, G16).
- A stringer's chord fraction and depth can vary along the span
  (``Stringer.position_law``, ``Stringer.depth_law``): a callable of ``z`` or a
  ``(z, values)`` table. A fixed ``position`` and ``depth`` are unchanged (G15).
- ``BladeGeometry(..., wall_reference=)`` places shell nodes. ``"mid"``
  (default, unchanged) is the laminate mid-surface. ``"oml"`` moves each skin
  run out along its normal by half the skin thickness. Webs stay on their
  midline (G14).
- ``spar_cap_thickness`` may be ``(suction, pressure)`` and
  ``shear_web_thickness`` may be one value per web (or a callable of ``z``
  returning either). A single number still applies to every wall of that kind
  (G13).
- ``BladeGeometry(..., web_tilt_deg=)`` tilts a chord-fraction web away from
  the thickness direction. The web is the line through the outer-surface
  points at the tilted feet. Two-foot webs already carry that line. Zero is
  unchanged (G12).
- ``BladeGeometry(..., cap_edge_reference=)`` chooses where a cap window is
  measured. ``"midplane"`` (default, unchanged) is a chord fraction on the cap
  mid-plane. ``"outer"`` is the same fraction on the outer mould line; the
  mid-plane edge is that point stepped in along the normal by the skin plus
  half the cap (G11).
- ``merge_cap_and_skin=True`` keeps the cap partitions on the shell graph.
  Rebuilding the graph from the merged runs dropped them, because those runs
  have no skin bonds, and a cap region was then lofted onto the neighbouring
  skin (BG-040, G10).
- ``BladeGeometry(..., twist_sense=)`` documents the station twist. ``"nose_up"``
  (default, unchanged) moves the leading edge toward +y. ``"nose_down"`` places
  the same degree value the other way (G9).
- Webs, cap windows and stringers can be given in metres from the pitch axis
  (``web_x_from_pitch``, ``cap_x_from_pitch``, ``Stringer.position_m``). Each
  station converts them with its own chord and pivot
  (``chord_fraction_from_pitch``), so a root blend does not reuse a fraction
  of a different chord (G8).
- ``BladeGeometry(..., airfoil_morph=)`` chooses the station-table airfoil blend:
  ``"auto"`` (unchanged: smoothstep when one station is at least 60 % thick or
  an ellipse and the other is not), ``"smoothstep"``, ``"thickness"`` or
  ``"linear"``. A callable ``section(z)`` is still not morphed again (G7).
- windIO web and cap anchors follow the arc placed on the section at that span
  for the whole web window. A chord-fraction table of the file's grid froze at
  the last sample, and on the IEA 15 MW the cap edge then passed that frozen
  web near 113.3 m of 117 m (BG-037, G18).
- A blade can be lofted from a callable ``section(z)``
  (``BladeGeometry.from_section``). The callable is already the consumer's
  blend. Stations are added until the linear loft of those samples is within
  a stated tolerance of ``section(z)`` on the placed outer mould line, and
  ``interpolate`` does not run ``_morph_surfaces`` again on that path. Station
  tables still morph with the 60 % smoothstep rule (G6).
- windIO arcs are placed on the blade's own sections (``blade/windio_arc.py``).
  A point at ``nd_arc = s`` is the outer-surface point at that arc length on
  the section the blade has at that span; the old mapping ``x/c = 1 - 2 min(s,
  1 - s)`` (still in ``windio_nd``) took arc length as chord position and put
  the IEA 15 MW webs 25 to 290 mm off (BG-038).
  ``web_feet_fn_from_windio_structure``, ``cap_side_windows_fn_from_windio_structure``
  and ``WallRegionGraph.from_windio_structure(..., geo=)`` use it.
  The arc runs along the two surfaces only: an open blunt base is not among the
  points, and a base the section lists as points (surfaces that run on down the
  base to its mid-point) carries no arc length.
- Two-foot webs: ``BladeGeometry(web_positions=...)`` may return ``(suction,
  pressure)`` pairs; the web mid-line is the line through the two outer-surface
  points. A single fraction per web works as before.
- Per-side cap windows: ``BladeGeometry(cap_windows=...)`` may return
  ``{"suction": (lo, hi), "pressure": (lo, hi)}``
  (``CapPlacementRule.from_side_windows``).
- windIO webs take their span window from their ``nd_arc`` grid (BG-036); where
  no web is live the section has no webs and no web-bound caps.
- The ends of a partial-span web are forced stations, so the mesh's webs start
  and end where the web does and not at the nearest evenly spaced station
  (BG-045).
- A tip (or rib) on a section without webs is always meshed: the skin loop
  closes on at least five nodes (BG-039).
- A station ``Airfoil`` passes through the points it was given. Its spline was
  sampled 0.04 % of chord apart at the trailing edge and cut any sharper corner
  (the flare into a blunt trailing edge: 0.1 mm on a 4.5 m chord, BG-042). The
  golden numbers move by at most 4e-8 (sections) and 4e-7 (blade, sums of
  coordinates) and are re-baselined.
- A round trailing end (a circle, an ellipse, a root transition section) ends at
  its end point: the surface's spline has a vertical end tangent there. It used
  to bulge 1e-5 of chord aft of it, where sorting the samples by x scrambled the
  surface (BG-043). A blunt base listed as points (surfaces that run on down
  the base to its mid-point) keeps its corner: the spline stops at the corner
  and the base segment is straight. Golden numbers unchanged.
- ``docs/REFACTOR_PLAN.md`` lists the geometry a consumer adapter still has to
  do itself, as kernel to-dos (G1 to G18).

## [0.9.2] - 2026-11-11

- ``ShellMesh`` element normals follow one rule per surface: out of the
  section on the skin (consistent across every shared skin edge), towards the
  trailing edge on webs, and along +z on ribs and the tip closure. A cap
  stack's mid-plane lies ``eccentricity`` inside the skin, along -normal.
  Before this, the suction and pressure skins and the webs had opposite
  windings, which a shell solver reads as flipped normals.
- Tip closure on every blade (``TipClosure``). Every ``BladeGeometry`` closes
  its skin at the tip station, whether it comes from a catalogue layout, a
  concept or windIO. The closure is part of the skin: its faces carry the skin
  partition (``layers=("skin",)``, ``kind="tip_closure"``) and the skin
  thickness law at the tip, and they fill the skin mid-surface loop, split at
  any web that reaches the tip. ``tip_closure_polygons(geo)`` gives its n-gons
  from the mapped loft, with the skin's tip-ring nodes as the perimeter. OBJ/STL
  export writes it. ``docs/MIGRATING.md`` has the rows.
- ``nR`` counts interior ribs only. ``-10R`` places 10 ribs evenly between root
  and tip (``z0 + k L / 11``), plus the tip closure; it used to place 9 ribs and
  make the 10th the tip closure. Rib ``k`` moves by ``k L / 110`` towards the
  root (rib 9: 8.2 % of the span). ``transverse_members_from_windio`` no longer
  adds a tip rib. The blade and section golden numbers do not change.
- ``TransverseMember("tip_closure", ...)`` is deprecated: at the tip it becomes
  the blade's ``TipClosure`` with its thickness and a ``DeprecationWarning``;
  anywhere else it is an error.
- CI takes ``libgeos_c`` (GEOS 3.14.1) from the pinned Shapely 2.2.0 wheel on
  PyPI through ``GEOS_LIBRARY_PATH``, instead of apt ``libgeos-dev`` (3.12.1),
  so an Ubuntu mirror outage no longer fails every job. The suite gives the
  same result on both GEOS versions.
- Shell mesh (K7). ``mesh.shell_mesh(geo, n_span | h=)`` returns a ``ShellMesh``:
  shared nodes, quads on the skin and webs, polygons (5 or more nodes) on rib
  faces and the tip closure, and per element its region, surface, cut
  partition, thickness, layers, layer thicknesses and cap eccentricity. One
  conforming sheet: strips reuse each station's nodes, rib and tip perimeters
  are skin and web nodes, and web/cap start and end bands take an all-quad
  transition. ``mesh.write_vtk`` writes it with polygons kept whole.
  ``mesh_stations`` adds forced stations, the tip, and the spans where a cap
  edge passes a web foot (``key_crossing_stations``).
  ``topology.region_counts.region_counts`` sets each region's node count from
  its length at each station, holding it while the element size stays between
  ``h / 2`` and ``h``. Example 15.
- Mesh refinement controls (K8): ``shell_mesh(..., region_h={"le_su": ..,
  "le_pr": ..})`` sets the element size of named regions (leading-edge
  refinement), and ``refine=[(z0, z1, dz)]`` (also on ``mesh_stations``) adds
  span stations in a window. Regions sized from ``h`` have evenly spaced nodes
  (no TE bunching), and the all-quad transition zips its two stations the same
  way whichever one is finer (bug log BG-034).
- Regions now have an odd node count. ``sample_region_polylines`` with
  ``n_chord`` even returns ``n_chord + 1`` nodes per region (TE regions and
  the wrap likewise round up to odd).
- Mesh cap keys sit on each side's own cap edges from the cut, not on one chord
  window shared by both sides, and station templates order each side's regions
  by that side's keys. On twisted published blades the ``cap_*`` regions now
  coincide with the section's caps (bug log BG-031).
- A spar cap is no longer dropped from the skin loop at a concave skin vertex:
  cap vertices that share one foot are spread along the skin by cap arc length
  (SG-029; the IEA 22 pressure cap near 9–10 % span).
- Side arcs on a blunt TE walk to the LE without passing the other TE corner
  (BG-033).
- The polygon fill (``polygon_mesh_ring``) clips exactly with GEOS, returns
  ring nodes bit for bit, never puts a node on a ring edge, and merges 3- and
  4-node cells (BG-029). The numba angle-sort clipper is removed.
- Deprecated: the Gmsh strips and triangle rib fills in ``mesh.gmsh``
  (``mesh_shell``, ``write_shell_msh``, ``triangulate_ring(s)``,
  ``fill_rib_cells``, ``mesh_rib_cells(_many)``) warn ``DeprecationWarning``;
  use ``mesh.shell_mesh``. They stay for comparison studies.

## [0.9.1] - 2026-11-11

- ``SectionCut.mid_surface()`` docstring: a capped run stays on the skin
  mid-surface (since 0.7.0; 0.2.0 moved it to the stack's mid-surface).
  Consumers carry the cap eccentricity in their laminate. ``docs/MIGRATING.md``
  has the row.

- Loft morph: interior stations blend the parent surfaces directly at each
  chord position instead of refitting an intermediate aerofoil. A prismatic
  loft now reproduces its end sections exactly (it drifted by up to
  0.7 mm at the leading edge after 0.2.0, which was exact). The blade
  golden numbers moved at interior cuts only (z = 0.5, 2, 4.5): two thirds by
  under 1e-4 relative, the largest by 0.5 % (a web end point, 0.27 mm).

- Release notes: 0.9.0 gets its own section with a Breaking list;
  ``docs/MIGRATING.md`` maps every 0.2.x call to its 0.9 form, and
  ``tests/test_compat_0_2.py`` checks the migrated call reproduces 0.2.0 geometry.
  0.7.0 now records the layout-code change it shipped.

- A lone family-C cap pad is published under its surface's canonical label
  (``spar_cap_suction_surface``), as before 0.8.2, so cap names stay stable
  where the family changes along the span (root and tip of IEA 10 MW).
- Private-data tests: marked ``reference`` (``pytest -m reference``),
  honour ``PRIVATE_DATA_DIR``, and no longer read a helper example 08
  dropped. ``pyyaml`` is in ``[dev]``.
- Consumer names: the shell-FE replacement gap report is
  ``docs/section/reports/SHELL_FE_REPLACEMENT_GAPS.md``; docs, examples and
  docstrings describe consumers generically. ``tests/test_consumer_names.py``
  now also scans ``examples/`` and checks that no private consumer is named
  anywhere in the repository.
- Tooling: ``ruff`` and ``mypy`` are pinned in ``[dev]``; mypy runs on Python
  3.11 and 3.13; a weekly ``tool-drift`` workflow tries the newest releases.
  Fixed the numpy-typing errors those releases report.

## [0.9.0] - 2026-11-10

### Breaking

Moving from 0.2.x? Follow [`docs/MIGRATING.md`](docs/u/U5_stability/migrating.md).

- ``SectionGeometry`` takes ``(spec, options)`` only; ``SectionGeometry.from_kwargs``
  and keyword ``layout=`` / ``airfoil=`` are removed.
- ``ExprSDF``, ``CircleSDF`` and ``PolygonSDF`` are removed; use ``TagNode``.
- ``WallRegionGraph.cap_mode`` is removed; use ``cap_placement.kind``.
- Span interpolation is linear only: ``TableLaw(kind=)`` and
  ``BladeGeometry(span_kind=)`` are removed.
- PA web freeze uses a uniform root-band lattice in place of the authored slots.

### Changes

- **BG-027:** planform ``axes.png`` no longer labels a cell-area locus as shear
  centre. Example 14 compares three geometric-centroid routes (shoelace,
  thin-wall strip, quadtree).

- ``LoftedPolygonSDF.accel_at`` / ``bvh`` expose the shipped uniform-grid AABB
  cache (G7 / WP6 docs no longer say there is no BVH).

- G10 closed here: no ``thin_wall`` module; loft/cut docs name ``mid_surface`` /
  ``shell_graph`` as the handoff. G11 stays out (no PCOMP in ``src/``); G4 ``T``
  step stays locked (no geometric taper).

- Sphinx + MyST extra ``[docs]`` builds HTML from the existing Markdown tree
  (``docs/conf.py``, no autodoc, no ``docs/manual/`` copy). GitHub Pages is not
  wired.

- Regenerated example 09 ``csg_mesh`` after BG-025/026 (shared quadtree
  occupancy). Example 08 skipped (no local ``private_data/`` catalogue).

- Kernel station/CSG mesh is ``build_shared_quadtree``; ``[mesh]`` / Gmsh stays
  unadvertised convenience. Locked loft ``n_held`` is a strip contract, not a
  Gmsh job.

- CSG property panels reuse occupancy thin-band wall-tube refine (BG-025).
  Occupancy ``max_cells`` is 400000 so 5D root stations finish (BG-026).

- Docs hygiene: package bug logs (no repo-root ``BL-`` file); section module
  table uses ``walls/`` / ``boundary/`` / ``properties/``; reports index;
  span interpolation is linear (PCHIP wording dropped from the refactor plan).

- House-rule splits: ``blade/loft/`` holds the loft façade; ``windio`` nd-arc
  helpers are ``windio_nd.py``. ``members.py``, ``mesh/polygon``, ``spec/runner``,
  ``quadtree/soa``, and ``plot_section_hybrid`` stay under 400 lines. Public
  names are unchanged. ``build_spar_caps`` / ``skin_split`` remain under 400;
  station network and spanwise SDF fields live in ``blade/topology/``; planform
  CSV I/O in ``blade/concepts/planform.py``.

- Teaching scripts, section demos, contract 01, feature-field loft and box-beam
  assemble use ``SectionSpec`` / ``SectionGeometry(spec, options)`` and
  ``TagNode(Circle|Polygon, …)``.

- Manuals show ``SectionGeometry(spec, options)``; glossary topology homes are
  ``blade/topology/``. ``graphify-out/`` and local GEOS scratch are gitignored.

- ``BladeGeometry.section_at`` builds ``SectionSpec`` / ``SectionOptions``;
  min-thickness scale-up is ``_min_thickness_scale``.
  ``BladeGeometry.layout`` is typed ``str | SystemLayoutSpec | SectionLayout``.

- Spar-cap construction dispatches ``CapPlacementKind`` through a callable
  table in ``build_spar_caps``.

- ``WallRegionGraph`` stores ``cap_placement`` (``CapPlacementKind``). Topology
  compile lives in ``blade/topology/layout_compile.py``; loop signatures in
  ``signatures.py``.

- Rib mesh patches split only at live web feet (``n_webs + 1``). Cap
  ``LoopBranch`` breakpoints stay on the skin midsurface and no longer seed
  extra rings (Family B/C).

- Example 09 lofts 18 catalogue tokens on the scaled 12 m planform (adds
  ``0A-LC-0R``, ``0B-LC-0R``, ``1B-F-LC-10R``, ``2A-F-LC-10R``, ``2C-F-LC-10R``,
  ``2D-CN-LC-10R``).

- Example 09 synthetic planform is the original 20 m knots scaled to 12 m
  (span, chord, and wall gauges × 12/20), not a truncated tip.

- Meshing lives under ``mesh/``: kernel polygonal fill (``mesh/polygon.py``,
  GEOS Voronoi), numpy Steiner Delaunay (``mesh/delaunay.py``), and Gmsh in
  ``mesh/gmsh/`` (  ``plane.py`` fills all rib cells in one Gmsh session). Native rib fill uses
  scipy Qhull when present, else numba Bowyer–Watson. Rib n-gon fill
  (``mesh/polygon.py``) uses Qhull Voronoi plus a numba clip; faces have more
  than four nodes. Example 08/09 rib figures use that n-gon fill. OBJ still
  writes the cell n-gon.

- Rib drawing/STL ear-clips each cell n-gon (same loft nodes, no Steiner
  points) so matplotlib no longer fans through the LE cell. Rib mesh strokes
  match loft quads on webs and skins; cutaway captions note the omitted-suction
  camera.

- Example loft palette ``RETRO_PANELS`` is 32 colours; 08/09 loft quads share
  a darker ``MESH_EDGE`` stroke.

- ``SectionCut.layout`` is the authored blade concept after web drop, not a
  sibling catalogue token. Realised W and X are ``station_webs`` /
  ``station_family``. Cascade helpers remain assemble recipes for that slice.

- Docs and gallery cleanup after the closed architecture programme: stale
  Shapely / Phase 2d / CAD-wait wording in maintainer notes; ``[mesh]`` dropped
  from the public package map; glossary rows for ``station_webs`` /
  ``station_family``; ``examples/demos/section`` hosts assemble through
  ``SectionGeometry``.

## [0.8.2]

- Family **C** pad 0 is stored as ``spar_cap_*_0`` in the unrotated pad dict.
  Constructive union is indexed pads only; the canonical label stays the merged
  product (and family **D** box).
- Mapped loft strips resample unmatched station polylines to a shared vertex
  count and omit collapsed or non-finite faces (example 09 3-D autoscale).

## [0.8.1]

- Family **C** constructive cap union includes pad 0 (stored under the
  canonical surface label). Hybrid ``2C-CN-LC-0R`` ``spar_cap_suction_surface``
  area 9.15e-4 → 1.83e-3 (×2.00); pressure 9.13e-4 → 1.82e-3. Cores lose the
  extra pad. Quadtree occupancy was already the pad union; hybrid parity for
  C-family wall solids uses the same tight tolerance as the other families.

## [0.8.0]

- Breaking: ``apply_shapely`` is removed. Use ``apply_clip``. The name was a
  deprecated alias in 0.7.0.

## [0.7.0]

- Breaking: layout codes need web anchoring and rib count. ``"2D-F"`` is
  rejected; write ``"2D-F-LC-0R"`` (or ``-LE-`` / ``-PA-``, and ``nR`` ribs).

- CI after the tree freeze: mypy on loft mixins and GEOS ctypes; named
  ``feature_curve`` passes all four ``partition_edge_curve`` arguments;
  ``PolygonOps.distance`` is GEOS ``GEOSDistance_r`` (tests use ``OPS``, not
  methods on kernel ``Polygon``); C-family hybrid vs quadtree area is
  documented as per-web pads, not circular disks; ``09_blade_concepts``
  ignores empty/non-finite 3-D faces and degenerate axis limits. Public API
  snapshot records the GEOS / ``apply_clip`` names; ``apply_shapely`` is a
  deprecated alias of ``apply_clip``.

- Shapely is gone. Constructive offset and overlay stay **GEOS** (JTS C++)
  through ``implicit_geometry_kernel.geos`` (ctypes ``libgeos_c``, kernel
  ``Polygon``, WKB). Install system/conda GEOS or set ``GEOS_LIBRARY_PATH``.
  ``GeosPolygonOps`` is production ``OPS``. Emitters and ``apply_clip`` route
  Booleans through ``OPS``. Catalogue section goldens follow the kernel WKB
  ``Polygon`` (same GEOS as Shapely 2 on this machine; previous JSON was
  slightly off).

- Mid-surface patches: STL/OBJ per authored member; STEP via extra ``[cad]``
  (cadquery compound, no fuse). ``members=`` filters patches. Debug SDF contours
  declare extra ``[contours]`` (contourpy).

- Teaching example ``06_consumer_seams.py`` shows how a laminate or
  section-model repo consumes ``ThicknessLaw``, ``named_edges``, ``size_fields``
  and ``merge_cap_and_skin``.

- Architecture programme closed at the target tree: ``catalogue/`` is a layer;
  ``plotting``, ``mesh``, ``blade.cad``, and ``profiling`` are extras. House-rule
  splits: loft façade, topology map, shell-graph build, spar-cap pads, section
  plotters. ``StiffenerWall`` is a registered constructive kind; ``build`` is the
  only ``WallType`` pipeline hook. Extract tests live under ``tests/extract/``.

- Constructive polygon calls go through ``PolygonOps`` (gateway
  ``section/boundary/polygons.py``). ``apply_clip`` is the clip interpreter;
  ``apply_shapely`` is a deprecated alias (removed in 0.8.0). Shoelace and
  plotting do not import Shapely. Oracles live in
  ``tests/section/test_polygon_ops_oracle.py``.

- Target tree lists ``catalogue/`` as a layer; ``plotting``, ``mesh``, ``blade.cad``,
  and ``profiling`` are extras. Import-boundary tests cover ``mesh``. ``SDFGrid``
  debug contours use contourpy only (no matplotlib fallback).

- Station wall kinds dispatch on ``SECTION_BUILDERS`` flags (``on_shell_product``,
  ``polygon_by_surface``). ``build_section_view`` is the assemble host helper in
  ``section.assembly``; gated products stay on ``build_section_geometry``.
  Catalogue and concept shims (``section.layout.system_layout``, ``blade.concept``)
  are gone. ``blade.topology`` is a package; OML writers live in ``blade.oml``.

- ``sdf`` is one tree: ``kernels``, ``nodes``, ``shapes``, ``solve``. Retired
  top-level ``sdf/{ir,airfoil,csg,grid,primitives,naca,transforms,_polygon_numba}``.
  One ``AirfoilSDF`` (``sdf.shapes``); author via ``Airfoil.to_sdf()``.
  ``SDFGrid`` is an evaluation grid; product integrals stay in ``integration``.
  ``GeometrySolver`` stays in ``sdf.solve``; ``extract`` traces zero-set polylines.

- Catalogue tokens live in ``implicit_geometry_kernel.catalogue`` (below
  ``section``). ``blade.concepts`` authors a full blade (``BladeConcept.from_key``,
  R-letter ribs). Taxonomy: ``docs/blade/concepts/taxonomy.md``.

- Documentation is split into a **manual** (package READMEs, guides, frames,
  taxonomy, numbered equations) and **internal** pages (bug logs, ADRs,
  reports). House style: ``docs/conventions/DOCUMENTATION_STANDARDS.md``.
  Completeness: ``docs/glossary.md`` lists every kernel ``__all__`` name.
  Hub data flow is ``BladeGeometry`` → ``SectionCut`` → ``SectionGeometry``.
  ``docs/contract/README.md`` describes live DTOs only (loads remain in
  ``docs/FORK.md``). Sphinx/autodoc is deferred.

- Mapped loft and geometry-to-mesh handoff are frozen (consume table in
  ``docs/section/guides/geometry_to_mesh.md``; loft rules and closed bugs in
  ``docs/blade/bug_log.md``).

- Loft keep-set equals intercept ``DroppedWeb.index`` when that set is passed:
  no 0.08 cluster or extra TE-plug omit. ``_regularise_anchors`` keeps a
  ``web_*`` over a nearby ``cap_*``. TE wrap walks include the OML ridge;
  TE metrics use nearest-ridge / max chord-frac, not blade-x.

- TE wrap is a loft-zone event from the skin-mid opening (blunt vs sharp).
  Blunt stations walk the real TE edge; sharp stations share one ridge key
  and drop wrap. Hysteresis holds the boolean so a station at ε cannot
  chatter. `_te_frac_drop` is superseded (BG-005).

- Loft VTK writes PNG ``panel_colour`` RGB as ``COLOR_SCALARS`` so ParaView
  shows the same patches; cell field ``role`` keeps the region name.

- Skin loft at a PA web onset/drop rules each t1 panel from the t0 mould walk
  between its mapped ends (not a cavity chord or a collapsed TE point). Dropped
  web anchors leave the loop.

- PA/LE loft anchors follow the metre freeze, not catalogue LC fractions, so
  ``web_0`` / ``web_3`` walk to the LE/TE with the live intercept instead of
  vanishing mid-chord.

- Cylinder loft clustering no longer uses a 0.20 chord radius, so a 4-web PA
  lattice (0.2 / 0.4 / 0.6 / 0.8) keeps ``web_2`` through the root. TE-named
  plugs are still omitted on a cylinder.

- Loft templates keep authored web indices from ``DroppedWeb.index`` (order-
  preserving match only as fallback). TE corners track the OML TE so cylinder–
  foil stations do not jump. Example 09 tip chord is 0.75 m so 3D-F still
  anchors one web at the tip.

- Example loft dumps write OBJ, VTK POLYDATA, and NPZ (`polygons` includes rib
  n-gons). Example 09 also writes a suction-omitted `cutaway.obj` / `cutaway.vtk`.

- Ribs (and tip closure) are n-gons whose vertices are the mapped-loft skin
  and web nodes at the member station. Skins and webs stay span quads. OBJ
  keeps those n-gons; STL fans from the first loft vertex. TE keys are the
  start of each TE→LE side arc.

- Breaking: PA web freeze is hard-coded blade-x from the pitch axis, not a
  ``k·c_root/n`` lattice and not the two-web ``(0.15, 0.50)`` pair. Primary
  slots sit in the root ``[x_LE, x_TE]`` band about PA; secondary slots sit in
  the TE shelf ``[x_TE(root), x_TE(max_chord)]``. LC/LE remain authored chord
  fractions / metres from LE. ``BladeConcept`` lives in
  ``blade.concepts`` (``blade.concept`` is a shim). Web labels keep authored
  indices through drop/onset. Example 09 adds ``4D-F-PA-10R``.

- Breaking: `BladeGeometry` requires `pivot_fraction` (float or span table) —
  the S-frame origin and XY stacking point. There is no 0.25 / 0.333 fallback.
  `pitch_axis=` remains an alias for the same table; do not pass both.

- Authored loft topology: `WallRegionGraph` (concept `from_section_layout` and
  windIO `from_windio_structure`), `ShellTopologyTemplate.map_vertex`,
  `zone_region_graphs`, and `loft_mapped_strips`. Figure loft and
  `write_mid_surfaces` join by region id, not run-name intersection. windIO
  compile adds a `tip_closure` `TransverseMember` at last span (plus YAML
  `ribs` / `bulkheads`). Example 08 colours loft faces with `RETRO_PANELS` by
  role and draws rib faces. Cores stay solids. `shared_loft_names` is unchanged
  (Wave 2). No Gmsh / PCOMP.

- Locked loft: `shell_loft_zones`, `LockedLoftPlan`, and `resample_locked` keep
  held chord counts and shared partition vertices. Surviving names loft through
  topology events; only missing names are omitted. `write_mid_surfaces` and
  example 08 use that rule instead of a whole-blade name intersection.

- Conformal loop: cap paint on two web-bounded panels stays two runs
  (no jump-join). Published `chord_window` survives a web drop instead of
  renaming caps to `per_web_pads` `*_0`.

- windIO `cap_windows`: `CapPlacementRule.from_chord_windows` stores the
  published `(lo, hi)` chord interval (`chord_window`). Assemble uses that
  band, not a pitch-centred half-width pad.

- Shell mesh: conformal **skin mid** (no stack-NA kink at cap ends). Cap
  footprints are `LaminateOffsetRegion`s (`ShellGraph.offset_regions()`) for
  downstream constitutive OFFSET. `wall_mid_sdf` follows the skin mid; stack
  `T` stays a thickness oracle.

- Breaking: `result.midline_strips` / `build_shell_midline_strips` are
  skin+web only. Cap solids stay on `cut.walls` (and properties); they are
  not a second mesh polyline. Anyone counting cap rows on the midlines
  product must use `cut.walls` or `shell_graph` partitions.

- windIO: span-varying `web_position_table_from_windio_structure` /
  `cap_window_table_from_windio_structure`. Example 08 compiles published
  `nd_arc` tables instead of overlaying a 2D-F layout.

- Docs: layered `README.md` files from the repository root through `docs/`,
  `src/`, `tests/`, and `examples/`. New hub at `docs/README.md` with a
  capability map and mermaid package / data-flow trees. Package pages for
  `blade` and `sdf`; restored `docs/conventions/` (documentation, API runner,
  module layers).

- Breaking for scripts and bookmarks: numbered examples now live under
  `examples/<package>/NN_*` (blade, section, structure, sdf, frames). Teaching
  scripts moved to `examples/section/teaching/` including
  `05_midline_handoff.py` (replaces the deleted mesh-driver twin).

- WallType: leftover label tests go through `wall_type_for_label` / `kind`
  (cut key-points, zone gauges, web counts, property wall-solid keys). A
  `BondlineBuilder` is registered on `SECTION_BUILDERS` with an empty `build`
  so catalogue layouts stay at 40 letters; tests may override it.

- G9: `shell_graph(..., include_solids=True)` adds core and insert `ShellRun`s
  from polygon boundaries (`surface` `"core"` / `"insert"`). Default remains
  off; 2D-F run-name goldens unchanged.

- WP6: named `feature_curve(geo, name_a, name_b, zs)` delegates to
  `partition_edge_curve`. `classify_trailing_edge` accepts a stacked skin loop
  (`ShellGraph`) as well as an OML ring. `LoftedPolygonSDF` caches an AABB /
  uniform-grid BVH for batched queries; `phi` is unchanged.

- `BladeGeometry.write_mid_surfaces` writes one STL/OBJ patch per loftable
  run. Optional extra `[cad]` (cadquery) exports those patches as STEP from
  `blade.cad` only.

- Additive `SpanwiseScheme` and `BladeConcept` compile to existing
  `BladeGeometry` kwargs (`from_concept` / `concept`). Catalogue keys stay
  presets of `SectionLayout`.

- `sdf` remains `implicit_geometry_kernel.sdf`. Import tests enforce
  down-only layers (`contract` ← `sdf` / `integration` / `frames` ←
  `structure` ← `section` ← `blade` ← `extract`).

## [0.6.0]

- Breaking: 0.5.x deprecation aliases are gone. Removed dual names
  (`CellLoop`, `SpanWeb`, `SectionGeometryRunner`, `station_at`,
  `web_x_positions_m`), shim packages (`section.api`, `section.placement`,
  `section.constructive`, `section.props`, `section.recipes`, root `plotting`,
  flat `sdf.*` redirects, `integration.quadrature`), the keyword form of
  `build_section_geometry`, `compile_expr_to_node` / `eval_via_nodes`, silent
  `*Node` CSG aliases, and `blade.cut` re-exports of `shell_graph`. Import
  `implicit_geometry_kernel.plotting`, `section.spec`, and
  `blade.shell_graph`. Geometry goldens unchanged.

- Architecture: this kernel is the source of truth for blade geometry
  parameterisation. Plots go behind `[plots]`; mid-surface field from
  `shell_graph`; demos stay and will be ported; seams for thickness/edges/size
  live here; no Gmsh extra, no constitutive plies, no separate blade-model
  package. Optional `[cad]` waits until after those seams.

- Plots live in `implicit_geometry_kernel.plotting` behind extra `[plots]`.
  Geometry modules still do not import matplotlib.

- Exactness: `wall_mid_sdf` is the signed polygon SDF of the `shell_graph`
  skin loop at each `z` (run interiors and partition vertices on `phi = 0`).
  Webs remain branches. Section and blade goldens unchanged. Worst `|phi|` at
  loop-run interiors on all 40 layouts is below 5e-4.

- Demos under `examples/demos/` import `section.spec` and
  `implicit_geometry_kernel.plotting`. Anatomy demo also prints a
  `BladeGeometry.shell_graph()` inventory.

- Seams for meshing and thickness: `ThicknessLaw` is `T(z, s)` in metres
  (`from_span` wraps a span law). `BladeGeometry` exposes `thickness_law()`,
  `named_edges(z)`, `size_fields(points)`, ply-drop ends on `forced_stations()`,
  and opt-in `merge_cap_and_skin` (default off; goldens use stacked caps).

- Blade completeness: ply-drop `T(z, s)` ramps, named key points, watertight
  OML STL/OBJ, batched point queries, planform CSV in / windIO dict out, and
  `validate()` with station and member named. NACA 4-digit thickness at the
  nose matches the analytic formula to 1e-8; insert polygons match shoelace
  area to 1e-12. Geometry goldens unchanged.

- Optional `BladeGeometry(span_kind="pchip")` interpolates chord, twist, pitch
  axis and offset with a monotone cubic (airfoils stay linear).
  `Airfoil.cylinder_to_airfoil` is the named root cylinder→airfoil law.

- `Airfoil` grows CST, NACA 5/6, camber-line t/c families, flatback TE,
  Selig/Lednicer readers and interpolation by thickness. NACA vertex maths
  stays in `sdf.shapes.naca`.

- `Stringer` on `BladeGeometry` is a free-end or through branch, optionally
  limited by `extent`. Inside that interval it appears on `ShellGraph.branches`;
  the ends are topology events and `forced_stations()`.

- `TransverseMember` on `BladeGeometry` places ribs, bulkheads and frames at a
  span station. `section_at` at that `z` attaches closed rib faces on
  `ShellGraph.faces` (cell-wall loops, or the skin loop when there are no
  cells). `forced_stations()` lists those `z` values; `topology_diff` records a
  rib event when the face is present on only one station. Goldens unchanged.

- Quadtree refinement is the array-based path only (`soa.py`). Object-model
  `refine.py` / `refine_multi.py` are gone; `build_area_mesh_2d` uses
  `build_shared_quadtree`.

- Live `docs/` no longer import or path into downstream packages; fork history
  stays in `docs/FORK.md`.

- Dual names from 0.5.x are removed (see Breaking above).

- `Airfoil` is the shape; `AirfoilSDF` is the implicit field via `Airfoil.to_sdf()`.
  NACA 4/5/6 vertex maths lives only in `sdf.shapes.naca`.

- Comments in `src/` and `tests/` use plain sentences instead of tracking codes
  (SG-/BL-/G-POLY/"Wave 0"); `docs/section/bug_log.md` still holds the history.

- CI: mypy on `src/implicit_geometry_kernel`, a consumer-name grep on `src/` and
  `tests/`, and `py.typed`. Branch protection on `main` requires the test jobs.

## [0.5.0]

- Package version is `0.5.0`. `SpanWeb` remains an alias of `ShearWeb` until 0.6.0.

- Wall types register on `SECTION_BUILDERS` (`WallType` protocol). Label
  classification, midlines, junctions, cells and properties look up the
  registry instead of string prefixes. A dummy stiffener type registered only
  in tests flows through those stages. Goldens unchanged.

- Keyword aliases (`cap_height`, `web_thickness`, `twist_angle`) resolve on
  `SectionSpec.from_kwargs`; `kwarg_aliases.py` re-exports those helpers until
  0.6.0. Numbers unchanged.

- `section/api` folded into `section/spec` (moves only, geometry unchanged):
  runner, factory, layout resolution, results, kwarg aliases, and the worker
  live next to `SectionSpec`. `worker.py` is split into `build.py` (emit) and
  `prep.py` (cache key and sized assemble). `section.api` and its modules remain
  as aliases until 0.6.0.

- `SectionSpec`, `Gauges` and `SectionOptions` are the station geometry input
  (`section.spec`). `build_section_geometry(spec, options=...)` is the worker
  entry; the keyword form builds a spec and warns (removed in 0.6.0).
  `SectionGeometry` and `BladeGeometry.section_at` build a spec internally.
  Geometry unchanged.

- `blade/cut.py` split (moves only, geometry unchanged): wall/cell types stay in
  `cut.py`; the mid-surface graph, shell graph, partitions and topology diff live
  in `blade/shell_graph.py`. `blade.cut` still exports the graph names until 0.6.0.

- `section/placement` folded into `section/layout` (moves only, geometry unchanged):
  `anchoring.py`, `collision.py` and `handoff.py` now live beside the catalogue
  modules. `section.placement` and its modules remain as aliases until 0.6.0.

- `section/constructive` folded into its target homes (moves only, geometry unchanged):
  `export.py` is split into `section/boundary/walls.py` (skin, web and cap solids) and
  `section/boundary/cores.py` (cores, inserts, the combined set); `emitters.py` and
  `labels.py` move to `section/boundary/`; `properties.py` becomes
  `section/properties/polygons.py`. `section.constructive` and its modules remain as
  aliases until 0.6.0. `docs/REFACTOR_PLAN.md` status is updated: 5a/5b done, next is
  5c (`placement` into `layout`); Step↔Phase numbering is mapped in the status section.

- `section/` subpackages renamed to their target names (moves only, geometry
  unchanged): `section.props` is now `section.properties` and `section.recipes` is now
  `section.walls`. The old package and module paths remain as aliases until 0.6.0.

- `frames/` moved to its target tree (moves only, numbers unchanged): the 638-line
  `tensors.py` is now the package `frames/tensors/` with `inertia` (second moments and
  `structural_product_moment`), `moments`, `forces` and `thickness`.
  `frames.tensors` still exposes every former name.

- `integration/` moved to its target tree (moves only, geometry unchanged). The
  1,258-line `quadtree.py` and 566-line `quadrature.py` are now the package
  `integration/quadtree/`: `tree` (cells, meshes, roots), `refine` and `refine_multi`
  (object-model refinement), `soa` (array refinement, `build_shared_quadtree`),
  `marching` (zero contours, summaries), `moments` (exact cell moments) and `quadrature`
  (section properties). `integration.quadtree` still exposes every former name;
  `integration.quadrature` is an alias until 0.6.0.

- `sdf/` moved to its target tree (moves only, geometry unchanged): `sdf/nodes/`
  (`base`, `primitives`, `csg`, `bbox`, `tagged`, `span`, `lofted`), `sdf/kernels/`
  (`primitives`, `polygon_numba`, `grid`, `csg`, `transforms`) and `sdf/shapes/`
  (`airfoil`, `naca`). `sdf.ir` is split across `sdf.nodes`. The old module paths
  (`sdf.field`, `sdf.ir`, `sdf.span_nodes`, `sdf.lofted`, `sdf.primitives`, `sdf.grid`,
  `sdf.csg`, `sdf.transforms`, `sdf.airfoil`, `sdf.naca`) remain as aliases until 0.6.0;
  `sdf.nodes` is now the package and still exports the tagged nodes.
- `docs/REFACTOR_PLAN.md`: the restructure and exactness plan with a status table, so
  the work can be resumed from the repository alone.

- One Shapely gateway: `section.boundary` (module `section/boundary/polygons.py`) holds
  every polygon offset, Boolean clean-up, rotation and clip, and re-exports the Shapely
  types the section uses. No other section module imports Shapely (a test enforces it;
  `integration/shoelace.py` is the only other user). `section.constructive.helpers`,
  `section.constructive.offset_locus` and `section.midlines.offset_math` remain as
  aliases until 0.6.0. Geometry unchanged.
- One shape model: the CSG shapes in `sdf.ir` (`Circle`, `Polygon`, `Union`, `Offset`,
  `Rotate`, `Slab`, ...) are now `SDFNode` subclasses that evaluate themselves, carry
  feature ids through combinators and have a `bbox()` method. The compile step is gone:
  `compile_expr_to_node` returns its argument and `eval_via_nodes` equals
  `eval_expr_batch` (both kept until 0.6.0). `UnionNode`, `IntersectNode`,
  `SubtractNode`, `OffsetNode`, `RotateNode`, `ShellNode` and `SlabNode` are now the
  same classes as `Union`, `Intersect`, ... (positional arguments unchanged).
  `ExprSDF(expr, meta)` only stamps a feature id. Geometry unchanged.
- Sections are assembled through `structure`. `MultiCellSection` now plans its inputs
  (`section/assembly/plan.py`), runs member builders (`section/assembly/members.py`:
  skin, webs, caps, cores, inserts) and assembles the result; `MultiCellSection.structure`
  returns it and `registry=` adds builders. Geometry is unchanged (golden numbers
  identical). Caps are stacked wall layers under the skin.
- `structure`: `WallContribution(stacked=True)` for a layer beneath the wall; a partition
  now replaces the base wall inside its footprint (highest priority wins) instead of
  taking the larger thickness; every contribution takes an optional `source`.
- Safety net for the restructure: `tests/golden/` records section properties, midline
  strips and cell loops for every catalogue layout at 0, 15 and 35 degrees of twist, plus a
  lofted blade cut at five stations, and a snapshot of the public API. `tests/test_snapshots.py`
  fails if any of them move. Regenerate with `python scripts/snapshots.py --update` only for
  an intended change, and say why here.
- `scripts/check_consumer.py PATH` runs a downstream package's tests against this checkout.
- New `structure` package (geometry only): wall, branch, region and transverse
  contributions, a `MemberBuilder` extension point, `StructureAssembler`, and span laws
  (`ConstantLaw`, `TableLaw` with monotone PCHIP, and combinators). It assembles the wall
  thickness field, wall reference surface, cavity and a priority-owned material field,
  and reports the stations where members start or end. See `docs/structure/README.md`.
- New SDF nodes `ComplementNode`, `MaxNode`, `LawOffsetNode` and `SpanIntervalNode`;
  `FeatureKind` gains `core`, `stringer`, `transverse` and `bond`.
- Fixed: an opaque `CallableField` leaf now compares by its token and its callable. Comparing
  the token alone let the compile cache hand one section's clip function to a later section
  whose token matched (tokens built from `id()` repeat after garbage collection), so results
  could depend on what had been built earlier in the process.

- Fixed: `Airfoil.naca4(code, n)` again samples `n` points per surface (0.4.0 passed `n`
  as the total, halving the density and opening a small gap at the leading edge).
- `ShearWeb` is the public name of the blade-station web again (top level and `blade`), so
  shell-fem and anisotropic-section-model import unchanged. `SpanWeb` (the 0.4.0 name) is an
  alias, removed in 0.5.0. The section-level SDF class in `section.recipes.shear_web` that
  shared the name is now `ShearWebComponent`.
- Lint: two unused imports in tests (CI was red on 0.4.0).

## [0.4.0]

- README names the public contract: two input tracks (parametric vs windIO) into
  one assembler; `BladeGeometry` interpolates along span then calls
  `SectionGeometry` for one station; three products (`properties_map`,
  `ShellMidlineStrip` mesh hand-off, `CellWallLoop`).
- `SectionGeometryRunner` is an alias of `SectionGeometry`.
  `BladeGeometry.interpolate` is the scalar/foil interpolator (`station_at`
  remains an alias). Loft cell interiors are `CellPolygon` (`CellLoop` alias).
  Station metres-from-LE webs accept `web_offsets` (same quantity as
  `StationLayoutResolution.web_x_positions_m`).
- `Airfoil.naca4` and `AirfoilSDF.from_naca` share `naca_four_digit_vertices`.
  Prefer `Airfoil.to_sdf()`. `sdf` still does not import `blade`.
- `extract/` is documented (`docs/extract/`); off the kernel barrel. Node zoo
  imports from `sdf.nodes`. G-row documents `placement/` vs `CapPlacementRule`.
- Matplotlib helpers moved out of the kernel to the sibling package `plotting/`
  (`import plotting`, extra `[plots]`).
- Docs and the import-boundary test follow the split of composite-laminate-model into
  laminate-constitutive-model and shell-fem; the kernel imports neither.
- Worked examples 02–09 with figures and READMEs. `examples/README.md` indexes them.
- Fixed: `frames.transform_second_moments_S_to_B` (and `_B_to_S`) gave the wrong sign to
  the Ixy term of `Ixx_B`, so Ixx + Iyy was not invariant under twist.

## [0.3.0]

Removed the deprecated import paths listed in 0.2.x (`blade_geometry`,
`section_geometry`, `frames.section_frames`, and the section shims
`sections` / `junction_preparation` / `cell_wall_loops` / `props_emit` /
`recipes.sdf_ir`). Offset math lives under `section.midlines`; G-POLY may
import that leaf. Public docs prefer `Airfoil.to_sdf()` and `SpanWeb`.

## [0.2.0]

The kernel is now the geometry of blade and wing cross-sections only, regrouped into
`blade`, `section`, `sdf`, `frames`, `integration` and `contract`. See
[docs/FORK.md](docs/internal/FORK.md) for the full map from the old names.

- `SYSTEM_TYPE_KEYS`, `resolve_system_type` and `MidSurface` are exported from the top
  level.
- Breaking: subpackage import paths change (`section_geometry` -> `section`,
  `coordinate_frames` -> `frames`, `section_contract` -> `contract`, `area_2d` and
  `shoelace_integration` -> `integration`, `section_geometry.sdf` -> `sdf`,
  `section_geometry.visualisation` -> `plotting`). `blade_geometry` and
  `section_geometry.layout.system_layout` keep working with a `DeprecationWarning`
  until 0.3.0.
- Removed: ply stress and strain rotations, shell-solver load channels, the beam
  stiffness transform, `BeamResultantVector` and its load-order constants (they belong
  to composite-laminate-model and anisotropic-section-model), the `api/` and `types/`
  barrels, the `topology` aliases, and code with no caller.
- Tests, examples, demos and docs moved out of the installed package; the wheel goes
  from 331 files to about 120.
- Matplotlib is only needed for the sibling `plotting` package; the kernel imports without it.

## [0.1.0] - 2026-10-29

- Split out of a private predecessor repository
  with its history. The package was `blade_geometry_model` there and is now
  `implicit_geometry_kernel`.
- `BladeGeometry` lofts any of the 40 layouts along the span; `section_at(z)` returns
  the wall midlines, thicknesses, labels and cells; `SectionCut.mid_surface()` gives the
  wall graph that the laminate and section models build on.
- Flapwise (`-F`) webs stay normal to the rotor plane under twist.
- Forked from a private structural-model repository: `section_geometry`, `section_contract`,
  `coordinate_frames`, `area_2d` and `shoelace_integration`.
