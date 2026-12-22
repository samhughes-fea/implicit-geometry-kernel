# Examples

Worked examples grouped by package. Theory lives in the [manual](../docs/README.md).
Each numbered folder has a script, the figures it writes, and a README. Teaching
scripts under `section/teaching/` are print-first. `demos/` is the figure gallery
(not the first on-ramp).

↑ [repository](../README.md) · [docs hub](../docs/README.md)

```mermaid
flowchart TB
  Index[examples_README]
  Blade[blade]
  Section[section]
  Structure[structure]
  Sdf[sdf]
  Frames[frames]
  Catalogue[catalogue]
  Contract[contract]
  Extract[extract]
  Integration[integration]
  Demos[demos]
  Teaching[section_teaching]
  Index --> Blade
  Index --> Section
  Index --> Structure
  Index --> Sdf
  Index --> Frames
  Index --> Catalogue
  Index --> Contract
  Index --> Extract
  Index --> Integration
  Index --> Demos
  Section --> Teaching
```

## Which API?

| Goal | Prefer | Entry |
|------|--------|--------|
| Gated station / properties / midlines | `SectionGeometry` | `section/teaching/01` |
| Span loft, cuts, webs, concepts | `BladeGeometry` / `section_at` | `blade/01` |
| A section anywhere on the blade | `BladeField`, `probe` | `blade/28` |
| Loft SDF oracles / feature ids | `wall_mid_sdf`, `wall_meta` | `blade/10` |
| Member SDF assembly | `structure.assemble` | `structure/03` |
| Consumer seams | `ThicknessLaw` | `section/teaching/06` |
| Shell or solid mesh | `mesh.shell_mesh`, `mesh.section_solid_mesh` | `blade/15`, `blade/24` |
| Figure gallery | demos | last |

## By package

| Package | Folder | What it shows |
|---|---|---|
| blade | [blade/](blade/README.md) | Loft, airfoils, queries, oracles, shell and solid meshes, trailing edges |
| section | [section/](section/README.md) | Catalogue, properties, mid-surface; teaching `01`–`06` |
| structure | [structure/](structure/README.md) | Rib face, stringer, `assemble`, rib n-gons |
| sdf | [sdf/](sdf/README.md) | Primitives, CSG, Steiner, tagged loft field |
| frames | [frames/](frames/README.md) | NACA / S / B, twist on second moments |
| catalogue | [catalogue/](catalogue/README.md) | Web-count cascade |
| contract | [contract/](contract/README.md) | Three product DTOs |
| extract | [extract/](extract/README.md) | Zero loops, feature curves |
| integration | [integration/](integration/README.md) | Quadtree versus shoelace |
| gallery | [demos/](demos/README.md) | Figure scripts |

## Numbered catalogue

### blade

| # | Example | Main API |
|---|---|---|
| 01 | [Loft and cut](blade/01_loft_and_cut/) | `BladeGeometry`, `section_at` |
| 02 | [Web placement](blade/02_web_placement/) | `web_positions`, `web_offsets`, `dropped_webs` |
| 03 | [Airfoils and root transition](blade/03_airfoils_and_root_transition/) | `Airfoil`, `Station` |
| 04 | [Airfoil families](blade/04_airfoil_families/) | `Airfoil.cst`, `with_thickness` |
| 05 | [Span laws](blade/05_span_laws/) | Linear `TableLaw`, `PlyDrop` |
| 06 | [Blade queries](blade/06_blade_queries/) | `thickness_at`, `query`, `write_oml`, `validate` |
| 07 | [Mid-surfaces](blade/07_mid_surfaces/) | `write_mid_surfaces` |
| 08 | Published blades: moved to the private data repository's worked examples (2026-12-09), because its figures are computed from published-blade files | windIO → `BladeGeometry` |
| 09 | [Blade concepts](blade/09_blade_concepts/) | `BladeConcept` on a made-up planform |
| 10 | [Loft oracles](blade/10_loft_oracles/) | `oml_sdf`, `wall_mid_sdf`, `wall_meta` |
| 13 | [Planform CSV](blade/13_planform_csv_roundtrip/) | `read_planform_csv`, `write_windio` |
| 14 | [Geometric centroid](blade/14_geometric_centroid/) | shoelace / thin-wall strip / quadtree |
| 15 | [The shell mesh](blade/15_shell_mesh/) | `mesh.shell_mesh`, `write_mesh_tables`: all-quad skin and webs, polygon ribs and tip |
| 16 | [Bottleneck splits](blade/16_bottleneck_splits/) | `profiling`: shell mesh, figure and quadtree timings (print only) |
| 17 | [Aerofoil construction](blade/17_aerofoil_construction/) | NACA, CST and ellipse families (Figure R2.1) |
| 18 | [PCHIP span laws](blade/18_pchip_span_laws/) | `PchipLaw`, leave-one-out check, airfoil morph (Figure R3.1) |
| 19 | [Loft checks](blade/19_loft_checks/) | placement, tilted webs, locked loft, `PartitionPatch` (Figure R8.1) |
| 20 | [Shell mesh checks](blade/20_shell_mesh_checks/) | `shell_mesh` sizing, mesh lines, orientation, rib fill (Figure R9.1) |
| 21 | [Mesh refinement](blade/21_mesh_refinement/) | `shell_mesh(h=...)`, `ShellMesh.element_quality`, `run_mesh_health` (Figure V3.1) |
| 22 | [Published planforms](blade/22_published_planforms/) | windIO lofts against their files; needs the private catalogue (Figure V5.1) |
| 23 | [Trailing-edge shapes](blade/23_trailing_edge_shapes/) | `trailing_edge="medial"`, `TrailingEdgeMeasures.structure_shape` (Figure R6.2) |
| 24 | [Section solid mesh](blade/24_section_solid_mesh/) | `mesh.section_solid_mesh` and its checks |
| 25 | [Layered solid mesh](blade/25_layered_solid_mesh/) | `mesh.layered_solid_mesh` on the shell mesh, across a web end |
| 26 | [Trailing-edge mesh sections](blade/26_trailing_edge_mesh_sections/) | `mesh.probe_mesh` on a `trailing_edge="medial"` mesh |
| 27 | [Solid mesh on the field](blade/27_solid_mesh_on_the_field/) | `LayeredSolidMesh.node_velocities`, `span_rates`, `mesh.write_solid_vtu` |
| 28 | [Blade field and probe](blade/28_blade_field_probe/) | `BladeField`, `probe`, `SectionJet` (Figure R11.1) |
| 29 | [Curved-axis sections](blade/29_curved_axis_sections/) | `probe(field, s, plane="normal")`, `reference_axis` (Figure R11.2) |
| 30 | [Design derivatives](blade/30_design_derivatives/) | `field.derivative`, `jet_covariance`, `node_position_jacobian`, `morph_mesh`, `shell_karhunen_loeve` (Figure R13.1) |
| 31 | [Topology along the span](blade/31_topology_along_the_span/) | `topology_events`, `topology_signature`, `blade_skeleton`, `joint_angles` (Figure R11.3) |
| 32 | [Fibre paths](blade/32_fibre_paths/) | `geodesic_path`, `fixed_angle_path`, `PartitionPatch.tensors`, `BladeField.fibre_direction` (Figure R8.2) |
| 33 | [Provenance and archive](blade/33_provenance_and_archive/) | `Provenance`, `read_provenance`, `emit_event`, `Tolerances`, `archive.save`, `archive.load` |
| 34 | [Shell mesh outputs](blade/34_shell_mesh_outputs/) | `quadratic_shell_mesh`, `node_records`, `reference_frames`, `write_vtu`, `read_vtu_arrays`, `node_position_covariance` |
| 35 | [Manufactured and independent](blade/35_manufactured_and_independent/) | `BladeField.point`, `SectionJet.rates`, `SectionJet.integrals`, `field.derivative`, `SectionJet.regions` (V7) |
| 36 | [Ply drops in the solid](blade/36_ply_drops_in_the_solid/) | `mesh.layered_solid_mesh(..., layers=)`, `mesh.SpanLayer` |
| 37 | [The end of a web in the solid](blade/37_web_end_in_the_solid/) | `mesh.layered_solid_mesh` across the end of a web, the event on the provenance record |

### section

| # | Example | Main API |
|---|---|---|
| 01 | [Layout catalogue](section/01_layout_catalogue/) | `SYSTEM_TYPE_KEYS`, `resolve_system_type` |
| 02 | [Section properties](section/02_section_properties/) | `SectionGeometry(spec, SectionOptions(outputs=("properties",)))` |
| 03 | [Mid-surface and cells](section/03_mid_surface_and_cells/) | `SectionCut.walls`, `cells`, `mid_surface()` |
| 04 | [Layout construction](section/04_layout_construction/) | catalogue, wall fields, web axes and anchoring (Figure R5.1) |
| 05 | [Mid-surfaces and cells](section/05_midsurfaces_cells/) | skin mid ring, web feet, cap eccentricity, cells (Figure R6.1) |
| 06 | [Feasibility checks](section/06_feasibility_checks/) | floors, web drops, step-down, cap clamp and run-out (Figure R10.1) |

Teaching: [section/teaching/](section/teaching/) (`01_first_station` … `06_consumer_seams`).

### structure

| # | Example | Main API |
|---|---|---|
| 01 | [Transverse rib](structure/01_transverse_rib/) | `TransverseMember`, `ShellGraph.faces` |
| 02 | [Partial-span stringer](structure/02_partial_span_stringer/) | `Stringer`, `ShellGraph.branches` |
| 03 | [Assemble box beam](structure/03_assemble_box_beam/) | `assemble`, `WallContribution` |
| 04 | [Partition rib faces](structure/04_partition_rib_faces/) | rib cells of `mesh.shell_mesh`, `partition_edge_curve` |
| 05 | [Layer extents](structure/05_layer_extents/) | `LayerExtent`, `SubPartition`, `assign_layer_extents`, `apply_layer_extents`, `point_layers` |

### sdf

| # | Example | Main API |
|---|---|---|
| 01 | [Signed distances and CSG](sdf/01_signed_distance_csg/) | `sdf`, `SDFGrid`, `integration` |
| 02 | [Feature field loft](sdf/02_feature_field_loft/) | `LoftedPolygonSDF`, `TagNode`, `GeometrySolver` |
| 03 | [Distance and CSG](sdf/03_distance_and_csg/) | primitives, CSG bounds, smooth union, Newton (Figure R4.1) |

### frames

| # | Example | Main API |
|---|---|---|
| 01 | [Frames and twist](frames/01_frames_and_twist/) | `frames` |
| 02 | [Frame triad](frames/02_frame_triad/) | `frames`, Figure R1.1 |
| 03 | [Rotations and typed tensors](frames/03_rotations_and_typed_tensors/) | `so3_exp`, `so3_log`, `interpolate_frames`, `screw_between`, `SectionJet.rates`, `TypedTensors`, `typed_field` (Figure R12.1) |

### catalogue

| # | Example | Main API |
|---|---|---|
| 01 | [Web-count cascade](catalogue/01_web_count_cascade/) | `step_down_cascade` |

### contract

| # | Example | Main API |
|---|---|---|
| 01 | [Three products](contract/01_three_products_dtos/) | `ShellMidlineStrip`, `CellWallLoop` |

### extract

| # | Example | Main API |
|---|---|---|
| 01 | [Zero loops](extract/01_zero_loops_and_features/) | `extract_zero_loops`, `feature_curve` |

### integration

| # | Example | Main API |
|---|---|---|
| 01 | [Quadtree vs shoelace](integration/01_quadtree_vs_shoelace/) | `ring_sums_S`, `section_properties_from_quadtree` |
| 02 | [Property quadrature](integration/02_property_quadrature/) | `section_properties_S`, `section_properties_from_quadtree` (Figure R7.1) |
| 03 | [Section convergence](integration/03_section_convergence/) | area and boundary methods under refinement (V2) |

## Running

```bash
pip install -e ".[dev]"
python examples/section/01_layout_catalogue/layout_catalogue.py
python scripts/run_examples.py
```

Each numbered script writes figures into its own `figures/` folder. A PNG is
rewritten only when more than 0.5 % of its pixels change
(`plotting.figure_io.write_png`; set `IGK_WRITE_FIGURES=always` to force it).
Font rendering still differs between machines and Matplotlib versions, by more
than that on some figures, so commit regenerated PNGs only when the example's
subject changed. Mesh exports (`*.stl`, `*.obj`, `*.vtk`) are not committed.

Bulk headless run: `python scripts/run_examples.py` (CI uses `--smoke` for
`blade/09`; `python scripts/run_examples.py --full` draws every catalogue key).
Gallery artefact commands: [demos/section/ARTIFACTS.md](demos/section/ARTIFACTS.md).
Golden numbers (not figures): `python scripts/snapshots.py`.

On-ramp: [section/teaching](section/teaching/) (`01`–`05`) → [blade/01](blade/01_loft_and_cut/) →
[section/03](section/03_mid_surface_and_cells/) (conformal skin-mid graph) →
[blade/02](blade/02_web_placement/) → [section/teaching/06](section/teaching/06_consumer_seams.py) →
[blade/10](blade/10_loft_oracles/) →
[structure/03](structure/03_assemble_box_beam/) → [extract/01](extract/01_zero_loops_and_features/) →
[blade/09](blade/09_blade_concepts/) → [blade/14](blade/14_geometric_centroid/) → [blade/22](blade/22_published_planforms/) → [demos](demos/).

## Layout

```
examples/
├── README.md
├── _shared/              plot style for numbered examples
├── blade/ NN_*/
├── section/ NN_*/ and teaching/
├── structure/ NN_*/
├── sdf/ NN_*/
├── frames/ NN_*/
├── catalogue/ NN_*/
├── contract/ NN_*/
├── extract/ NN_*/
├── integration/ NN_*/
└── demos/                gallery
```
