# blade examples

Span loft, airfoils, queries, catalogue concepts, published blades, shell and solid meshes.

↑ [examples](../README.md) · [docs/blade](../../docs/u/U7_packages/blade.md)

| # | Folder | API |
|---|---|---|
| 01 | [01_loft_and_cut](01_loft_and_cut/) | `BladeGeometry`, `section_at` |
| 02 | [02_web_placement](02_web_placement/) | `web_positions`, `dropped_webs` |
| 03 | [03_airfoils_and_root_transition](03_airfoils_and_root_transition/) | `Airfoil`, `Station` |
| 04 | [04_airfoil_families](04_airfoil_families/) | CST, t/c family |
| 05 | [05_span_laws](05_span_laws/) | linear `TableLaw`, `PlyDrop` ramps |
| 06 | [06_blade_queries](06_blade_queries/) | `thickness_at`, `query`, `write_oml`, `validate` |
| 07 | [07_mid_surfaces](07_mid_surfaces/) | `write_mid_surfaces` |
| 08 | moved to the private data repository's worked examples | windIO (needs `[reference]` / catalogue) |
| 09 | [09_blade_concepts](09_blade_concepts/) | `BladeConcept` on a made-up planform |
| 10 | [10_loft_oracles](10_loft_oracles/) | `oml_sdf`, `wall_mid_sdf`, `wall_meta` |
| 13 | [13_planform_csv_roundtrip](13_planform_csv_roundtrip/) | `read_planform_csv`, `write_windio` |
| 14 | [14_geometric_centroid](14_geometric_centroid/) | wall geometric centroid (shoelace / strip / quadtree) |
| 15 | [15_shell_mesh](15_shell_mesh/) | `mesh.shell_mesh`, `mesh.write_mesh_tables`: all-quad skin and webs, polygon ribs and tip |
| 16 | [16_bottleneck_splits](16_bottleneck_splits/) | shell, figure, quadtree, and station/strip timings |
| 17 | [17_aerofoil_construction](17_aerofoil_construction/) | `Airfoil.naca4`, `naca5`, `naca6`, `cst`: Figure R2.1 and checks of R2 |
| 18 | [18_pchip_span_laws](18_pchip_span_laws/) | `PchipLaw`, `check_pchip_sampling`, airfoil morph: Figure R3.1 and checks of R3 |
| 19 | [19_loft_checks](19_loft_checks/) | `section_at`, `PartitionPatch`: Figure R8.1 and checks of R8 |
| 20 | [20_shell_mesh_checks](20_shell_mesh_checks/) | `mesh.shell_mesh` with its R9 invariants: Figure R9.1 and checks of R9 |
| 21 | [21_mesh_refinement](21_mesh_refinement/) | `mesh.shell_mesh(h=...)`, `ShellMesh.element_quality`, `mesh.run_mesh_health`: Figure V3.1, the shell mesh under refinement |
| 22 | [22_published_planforms](22_published_planforms/) | windIO lofts against their files (needs the catalogue): Figure V5.1 |
| 23 | [23_trailing_edge_shapes](23_trailing_edge_shapes/) | `trailing_edge="medial"`, `TrailingEdgeMeasures.structure_shape`: Figure R6.2, every regime against the exact solid |
| 24 | [24_section_solid_mesh](24_section_solid_mesh/) | `mesh.section_solid_mesh`: the partition-conformal solid mesh of a section, with its checks |
| 25 | [25_layered_solid_mesh](25_layered_solid_mesh/) | `mesh.layered_solid_mesh`: the layered solid of a span chunk on the shell mesh, across a web end, and a refusal |
| 26 | [26_trailing_edge_mesh_sections](26_trailing_edge_mesh_sections/) | `probe_mesh` on a `trailing_edge="medial"` mesh: the mesh section over the outer mould line at every trailing edge, and through the closure-to-bond changeover |
| 27 | [27_solid_mesh_on_the_field](27_solid_mesh_on_the_field/) | `LayeredSolidMesh.node_velocities`, `span_rates` and `mesh.write_solid_vtu`: design velocities, span rates and a VTU file of a layered solid |
| 28 | [28_blade_field_probe](28_blade_field_probe/) | `BladeField`, `probe`, `SectionJet`: Figure R11.1, the field's refinement and the jet's integrals |
| 29 | [29_curved_axis_sections](29_curved_axis_sections/) | `probe(..., plane="normal")`, `reference_axis`: Figure R11.2, sections normal to a prebent axis |
| 30 | [30_design_derivatives](30_design_derivatives/) | `field.derivative`, `jet_covariance`, `node_position_jacobian`, `shell_karhunen_loeve`: Figure R13.1, derivatives with Richardson errors, covariance and random fields |
| 31 | [31_topology_along_the_span](31_topology_along_the_span/) | `topology_events`, `blade_skeleton`, `joint_angles`: Figure R11.3, events, skeleton curves and web-foot dihedrals along the span |
| 32 | [32_fibre_paths](32_fibre_paths/) | `geodesic_path`, `fixed_angle_path`, `PartitionPatch.tensors`, `fibre_direction`: Figure R8.2, geodesics, steering and the Darboux frame |
| 33 | [33_provenance_and_archive](33_provenance_and_archive/) | `read_provenance`, `Tolerances`, `archive.save`, `archive.load`: records, events and the `.igk` round trip |
| 34 | [34_shell_mesh_outputs](34_shell_mesh_outputs/) | `quadratic_shell_mesh`, `node_records`, `reference_frames`, `write_vtu`, `node_position_covariance`: curved elements, node frames, VTU and node scatter |
| 35 | [35_manufactured_and_independent](35_manufactured_and_independent/) | `BladeField`, `SectionJet.regions`: V7, a self-similar blade known in closed form and regions against a NumPy integrator |
| 36 | [36_ply_drops_in_the_solid](36_ply_drops_in_the_solid/) | `mesh.layered_solid_mesh(..., layers=)` with `SpanLayer`: plies of the skin, the caps and the webs that stop along the span |
| 37 | [37_web_end_in_the_solid](37_web_end_in_the_solid/) | `mesh.layered_solid_mesh` across the end of a web: both sections on one set of lines at the event's station, the caps' volumes either side |
