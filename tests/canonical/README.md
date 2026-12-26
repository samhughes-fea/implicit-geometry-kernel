# tests/canonical

↑ [tests](../README.md) · [decisions](../../docs/decisions/README.md)

`pytest tests/canonical -q`

Closure checks for the kernel's canonical representations (decisions
0035 to 0040, issue #282; decisions 0041 to 0044, strict `xfail` until their plan rows land). Each module fixes one description of the geometry,
splits it into parts, and checks that the parts add back to the whole.

| Module | Decision | Checks |
|---|---|---|
| `test_twist_and_frames.py` | 0035 | Frame orthonormal with `d3` the tangent; Darboux vector equals the frame's rotation rate; B round trip; the frame's chord is the normal cut's and `k3` is minus the measured twist's rate (BG-100) |
| `test_through_thickness.py` | 0036 | Layers tile the wall; skin outer face on the mould line; eccentricity derived from the stack on mesh, cut and offset region; `layer_intervals` on mesh and cut agree |
| `test_wall_coordinate.py` | 0037 | Loop partitions tile the loop; `arc_intervals` tile it in point order; `t` and metric edges are derived from the arc coordinate |
| `test_mesh_node_parameters.py` | 0038 | Every shell node is the mid-line at a mesh station, and is rebuilt from its stored host and arc position |
| `test_topology_signature.py` | 0039 | Events from the root rebuild every station's signature; located events sit at the change |
| `test_trailing_edge_regions.py` | 0040 | One trailing-edge treatment per station, joined to the trailing-edge skins; the solid regions tile the section |
| `test_section_probe.py` | 0041 | The blade field equals the builder's cut at its stations and stays within `eps` of it between them (`BladeField`, CR7s); without refinement it does not; at a mesh station the mesh probe's points lie on the field's runs (CR11) |
| `test_section_regions.py` | 0042, 0056 | Regions union to the outer mould line; region areas add up, untwisted and twisted (passes since the SG-044 fix); hybrid and quadtree agree label by label; the members meeting in the material field (label ties) are the regions sharing an edge; the design rates of each region from the field by Hadamard equal those of the boundary method (LV5) |
| `test_member_records.py` | 0043 | `geo.members()` lists member records (strict `xfail`) |
| `test_span_position.py` | 0044 | Mesh frame `e1` is the projected axis tangent, on a straight and on a flapwise-bent axis (passes since #438) |
| `test_typed_tensors.py` | 0025, 0035 (plan CR14) | Vectors, pseudo-vectors, tensors and Voigt columns round-trip through every frame pair; cross products and tensor action commute with every map; every array of a declared output names its frame |
