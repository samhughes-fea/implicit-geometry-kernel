# tests/canonical

↑ [tests](../README.md) · [decisions](../../docs/decisions/README.md)

`pytest tests/canonical -q`

Closure checks for the kernel's canonical representations (decisions
0035 to 0040, issue #282). Each module fixes one description of the geometry,
splits it into parts, and checks that the parts add back to the whole.

| Module | Decision | Checks |
|---|---|---|
| `test_twist_and_frames.py` | 0035 | Frame orthonormal with `d3` the tangent; Darboux vector equals the frame's rotation rate; B round trip; the frame's chord is the normal cut's and `k3` is minus the measured twist's rate (BG-100) |
| `test_through_thickness.py` | 0036 | Layers tile the wall; skin outer face on the mould line; eccentricity derived from the stack on mesh, cut and offset region; `layer_intervals` on mesh and cut agree |
| `test_wall_coordinate.py` | 0037 | Loop partitions tile the loop; `arc_intervals` tile it in point order; `t` and metric edges are derived from the arc coordinate |
| `test_mesh_node_parameters.py` | 0038 | Every shell node is the mid-line at a mesh station, and is rebuilt from its stored host and arc position |
| `test_topology_signature.py` | 0039 | Events from the root rebuild every station's signature; located events sit at the change |
| `test_trailing_edge_regions.py` | 0040 | One trailing-edge treatment per station, joined to the trailing-edge skins |
