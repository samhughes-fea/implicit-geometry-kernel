# 34 · What a shell mesh hands downstream

A shell solver reads more than nodes and elements. This example checks the
outputs a consumer takes from a `ShellMesh` of a two-station blade (NACA 0024 to
2412 over 4 m): curved second-order elements
([decision 0021](../../../docs/decisions/0021-curved-second-order-shell-mesh.md)),
per-node records with frames and curvatures
([decision 0038](../../../docs/decisions/0038-mesh-nodes-carry-their-parameters.md)),
material reference frames
([decision 0026](../../../docs/decisions/0026-transverse-members-take-the-twisted-chord.md)), the VTU file
with its provenance comment, and first-order node scatter from a tolerance on one
input (R9.22).

![Straight-edge sagitta against the chordal tolerance, mid-side offsets, node curvature and node scatter](figures/shell_mesh_outputs.png)

```bash
python examples/blade/34_shell_mesh_outputs/shell_mesh_outputs.py
```

The VTU file is written to a temporary folder and removed.

## Checks

| # | Result | Source | Value |
|---|---|---|---|
| 1 | Mid-side nodes of curved skin edges lie on the skin patch; straight edges are off it by the sagitta, held under the chordal tolerance (0.0015 of the chord at the edge's station) at any h | `quadratic_shell_mesh`, R9.4, R9.20 | mid-side ≤ 1e-16 m; straight ≤ 0.887 of the tolerance at h = 0.16 and 0.08 m |
| 2 | Node frames are orthonormal and right-handed, third axis along the patch normal | `node_records` | 6.7e-16; 1 − \|e3·n\| ≤ 2.4e-11 |
| 3 | On the suction cap, e1 is the span axis projected onto the tangent plane | `reference_frames` | 1.1e-16, no fallback nodes |
| 4 | Cell data and thickness read back unchanged; the file's comment carries a provenance record | `write_vtu`, `read_vtu_arrays` | equal |
| 5 | For one input of standard deviation sigma, each node's standard deviation is sigma \|dX/dp\| | `node_position_covariance` | sigma = 5 mm on `chord[1]`: up to 3.50 mm, error 4e-19 m |

↑ [blade examples](../README.md)
