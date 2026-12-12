# 0038. Mesh nodes are images of parameters and carry them

*Accepted by the maintainer on 2026-12-12 (issue #282, PR #283).*

**Decision.** Every skin and web node of the shell mesh is `X` at a parameter point:
its partition, a span station of the mesh, and its arc position `a` (decision 0037) on
that partition's mid-line there. `ShellMesh` carries those parameters beside the node
positions, so a node, a mid-side node or a transferred field is found from its
parameters, never by a search. Fibre directions are evaluated the same way, at a
node's parameters, from the angle rule a ply book hands in with the ply's extent; the
kernel holds no default angle of its own (`SCOPE.md`).

**Why.** `ShellMesh` stores positions only. `quadratic_shell_mesh` recomputes each
corner's `t` to place mid-side nodes on the patch ([0021](0021-curved-second-order-shell-mesh.md)),
and a consumer that wants the surface frame or curvature at a node has to project it back onto
the surface. Stored parameters make the mesh an exact image of the geometry, checkable
node by node.

**Follows.**
- Closure check in `tests/canonical/test_mesh_node_parameters.py`: every skin and web
  node lies on a mesh station and on its partition's mid-line there, to round-off. It
  recovers the parameters today and passes on 0.9.11.
- Code (after acceptance): parameter arrays on `ShellMesh` (additive), filled by the
  partition mesher; the check then compares stored and recovered parameters.
