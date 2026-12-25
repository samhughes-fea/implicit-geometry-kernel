# 0055. A mesh node moves with the surfaces it lies on

*Asked for by the maintainer on 2026-12-23 and accepted with the plan of that day
("happy to go with your recommendations on the best long term structure", 2026-12-25).
Proposed in this record; accepted when its pull request merges. Amends
[0045](0045-design-derivatives-of-the-field.md) and extends
[0038](0038-mesh-nodes-carry-their-parameters.md) and
[0048](0048-exact-decisions-accurate-constructions-no-masking.md) item 4. Plan rows LV6a
to LV8.*

**Decision.** The design velocity of a mesh node has two parts, kept apart on one
object, `NodeVelocity`:

1. **The geometric part** is the least motion that keeps the node on every surface and
   every moving partition line it lies on. Each constraint gives one row: a surface
   gives its unit normal at the node's parameters and its normal speed
   `V = n · dX/dp` there; a partition line that moves within its surface (a cap edge, a
   web's free end, a ply-drop line) gives its in-surface conormal and the line's end
   velocity. With the rows stacked as `N` and `V`, the geometric velocity is
   `v = N⁺ V = Nᵀ (N Nᵀ)⁻¹ V`: every row holds exactly and nothing moves along the free
   directions. A node inside a face has one row (`v = V n`), a node on a web-skin joint,
   a sharp trailing edge or a moving partition line has two, and a corner where a rib,
   a web and the skin meet has three.
2. **The gauge part** is a tangential motion that says how the mesh slides over the
   surface. It carries no geometry and is always named. The first gauge, `"fixed_t"`,
   is the mesh motion at fixed `t` that `node_jacobian` gives today, minus the
   geometric part. Other gauges (a harmonic extension from the partition lines) can be
   added without a new interface.

**The rank comes from data.** Which rows a node has is read from the mesh skeleton
(`ShellMesh.skeleton`, its junctions and corners), never from the numerical rank of
the normals (0048 item 1). A seam (`ring_start`) is not a constraint.

**Conditioning is reported, not thresholded.** Every node carries `κ`, the condition
number of `N Nᵀ`. A node gets a named event when its propagated relative error, `κ`
times the relative Richardson error of `V` (R13.7), exceeds `Tolerances.fidelity`.
There is no regulariser and no fixed angle.

**Why.** Node velocities today are central differences of the mesh moved at fixed
`(station, t)` (`mesh.node_jacobian`, decision 0045). The tangential part of that motion
is set by the mesher's choice of `t`, which V8 lists as not smooth in design
parameters, and nothing combines the motions of the two or three surfaces that meet at
a joint or a corner. The geometric part is what a shape derivative needs (Hadamard's
formula reads only the normal speed; Sokolowski and Zolésio 1992, R0 bibliography), and
it is the same for every mesh size because it is computed at the node's parameters.
Solving for a node that lies on several surfaces from their normals follows Ju et al.
2002 (R0 bibliography). Keeping the gauge as a named part means the parametrisation is
never read as geometry, and a mesh morph still has the full motion it needs.

**Measured on main (755210a, 2026-12-23).** All 40 catalogue layouts mesh. Web-skin
joints meet at 64.9 degrees or more (median 84.3); the smallest crease of any kind is
skin to trailing-edge bond, 7.2 degrees, `κ` about 63. On `2D-F-LC-0R`, 86 of 2,419
nodes carry no parameter record: 81 on the trailing-edge bond and 5 inside the tip
closure.

**Follows.**

- LV6a: every node carries a parameter record. Trailing-edge bond nodes get their host
  (the bond) and arc across it; tip-closure and rib interior nodes get barycentric
  coordinates on their ring. The closure check of 0038 is extended to every node.
- LV6: `mesh.node_velocity(mesh, derivative)` for shell meshes, returning
  `NodeVelocity(geometric, gauge, rank, condition, events)`; `node_jacobian` becomes
  geometric plus the `"fixed_t"` gauge, read from the same object. A new section of
  R13.
- LV7: checks in V2 (face nodes against the normal part of `node_jacobian`, joint and
  corner rows to round-off, the joint line against an independent intersection, mesh
  independence, the area derivative by Hadamard, conditioning of two planes); the V8
  row on sliding `t` closed for node velocities; a worked example.
- LV8: the same for the section and layered solid meshes; `node_position_covariance`
  can take the geometric part.
- Additive throughout: no existing result changes and the golden numbers do not move.
