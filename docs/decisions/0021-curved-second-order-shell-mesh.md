# 0021. The curved second-order shell mesh is an optional layer on the linear mesh

**Decision.** The kernel offers a curved second-order shell mesh,
`mesh.quadratic_shell_mesh(mesh, geo)`, built on a linear shell mesh: its corner
nodes, node ids, element order and per-element data are the linear mesh's, and
one mid-side node is added per element edge, shared by every element on it.
Skin and web quads become 8-node serendipity quads, rib and tip-closure
triangles 6-node triangles, in the S8R / Gmsh / VTK node order. A mid-side node
on a skin, web or stringer edge lies on its partition's smooth patch
([0017](0017-analytic-surface-derivatives.md)) at the mean (t, z) of its corners;
a junction edge uses the web's patch, whose end row is the junction. Where a
corner is off its partition's mid-line (many nodes of the ruled-strip mesh) the
node goes on the cut's mid-line instead. Rib and tip edges stay straight: they
lie in a station plane. Nine-node quads are not offered.

**Why.** A consumer kept its own station mesher only because the kernel's mesh
was linear (plan gap G20), and flat 4-node facets are too soft in torsion on
thick curved sections. Building the curved mesh on the linear one keeps one
mesher, one set of partitions and one skeleton: the corners, skeleton node ids
and region names are the same at either order, and the linear mesh stays the
default.

**Follows.** The linear mesh is unchanged and remains what `shell_mesh` returns.
`write_vtu` writes the curved mesh with VTK quadratic cells, and its provenance
carries `order = 2` and both digests. `scaled_jacobians` gives each curved
element's worst scaled Jacobian; every one must be positive.
