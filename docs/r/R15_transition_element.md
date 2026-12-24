# R15 · The five-node transition element and its prism

## 1. Problem

Where a strip of the shell mesh changes its column count by one between two
stations (`shell_mesh(..., transitions="pentagon")`), one element of the bay has
three nodes on one station and two on the next. `mesh.layered_solid_mesh` puts one
ten-node prism under it in each row of the wall. This document defines both
elements: their reference shape, shape functions, validity and quadrature, so that
the shell mesh, the solid mesh and a solver that reads them agree
([decision 0048](../decisions/0048-exact-decisions-accurate-constructions-no-masking.md)).

## 2. Definitions and assumptions

- The element's nodes run round it with the surface's normal. Its **wide side**
  holds three nodes, all on one station; the **narrow side** holds two, on the
  neighbouring station. Reference numbering starts on the wide side: nodes 0, 1, 2
  along it, then 3 and 4 back along the narrow side.
- In the surface's own parameters (arc, span) a station is a straight line, so
  nodes 0, 1 and 2 are in line there: the element is a quadrilateral with a node
  on one edge, not a shape with five corners. A formulation on a regular pentagon
  (Wachspress coordinates) has a Jacobian of zero at node 1 on this geometry and
  is not used.
- Reference element: the square $[-1, 1]^2$ in $(\xi, \eta)$ with nodes at
  $(-1,-1)$, $(0,-1)$, $(1,-1)$, $(1,1)$, $(-1,1)$. Node 1 need not be midway
  between nodes 0 and 2 in space.

## 3. Derivation

### 3.1 Shape functions

The element is a bilinear quadrilateral with one more function for the node on
its edge, the transition element of {cite:t}`gupta1978`:

$$
N_1 = \tfrac12 (1 - |\xi|)(1 - \eta), \qquad
N_0 = \tfrac14 (1 - \xi)(1 - \eta) - \tfrac12 N_1, \qquad
N_2 = \tfrac14 (1 + \xi)(1 - \eta) - \tfrac12 N_1,
$$

$$
N_3 = \tfrac14 (1 + \xi)(1 + \eta), \qquad N_4 = \tfrac14 (1 - \xi)(1 + \eta).
\tag{R15.1}
$$

Each is one at its node and zero at the others. They sum to one, and
$\sum_i N_i\,\xi_i = \xi$, $\sum_i N_i\,\eta_i = \eta$, because $N_1$ is taken from
its two neighbours in equal halves and node 1 is at their middle: a linear field is
reproduced exactly, which is the condition of the patch test. On the wide side the
field is linear from node 0 to node 1 and from node 1 to node 2, so the element
matches the two bilinear quadrilaterals beside it there; on its other three sides
it is a bilinear quadrilateral.

### 3.2 Validity

The functions are bilinear on each half $\xi < 0$ and $\xi > 0$. On the half
$\xi < 0$ the map $\mathbf{x} = \sum_i N_i \mathbf{x}_i$ is the bilinear map of the
quadrilateral $(\mathbf{x}_0, \mathbf{x}_1, \mathbf{m}, \mathbf{x}_4)$, and on the
other half that of $(\mathbf{x}_1, \mathbf{x}_2, \mathbf{x}_3, \mathbf{m})$, with

$$
\mathbf{m} = \tfrac12 (\mathbf{x}_3 + \mathbf{x}_4)
\tag{R15.2}
$$

the middle of the narrow side, since at $(0, 1)$ only $N_3$ and $N_4$ are not zero
and each is one half. The Jacobian of the element is therefore positive everywhere
exactly when both of those quadrilaterals are valid. At node 1 it is the cross
product of the half edge and the line to $\mathbf{m}$, which is not zero with the
three wide nodes in line.

### 3.3 Quadrature

Each half is a bilinear quadrilateral on a reference rectangle of half the width.
Two by two Gauss points on each half (eight points, each of weight one half)
integrate the Jacobian of a straight-sided element exactly:

$$
A = \sum_{h=1}^{2}\sum_{g=1}^{4} \tfrac12\,\det J(\xi_{hg}, \eta_{hg}).
\tag{R15.3}
$$

A single rule across $\xi = 0$ would integrate through the crease of $N_1$ and is
not exact.

### 3.4 The prism

Under the element the wall of the layered solid holds, in each row, the same five
nodes on the row's inner face (nodes 0 to 4) and on its outer face (5 to 9), with

$$
N_i^{\mp}(\xi, \eta, \zeta) = N_i(\xi, \eta)\,\tfrac12 (1 \mp \zeta), \qquad i = 0, \dots, 4.
\tag{R15.4}
$$

It is valid exactly when its two halves, the hexahedra on the quadrilaterals of
(R15.2) of both faces, are valid; its rule is (R15.3) times two Gauss points in
$\zeta$. The solid makes the prism from the two elements a column that ends leaves
in a row (R14 Section 3.5): the wedge between that column and the line it closes
onto, and the hexahedron on the column's other side. Their union has the prism's
ten nodes, and the prism's field is continuous across what was their shared face.

## 4. Algorithm

1. `penta5_order` finds the wide side from the five nodes' stations and gives the
   cyclic order that starts on it.
2. `_column_tracks` follows the shell's columns and closes the middle node's
   column toward the first node of the wide side.
3. `_build` records each wall wedge that closure makes, and `_join_prisms` joins
   it with the hexahedron that shares the ending column's face in the same row.

## 5. Implementation

| Result | Function |
|---|---|
| (R15.1) | `mesh.elements.penta5_shape`, `PENTA5_NODES`, `penta5_order` |
| (R15.2) | `mesh.elements.penta5_halves`, `penta10_halves`; `LayeredSolidMesh.min_jacobian` |
| (R15.3) | `mesh.elements.penta5_rule`, `penta10_rule`; `LayeredSolidMesh.volumes` |
| (R15.4) | `mesh.elements.penta10_shape`; `mesh.solid.layered._join_prisms` |

## 6. Limits

1. **Linear only.** There is no quadratic form. A quadratic solid on a shell with
   five-node elements keeps the wedge and the hexahedron (`Wedge15`, `Hex20`).
2. **A core's face.** A core beside a prism has two wedges on the prism's inner
   face, one with an edge shut (`LayeredSolidMesh.collapsed`). They share its five
   nodes, but split the face into a triangle and a quadrilateral where the prism
   creases it along $\xi = 0$: the two surfaces differ by the sliver between those
   two splits, which is zero where the five nodes are in a plane.
3. **A row with no hexahedron beside the wedge** in the same layer and sub-layer
   keeps its wedge.
4. **Drawing.** VTK's pentagonal prism (cell type 15) interpolates in its own way,
   so a picture is right at the nodes and approximate inside the element.

## 7. Verification

| Result | Check | Test |
|---|---|---|
| (R15.1) | one at its node and zero at the others; sum to one, reproduce $\xi$ and $\eta$ and their unit gradients to $10^{-15}$; linear between the nodes of the wide side, a quadrilateral's on the others; derivatives against central differences | `tests/mesh/test_transition_element.py` |
| (R15.2), (R15.3) | the area of a trapezium whose edge node is off the middle, by the rule and by the two halves, to $10^{-14}$; the Jacobian at the edge node is the half base times the height | `test_the_rule_gives_the_area_with_the_edge_node_anywhere_on_its_side`, `test_the_jacobian_is_positive_at_the_edge_node_where_a_pentagons_is_zero` |
| (R15.4) | the volume of the prism on that trapezium to $10^{-14}$; on a tapered box spar meshed at 25 mm with the shell's five-node elements the wall is hexahedra and prisms but for the trailing edge's wedges, every Jacobian positive, no face used more than twice, caps and webs within $2\times10^{-3}$ of their sections' volumes | `test_the_prism_is_the_element_through_a_row`; `tests/mesh/test_layered_solid_mesh.py::test_the_wall_under_a_five_node_shell_element_is_prisms` |

## 8. References

The transition element is that of {cite:t}`gupta1978`.
