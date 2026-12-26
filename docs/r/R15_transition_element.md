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

### 3.5 The quadratic element

The quadratic element has ten nodes: the five of (R15.1) and the middles of its five
sides, numbered 5 to 9 on the sides 0-1, 1-2, 2-3, 3-4 and 4-0. It is the
eight-node quadrilateral on the four corners, whose middle node of the wide side is
node 1, with one more function on each half of that side. With $Q_i$ the
eight-node quadrilateral's functions and $b_5$, $b_6$ the quadratic bubbles of the
two halves,

$$
b_5(\xi) = \begin{cases} -4\xi(1+\xi), & \xi < 0 \\ 0, & \xi \ge 0 \end{cases}
\qquad
b_6(\xi) = \begin{cases} 0, & \xi < 0 \\ 4\xi(1-\xi), & \xi \ge 0 \end{cases}
$$

$$
N_j = \tfrac12\, b_j(\xi)\,(1-\eta) \quad (j = 5, 6), \qquad
N_i = Q_i - Q_i(\mathbf{p}_5)\,N_5 - Q_i(\mathbf{p}_6)\,N_6 \quad \text{otherwise},
\tag{R15.5}
$$

where $\mathbf{p}_5 = (-\tfrac12, -1)$ and $\mathbf{p}_6 = (\tfrac12, -1)$ are the
new nodes. Only $Q_0$, $Q_1$ and $Q_2$ are not zero there, with values
$(\tfrac38, -\tfrac18)$, $(\tfrac34, \tfrac34)$ and $(-\tfrac18, \tfrac38)$. The
functions are one at their node and zero at the others, and since the $Q_i$
reproduce every quadratic field and each bubble is zero at every node but its own,
so do the $N_i$. On the wide side only its five nodes act, and each half is the
three-node quadratic edge of the element beside it; the other three sides are the
eight-node quadrilateral's. The element is continuous and piecewise polynomial with
the crease of (R15.1) on $\xi = 0$, where its Jacobian has a jump.

### 3.6 The quadratic prism

Under the element a quadratic solid holds a prism of 25 nodes in each row of the
wall: the five corners of the row's inner face (0 to 4) and of its outer face
(5 to 9), the five side middles of each face (10 to 14, 15 to 19) and the middles
of the five edges through the row (20 to 24). It is the twenty-node hexahedron on
the corners 0, 2, 3, 4 of both faces, whose middle nodes of the wide sides are
nodes 1 and 6, with five more functions: a bubble on each half of each wide side
and the edge through the row at node 1,

$$
N_{10,11}^{\mp} = \tfrac14\, b_{5,6}(\xi)\,(1-\eta)\,(1 \mp \zeta), \qquad
N_{21} = \tfrac12\,(1-|\xi|)\,(1-\eta)\,(1-\zeta^2),
\tag{R15.6}
$$

and every other function is the hexahedron's less its values at those five nodes
times their functions, as in (R15.5). On the face $\eta = -1$, the wide station,
each half then carries exactly the eight-node face of the twenty-node hexahedron
beside it, so the prism conforms with the two hexahedra there as with the one on
each of its other faces. Corner nodes are the linear prism's, so its validity at
the corners is that of (R15.2).

For both quadratic elements the Jacobian is a polynomial of degree at most five in
each coordinate within a half, so three Gauss points a direction in each half are
exact:

$$
V = \sum_{h=1}^{2}\sum_{g=1}^{27} \tfrac12\, w_g\,\det J(\xi_{hg}, \eta_{hg}, \zeta_{hg}).
\tag{R15.7}
$$

The solid makes the quadratic prism from the same two elements as the linear one,
with their mid-side nodes; the node on the middle of the edge they shared lies
inside the prism's face and is no node of the mesh.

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
| (R15.5) | `mesh.elements.pentaq10_shape`, `PENTAQ10_NODES` |
| (R15.6) | `mesh.elements.penta25_shape`, `PENTA25_NODES`; `mesh.solid.layered._join_prisms` |
| (R15.7) | `mesh.elements.pentaq10_rule`, `penta25_rule`; `LayeredSolidMesh.volumes` |

## 6. Limits

1. **The quadratic shell element is defined, not yet meshed.** (R15.5) is the form
   the quadratic prism's faces carry; the quadratic shell mesh does not yet make
   ten-node elements. The validity check of a quadratic prism is that of its
   corners (R15.2); a mid-side node far off its edge's middle is not tested.
2. **A core's face.** A core beside a prism has two wedges on the prism's inner
   face, one with an edge shut (`LayeredSolidMesh.collapsed`). They share its five
   nodes, but split the face into a triangle and a quadrilateral where the prism
   creases it along $\xi = 0$: the two surfaces differ by the sliver between those
   two splits, which is zero where the five nodes are in a plane.
3. **A row with no hexahedron beside the wedge** in the same layer and sub-layer
   keeps its wedge.
4. **Drawing.** VTK's pentagonal prism (cell type 15) interpolates in its own way,
   so a picture is right at the nodes and approximate inside the element. VTK has
   no quadratic pentagonal prism: a 25-node prism is drawn by its ten corners.

## 7. Verification

| Result | Check | Test |
|---|---|---|
| (R15.1) | one at its node and zero at the others; sum to one, reproduce $\xi$ and $\eta$ and their unit gradients to $10^{-15}$; linear between the nodes of the wide side, a quadrilateral's on the others; derivatives against central differences | `tests/mesh/test_transition_element.py` |
| (R15.2), (R15.3) | the area of a trapezium whose edge node is off the middle, by the rule and by the two halves, to $10^{-14}$; the Jacobian at the edge node is the half base times the height | `test_the_rule_gives_the_area_with_the_edge_node_anywhere_on_its_side`, `test_the_jacobian_is_positive_at_the_edge_node_where_a_pentagons_is_zero` |
| (R15.4) | the volume of the prism on that trapezium to $10^{-14}$; on a tapered box spar meshed at 25 mm with the shell's five-node elements the wall is hexahedra and prisms but for the trailing edge's wedges, every Jacobian positive, no face used more than twice, caps and webs within $2\times10^{-3}$ of their sections' volumes | `test_the_prism_is_the_element_through_a_row`; `tests/mesh/test_layered_solid_mesh.py::test_the_wall_under_a_five_node_shell_element_is_prisms` |
| (R15.5), (R15.6) | one at its node and zero at the others to $10^{-14}$; every quadratic field and its gradient reproduced at 40 points to $10^{-11}$; each half of the wide side is a three-node edge, and each half of the prism's wide face the eight-node face of a twenty-node hexahedron, to $10^{-14}$; derivatives against central differences | `tests/mesh/test_transition_element.py` |
| (R15.7) | the area of a curved ten-node element against its boundary's (Green) to $10^{-6}$ (the boundary's sampling), and the volume of its prism | `test_the_quadratic_rules_give_the_measure_of_a_curved_element` |
| (R15.6) in the solid | the tapered box spar of (R15.4) with quadratic elements: a 25-node prism wherever the linear mesh has a ten-node one, the wall's wedges only the trailing edge's, every node used, every prism edge shared with a hexahedron carries that hexahedron's mid-side node, caps and webs within $2\times10^{-3}$ of the linear mesh's volumes | `tests/mesh/test_layered_solid_mesh.py::test_the_quadratic_wall_under_a_five_node_shell_element_is_quadratic_prisms` |

## 8. References

The transition element is that of {cite:t}`gupta1978`. The quadratic forms of
Sections 3.5 and 3.6 are built here in the same way, by adding a function for each
node on the divided side to the element without it.
