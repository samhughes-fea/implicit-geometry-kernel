# R7 · Section properties by shoelace, quadtree and Green's-theorem integration

## 1. Problem

Each wall solid of a section (R5) has an area $A$, a centroid $(\bar X, \bar Y)$ and
second moments $I_{xx}$, $I_{yy}$, $I_{xy}$, as defined in (R1.17). The kernel
computes them in two ways:

- **Shoelace.** Green's theorem on the solid's boundary polygon. This is exact for
  the polygon.
- **Quadtree.** Quadrature of the solid's field $\phi$ over an adaptive quadtree.
  The error converges as the square of the smallest leaf.

The default "hybrid" backend uses the shoelace for the wall solids, whose polygons
the kernel builds, and the quadtree for regions that are known only as fields. This
document derives both rules and their errors, the leaf classes and the refinement
rule of the quadtree, and the reduction to the centroid.

There are two integration methods and four backends that choose between them. The
shoelace and the green backend are the same method, Green's theorem on a label's
boundary, taken on two boundaries: the polygon, or the smooth curves behind its edges
(Section 3.12). The quadtree and the grid are the same method, quadrature of $\phi$
over an area, on two meshes.

| Backend | Method | Boundary or mesh | Geometry it reads |
|---|---|---|---|
| `"hybrid"` (default) | Green's theorem (shoelace), then quadrature for the rest | Polygon edges; quadtree for residual labels | Constructive polygons; SDF for residual labels |
| `"green"` | Green's theorem, then quadrature for the rest | Smooth curves and straight cuts (R7.20); quadtree for residual labels | Constructive polygons with tagged edges; SDF for residual labels |
| `"quadtree"` | Quadrature | Adaptive quadtree (R7.9)–(R7.12) | SDF |
| `"grid"` | Quadrature | Uniform grid, cell centres (debugging only) | SDF |

The two methods read two geometry sources, polygons and the SDF, built by separate
code. Decision [0042](../decisions/0042-section-regions-tile-the-section.md)
(proposed) makes both read one set of section regions and checks that they agree
label by label. SG-044 (#285) is a defect of that kind: the polygon route and the SDF
route read the flapwise cores' half-planes the opposite way round.

## 2. Definitions and assumptions

1. **Frame.** Coordinates $(X, Y)$ in the station frame S of [R1](R1_frames.md),
   with its origin on the pitch axis. In the code these are written $(x, y)$.
2. **Polygon.** A simple polygon with vertices $\mathbf{p}_i = (x_i, y_i)$,
   $i = 1, \dots, n$, closed by $\mathbf{p}_{n+1} = \mathbf{p}_1$, counter-clockwise.
   Its edge cross products are $c_i = x_i y_{i+1} - x_{i+1} y_i$.
3. **Raw moments** about the origin:
   $S_x = \int X\,\mathrm{d}A$, $S_y = \int Y\,\mathrm{d}A$,
   $S_{xx} = \int X^2\,\mathrm{d}A$, $S_{yy} = \int Y^2\,\mathrm{d}A$,
   $S_{xy} = \int XY\,\mathrm{d}A$. In the notation of (R1.17), $I_{xx} = S_{yy}$,
   $I_{yy} = S_{xx}$ and $I_{xy} = S_{xy}$ about the origin.
4. **Field.** $\phi$ is negative inside the solid and 1-Lipschitz, as in
   [R4](R4_sdf_csg.md).
5. **Quadtree.** Square leaves of side $w$ and diagonal $D = \sqrt2\,w$. The
   smallest side is $h$ (`min_cell_size`). Each leaf stores $\phi$ at its four
   corners, numbered counter-clockwise from the lower left, and at its centre.

## 3. Derivation

### 3.1 The shoelace rule

Join the origin to every edge of the polygon. Triangle $T_i = (\mathbf{0},
\mathbf{p}_i, \mathbf{p}_{i+1})$ has signed area $c_i/2$. It is positive where the
edge runs counter-clockwise about the origin and negative otherwise. Every point
of the polygon is covered with net weight one, so any integral over the polygon is
the signed sum over the triangles. For the area:

\begin{equation*}
A = \frac12 \sum_{i=1}^{n} c_i .
\tag{R7.1}
\end{equation*}

A polynomial integrated over a triangle with vertices $\mathbf{v}_0, \mathbf{v}_1,
\mathbf{v}_2$ is fixed by its vertex values. For degree two {cite:p}`pilkey2002`:

\begin{equation*}
\begin{gathered}
\int_T X\,\mathrm{d}A = \frac{A_T}{3}\sum_k x_k,
\qquad
\int_T X^2\,\mathrm{d}A = \frac{A_T}{6}\Big(\sum_k x_k^2 + \sum_{j<k} x_j x_k\Big),
\\
\int_T XY\,\mathrm{d}A = \frac{A_T}{12}\Big(2\sum_k x_k y_k + \sum_{j\ne k} x_j y_k\Big).
\end{gathered}
\tag{R7.2}
\end{equation*}

Put $\mathbf{v}_0 = \mathbf{0}$, $\mathbf{v}_1 = \mathbf{p}_i$, $\mathbf{v}_2 =
\mathbf{p}_{i+1}$ and $A_T = c_i/2$. Every term with $\mathbf{v}_0$ vanishes, and
summing over $i$ gives the first moments

\begin{equation*}
S_x = \frac16\sum_i (x_i + x_{i+1})\,c_i,
\qquad
S_y = \frac16\sum_i (y_i + y_{i+1})\,c_i ,
\tag{R7.3}
\end{equation*}

and the second moments

\begin{equation*}
\begin{gathered}
S_{xx} = \frac1{12}\sum_i \big(x_i^2 + x_i x_{i+1} + x_{i+1}^2\big)\,c_i,
\\
S_{yy} = \frac1{12}\sum_i \big(y_i^2 + y_i y_{i+1} + y_{i+1}^2\big)\,c_i ,
\end{gathered}
\tag{R7.4}
\end{equation*}

\begin{equation*}
S_{xy} = \frac1{24}\sum_i \big(x_i y_{i+1} + 2x_i y_i + 2x_{i+1}y_{i+1} + x_{i+1}y_i\big)\,c_i .
\tag{R7.5}
\end{equation*}

The integrands are polynomials, and the triangles are exact, so (R7.1)–(R7.5) are
exact for the polygon, with no quadrature error. The centroid is
$\bar X = S_x/A$, $\bar Y = S_y/A$.

### 3.2 Holes and parts

The rules are linear in the region. A polygon with holes $H_j$ integrates as the
outer ring minus each hole, where each hole's sums are taken counter-clockwise. A
multipolygon with parts $P_k$ integrates as the sum of its parts. Both hold for any
raw moment $M$ about a common origin:

\begin{equation*}
M(P \setminus \textstyle\bigcup_j H_j) = M(P) - \sum_j M(H_j),
\qquad
M\big(\textstyle\bigcup_k P_k\big) = \sum_k M(P_k) .
\tag{R7.6}
\end{equation*}

The moments must be summed about the common origin, not about each part's own
centroid. An earlier version shifted them through the combined centroid and lost
each part's offset ([SG-036](../d/D7_bug_log/section.md#sg-036)).

### 3.3 Reduction to the centroid

The centroidal moments follow from the parallel-axis relations (R1.24) solved for
S′:

\begin{equation*}
I'_{xx} = S_{yy} - A\bar Y^2,
\qquad
I'_{yy} = S_{xx} - A\bar X^2,
\qquad
I'_{xy} = S_{xy} - A\bar X\bar Y .
\tag{R7.7}
\end{equation*}

The radii of gyration are $r_x = \sqrt{I'_{xx}/A}$ and $r_y = \sqrt{I'_{yy}/A}$.
(R7.7) subtracts two nearly equal numbers when the centroid is far from the origin
against the section's size. The relative rounding error then grows by
$(\bar X^2 + \bar Y^2)/r^2$.

### 3.4 A polygon for a curved boundary

The shoelace is exact for the polygon, so its only error is the polygon's. A chord
of length $\ell$ across an arc of curvature $\kappa$ cuts off a segment of area
$\kappa\ell^3/12 + O(\ell^5)$. For a circle of radius $R$ sampled by an inscribed
$N$-gon, (R7.1) gives $\tfrac N2 R^2\sin(2\pi/N)$, so the relative deficit is

\begin{equation*}
1 - \frac{\sin(2\pi/N)}{2\pi/N} = \frac{2\pi^2}{3N^2} + O(N^{-4}) .
\tag{R7.8}
\end{equation*}

The error is second order in the vertex spacing. The aerofoil polygons of R2 are
sampled finely enough that this is the polygonisation error quoted there. The
offset polygons of R6 inherit it.

### 3.5 Interior leaves

A leaf with every corner and its centre inside ($\phi \le 0$) contributes its whole
rectangle $[x_0, x_1]\times[y_0, y_1]$. The integrals separate:

\begin{equation*}
\begin{gathered}
A = (x_1 - x_0)(y_1 - y_0),
\qquad
S_x = A\,\frac{x_0 + x_1}{2},
\\
S_{xx} = A\,\frac{x_0^2 + x_0x_1 + x_1^2}{3},
\\
S_{xy} = \frac{x_1^2 - x_0^2}{2}\cdot\frac{y_1^2 - y_0^2}{2}
= A\,\frac{(x_0 + x_1)(y_0 + y_1)}{4},
\end{gathered}
\tag{R7.9}
\end{equation*}

and likewise in $y$. Before #124 the kernel's product moment had a factor
$\tfrac12$ on the mixed terms $x_0y_1 + x_1y_0$
([IN-001](../d/D7_bug_log/integration.md#in-001), fixed); it now evaluates the factored
form, and a circle of radius 0.2 centred at $(0.2, 0.1)$ gives $I'_{xy}$ at
round-off.

### 3.6 Cut leaves

On a leaf whose corners change sign, the kernel approximates $\phi$ as linear along
each edge. The crossing on the edge from corner $a$ to corner $b$ is then at
(R4.30), $\mathbf{x} = \mathbf{p}_a + \phi_a/(\phi_a - \phi_b)\,(\mathbf{p}_b -
\mathbf{p}_a)$. The inside of the leaf is approximated by the polygon that walks
the corners in order, taking each inside corner and each edge crossing:

\begin{equation*}
Q = \big(\ \dots,\ \mathbf{p}_a\ [\text{if } \phi_a \le 0],\ \mathbf{x}_{ab}\ [\text{if } \operatorname{sign}\phi_a \ne \operatorname{sign}\phi_b],\ \dots\big) .
\tag{R7.10}
\end{equation*}

The leaf contributes the shoelace moments (R7.1)–(R7.5) of $Q$. If $\phi$ is linear
on the leaf, its zero set is a straight line through the two crossings, and $Q$ is
exactly the inside. In a saddle leaf (corners alternating in sign), $Q$ is one
hexagon that joins the two inside corners through the leaf. This is the joined case
of (R4.31), taken without testing the decider.

### 3.7 Leaf classes and refinement

From the corner values $\phi_{1..4}$ and the centre value $\phi_c$, each leaf falls
into one of four classes:

\begin{equation*}
\begin{array}{ll}
\text{exterior:} & \phi_{1..4} > 0,\ \phi_c > 0 \quad\Rightarrow\ \text{nothing},\\
\text{interior:} & \phi_{1..4} \le 0,\ \phi_c \le 0 \quad\Rightarrow\ \text{(R7.9)},\\
\text{cut:} & \text{otherwise, with corners of both signs} \quad\Rightarrow\ \text{(R7.10)},\\
\text{hollow:} & \phi_{1..4} > 0,\ \phi_c \le 0 \quad\Rightarrow\ \text{split up to 2 levels}.
\end{array}
\tag{R7.11}
\end{equation*}

A hollow leaf holds a feature thinner than the leaf, which no corner sees. It is
split into four, and the children are classified again, at most twice.

The tree is refined from square roots. A cell is split, until its side reaches $h$,
when its probes (corners, centre and edge midpoints, or 13 points with
`refine_probes="full"`) either change sign, or come within the band:

\begin{equation*}
\begin{gathered}
\min_{\text{probes}} |\phi| < b(D),
\\
b(D) =
\begin{cases}
\min(b_{\max},\ sD) & \text{filled solids},\\
sD + b_{\max} & \text{thin bands } (\texttt{thin\_band}),
\end{cases}
\end{gathered}
\tag{R7.12}
\end{equation*}

with $s$ = `refine_band_scale` (1.5) and $b_{\max}$ = `refine_band`. The probes form
a $3\times3$ lattice of spacing $w/2$, so every point of the cell is within $D/4$ of
a probe. If the cell holds a boundary point, then by the Lipschitz bound some probe
has $|\phi| \le D/4$. That probe triggers (R7.12) whenever $b(D) > D/4$. This always
holds for thin bands. For filled solids it holds once $D < 4b_{\max}$. Above that
size, the rule relies on a sign change between probes, and a feature narrower than
the probe spacing can be missed until the hollow test of (R7.11) catches it.

### 3.8 Convergence of the quadtree

Every cut leaf has side $h$ by (R7.12), and there are about $L/h$ of them along a
boundary of length $L$. Two errors arise on each:

- Interpolating a 1-Lipschitz field with curvature $\kappa$ moves each crossing by
  $O(\kappa h^2)$.
- The chord between the crossings cuts off $O(\kappa h^3)$ of area, by Section 3.4.

Summed over the cut leaves:

\begin{equation*}
\frac{|A_h - A|}{A} = O\!\left(\frac{\kappa L h^2}{A}\right),
\tag{R7.13}
\end{equation*}

and the same order holds for each moment. Interior leaves are exact by (R7.9). On a circle of radius 0.3, the area error falls from
$5.8\times10^{-4}$ at $h = 0.02$ to $8.8\times10^{-6}$ at $h = 0.0025$, a log-log
slope of 2.02.

### 3.9 The hybrid backend

The kernel builds every wall solid (skin, caps, webs, cores) as a polygon:

- offsets by the polygon buffer of R6, (R6.2);
- the caps' bands and the webs' strips by polygon intersection.

(R7.1)–(R7.7) are exact on those polygons. That leaves only the polygonisation error
(R7.8) of the aerofoil and of the offset joins. Regions defined only by a residual
field, the leading and trailing edge inserts, have no polygon and are integrated on
the quadtree:

\begin{equation*}
P(\text{label}) =
\begin{cases}
\text{(R7.1)–(R7.7), polygon} & \text{walls and cores},\\
\text{(R7.9)–(R7.12), quadtree} & \text{inserts, other labels}.
\end{cases}
\tag{R7.14}
\end{equation*}

At the default leaf size ($h = 0.0015c$), the two backends agree on the walls of a
2 m NACA 2418 section to about $10^{-3}$ in area, which is the quadtree's (R7.13).

### 3.10 Exact moments over smooth curves and the second-moment tensor

The polygon error (R7.8) is second order in the point spacing. A periodic C2 cubic
spline through the same points, parametrised by chord length $h_k$ per segment,
has knot second derivatives $M$ from the cyclic system

\begin{equation*}
h_{k-1}M_{k-1} + 2(h_{k-1} + h_k)M_k + h_k M_{k+1} = 6(\delta_k - \delta_{k-1}),
\qquad k = 0, \dots, n-1 \ (\text{indices mod } n),
\tag{R7.15}
\end{equation*}

and converges to a smooth boundary at fourth order. The loop is the section-curve
spline of (R4.32) (`sdf.SmoothCurve`, closed): where it turns by more than
`corner_deg` (30 degrees by default) at a point, such as a sharp trailing edge or a
cut corner, (R7.15) is replaced by one not-a-knot cubic run between each pair of
corners, so a corner stays a corner and the order holds up to it. Either way every
segment is a cubic. Green's theorem turns each
moment into a boundary integral; with the boundary anticlockwise and holes
clockwise,

\begin{equation*}
\begin{gathered}
A = \tfrac12\oint (x\,\mathrm{d}y - y\,\mathrm{d}x),
\quad
\textstyle\int x\,\mathrm{d}A = \oint \tfrac{x^2}{2}\mathrm{d}y,
\quad
\int y\,\mathrm{d}A = -\oint \tfrac{y^2}{2}\mathrm{d}x,
\\
\textstyle\int x^2\mathrm{d}A = \oint \tfrac{x^3}{3}\mathrm{d}y,
\quad
\int y^2\mathrm{d}A = -\oint \tfrac{y^3}{3}\mathrm{d}x,
\quad
\int xy\,\mathrm{d}A = \oint \tfrac{x^2 y}{2}\mathrm{d}y .
\end{gathered}
\tag{R7.16}
\end{equation*}

On a cubic segment each integrand is a polynomial of degree at most 11 in the
segment parameter, so six-point Gauss–Legendre is exact: the moments are those of
the spline region, with no quadrature error. Reduced to the centroid by (R7.7) they
form the symmetric tensor

\begin{equation*}
J = \int (\mathbf{r} - \mathbf{c})(\mathbf{r} - \mathbf{c})^{\mathsf T}\mathrm{d}A
= \begin{pmatrix} I_{yy} & I_{xy} \\ I_{xy} & I_{xx} \end{pmatrix}
= Q\,\Lambda\,Q^{\mathsf T},
\qquad
J' = Q_\theta^{\mathsf T} J\, Q_\theta ,
\tag{R7.17}
\end{equation*}

whose eigenvalues are the principal second moments and whose eigenvectors the
principal axes; turning the axes by $\theta$ is the congruence $J'$. For a thin wall
with mid-line $\mathbf{r}(s)$, thickness $t(s)$ and unit normal $\boldsymbol\nu$,

\begin{equation*}
J_{\mathrm{thin}} = \oint t\,(\mathbf{r} - \mathbf{c})(\mathbf{r} - \mathbf{c})^{\mathsf T}\mathrm{d}s
+ \oint \frac{t^3}{12}\,\boldsymbol\nu\boldsymbol\nu^{\mathsf T}\mathrm{d}s,
\qquad
J_{\mathrm{Bredt}} = \frac{4A_m^2}{\oint \mathrm{d}s/t},
\tag{R7.18}
\end{equation*}

with $A_m$ the area inside the mid-line; $J_{\mathrm{Bredt}}$ is the geometric torsion
constant of a homogeneous single cell, to be multiplied by a shear modulus downstream.
(R7.18) is the leading part of the strip integral of section 3.16, which is what the
kernel computes (`integration.thin_wall_integrals`); it leaves out the curvature term
of (R7.24).
On an ellipse with semi-axes 0.5 and 0.09 m the spline gives $I_{xx}$ within
$3.1\times10^{-5}$, $2.2\times10^{-6}$ and $1.4\times10^{-7}$ at 40, 80 and 160 points,
where the polygon is off by $8.2\times10^{-3}$, $2.1\times10^{-3}$ and $5.1\times10^{-4}$.

### 3.11 Shape sensitivities from the signed distance

When a region $\{\phi(\mathbf{x}; p) < 0\}$ moves with a parameter $p$ (a thickness, a
chord, a web position), the outward normal velocity of its boundary and the
derivative of any area integral are, by Hadamard's formula,

\begin{equation*}
V_n = -\frac{\partial\phi/\partial p}{|\nabla\phi|},
\qquad
\frac{\mathrm{d}}{\mathrm{d}p}\int_{\Omega(p)} f\,\mathrm{d}A = \oint_{\partial\Omega} f\,V_n\,\mathrm{d}s .
\tag{R7.19}
\end{equation*}

For an exact signed distance $|\nabla\phi| = 1$. `sdf.analysis.sensitivity.shape_velocity` takes
$\partial\phi/\partial p$ by a central difference of the field in $p$ at the boundary
points only, so nothing is remeshed. `integration.boundary.green.moment_sensitivity` applies
(R7.19) with $f = 1, x, y, x^2, y^2, xy$, and `tensor_sensitivity` carries the
result through the reduction (R7.7) to the derivatives of area, centroid and $J$.
On an ellipse $\mathrm{d}A/\mathrm{d}b = \pi a$ and $\mathrm{d}I_{xx}/\mathrm{d}b = 3\pi ab^2/4$
are met to $10^{-7}$; on a NACA 0018, against central differences in the thickness, to $10^{-6}$.

### 3.12 The green backend: clipped labels on their true curves

The hybrid backend's error is the polygon's (R7.8). The polygons of the walls and
cores are cut from one aerofoil polygon $P_0$ and its inward offsets $P_d$ (the
cavity at the skin depth, the caps' inner surface at skin plus cap depth) by
straight cuts: web faces, cap ends, the skin's leading and trailing edge splits.
Polygon Booleans keep the vertices they are given, so each edge of a label's ring
is one of three kinds. If both ends are consecutive vertices of one $P_d$, or lie
on one edge of it, the edge samples the parallel curve

\begin{equation*}
\mathbf X(s, d) = \mathbf c(s) - d\,\mathbf n(s),
\qquad
\frac{\partial\mathbf X}{\partial s} = \mathbf c'(s) - d\,\frac{\mathrm d\mathbf n}{\mathrm ds},
\qquad
\frac{\mathrm d\mathbf n}{\mathrm ds} = R_{-90^\circ}\,
\frac{\mathbf c''\,|\mathbf c'|^2 - \mathbf c'(\mathbf c'\cdot\mathbf c'')}{|\mathbf c'|^3},
\tag{R7.20}
\end{equation*}

of the section-curve spline $\mathbf c$ through $P_0$ (R7.15) with outward normal
$\mathbf n$, at the offset's nominal depth $d$; it is an **arc**. Every other edge is
a straight **cut**. A source edge is not an arc if its two ends' feet $s$ are more
than twice its chord apart (it crosses the trailing edge), if it ends at or runs
across a corner of $\mathbf c$ (where the polygon's mitre stands for the meeting of
two parallel curves), or if its parallel curve's mid-point lies nearer another part
of $\mathbf c$ than $d$ (past the offset's medial axis, at a closing trailing edge).
Each tagged vertex moves onto its curve, $\mathbf X(s, d)$, so neighbouring labels
share their cut ends exactly; zero-width spikes left by the Booleans are dropped.
(R7.16) is then summed over the arcs, split at the knots of $\mathbf c$ and
integrated with six-point Gauss on (R7.20), and over the cuts, exactly. The
offsets' mitre joins and the polygon's chords drop out, and only the cut ends stay
polygonal. A twisted section is tagged in the chord frame and every point turned by
the twist.

The spline's corner angle is 75 degrees here (30 for `SmoothCurve`'s default): a
NACA section sampled uniformly in $x$ turns at its leading-edge point by about 34
degrees at 161 points per side, 47 at 81 and 65 at 41, a corner it does not have,
while a sharp trailing edge turns by well over 90 degrees. (At 45 degrees, the first
choice, the leading edge of an 81-point section was taken as a corner and the
spline overshot it: an area error of $1.7\times10^{-2}$ against $1.1\times10^{-3}$ at 75.) Against a 4001-point hybrid reference on the
2 m NACA 2418 2D-F section (`SectionOptions(props_backend="green")`), the largest
relative error over the nine labels is

| Points per side | Area, green | Area, hybrid | $I_{yy}$, green | $I_{yy}$, hybrid | Time, green / hybrid |
|---|---|---|---|---|---|
| 81 | $1.1\times10^{-3}$ | $2.4\times10^{-3}$ | $3.3\times10^{-3}$ | $8.0\times10^{-3}$ | |
| 161 | $2.1\times10^{-4}$ | $8.3\times10^{-4}$ | $6.6\times10^{-4}$ | $2.9\times10^{-3}$ | 0.20 s / 0.06 s |
| 321 | $5.7\times10^{-5}$ | $2.9\times10^{-4}$ | $1.9\times10^{-4}$ | $1.0\times10^{-3}$ | 0.48 s / 0.11 s |
| 641 | $2.1\times10^{-5}$ | $9.7\times10^{-5}$ | $7.1\times10^{-5}$ | $3.6\times10^{-4}$ | 1.3 s / 0.21 s |

with the quadtree at $1.9\times10^{-3}$ throughout. The cores, bounded by offsets and
cuts only, gain the most (from $8.3\times10^{-4}$ to $2.3\times10^{-6}$ in area at 161 points); the skins gain least, because
the uniform-$x$ sampling leaves the leading edge under-resolved for any curve
through those points, which limits both backends to about second order there. Sampling
the outline by the cosine rule instead, `to_sdf(spacing="cosine")` (R2.23), removes
most of it: at 161 points the walls' worst area error against a 4001-point cosine
reference is $1.0\times10^{-4}$ for the hybrid and $6.7\times10^{-5}$ for the green
backend (from $8.4\times10^{-4}$ and $2.1\times10^{-4}$ uniform).
Labels with no polygon (inserts) stay on the quadtree, as in (R7.14).

### 3.13 Sensitivities of clipped labels

A label of the green backend is bounded by arcs and cuts, and a parameter $p$
(a thickness, the twist, a web position) moves both: arcs with their offset depth,
cuts with their recipe. The label's own field $\phi_\ell(\mathbf x; p)$ vanishes on
the same polygon, so its normal velocity (R7.19) holds on every piece at once.
Summed over the tagged pieces $\mathbf X_k(u)$ of Section 3.12,

\begin{equation*}
\frac{\mathrm d}{\mathrm dp}\int_{\Omega_\ell} f\,\mathrm dA
= \sum_k \int_0^1 f(\mathbf X_k)\,
V_n(\mathbf X_k)\,\Big|\frac{\partial\mathbf X_k}{\partial u}\Big|\,\mathrm du,
\qquad
V_n = -\frac{\partial\phi_\ell/\partial p}{|\nabla\phi_\ell|},
\tag{R7.21}
\end{equation*}

for $f = 1, x, y, x^2, y^2, xy$, carried through (R7.7) by `tensor_sensitivity`.
Nothing is clipped again and nothing is remeshed: the section is rebuilt only at
$p \pm \delta$ to difference the field at the quadrature points. A zero-width spike
left by the Booleans adds no area but would count its two sides twice in (R7.21),
so it is dropped before tagging. On the 2D-F section at 161 points, against central
differences of the green backend's own values, the derivatives in skin, cap and web
thickness meet area and second moments to $2\times10^{-4}$ of the largest
derivative and centroids to 3 % (the skins' trailing-edge tip); the twist
derivatives meet them to $2\times10^{-2}$ of each label's area and moments.

### 3.14 Tolerances

A section built from parameters $\mathbf p \in \mathbb R^n$ (thicknesses, web
positions, the twist) whose manufacturing spread is stated as a covariance
$\boldsymbol\Sigma_p$ has properties $\mathbf q(\mathbf p)$: the area, centroid and
$I_{xx}, I_{yy}, I_{xy}$ of every label, stacked. To first order about the nominal
$\bar{\mathbf p}$,

\begin{equation*}
\mathbf q(\bar{\mathbf p} + \delta\mathbf p) \approx \mathbf q(\bar{\mathbf p}) + \mathbf J\,\delta\mathbf p,
\qquad
\boldsymbol\Sigma_q = \mathbf J\,\boldsymbol\Sigma_p\,\mathbf J^{\mathsf T},
\qquad
J_{ij} = \frac{\partial q_i}{\partial p_j},
\tag{R7.22}
\end{equation*}

with each column of $\mathbf J$ from (R7.21) in one parameter. The boundary is
tagged once at $\bar{\mathbf p}$ and shared by every column, so the cost is one
section at $\bar{\mathbf p}$ and two per parameter, against hundreds for a Monte
Carlo estimate of the same spread. $\boldsymbol\Sigma_q$ holds the cross terms
between labels too, so the spread of a sum over labels (the total wall area, say)
is $\mathbf 1^{\mathsf T}\boldsymbol\Sigma_q\mathbf 1$, not the sum of the variances.
A tolerance stated as a band $\pm w$ is read as $w/k$ standard deviations for a
normal spread ($k = 3$ by default) or $w/\sqrt3$ for a uniform one, and
$\boldsymbol\Sigma_p = \mathbf D\mathbf R\mathbf D$ from the standard deviations
$\mathbf D$ and a correlation $\mathbf R$. The share of a quantity's variance owed
to parameter $j$ is $J_{ij}(\boldsymbol\Sigma_p\mathbf J^{\mathsf T})_{ji} / (\boldsymbol\Sigma_q)_{ii}$;
the shares sum to one.

The result is a covariance of geometric quantities only: carrying it into stiffness
or mass is the consumer's chain rule, with its own material spread on top.

### 3.15 High-order cut leaves

The cut-leaf polygon (R7.10) limits the area method to $O(h^2)$ (R7.13) while
the boundary method is fourth order or exact. With `cut_rule="saye"`
(`section_properties_from_quadtree`) a cut leaf is integrated to high order by
Saye's dimension reduction {cite:p}`saye2015`. In a leaf $[u_0, u_1]\times[v_0, v_1]$,
written with the *height* $v$ the axis along which $\phi$ changes more across the
leaf and the *base* $u$ the other,

\begin{equation*}
\int_{\text{leaf}\,\cap\,\{\phi<0\}} f
= \sum_{j}\int_{u_j}^{u_{j+1}} \sum_{\text{pieces } (a,b)} \int_a^b f(u, v)\,\mathrm{d}v\,\mathrm{d}u,
\tag{R7.23}
\end{equation*}

where the $u_j$ are $u_0$, $u_1$ and the roots of $\phi$ on the faces $v = v_0$ and
$v = v_1$, and the pieces are the intervals between consecutive roots of
$\phi(u, \cdot)$ on $[v_0, v_1]$ whose midpoint has $\phi < 0$. Each inner integral
takes $q$ Gauss–Legendre points on its piece, exact for the moment integrands
$1, x, y, x^2, y^2, xy$ when $q \ge 2$; each outer integral takes $q$ points on
$[u_j, u_{j+1}]$. Between consecutive $u_j$ the piece ends are smooth functions of
$u$ wherever the boundary is a graph over the base, and splitting at the face roots
removes the kinks where the boundary leaves through a face, so the error per leaf
is $O(h^{2q+1})$ and the total $O(h^{2q})$, against $O(h^2)$ for (R7.10). On a
circle of radius 0.25 the area error at $h = 0.01$ is $7\times10^{-9}$ for $q = 2$,
$2\times10^{-12}$ for $q = 3$ and round-off for $q = 4$.

Roots come from values of $\phi$ alone. Each line is sampled at $2q + 2$ points. An
interval whose end values change sign is closed by bisection to the floating-point
grid. An interval without a change of sign holds no root when
$|\phi(a)| + |\phi(b)| > L\,(b - a)$, with $L$ the field's Lipschitz constant
(`sdf.distance_record`, 1 for a signed distance); otherwise it is halved and tested
again down to the coincident tolerance, below which a touching zero is a double
root and splits nothing. A leaf is classed by its centre too: inside when
$\phi_c < -L\,d/2$ and outside when $\phi_c > L\,d/2$ for diagonal $d$, and cut
otherwise, so a boundary that passes between two corners of one sign, which (R7.11)
misses, is integrated. The decisions are therefore exact for the stated $L$.

### 3.16 Thin-wall strips

A wall is a strip along a reference curve $\mathbf{r}(s)$ with unit tangent
$\mathbf{T}$, left unit normal $\boldsymbol\nu$ and signed curvature $\kappa$
(positive where the curve turns left, $\mathbf{T}' = \kappa\boldsymbol\nu$). The strip
has thickness $t(s)$ and its centre-line lies at depth $e(s)$ to the left of the
curve, so its points are $\mathbf{x} = \mathbf{r} + q\boldsymbol\nu$ with
$e - t/2 \le q \le e + t/2$. Because $\boldsymbol\nu' = -\kappa\mathbf{T}$, the area
element is $\mathrm{d}A = (1 - q\kappa)\,\mathrm{d}q\,\mathrm{d}s$: a line at offset
$q$ is shorter inside a turn and longer outside it. With
$M_k = \int q^k\,\mathrm{d}q$ over the thickness, the strip's area, first and second
moments about the origin are

\begin{equation*}
\begin{aligned}
A &= \int (M_0 - \kappa M_1)\,\mathrm{d}s,
\qquad
\mathbf{S} = \int \mathbf{r}\,(M_0 - \kappa M_1) + \boldsymbol\nu\,(M_1 - \kappa M_2)\,\mathrm{d}s,
\\
\mathbf{J}_O &= \int \mathbf{r}\mathbf{r}^{\mathsf T}(M_0 - \kappa M_1)
+ (\mathbf{r}\boldsymbol\nu^{\mathsf T} + \boldsymbol\nu\mathbf{r}^{\mathsf T})(M_1 - \kappa M_2)
+ \boldsymbol\nu\boldsymbol\nu^{\mathsf T}(M_2 - \kappa M_3)\,\mathrm{d}s .
\end{aligned}
\tag{R7.24}
\end{equation*}

Nothing is dropped: (R7.24) is the integral of $1$, $\mathbf{x}$ and
$\mathbf{x}\mathbf{x}^{\mathsf T}$ over the strip, exact while the strip does not
fold ($|q\kappa| < 1$). For a strip on its own mid-line ($e = 0$) $M_0 = t$,
$M_1 = M_3 = 0$ and $M_2 = t^3/12$, so

\begin{equation*}
\mathbf{J}_O = \int t\,\mathbf{r}\mathbf{r}^{\mathsf T}
+ \frac{t^3}{12}\,\boldsymbol\nu\boldsymbol\nu^{\mathsf T}
- \frac{\kappa t^3}{12}\,(\mathbf{r}\boldsymbol\nu^{\mathsf T} + \boldsymbol\nu\mathbf{r}^{\mathsf T})\,\mathrm{d}s :
\end{equation*}

the centre-line term, the strip's own bending term of (R7.18), and a curvature term
of the same order $t^3$. On a ring of radius $R$ the exact $t^3$ part of a second
moment is $\pi R t^3/4$; own bending gives $\pi R t^3/12$ of it and the curvature
term $\pi R t^3/6$, twice as much. A method that keeps $t^3/12$ and drops the
curvature term is therefore no more accurate in order than the centre-line sum.

**Corners and straight strips.** Where the curve has a corner of turning angle
$\theta$ the curvature is concentrated at a point, and (R7.24) integrated over the
turn is a mitre: at offset $q$ each side ends on the bisector, a signed length
$-q\tan(\theta/2)$ beyond its square end. A straight strip between two end faces is
then a quadrilateral, with corners $\mathbf{a} \pm \tfrac{t}{2}(\boldsymbol\nu + \sigma_a\mathbf{T})$ and
$\mathbf{b} \pm \tfrac{t}{2}(\boldsymbol\nu + \sigma_b\mathbf{T})$, where the slant $\sigma$ of a face of
direction $\mathbf{f}$ is $(\mathbf{f}\cdot\mathbf{T})/(\mathbf{f}\cdot\boldsymbol\nu)$,
and its moments are the polygon sums (R7.1)–(R7.5), exact. `strip_integrals` builds
those quadrilaterals. Two strips of one thickness that share an end point get the
bisector as their common face; a face may also be given (a spar cap that ends on a
web's face, a web that ends on the inner face of the skin); any other end is square.
A corner sharper than `MITRE_LIMIT_DEG` (120 degrees), and a given face more than
half of that from square, is left square: a mitre there is a spike longer than the
wall is thick. A negative thickness reverses the quadrilateral and takes its area
away.

**Cell quantities.** For one closed curve the enclosed area and $\oint\mathrm{d}s/t$
are taken on the strip's centre-line, the curve offset by $e$: with $A_r$ the area
inside the reference curve,

\begin{equation*}
A_m = A_r - \oint\Big(e - \frac{e^2\kappa}{2}\Big)\mathrm{d}s,
\qquad
\oint\frac{\mathrm{d}s_m}{t} = \oint\frac{1 - e\kappa}{t}\,\mathrm{d}s,
\qquad
J_{\mathrm{Bredt}} = \frac{4A_m^2}{\oint \mathrm{d}s_m/t},
\tag{R7.25}
\end{equation*}

for an anticlockwise curve, with the corner terms $+e^2\tan(\theta/2)$ and
$-2e\tan(\theta/2)/t$ at each corner.

**Three callers, one integral.** `thin_wall_integrals` takes a mid-line with
thickness (a smooth curve through the points, 6-point Gauss per cubic segment on
(R7.24), or a polygon), a section cut (one strip per wall segment) or a section jet
(one strip per layer at its depth with its end faces, R11.12), and returns one
record, `ThinWallIntegrals`. *Approximation:* a smooth mid-line is the interpolating
curve through the given points; on a 64-point ring with $t/R = 0.1$ area, second
moments, enclosed area and the Bredt constant are within $4\times10^{-7}$ of the
annulus. Straight strips are exact for the polygon they describe: a square frame
gives area, second moments, enclosed area and $\oint\mathrm{d}s/t$ to round-off, at
any depth.

## 4. Algorithm

Properties of one section (`compute_section_properties`, backend `"hybrid"`):

1. Split the labels into constructive (walls, cores) and residual (inserts)
   (`classify_property_labels`).
2. Emit a polygon for each constructive label, and drop empty ones.
3. For each polygon, sum (R7.1)–(R7.5) over the outer ring and the holes, (R7.6),
   and reduce by (R7.7).
4. If residual labels exist, build one shared quadtree for them. Roots are squares
   of side about the section's minor extent; refine by (R7.12) to $h$.
5. Sample the centres, classify the leaves by (R7.11), accumulate (R7.9) and
   (R7.10) for each label, and reduce by (R7.7).

Backend `"green"` replaces steps 2 and 3:

2. Emit the constructive polygons in the chord frame, recording every inward
   offset made (`section.boundary.record_offsets`).
3. Fit the spline through the aerofoil polygon, tag each ring's edges as arcs or
   cuts against the aerofoil and its recorded offsets (Section 3.12), sum (R7.16)
   over the pieces turned by the twist, and reduce by (R7.7).

## 5. Implementation

| Result | Function (`implicit_geometry_kernel` unless stated) |
|---|---|
| (R7.1)–(R7.5) | `geos.polygon.boundary_polygon_sums` (the one evaluation; `integration.boundary_polygon_sums`), `boundary_polygon_centroid`; called by `integration.boundary.shoelace.ring_sums_S`, `integration.strip_integrals`, `SectionJet.regions`. The quadtree's own, kept separate so that area integration checks boundary integration: `integration.area.moments._polygon_moments`, `_shoelace_moments_batch` |
| (R7.6) | `integration.boundary.shoelace.section_properties_S` (holes and `MultiPolygon` parts) |
| (R7.7) | `integration.boundary.shoelace.section_properties_Sprime`; `integration.area.quadrature._raw_to_section_properties` |
| (R7.9) | `integration.area.moments._rectangle_moments`, `_rectangle_moments_batch` |
| (R7.10) | `integration.area.moments._inside_polygon_from_cell`, `_boundary_recipe`, `_boundary_moments_batch` |
| (R7.11) | `integration.area.quadrature._accumulate_moments_vectorized`; `integration.area.moments._accumulate_cell` (hollow leaves) |
| (R7.12) | `integration.area.soa._effective_refine_bands`, `_cells_need_refine_batch`; `integration.area.soa_build.build_shared_quadtree`; defaults in `section.properties.backend.quadtree_spec_for_airfoil` |
| (R7.15)–(R7.17) | `integration.boundary.green.ClosedSpline`, `raw_moments`, `exact_second_moments`, `SecondMomentTensor` |
| (R7.18) | the leading part of (R7.24), in `integration.thin_wall_integrals` (`thin_wall_tensors` until 0.9.19) |
| (R7.24), the measure | `_numeric.offset_measure`, `offset_moments`; also `PointRecord.band_area`, `SurfaceTensors.area_ratio`, `mesh.shell.node_records` |
| (R7.24), (R7.25) | `integration.boundary.thin_wall.thin_wall_integrals`, `strip_integrals`, `as_strips`, `ThinWallIntegrals`; `SectionCut.integrals`, `SectionJet.integrals` |
| (R7.19) | `sdf.analysis.sensitivity.shape_velocity`; `integration.boundary.green.moment_sensitivity`, `tensor_sensitivity` |
| (R7.20), backend `"green"` | `integration.boundary.offset_boundary.OffsetFamily`, `BoundaryTagger`, `BoundaryPath`; `section.properties.green.green_section_properties`, `label_boundary_paths`; `section.boundary.record_offsets` |
| (R7.21) | `section.properties.green.section_property_sensitivity`; `integration.boundary.offset_boundary` (spike removal) |
| (R7.22) | `section.properties.tolerance.section_property_jacobian`, `section_property_covariance`, `SectionPropertyCovariance`, `propagate_covariance`, `parameter_covariance`, `tolerance_std` |
| (R7.14), algorithm | `section.properties.compute.compute_section_properties`, `_compute_hybrid`; `section.boundary.labels.classify_property_labels`; `section.properties.area_mesh.section_properties_via_quadtree` |

## 6. Limits

1. **Polygonisation** (R7.8) is second order in the vertex spacing. The shoelace is
   exact only for the polygon it is given.
2. **Saddle leaves** (R7.10) are always joined. Two boundaries closer than one leaf
   can be merged in the fill. The error is at most the leaf's area, on the rare
   leaves where it occurs.
3. **Coarse cells.** Above $D = 4b_{\max}$, refinement of a filled solid relies on
   sign changes (R7.12). A sliver thinner than the probe spacing inside such a cell
   is found only by the hollow test, and only two levels deep.
4. **Leaf budget.** `max_cells` stops refinement. If it is reached, cut leaves
   coarser than $h$ remain, and (R7.13) holds with the larger size.
5. **The grid backend** (`SDFGrid.section_properties`) counts cell centres with
   $\phi < 0$. Its error is first order in the grid step, and it is for debugging
   only.
6. **Cancellation** in (R7.7) for sections far from the origin: see Section 3.3.
7. **Green backend.** Cut ends stay where the polygon put them, moved onto the curve
   along the source edge, an $O(h^2)$ shift of the cut. Under-sampled leading edges
   bound the gain (Section 3.12). Only offsets of the aerofoil polygon are curves; a
   layout whose regions come from another polygon gets the shoelace values there.
8. **Tolerances** (R7.22) are first order. They hold while the properties are close
   to linear over the stated band, which a tolerance that keeps the section's
   topology satisfies (V2, Section 3.6); a band wide enough to drop a web, merge two
   walls or move a cut across a corner is not. The derivative in a web position
   carries the $O(h^2)$ cut-end shift of Limit 7: on the 2D-F section at 161 points
   it is 3 % off central differences in the web's own area.

9. **High-order cut leaves** (R7.23) need the boundary to be a graph over the
   base in each cut leaf; a leaf that holds a point where the boundary is parallel
   to the height axis in both directions (a corner of a polygonal field, a cusp)
   keeps the rule's exact decisions but loses order there. Three roots inside one
   sample interval of a line ($h/(2q+1)$) are read as one; with an exact $L$ two
   are never missed. A wrong (too small) $L$ can miss a pair.

## 7. Verification

Every result of this document is checked in [V1, Section
3.7](../v/V1_analytic_checks.md#37-r7--section-properties), which lists for each one
the closed form or independent computation it is checked against, the largest error
measured, the bound CI asserts, and the example check or test that runs it.
Convergence on a full section is in [V2](../v/V2_integration_convergence.md).

```{figure} ../../examples/integration/02_property_quadrature/figures/property_quadrature.png
:alt: Left, quadtree leaves on a quarter circle coloured as interior or cut; centre, area and second moment errors falling as h squared; right, the area deficit of an inscribed N-gon against 2 pi squared over 3 N squared
:width: 100%

**Figure R7.1.** Left: the leaves of a quadtree on a circle at $h = 0.02$. Interior
leaves contribute their rectangle (R7.9), and cut leaves their inside polygon
(R7.10). Centre: the relative errors of area and $I_{xx}$ fall as $h^2$ (R7.13).
Right: the shoelace on an inscribed $N$-gon, against (R7.8). Drawn by
`examples/integration/02_property_quadrature/property_quadrature.py`.
```

## 8. References

Moments and the parallel-axis relations are as in {cite:t}`megson2017` and
{cite:t}`pilkey2002`. Cut cells follow marching squares {cite:p}`lorensen1987`; high-order cut leaves follow {cite:t}`saye2015`.
The fields are those of [R4](R4_sdf_csg.md) and the polygons those of
[R6](R6_midsurfaces_cells.md). Full bibliography entries are in
[R0](R0_notation.md#bibliography).
