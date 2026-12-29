# R14 · Solid section mesh: columns, mitres and the medial axis

## 1. Problem

`mesh.section_solid_mesh` meshes the material of one section on the regions that
tile it ([decision 0049](../decisions/0049-kernel-ships-the-solid-mesh.md)),
and `mesh.layered_solid_mesh` sweeps that mesh along the span. Every node is placed
by one of three constructions: a column through the wall at a station of the skin
loop, the mitre of two columns where two runs meet at an angle, and the medial axis
of the outer mould line where the section is thinner than two walls. This document
derives each construction and states its error and the order of that error
([decision 0048](../decisions/0048-exact-decisions-accurate-constructions-no-masking.md): accurate
constructions with a stated error), then the order of the mesh's area error.

## 2. Definitions and assumptions

1. **Loop.** The skin loop's mid-line is one curve $\mathbf{X}_m(a)$ in the arc
   coordinate $a$ of the shell graph
   ([decision 0037](../decisions/0037-position-around-the-wall.md)): a
   not-a-knot cubic spline through each run's points, with unit tangent
   $\mathbf{T}(a)$, unit outward normal $\mathbf{n}(a)$ and curvature $\kappa(a)$.
   The spline is taken as the true curve; its distance from the aerofoil is the
   builder's ([R7](R7_section_properties.md), (R7.4)). Where points crowd round a
   corner beside a long straight edge, such as a blunt base, a spline through all
   of them swings off the edge. An edge it would leave by more than 15 % of the
   gauge is kept straight, and the points on either side of it get splines of
   their own. The wall's outer face is then within $0.15\,g$ of the outline on any
   section. The limit has to be below $g/4$, the distance from which the search for
   the medial axis (Section 3.3) takes the outline for a wall across from the column.
   It does not have to tell a smooth edge from an overshoot, since both choices are
   within the outline's own accuracy: a smooth edge that is kept straight is the
   chord of Definition 4, off the true curve by its sagitta $|\kappa|\ell^2/8$.
   Finer points on the outline bring the sagitta, and with it the number of
   straight edges, down as $\ell^2$. The two tangents at such a break are a corner as in Definition 3,
   and one that turns by 30 degrees or more has a column.
2. **Gauge and stack.** A run has gauge $g$; its layers are stacked inward from the
   outer mould line at $n = +g/2$, outermost first, with depths
   $0 = d_0 < d_1 < \dots < d_m = D$.
3. **Run end.** Two runs meet at a point $\mathbf{P}$ with normals $\mathbf{n}_0$,
   $\mathbf{n}_1$ and turning angle $\theta$,
   $\cos\theta = \mathbf{n}_0\cdot\mathbf{n}_1$. On a smooth skin $\theta = 0$;
   $\theta \ne 0$ at a truncated or flat-back corner and at the trailing-edge
   corner.
4. **Outer ring.** The outer mould line as the cut gives it: a closed polyline with
   segments of length at most $\ell$, each within $\delta = |\kappa|\ell^2/8$ of
   the curve it samples (the sagitta of a chord).
5. **Element size.** $h$ is the target edge length along the wall. Assumed
   throughout: $h|\kappa| < 1$ and $D|\kappa| < 1$ (the wall is thinner than its
   radius of curvature).

## 3. Derivation

### 3.1 Columns

The node at station $a$ and depth $d$ is on the normal through the mid-line point:

\begin{equation*}
\mathbf{X}(a, n) = \mathbf{X}_m(a) + n\,\mathbf{n}(a),
\qquad n = \tfrac{g}{2} - d .
\tag{R14.1}
\end{equation*}

This is the map of the wall coordinates $(a, n)$ of
[R11](R11_blade_field.md); a layer interface $d = d_j$ is the offset curve
$n = g/2 - d_j$ of the mid-line. Corner nodes and, on quadratic elements, the
mid-side nodes are evaluated from (R14.1), so every node of a wall is on its
offset curve to round-off: (R14.1) has no discretisation error. The exception is an edge
whose end is off its own column's normal (at a pinched tip or a cap's slanted end face):
where the half-way column would cut it outside its middle third the edge is straight, since
a quadratic element whose mid-side node is within a quarter of an end folds over.

Beside a cap's end face the columns are not all square to the skin. A web that leans on a
sloping skin has its face at an angle to the wall's normal, and under a cap several times the
skin's thickness a column square to the skin would run into the web before it reached the
cap's depth. The columns between the face and the next column clear of it turn from the
face's direction to the normal, in equal steps of angle; the web's foot takes its steps from
the cap faces that stand on it, so a face is always a column. A piece of mid-line shorter
than the node merge length at a run's end does not turn the column there. A part of a cap
that has one end face only, a triangle between the normal at a partition boundary and a
leaning web's face, is not a part of its own: it joins the part it touches, and the web's
face line runs on to the cap's top. Where that line would stand within the snap length of a
run's end it stands on the run's end, which is a `clamp` event (BG-199).

A side of a leaning web can meet the cap's end face between its two corners. With the
side's offset across the web $x$, and $x_o$, $x_i$ those of the outer and the inner corner,
the foot is at the share $(x - x_o)/(x_i - x_o)$ of the way down the face. The face's column
has a node there, and the web's end runs over the cap's inner corner and down the face to
it, with a node at each of the cap's row lines it passes. Where the face overhangs, the
cap's inner face goes on past the last column square to the skin. A side that ends there
has its foot on that face's edge, and the cap's innermost element is parted at it by a
triangle. The side stood on the outer corner before, so the web was up to 3 % too large
(BG-303). The sections of a layered solid still put it there: a foot that is on the face at
one station only has no partner at the next. `layered_solid_mesh` checks each section's webs as
Section 3.4 does, and refuses such a web instead of returning it too large. On a normal plane the end faces
are the $z$ cut's, seen along the axis, on a cap thinner than the walls the mesh builds there, so there too the
side stands on the outer corner, and a web's strip is not counted as a misplaced foot.

A cavity is the ring of free edges round it. Two cavities can touch at one node, where a
web's corner meets a cap's; the ring is walked by taking the sharpest turn to the same side at
each node, so the two are two rings. A ring is named the core that holds most of the area of
its largest triangles, not by a point inside it (BG-197).

### 3.2 Mitre of two runs

At a run end the two runs' offset lines at distance $n$ are
$\{\mathbf{x} : (\mathbf{x} - \mathbf{P})\cdot\mathbf{n}_i = n\}$, $i = 0, 1$. Their
intersection is on the bisector $\mathbf{b} = (\mathbf{n}_0 + \mathbf{n}_1)/
|\mathbf{n}_0 + \mathbf{n}_1|$, and substituting $\mathbf{x} = \mathbf{P} +
\lambda\mathbf{b}$ gives $\lambda\,\mathbf{b}\cdot\mathbf{n}_i = n$:

\begin{equation*}
\mathbf{X}_\text{mitre}(n) = \mathbf{P} + \frac{n}{c}\,\mathbf{b},
\qquad c = \mathbf{b}\cdot\mathbf{n}_0 = \cos\tfrac{\theta}{2}.
\tag{R14.2}
\end{equation*}

(R14.2) is exact for straight runs. For curved runs the offset curve of run $i$
leaves its tangent line at $\mathbf{P} + n\mathbf{n}_i$ with curvature
$\kappa_i/(1 + \kappa_i n)$, and the mitre point is at distance
$n\tan(\theta/2)$ along that tangent line. Expanding the curve to second order, the
mitre point is off the offset curve of run $i$ (continued past the run end) by

\begin{equation*}
e_\text{mitre} = \tfrac{1}{2}\,\kappa_i\,n^2\tan^2\tfrac{\theta}{2}
\;\big(1 + O(\kappa_i n)\big).
\tag{R14.3}
\end{equation*}

The error is second order in the depth and does not depend on $h$: it is a
property of the construction, not of the mesh. It vanishes on a smooth skin
($\theta = 0$), where the mitre is the common normal. For a wall 10 mm deep on a
radius of 1 m turning through 90° it is 50 µm.

Where a mid-line bends smoothly at a run end through a radius less than half the wall's gauge $g$
from it, or the outline does through a radius less than $g$, the normals of the bend cross
before they reach the inner face and (R14.2) has nothing to say there. The inner face has a
corner of its own: the point $\mathbf{C}$ where the offsets of the two runs at $n = -g/2$
cross. Let $\mathbf{C}$ be at distances $b$ and $f$ along the two mid-lines, measured from the run
end to the points whose normals pass through it. No column stands between them except the run
end's own (at a sharp corner of the mid-line the mitre's), which runs from $\mathbf{C}$ to the outer face on the bisector, so its mid point is
half-way between the two ends and its $c$ is $g$ over their distance (BG-249). The curve of a run beside such a bend may
leave a straight edge by $e = \tfrac{3}{2}\epsilon_A g$ at most: a bow $e$ moves an area
$\tfrac{2}{3} e L$ of a strip whose area is $g L$, so its share is within the area check's own
$\epsilon_A$ (3.4).

At a pinched trailing edge the mitre at $n = g/2$ is the outline's own tip only where both
skins run to it at their constant offset; where the mid-lines meet at a small angle it lies
outside the section. The tip node is therefore the outline's own vertex farthest along
$\mathbf{b}$. A medial trailing edge keeps the mitre's point, where its bond ends.

Behind the corner $\mathbf{P}$ the section is thinner than one gauge and has no loop station.
Where the tip is more than the element size $h$ past $\mathbf{P}$, this tail of length
$\ell$ has $\lceil \ell/h \rceil$ columns, evenly spaced from $\mathbf{P}$. Each crosses
the line from $\mathbf{P}$ to the tip at right angles, from outline to outline; its two
halves meet in its middle, and each half holds its side's whole stack, scaled to fit as in
the wedge (3.3). A mesh with prescribed columns (one topology along a span) has no tail
columns.

### 3.3 Medial depth of the trailing-edge wedge

Where the gap between the two sides of the outer mould line is less than the two
stacks, a column cannot run its full depth. It ends where it is as far from the
other side as from its own foot. With $\mathbf{o}$ the column's point on the outer
mould line, $\mathbf{d}$ its inward unit direction and
$\rho(\mathbf{x})$ the distance from $\mathbf{x}$ to the far side of the outer
ring, the medial depth $m$ is the root of

\begin{equation*}
f(t) = \rho(\mathbf{o} + t\,\mathbf{d}) - t, \qquad f(m) = 0 .
\tag{R14.4}
\end{equation*}

$f(0) > 0$ and $f < 0$ at the gap, so the root is bracketed; it is found by
bisection, 60 halvings of the gap, which is the last bit of a double. The station of the
other side whose column passes through $\mathbf{o} + m\mathbf{d}$ is the column's
partner. For two straight sides at half angle $\beta$ the root is $m = r\tan\beta$ at
distance $r$ from the apex, which the bisection returns to round-off.

**The wedge closes layer by layer.** Every layer keeps its own depths, and ends where the
two walls meet (BG-285). With $d_1, d_2$ the distances from a point to the two sides of the
outline and $D_1, D_2$ the stacks there, the point is the first wall's if

\begin{equation*}
d_1 \le D_1 \quad\text{and}\quad (d_1 \le d_2 \ \text{or}\ d_2 > D_2) ,
\tag{R14.15}
\end{equation*}

and in the layer whose depths hold $d_1$. A wall is cut on the medial axis where the
other reaches it, and on the other's inner face where the other has run out of layers before the
axis. In a straight wedge the interface at depth $n$ of the first wall ends at the distance

\begin{equation*}
r(n) = \frac{n}{\tan\beta} \quad (n \le D_2), \qquad
r(n) = \frac{n\cos 2\beta + D_2}{\sin 2\beta} \quad (n > D_2)
\tag{R14.16}
\end{equation*}

from the apex, and a layer from $n_0$ to $n_1$ loses $\int_{n_0}^{n_1} r\,dn$ of the area
its thickness and length give, $(n_1^2 - n_0^2)/(2\tan\beta)$ in the first case. The inner
layers lose the most. The mesh has a column at every $r(n)$, so no element crosses an
interface. A column and its partner are one line from outline to outline, bent on the medial
axis: a wall that goes on past the axis does so along its partner, at the depths it has there from its
own side. The two walls share the nodes both have on that line. Where a layer ends inside
the wedge a wall stops at two depths on one column, one on each side of the layer's end. Where
neither wall reaches the other a slit is left between them. It stays empty, and is
never a cell of the section.

The mesh's provenance has a `clamp` event for each layer the edge cuts, with the area
given, the area there is and the area lost, and one for each slit with its place and area. A layer
that is given and has no element left is an error. The rule draws what fits. It does not say that a blade is
built so, and the joint is node to node, with no adhesive between the skins.

A mesh with prescribed columns (`columns=`) and the span mesh (Section 3.5) need the same
rows at every station and cannot end them: there the rows of a column are scaled by $m/D$, so every
layer has the wrong thickness in the wedge, as in all versions before (Limit 15).

**Where the wedge is.** The medial axis also runs into every convex corner of the
outline, where a wall is less deep than its stack without being thin. The two radii
from a medial point to the walls it touches tell the cases apart: they open by
$\pi - 2\beta$ in a wedge of half angle $\beta$ ($\pi$ in a slab) and by $\pi/2$ at a
square corner. A stretch of the loop with $m < D$ is the wedge only if the radii open
by $2\pi/3$ or more somewhere on it, a wedge of 60 degrees or less. The walls of any
other corner meet on their mitre (Section 3.2). Two stretches less than one stack
apart are the two sides of one wedge.

**A wedge that ends on a blunt base.** At a blunt trailing edge the outline ends in a
face, the base, between two corners. The medial axis of the outline does not run to one
point there: it runs to the centre $\mathbf{J}$ of the last disc inside the section, which
touches both sides and the base, and forks to the two corners. With $b$ the base's height
and $D$ a skin's stack, the two skins close on each other before the base wherever
$b < 2D$, whatever the mid-lines do there (they cross before the base for $b < D$, and one
of them turns a short edge into it up to $2D$). The base is found on the outline alone: the
corner near the wedge's tip that lies farthest along its mitre, and the next corner along
the outline, where a corner is a turn of 30 degrees or more seen over a length of outline
that an overlay's round-off does not reach. $\mathbf{J}$ is the point of largest medial
depth (R14.4) from the base, found by a golden-section search along it, and
$\mathbf{T}$ is where its disc touches the base. The wedge's paired columns stop where
their medial point passes the fork; the last pair of columns runs from $\mathbf{J}$ to the
two corners, and the elements between them and $\mathbf{T}$ close the base. The wedge
starts, on each side, where the medial depth first equals the stack, followed along the
loop from the base's corner, however slender the wedge is. A short, wide wedge on a thick
section can lie between two samples, or close at an angle past the facing rule: where the
samples hold no wedge the base is looked for beside each run end of the loop, and the wedge is
taken from it if the last disc there is no wider than a wall. Where the loop's mid-line runs
along the base and that disc is wider, the base is a wall of its own, however thin the samples
are across it. The mid-line has a corner at each end of the base: the loop
is followed from a skin's end both ways to the next corner, and the stretch between the two is a base if it
turns less than a right angle and is less than a quarter of the loop long. The skins can share it, at a bond or where a base bulges aft. The curve
of Definition 1 stops at each corner, and a column stands there (BG-251, BG-319). Where the hollow reaches the
base ($b \ge 2D$ and more, or where the last disc on the base is wider than a wall) each side has a whole wall there and the base is a wall of its
own, as before. The base's material is the region's whose mid-line turns into it, and a
bond's where a bond runs to it; the section's regions part the two skins there by the same
medial axis, taken between the two parts of the outline (decision 0050 rule 2), and not by
a column through the joint of the two mid-lines, which lies before the base. At a sharp edge the
regions are parted the same way, the outline past the joint being divided at the tip (BG-269).
A cap goes on past a web that stands on it (R5.7), and the column through the web's foot
parts the cap's regions there, square to the wall. A web that ends a cap can leave a corner of the
cap on its far side where it leans; that corner is the region's on that side (BG-272).

**A tail past the loop's corner.** The two mid-lines meet where the section is one gauge
thick, and the outline runs on from there to its tip or its base. That tail has no loop
station. Its columns cross the line from the corner to the tip (to $\mathbf{J}$ where there
is a base) at right angles, from the outline on one side to the outline on the other, an
element apart on a pinched edge. Under a bond the tail is the bond's and has no wall to size
it, so its columns stand a skin's stack apart at most and each is the outline's two crossings
of the line across the tail: both sides then follow a cusped outline, whose tail is bent by
the camber and ends past the point where the skins' straight lines would meet (BG-250).

The far side is the polyline of Definition 4, not the curve. If it moves by
$\delta$ along its normal, $\rho$ changes by $\delta$, and since
$\mathrm{d}\rho/\mathrm{d}t = -\cos\varphi$ with $\varphi$ the angle between the
column and the direction to its nearest point on the far side,
$f'(t) = -(1 + \cos\varphi)$ and

\begin{equation*}
|\Delta m| = \frac{\delta}{1 + \cos\varphi} \le \delta = \frac{|\kappa|\,\ell^2}{8},
\qquad 0 \le \varphi \le \tfrac{\pi}{2}.
\tag{R14.5}
\end{equation*}

The medial node is therefore within the outer ring's own chord error of the medial
axis of the true curve: second order in the ring's spacing $\ell$, and independent
of the element size $h$.

### 3.4 Area error of the mesh

A wall element's edges along the wall join nodes of one offset curve (R14.1). With
straight edges (`order=1`) an edge of length $h$ cuts off the segment between a
chord and its arc, of area $\kappa h^3/12$ to leading order. Summing over the
$L/h$ edges of an interface of length $L$,

\begin{equation*}
\Delta A_1 = \frac{h^2}{12}\int_0^L \kappa\,\mathrm{d}a + O(h^4),
\tag{R14.6}
\end{equation*}

second order in $h$, and largest in the regions at the leading edge, where
$\int\kappa\,\mathrm{d}a$ is. With a mid-side node on the offset curve at the
middle of the edge's arc (`order=2`) the edge is the parabola through three points
of the curve. Its distance from the curve is
$\tfrac{1}{6}\mathbf{X}'''\,\xi(\xi^2 - h^2/4) + O(h^4)$ in the arc length $\xi$
from the middle, an odd function whose integral over the edge vanishes, so the
area between them is $O(h^5)$ per edge and

\begin{equation*}
\Delta A_2 = O(h^4).
\tag{R14.7}
\end{equation*}

Layer interfaces inside a region do not enter: the region's area is a sum over its
elements, and an interior edge's error cancels between the two elements that share
it. Only edges on a region's boundary count.

**The error of a given mesh.** The two orders say how the error falls, not what it is
on one mesh. That is found exactly from the mesh and the region's outline
$\partial R$. Let the region's elements have the boundary edges $E_i$ from node
$\mathbf{p}_i$ to node $\mathbf{q}_i$, and let $C_i$ be the part of $\partial R$ from
the point $\mathbf{a}_i$ nearest $\mathbf{p}_i$ to the point $\mathbf{b}_i$ nearest
$\mathbf{q}_i$. By Green's theorem the elements' area less the region's is

\begin{equation*}
\Delta A = \sum_i s_i + \Delta A_0, \qquad
s_i = \tfrac{1}{2}\int_{E_i}(x\,\mathrm{d}y - y\,\mathrm{d}x)
    - \tfrac{1}{2}\int_{C_i}(x\,\mathrm{d}y - y\,\mathrm{d}x)
    - \tfrac{1}{2}\left(\mathbf{p}_i\times\mathbf{q}_i - \mathbf{a}_i\times\mathbf{b}_i\right),
\end{equation*}

where $s_i$ is the bow of the edge from its chord less the bow of the outline from its
own, and $\Delta A_0$ is zero if the edges go once round the region with every node on the
outline: the $C_i$ then make up the whole outline and the chords $\mathbf{p}_i\mathbf{q}_i$
and $\mathbf{a}_i\mathbf{b}_i$ are the same. For a skin, a cap or a closure the strip between
the two chords of an edge is counted in $s_i$ too: at a rounded corner or on a curve a node
stands off the outline by an amount of the edge's length. A web's sides are straight, so a
strip beside one is a foot in the wrong place, which no element size explains (BG-303). It
stays in $\Delta A_0$ unless both ends are within the mesher's merging length, a thousandth
of the element size, inside which two points are one.
For a straight edge or a parabola the first integral is a closed form
(a parabola and its chord enclose $\tfrac{4}{3}$ of the triangle of its three points),
and the outline is a polygon, so nothing is fitted or approximated. A sliver counts
only where the edge lies along the outline: $s_i$ is taken as zero where an end is
farther from the outline than $\tfrac{1}{16}$ of the edge's length, where both ends are
farther than $\tfrac{1}{64}$ (the edge has moved as a whole), or where $C_i$ passes a
corner of the outline farther than $\tfrac{1}{16}$ from its ends. So a wall that ends in
the wrong place, an edge across a corner and material under another region's name all
stay in $\Delta A_0$, at any element size and order. The three shares are chosen, not
derived: a node on a mitre stands off the outline's own corner by a few per cent of the
wall, on one end of a long edge, and a misplaced end face is off at both ends of a
short one. Limit 10 says how the check uses $\Delta A_0$.

### 3.5 The layered solid

`layered_solid_mesh` places the section mesh at stations $z_k$ and joins equal
node names. A corner node is the section mesh's node at its station, so
(R14.1)–(R14.5) hold for it unchanged. A spanwise mid-side node (`order=2`) is the
same record read at the bay's middle $z$, so a spanwise edge is a parabola through
three points of the field and the volume error of a bay of length $\Delta z$ is
$O(\Delta z^4)$ by the argument of (R14.7); with straight spanwise edges it is
$O(\Delta z^2)$ times the span curvature of the surface (taper and twist rates).

**The wedge's columns along the span.** In the trailing-edge wedge (Section 3.3) a
column of one skin is paired with a column of the mesher's own on the other, and the
shell's columns of that other skin are not columns of the solid. The wedge's length
is set by the wall stacks and the trailing-edge angle, not by the chord, so on a
taper the shell's columns move toward it and one can stand outside the wedge at one
station and inside it at the next. Such a column would be a line of the mesh at some
stations only. It is therefore a column of the solid at none: a shell column within
the wedge (to twice the merge distance) at any station, other than one paired on the
first skin at every station, is left out at every station. The wedge's first column,
at $a_s$ where the medial depth meets the stack, and its partner at $a_p$ are at
every station already. Between each and the next column out, at distance $g_k$ from
it at station $k$, stand

$$
n = \max_k \left\lceil g_k / h \right\rceil - 1, \qquad
a_q = a_s - g_k\left(1 - \frac{q + 1}{n + 1}\right)
\quad (\text{and } a_p + g_k\,\frac{q + 1}{n + 1} \text{ on the other skin}),\quad q = 0,\dots,n-1
\tag{R14.12}
$$

columns named by their side and $q$, so the spacing stays at most $h$ and the count
is one along the span. The columns are normal columns of (R14.1): no result of
Sections 3.1 to 3.4 changes. The shell nodes of the columns left out have no solid
column (`shell_closure` gives them no distance).

**A column that a web's foot crosses.** A web's foot moves along the loop as the wall and
the cap under it change in depth, and more where the web leans. A shell column that is
beside a foot at one station (farther than the merge distance) and in it or past it at another is
a column of the solid at none.

**A web's columns along the span.** The same holds along a web. The shell's columns
between a web's feet stand at equal shares of its length, and the web's other lines
(a cap's row line that crosses it, its two inner-face ends) stand at depths the wall
stacks set. On a taper the web gets shorter and a shell column nears one of those
lines; within the merge distance the two are one line of the section mesh. A shell
column of a web that is one line with another at some station of the chunk, and not
at every one, is a column of the solid at none.

**A shell column that ends along the span.** The shell's column counts follow the
width of each segment (R9.28). With `transitions="pentagon"` a count changes by one
in a five-node element: the middle node of its wide side is a column that ends on
that station, and all five nodes are on stations (R9.32). A column of the shell is
followed along the span by the shell's own element edges between station nodes. One
that is at the wide station $k$ and not at the narrow station $k+1$ is, at $k+1$,
the next line of the section mesh toward the wide side's first node: the column
that runs on, or a web's foot or a cap's face that stands between them. A web's
column that ends closes the same way along the web onto the next of the web's
lines: another column, a row line that crosses the web, or the web's end, which is
a node of the loop. The topology all stations share is the widest station's, which
must hold every column of the chunk.

In the wall, the row between the column and the line it closes onto is then a
wedge and the row on the column's other side a hexahedron; the two are joined into
one prism, the shell's five-node element through the row: ten nodes in a linear
solid (R15.4) and 25 in a quadratic one (R15.6). No wedge
stands at a count change. A core triangle on the column is a wedge with one edge
shut to a node, flagged in `LayeredSolidMesh.collapsed` (Limit 6). The solid's faces
on a station are the section mesh of that station, so the areas of Section 3.4 hold
at every station, and a bay's volume error is that of this section's first
paragraph. Every shell node has its column. A shell whose counts do not change
gives the mesh it gave before.

The default shell changes its counts in all-quad three-to-one bays, whose two
ending columns stop on nodes inside the bay. The solid has no nodes between
stations, so following them would close both columns over the bay and leave wedges
in the wall at every count change. Measured on a tapered box spar with layered
orthotropic walls (20 mm linear elements), those wedges move the stress beside them
by 4 to 12 % of the load case's peak against a mesh of hexahedra alone, where the
prisms stay within 2.4 %, inside the scatter between two hexahedron meshes. Such a
shell is therefore refused, naming the five-node elements and `column_shell_mesh`.

### 3.6 A layer that stops along the span

`layered_solid_mesh(..., layers=)` splits a layer of thickness $g(z)$ (the
geometry's own law) into sub-layers $t_j$, each over a span window. Let sub-layer
$d$ stop at the station $z_d$, and let the geometry thin from $g(z_d)$ to
$g(z_d) - t_d$ over the ramp $z_d \le z \le z_d + L$. At a station the row lines
stand at the depths

$$
n_i(z) = \sum_{j\ \text{outside}\ i} t_j \; + \; p(z)\,[\,d\ \text{outside}\ i\,],
\qquad p(z) = g(z) - \sum_{j \ne d} t_j ,
\tag{R14.8}
$$

measured from the outer mould line, with $p = t_d$ up to $z_d$, $0 \le p \le t_d$ on
the ramp and $p = 0$ past it. The outer mould line and the sub-layers outside $d$ do
not move; the sub-layers inside $d$ move out by $t_d - p(z)$. The elements of $d$
exist in the bays that lie inside its window, so they end on the plane $z = z_d$
(the end face). On the ramp the space between the row lines of $d$ is the wedge
$0 \le n - n_d \le p(z)$, of volume

$$
V_\text{pocket} = \int_{z_d}^{z_d + L} p(z)\, \ell(z)\, dz
\;=\; \tfrac12\, t_d\, L\, \ell \quad \text{for a linear ramp on a prismatic blade,}
\tag{R14.9}
$$

with $\ell$ the layer's length round the section; it is left open (the resin
pocket). Past the ramp the two row lines of $d$ are one line and their nodes one
node, so the sub-layers either side are joined face to face. A sub-layer that starts
is the mirror image.

A row line that closes takes with it the rows that stand on it. Where a cap's
sub-layer ends on a web, the web's row between its two row lines closes too: over
the ramp its quadrilaterals sweep to wedges (two opposite edges shut at the far
station), and past the ramp the row is not there. A core triangle with an edge on
the closing row sweeps over the ramp to a wedge with that edge shut at the far
station (five distinct nodes), and is not there past it. Nothing here depends on $h$: the ramp's length and shape are
the geometry's.

Where the geometry steps instead of ramping (a layer that is thicker from one
station on, with no ramp before it), a sub-layer that starts or stops there has the
cavity beside its end face, not a pocket. The mesher finds this from the geometry
in the middle of the bay: the layer there is as thick as at the end without the
sub-layer. The row's elements in that bay are then the core's, so the bay is
filled and the cavity keeps its shape up to the step: its triangles' prisms
together with those wedges are the cavity exactly. Only a sub-layer next to the
cavity can step (the innermost of the innermost layer, or one on a web's face): a
layer inside it would have to jump with it.

A cap can step along the arc too: its end face stands at one place up to a station
and at another from it on (a cap that is wider on one side of the station). Joined
as one line of the mesh, the face would cross the bay beside the station on a slant
and the step would be a ramp one bay long. So both faces are columns at every
station. The mesher finds the step as it finds a thickness step: in the middle of
the bay the face stands where it does at one end, and at the other end it stands
more than the merge distance away. On the wide side the narrow side's face is one
more column through the cap, at the offset the two faces have at the step's
station (as a share of the loop's length). On the narrow side the section is
meshed with the cap's rows run on to where the wide side's face would stand, as
lines of the mesh only: between the two faces the wall's elements take the narrow
section's own regions, and the cap's rows there are the cavity's. The two sides of
the station share every node, and each bay has its own side's cap exactly. The
shell's columns between the cap's other end and the next run end past the step
keep the places they have between those lines at the wide station nearest the
step, since the shell ramps them over the step's bay; a shell column that stands
on a face is the face's column. A step that the geometry has inside a bay is put
on the nearer station, with a `clamp` event that gives the distance.

A web has no outer mould line: it stands on its mid-line, and its row lines are at

$$
m_i(z) = -\tfrac12\, g(z) + \sum_{j < i} t_j(z), \qquad
t_j(z) = \begin{cases} t_j & j\ \text{there} \\ p_j(z) & j\ \text{stopped} \end{cases},
\qquad \sum_j p_j(z) = g(z) - \sum_{j\ \text{there}} t_j ,
\tag{R14.10}
$$

across it from its first face. Sub-layers that stop at one station (one on each
face, say) share the ramp in proportion to their thicknesses, so a web that loses a
ply on each face keeps its other plies where they are and both faces step in by
one ply. A sub-layer inside the web that stops leaves a pocket of volume (R14.9)
between the two parts, which ramp onto each other about the mid-line. The foot of a
row line on the skin is a column of the skin; where two row lines close, the strip
of skin between their feet shuts with them: over the ramp its quadrilaterals sweep
to wedges, and past it the strip is not there and the two columns are one. The
web's junction with the loop is on its mid-line and is a line of the mesh at every
station, so the sub-layers that stop must leave the mid-line in the sub-layer (or on
the row line) it is in.

A web ends where the cavity at it closes. The section's feasibility clamp has thinned
the caps up to there, from $t_c$ to a sliver $t^-$ at the event $z_e$; past it the
part of the cap between the web and the one before it is gone and the rest is at
$t_c$ again. The caps of the two sides share no thickness, so the mesh gives the cap
two sub-layers at every station, the thick side's inside the thin side's:

$$
\big(t_C, t_B\big)(z_k) = \begin{cases} \big(0,\ t(z_k)\big) & z_k < z_s \\
\big(t(z_k),\ 0\big) & z_k \ge z_s \end{cases},
\tag{R14.11}
$$

with $z_s$ the first station past $z_e$. The thin cap's rows close onto the skin's
inner face on $z_s$ (quadrilaterals sweep to wedges over the bay before it, as in a
ramp) and the thick cap's rows open from that face over the same bay, where they are
the cavity's: the bay before $z_s$ has the thin cap closing linearly and the cavity
down to the skin beside the thick cap's end face, which is on the station. The mesh
therefore differs from the geometry in that bay only: it has the cap's volume
$\tfrac12 A(z_{s-1})\,(z_s - z_{s-1})$ there, $A$ the cap's area, where the geometry
has the thin cap to $z_e$ and the thick one from it. A `clamp` event gives
$z_s - z_e$ and $t^-$; a station just past $z_e$ makes both small. This is joined
where $t^- \le 0.1\,t_c$; any other change of a part is refused.

Before the event the cap goes on past the web that stays, which stands on the cap's inner
face (R5.7); past it the cap ends on that web's face and the web runs to the skin. The
mesh cuts the cap in two at the row line of that web which the cap's end face stands on
past the event: one part stays and the other stops. The cap's rows under the web's foot are the
stopping cap's before the event and the web's own after it, on the web's lines beside the cap's
end face. No row is added: the web's nodes at the depths of the cap's rows are those rows' nodes.

No station has both sub-layers with a thickness, so the one topology is that of a
station before the event meshed with the cap in two halves, and every station's own
section, that one's too, is placed on it by its nodes' names. A cap's parts are
known along the span by where they are (the middle of a part over the chord), not
by the section's count of them, and each end face is a column named by its part.
The part that stops has past the event the lines of its two faces, at the places
the shell's columns give them, and its rows closed between them; the wall under it
takes the regions of the station's own section. The web that the part ended on has
the cap on one face only past the event: the thick cap's row line still crosses the
web from the other face, and its node on the bare face is the web's own. Beside
that face one quadrilateral of the closed rows keeps an area, a triangle with one
corner on that node, and sweeps to a wedge of the cavity. The web that ends is
carried past its end as lines of the mesh in the cavity, as a web absent from a
station is. A web whose junction with the loop is a run end at one station (the
last web of a cap) has the junction's row line at every station.

### 3.7 Layers that end inside a wall

`section_solid_mesh(..., extents=)` takes layers that cover part of a wall
(`structure.LayerExtent`: a window $[t_0, t_1]$ of a run, a thickness $g_j(t)$ and a
position in the stack). At a place $t$ the stack is the extents that reach it, in order,
and nothing else. Counting $j = 1, 2, \dots$ inward from the outer mould line, the row lines
of a skin or cap stand at the depths

$$
n_i(t) = \sum_{j \le i} g_j(t)\,[\,t_{0,j} \le t \le t_{1,j}\,],
\tag{R14.13}
$$

so the outer mould line does not move, and where layer $d$ ends every layer inside it
steps out by $g_d$ on one normal. A web's stack is centred on its mid-line, so there the
step is $g_d/2$ on each face. The area of layer $j$ on a run of curvature $\kappa$ is

$$
A_j = \int_{t_{0,j}}^{t_{1,j}} g_j \left(1 - \kappa\,\bar n_j\right) \frac{ds}{dt}\,dt ,
\tag{R14.14}
$$

with $\bar n_j(t)$ the offset inward of the layer's middle from the mid-line: its share of
the cut, which the elements of that layer cover.

**The column at an end.** Each $t_{0,j}$, $t_{1,j}$ is a column of the loop. It carries
the union of the two sides' depths (R14.13), so an element on either side of it has all of
the nodes on its own edge. In the segment on one side, each row is meshed between its own
two row lines, with a triangle for each depth on one edge that the other does not have. A
row's elements therefore never cross into another layer. The end face of layer $d$ is on
the column's normal, shared with the layers inside $d$ on the other side, which step
there: a blunt end with no resin pocket (decision 0050 rule 7). At the innermost end the step is a
free face of the wall, a side of the core.

**A layer whose thickness goes to zero** shares its two row lines there, and its last row
is triangles. A thickness that varies along the wall is read at each column and at each
mid-side node.

**A layer on a whole host.** An extent whose host is a cap or a skin covers the runs the host
is in at the cut: $t_{0,j}$, $t_{1,j}$ and $g_j$ are read in the host's own $t$, which (R9.43)
gives from each piece's. An extent on one piece stands for its layer there.

**Caps.** On a run that holds a cap, an extent is the cap's where its key is, or where at
its deepest it lies more than half inside the skin's own depth. The cap's extents end at
the cap's end faces, wherever their windows end. A web that stands on a cap is no end of
it: the layers run on under the web, which stands on the wall's inner face (BG-276), as the
cap does without extents (R5.7). A mesh where a layer has a hole, an arc
inside its own window with no element of it between two that have one, is refused. An extent's
end in the arc a slanted end face leans over takes the face's column.

That holds where the layers given beside the end faces are as deep as the section's own skin and
cap, or where a run there has no layers given. Where they add up to other depths the section's
face does not fit them: it starts and ends at the wrong depths, and crosses the columns beside it
(BG-293, BG-302). There the cap has no end face of its own. Its layers end where their windows do,
on the wall's normal, as every layer's edge does, and each layer has the area of (R14.14).

**A bend tighter than the layers are deep.** The layers can be much deeper than the section's own
skin: a core or a reinforcement round a trailing-edge base. Where the outline bends with a smaller
radius than their depth $D$, the normals of the bend cross before the inner face. That face has one
corner there, $\mathbf{C}$, found on the outline's polygon: each edge moves in square to itself, an
edge whose length is used up is taken out and its neighbours meet instead, the one used up first
going first, until every edge left has a length at depth $D$. The edges taken out between two that
stay are the bend, and $\mathbf{C}$ is where the lines of those two meet. The bend's ends are the two
places whose own normal passes through $\mathbf{C}$. A column between them runs from its own point
$\mathbf{X}$ of the outer face to $\mathbf{C}$, with $c = D/|\mathbf{X} - \mathbf{C}|$ in (R14.2),
so its rows are the depths' shares of that length, and all of them end on one node (BG-249). Where a
layer stops inside the bend, $D$ is the deepest stack there, and the columns of a thinner one end
short of $\mathbf{C}$. A turn of less than 20° in all is the wall's own curvature, and one of more than
135°, or a corner within 1.05 $D$ of another wall, is two walls that close on each other, which the wedge
below shares out. The wall is not thin in a bend: its columns are cut short by the corner, not by a wall opposite. Between the bend's
ends (R14.14) is not a layer's area: on a corner of angle $\theta$ with no radius, a layer $t$ thick
whose middle is at depth $\bar d$ holds $t\,\bar d\,(2\tan(\theta/2) - \theta)$ less. For $\theta$ to 111° that is
under the $t D$ that Limit 14 allows a layer at a run's end, where the corners of a trailing-edge base are.
A sharper bend, or one inside a run, can be refused there though its mesh is sound.

**Webs.** A web whose layers end along it is a chain of straight bands, one for each
stack. Two bands meet on one row of nodes that carries both sets of row lines; the
elements each side of it are made as in the loop. Beside a cap's end face no row of the
web splits a side of the cap's elements: the row ends on the nearest of the cap's own
nodes. Where a layer of the skin ends inside a web's foot, the web's material fills the
corner: a triangle between the step and the web's next line on the thinner side, or a
quadrilateral where the gap between two layers is narrower than the web.

**The trailing-edge wedge.** The walls close by (R14.15), with any two stacks. The section's own
regions part the two skins on the medial axis, which is the same rule where the stacks are equal, and the
section's own skin has one thickness on both sides. With prescribed columns the thicker
stack is pressed to the medial depth (R14.4) by itself from where it reaches the axis, and the two are
paired from where the thinner one reaches it too. If at the
trailing edge of a medial cut a skin's stack is thinner than the medial depth, the skins
do not meet on the bond and the section is refused, with the margin.

**Records.** A node on an extent's end belongs to the side whose row line it is, and
`SectionSolidMesh.node_edge` names the extent and the end: along the span the node goes
with the end, $dt/dz = dt_{0,j}/dz$, and `span_rates` includes it.

## 4. Algorithm

1. Build the loop spline and its stations (run ends, web feet, cap faces, then
   stations at most $h$ apart).
2. For each station, the column: (R14.1), or (R14.2) at a run end with
   $\theta \ne 0$.
3. Where the gap is under the two stacks: bracket the wedge, solve (R14.4) at each
   station of one side, pair the other side's stations through the medial nodes,
   scale the rows by $m/D$.
4. Webs between the loop's inner faces, then cells; elements from the node grid.

## 5. Implementation

| Result | Function |
|---|---|
| (R14.1) | `mesh.solid.section._Loop.at`, `_Loop.column`, `_Mesher.column_point`; read back by `SectionSolidMesh.node_a`, `node_n` |
| (R14.2) | `mesh.solid.section._Loop.column` (returns $\mathbf{P}$, $\mathbf{b}$, $c$) |
| Section 3.2, a bend tighter than the wall | `blade.inner_corner` (the point and the two distances); `mesh.solid.bends.tight_bends` (its columns); the regions' side of it in `blade.solid_regions._end_columns` |
| (R14.4) | `mesh.solid.section._medial_depth`; pairing and row scale in `_Mesher._wedge` (`SectionSolidMesh.node_scale`) |
| Section 3.4, the slivers and the check of the areas | `mesh.solid.chords.chord_area`; `_Mesher._check_regions` |
| Definition 1, an edge kept straight | `mesh.solid.section._edge_curvatures`; the breaks in `_Loop.breaks`, `_Loop.corners` |
| Section 3.1, columns beside a cap's end face | gallery sections with caps of 20 and 40 mm on 6 mm skins beside leaning webs (box-spar, four-web and five-web layouts): every Jacobian positive, every region present, each region's area within 2 % of its own (Section 3.4); a stub at a run's end does not turn the column | `test_a_thick_cap_beside_a_leaning_web_keeps_every_region_bg199`, `test_a_stub_at_a_run_end_does_not_turn_the_column_there_bg199` |
| Section 3.1, a web's side on a cap's end face | equations: a 20 mm web that leans by 0.78 of its thickness, with the cap's end at five places under its side, at 1 and 2 rows a layer: the web and both caps have the section's area to 2 mm² | `tests/mesh/test_solid_face_feet.py` |
| Section 3.4, the slivers | equations: a quarter ring of 2 and 5 elements, linear and quadratic, whose area error the slivers give to 1e-6 of itself, and the segment of one arc in closed form; a band that ends short and an edge across a corner give none; numerics: 60 mm linear elements pass the check and a cap 0.4 % short does not | `tests/mesh/test_solid_chords.py` |
| Section 3.1, cavities | two cells that touch at one node give two rings | `test_two_cells_that_touch_at_a_node_have_a_ring_each_bg197` |
| Section 3.2, a bend tighter than the wall | numerics: a base rounded at 0.5, 0.8 and 1 times the skin's gauge, with elements from five gauges to a third of one: every Jacobian positive and every region's area held; equations: the inner corner of two straight walls joined by an arc is the plain corner's to round-off | `tests/mesh/test_solid_blunt_base.py::test_a_base_rounded_tighter_than_the_skin_meshes_at_any_element_size_bg249`, `test_the_inner_faces_of_a_tight_bend_meet_where_two_straight_walls_do_bg249` |
| Limit 13, equations | two unit squares that lap by 0, 1e-6 and 0.25 m, the last two refused | `test_the_overlap_of_two_squares_is_its_closed_form_bg293` |
| Limit 14, equations | the area given to each layer of a ring is that of its annulus | `test_the_area_given_to_a_layer_of_a_ring_is_its_closed_form_bg302` |
| Limit 14, numerics | a sound mesh passes, and with one layer's elements under another's name on one wall is refused | `test_a_layer_meshed_in_place_of_another_is_refused_bg302` |
| Section 3.7, a cap's end, equations | a ring of 80.5 mm of layers on a skin of 0.5 to 80.5 mm and a cap of 0.5 to 80 mm: no overlap, and the ring's area | `test_the_layers_make_the_wall_beside_a_cap_whatever_the_sections_gauges_bg293` |
| Section 3.7, a cap's end, equations | a 50 mm cap layer that runs 2 mm onto a skin of 15 mm: each has its window times its thickness there, for a cap of 5 and of 50 mm | `test_a_cap_layer_that_runs_onto_the_skin_leaves_the_skin_its_own_bg302` |
| Limit 11 | a needle 40 um high on a 24 mm wall edge that bows 20 um: the edge is made straight, with one `clamp` event; under a triangle of its own height it keeps its bow. A mesh with one element turned over is refused | `test_a_curved_wall_edge_that_folds_the_needle_on_it_is_made_straight_bg220`, `test_a_mesh_with_an_element_inside_out_is_refused_bg220` |
| Limit 10 | a mesh without a core, with a fifth of a cap in another region, or with 30 % of a core elsewhere is refused; a core 10 % off is not; a region smaller than one wall element is a `clamp` event; a walls-only mesh is not missing its cores | `test_a_mesh_without_one_of_the_sections_regions_is_refused_bg197` |
| Section 3.3, a wedge that ends on a blunt base | `mesh.solid.blunt.base_face` (the corners, $\mathbf{J}$ and $\mathbf{T}$); the wedge in `mesh.solid.blunt.wedge_on_base` and its last columns in `mesh.solid.section._Mesher._tail_columns`, the base's region in `_base_run`; the regions' side of it in `blade.solid_regions._nearer_side` |
| (R14.6), (R14.7) | `SectionSolidMesh.region_areas`, `element_areas`; `LayeredSolidMesh.region_volumes` |
| (R14.8), (R14.9) | `mesh.solid.layered._span_split` (each station's sub-layer thicknesses and the pocket), `SpanLayer`; the names of closed row lines in `mesh.solid.section._row_lines` |
| (R14.10) | `mesh.solid.layered._span_split` (a web's layer); a web's row lines by name in `mesh.solid.section._Mesher._webs` (`web_lines`), followed along the span in `mesh.solid.layered._build` |
| (R14.12) | `mesh.solid.layered._wedge_columns`; a web's columns in `_build` (`web_out`) |
| Section 3.5, a shell column that ends | `mesh.solid.layered._column_tracks` (the shell's columns along the span and what each closes onto); the closing in `_build` (`shut_cols`, `web_way`); the prisms in `_join_prisms` (R15); a web's columns numbered along the span by `mesh.solid.section._Mesher` (`web_column_ids`) |
| (R14.13), (R14.14) | `mesh.solid.wall_extents._WallExtents` and `mesh.solid.web_extents._ExtentMesher` (`section_solid_mesh(extents=)`): the stack beside a place in `_stack_beside`, the end columns in `_snap_edges`, the rows in `_strip`, the cap's end faces in `_drop_faces` and `_fit_faces`, a web's bands in `_pieced_web` and `_mesh_bands`, the wedge in `_wedge_ends`; each element's stack in `SectionSolidMesh.element_stack` and `wall_stacks` |
| (R14.11) | `mesh.solid.layered._part_events` (the event and the two sub-layers), `_part_tracks` (a cap's parts along the span); the part that stops as rows of no thickness in `mesh.solid.section._Mesher` (`ghost_parts`), a web's junction line by `web_junctions` |

## 6. Limits

1. **Mitre on curved runs.** (R14.3) is not corrected: at a run end with
   $\theta \ne 0$ on curved runs the deep nodes of the column are off the two
   offset curves by $e_\text{mitre}$. On the catalogue's layouts every run end on
   the smooth skin has $\theta = 0$.
2. **Medial axis of a polyline.** (R14.5): the medial nodes follow the cut's outer
   ring, so they do not improve with $h$.
3. **Tolerances that scale with $h$.** Stations, feet and faces closer than
   `Tolerances.fidelity` times $h$ are merged, so a web foot or a cap face can sit
   up to $10^{-3}h$ from its place. This is first order in $h$ with a small
   constant: measured, web and cap areas move by up to $8\times10^{-5}$ of
   themselves between $h = 80$ mm and $h = 10$ mm, with either element order. The
   merge distance is the likely cause; it has not been isolated.
4. **Cells.** Core triangles are straight-sided inside a cell and take their curved
   edges from the walls around them; (R14.6) and (R14.7) apply to those edges.
5. **Records.** A node on a cap's slanted end face or at a pinched tip has a record
   that places it only approximately on another field (plan SR10); this does not
   affect the mesh itself.
6. **Layers that stop.** (R14.8) is joined for the skin's layers (given on every
   skin run alike) and for a cap's, (R14.10) for a web's. A web whose mid-line would
   pass into another sub-layer where one stops is refused (its junction's row line
   would have to cross a layer). A sub-layer that starts or stops at a step of the
   geometry must be next to the cavity. A cap's end face that steps along the arc is joined where
   the cap is a wall's innermost layer and the face steps once along the span. A face that stands on
   a web's row line at its own stations stands on that line's foot at the others, with the slant it
   has against the web. A part of a cap that ends with a web is joined where the cap has thinned to a tenth of its
   thickness past the event or less (R14.11), one such event a cap and none in a chunk with a face
   that steps along the arc; the event is on the first station past it. A chunk that runs on past
   the web's end to where the trailing-edge wedge takes in the ended web's place is refused: the
   wedge pairs the columns of the two skins there, which a station with the cavity open between
   them does not. (A shell column that the wedge takes in along the chunk is joined, (R14.12);
   the lines of a web are not.) A shell column that ends along the chunk is followed (Section 3.5)
   where it ends in one of the shell's five-node elements and the chunk has a station with every
   column; a shell with three-to-one bays, two columns that run on to one, a column that ends and
   starts again, and a chunk whose widest station is not a station with every web are refused. Two ramps that overlap on the loop, and a sub-layer that
   starts where another has stopped with no station holding both, are refused. A
   core beside a closing row keeps its triangles: the two that stand on the row
   become wedges with one edge shut to a node (`LayeredSolidMesh.collapsed`), whose
   Jacobian is positive inside and zero on that edge, so a consumer must integrate
   them at interior points. Where carrying a core's triangles with the wall folds
   one at such a station, the core's own nodes are placed there by Laplace's
   equation on the triangles' graph; a triangle that is still folded is refused.
7. **A web's junction line.** A web's row line through its junction with the loop
   ends on the junction's column of the skin, whose inner node is off the web's
   mid-line by about half the skin's gauge times the slope of the skin there
   (0.3 mm on the NACA 2418 box spar). The web's faces and thickness are right;
   the two rows either side of that line are not equal (bug BG-121). This does not
   improve with $h$.
8. **Layers that end inside a wall.** Ends closer than $10^{-3}h$ to one another, to a run's
   end or to a cap's face are one column (a `clamp` event gives the distance), and so is an
   end under a slanted cap face, up to about 1 mm away on the test blade. A web must have its
   geometry's thickness where a cap ends on its faces, to 5 %. A web's layer has one
   thickness from end to end of its window. A change of a web's stack
   inside the skin is left out (a `clamp` event). A pocket between the two skins in the
   trailing-edge wedge, where an inner layer ends and what is left does not reach the medial
   axis, is left empty. An end too close to a corner for the layer's thickness turns an
   element inside out; the mesher refuses it with the margin. Prescribed columns, and so the
   layered solid, do not take extents. `thickness_velocities` of a layer follows one side's
   row line at an end where the lines of the two sides stand at one depth: the layer's own
   area rate is within 1 % there, on the ply layups of the tests.
9. **A blunt base.** A wedge that ends on a base lower than two walls closes on the base's
   two corners (Section 3.3). Two things are left. The layered solid, and any mesh with
   prescribed columns, still closes a pinched base onto one of its corners and leaves the
   triangle to the other out: on a 6 mm base with 3 mm skins at $h$ = 5 mm the area is 0.13 %
   low, and this does not improve with $h$. And the elements between the last columns and the
   base are each one region's, where the section's regions can part them along a line: with a
   bond and a base 0.8 to 1 skin high, about 2 mm$^2$ of a 3 mm skin are in the next
   region's elements, the walls' sum being right.

10. **The mesh is checked against the section's regions.** `section_solid_mesh` compares the
    area of each region's elements with the region's own and refuses the mesh beyond a
    tolerance. For a wall region that is $\tfrac{1}{640}$ of the region (0.16 %) or
    $\tfrac{1}{32}\,\bar t^{\,2}$, whichever is more, with $\bar t$ twice the region's area
    over its perimeter; it holds for the difference as it is or for what is left of it when
    the slivers of Section 3.4 are taken off ($\Delta A_0$), so a coarse mesh of a right
    section is not refused for its element size. The two numbers are chosen, not derived. On
    the catalogue's 120 sections, at both element orders, $\Delta A_0$ is at most a tenth of
    the tolerance; the smallest known fault, a cap 0.18 % short (BG-252), is above it. The
    second term is for regions of a few square wall thicknesses, where one node a little off
    a mitre or a web's foot moves an area of that order. For a core the tolerance is 20 %: a
    core is cut by the section along a plumb line where the mesh follows a leaning web
    (BG-205). A region smaller than one element of the thinnest wall
    may have no element of its own; its material is in the next region's elements and a
    `clamp` event names it. With extents (Limit 8) a missing region and a hole in a layer are refused, since
    layers that end take area from the cut's regions. The layered solid is checked here for its webs only (BG-303);
    its volumes are checked in its tests.

11. **Every element is checked.** `section_solid_mesh` refuses a mesh with an element whose
    Jacobian is zero or negative at one of its Gauss points or corners, and names the worst. A core
    triangle that a curved wall edge would turn inside out does not come to that: the edge's
    mid-side node is put on the middle of its chord first, a `clamp` event with the distance
    it moved, so that one edge of the wall is straight where (R14.1) would bow it (BG-220).
12. **A corner rounded a little, on a thick wall.** Where the outline's corner at a trailing-edge base has a
    radius of about half the wall's gauge or less, the mid-line has a sharp corner and the column at it is
    the mitre (R14.2), whose outer end is outside the round corner. The closure and the skins are then
    off by an area of the order of the square of the radius, which does not fall with the element size.
    Section 3.4's check allows that on a long base and refuses the mesh where the base is not much longer
    than the wall is thick (BG-249).
13. **No two elements cover the same material.** `section_solid_mesh` sums the elements' areas and
    compares them with the area of their union. A sound mesh tiles the material and the two agree to
    round-off, bounded by the coordinates' spacing times the length of all element sides times
    $1 + \log_2$ of the number of elements. To that comes the square of the merge distance (0.001 of the element size, and at most half the thinnest row of a web):
    points closer than that are one to the mesher, and two columns of a closing trailing edge can
    cross within it. An overlap let through this way is a `clamp` event with its area. More is refused. A hole and an overlap can cancel in every layer's area, and
    each element can still be the right way round (BG-293), so no other check sees them.
14. **Layers that lost their place.** With layers (Section 3.7), `section_solid_mesh` compares each
    layer's meshed area on each run with the area it was given, which (R14.14) gives from the
    outline, the layer's window and its thickness, before any edge is moved. An edge of a layer
    may lean by up to the wall's depth $D$, on a mitre or a cap's end face, so a step $\Delta t$ in
    the layer's thickness allows $\Delta t\,D$; a straight-sided element over an arc of angle $b$
    allows $b^2/8$ of its area. In the closing trailing edge, where the skins press the layers, a
    layer may be smaller than given and never larger. Outside these the mesh is refused. A layer
    in place of another over a whole wall is caught so (BG-302). This check does not see a hole that an overlap cancels; Limit 13 does.
15. **The closing trailing edge.** With prescribed columns, and in the span mesh, the layers are pressed
    to fit the wedge: the stack has its area and each layer has not (BG-285). Layer by layer, the end face of a layer
    that stops inside the wedge bends with its column on the medial axis, where (R14.15) has it straight on
    the wall's normal: the layer's area is off by up to $2\beta\,(D - m)^2/2$ there, whatever the element
    size, 0.15 % of a 12 mm layer 0.3 m long at $\beta$ = 8°. The mesh's nodes on the contact line are recorded at
    their depth from their own side, so a rate (`thickness_velocities`, `node_velocities`) does not slide them
    along the line (BG-274). A section whose walls are thicker than it over more than half its outline, as at a solid
    blade tip, is refused.

## 7. Verification

| Result | Check | Test |
|---|---|---|
| (R14.16) | equations: each layer's area in a straight wedge, equal and unequal stacks, to 2 × 10⁻⁵ of the area it loses | `tests/mesh/test_solid_closing_edge.py::test_each_layer_ends_where_the_walls_meet_bg285` |
| (R14.15) | code to code: each layer's area against a count on a grid that knows only the rule, on blunt bases and with layers that end in the wedge, to 0.2 mm² | `::test_layers_against_a_count_of_the_rule_bg285` |
| Section 3.3, slits | equations: the area of the slit past two layers' ends | `::test_a_slit_stays_empty_and_is_reported_bg285` |
| (R14.2) | on a four-sided loop the mitre point at $n/c$ is at distance $n$ from both sides' lines, and $c = \cos(\theta/2)$, to round-off | `tests/mesh/test_solid_constructions.py::test_the_mitre_of_two_straight_runs_is_on_both_offset_lines` |
| (R14.3) | on two arcs of radius $R$ the mitre point is $\kappa n^2\tan^2(\theta/2)/2$ off the offset arc, to the next order in $n/R$ | `test_the_mitre_of_two_curved_runs_is_off_their_offsets_by_the_curvature_term` |
| (R14.4) | the medial depth of a straight wedge is $r\tan\beta$ to $10^{-15}$ m | `test_the_medial_depth_of_a_straight_wedge_is_exact` |
| (R14.5) | moving the far side by $\delta$ moves the depth by $\delta/(1 + \cos\varphi)$ | `test_the_medial_depth_moves_by_no_more_than_the_far_side_does` |
| Definition 1, an edge kept straight | a 60 mm base between corners with a point every 2 mm: the curve stays within the bow it is allowed, where one spline leaves the base by more than 1 mm | `tests/mesh/test_section_solid_mesh.py::test_a_curve_does_not_bow_off_a_long_straight_edge_beside_a_rounded_corner_bg204` |
| Section 3.3, where the wedge is | NACA 0018 box sections with bases of 3 to 20 mm and skins of 3 and 6 mm: every Jacobian positive, the elements fill the outline to $10^{-4}$ | `tests/mesh/test_section_solid_mesh.py::test_a_square_trailing_edge_corner_is_not_a_thin_wedge_bg190` |
| Section 3.3, a wedge that ends on a blunt base | sections with a pinched and a bonded trailing edge, bases of 0.5 to 2 skins on thick and thin aerofoils, three sub-layers a skin: every Jacobian positive and every wall's area within 1 mm$^2$ of the section's; a bond on a slender wedge has the section's area; the two trailing skins of a section with a base three skins high are one piece each; a wedge of straight sides gives $\mathbf{J}$ and $\mathbf{T}$ to $10^{-9}$; the bond of a cusped, cambered aerofoil has the section's area within 1 mm$^2$ | `tests/mesh/test_solid_blunt_base.py` |
| (R14.6), (R14.7) | on a NACA 2418 box-spar section the observed orders are 1.8 (linear, 40 to 20 mm) and 3.3 then 4.2 (quadratic, 80 to 40 to 20 mm); at 20 mm the quadratic mesh's area is within $10^{-6}$ of the 10 mm mesh | `test_area_error_orders_of_linear_and_quadratic_elements` |
| (R14.8), (R14.9) | a 1 mm sub-layer of a 4 mm skin stopped at a station, innermost, middle and outermost, linear and quadratic: its elements end on free faces at the station, the ramp bay is short of the full section by half the sub-layer's volume within 2 %, the bays either side are full within $10^{-4}$, and no two nodes share a place. A 2 mm sub-layer of an 8 mm cap, on caps that end on webs and on caps with free end faces: the same, every element valid, every face shared by at most two elements, and the cap's volume the section's within 0.5 % | `tests/mesh/test_layered_solid_drops.py` |
| (R14.10) | a 6 mm web on a box-spar blade that loses a 1 mm sub-layer on each face, a 2 mm one in its middle (quadratic), and 1 mm on one face: the web is as thick as the geometry before and after, about one mid-line to $10^{-9}$ m; the sub-layers that stay keep their volume within $10^{-3}$; the ramp bay is short by half the stopped sub-layers' volume within 2 %; the skin's strip between closing feet is wedges in the ramp bay only. A web whose mid-line would pass into another sub-layer is refused | `tests/mesh/test_layered_solid_drops.py` |
| (R14.11) | a five-web NACA 0018 blade tapered from 1.0 to 0.7 m chord whose aft web ends at $z = 1.946$ m, meshed from 1.8 to 2.1 m with a station at 1.96: five webs before the event's station and four from it on shared nodes, hexahedra and wedges, no face used more than twice; each cap's volume within $2\times10^{-3}$ of its sections' in the bays either side and within 1 % of $\tfrac12 A\,\Delta z$ in the event's bay; skins within 1 %, webs within $2\times10^{-3}$; quadratic elements valid | `tests/mesh/test_layered_solid_drops.py` |
| (R14.12) | the five-web blade of (R14.11) from 1.0 to 1.9 m at 60 mm, where the last shell column of one skin is outside the wedge at 1.0 and 1.5 m and inside it at 1.9 m: one topology (equal element counts in the two bays), every Jacobian positive, no face used more than twice, the shell's nodes on the columns that are left, caps and webs within $2\times10^{-3}$ of their sections' volumes; quadratic elements valid from 1.5 to 1.9 m | `tests/mesh/test_layered_solid_mesh.py::test_a_shell_column_the_trailing_edge_wedge_takes_in_along_the_chunk_is_a_column_at_no_station` |
| Section 3.5, a web's columns | the five-web blade of (R14.11) from 1.0 to 1.5 m at 30 mm, where the aft web's one shell column is on a cap's row line at 1.5 m and clear of it at 1.0 m: the chunk builds, every Jacobian positive, no face used more than twice, the webs within $2\times10^{-3}$ of their sections' volume | `tests/mesh/test_layered_solid_mesh.py::test_a_webs_shell_column_that_nears_another_of_its_lines_is_a_column_at_no_station` |
| Section 3.5, a shell column that ends | a NACA 0018 box spar tapered from 1.0 to 0.7 m chord, meshed at 25 mm on stations 0.5, 2.0 and 3.5 m with the shell's five-node elements: the wall is hexahedra and prisms but for the trailing edge's wedges, every Jacobian positive, no face used more than twice, no node twice, caps and webs within $2\times10^{-3}$ of their sections' volumes in each bay, every node of the loop on its column; the quadratic solid there keeps wedges and hexahedra; the three-to-one shell is refused by name; a chunk with no count change is node for node the mesh of the one-count shell | `tests/mesh/test_layered_solid_mesh.py::test_the_wall_under_a_five_node_shell_element_is_prisms`, `test_the_quadratic_solid_on_a_five_node_shell_keeps_wedges_and_hexahedra`, `test_a_shell_that_changes_its_counts_in_three_to_one_bays_is_refused_by_name`, `test_a_shell_of_one_count_gives_the_mesh_it_gave` |
| (R14.13), (R14.14) | on box-spar, four-web and five-web sections with a medial and a pinched trailing edge, skins of three plies, four-ply stepped caps and four-ply webs, some ending part-way: every skin and cap ply's area within $10^{-3}$ of the band between its depths, computed from the run's points alone (within $2\times10^{-6}$ on the caps' runs), a web's ply its thickness times its length to $10^{-9}$; the section's area that of the plain mesh to $10^{-5}$; no element inside out, no side shared by more than two elements, one outline. The walls' own layers given as extents make the plain mesh, to $10^{-14}$ m | `tests/mesh/test_section_solid_mesh_extents.py` |
| Section 3.7, a bend tighter than the layers are deep | equations: a 30 % section with an 80 mm base, square and rounded at 10 mm, under layers 15 and 30 mm deep, one of which stops inside the bend or at its end, at 50 and 10 mm elements: every Jacobian positive, each layer's area as given, a node within 0.5 mm of the corner of two straight walls of that depth | `tests/mesh/test_solid_blunt_base.py::test_layers_deeper_than_a_bases_bend_meet_on_its_inner_corner_bg249` |
| Section 3.7, records | area rates of layers that end, for their own thickness, against meshes of thicker and thinner layers (1 %); the span rate of a layer whose end moves along the span (2 %) | `test_thickness_velocities_of_layers_that_end`, `test_span_rates_follow_an_edge_that_moves` |
| (R14.1), Section 3.5 | region areas against the section's regions; bay volumes against Simpson's rule on the region areas; region volumes against OpenCascade's ruled solids | `tests/mesh/test_section_solid_mesh.py`, `tests/mesh/test_layered_solid_mesh.py`, `tests/validation/test_occ_layered_solid.py` ([V7](../v/V7_manufactured_and_independent.md), Section 3) |

## 8. References

The offset of a plane curve and its curvature are in {cite:t}`docarmo2016`. The
errors of the chord and of the parabola through three points are the interpolation
errors of {cite:t}`deboor2001`. The medial axis is used as defined in Section 3.3.
