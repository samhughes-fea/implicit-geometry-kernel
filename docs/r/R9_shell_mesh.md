# R9 · Shell mesh generation

## 1. Problem

`mesh.shell.shell_mesh` builds the blade's conforming shell mesh from a
`BladeGeometry`: quadrilaterals on the skin and web mid-surfaces, triangles on the
ribs and the tip closure. Its nodes lie on the mid-surfaces of the cuts
([R6](R6_midsurfaces_cells.md)) at a set of span stations; every element carries
the partition it lies on, with that partition's thickness, layers and cap
eccentricity ([ADR 0004](../decisions/0004-cap-on-skin-mid-surface.md),
[ADR 0005](../decisions/0005-kernel-shell-mesh.md)). This document derives the
choice of span stations, the chordwise element size, the placement of nodes and
mesh lines on each station, the span grading, the element data, the triangle fill
of ribs and the tip, the orientation rule and the hard invariants.

The default mesher since 0.9.6 is the $(t, z)$ partition mesher
([ADR 0015](../decisions/0015-partition-mesher.md)), used whenever the mesh is sized
by $h$ alone and the skin loop has the same partitions at every station. Otherwise
the ruled-strip mesher is used; Section 3.10 gives the rule it adds.

## 2. Definitions and assumptions

1. **Target edge.** $h$ (metres), or $h/c$ as a fraction of the local chord. The
   edge at $z$ is $s(z)$.
2. **Stations.** Span positions $z_0 < z_1 < \dots < z_{m}$ where nodes are
   placed; a bay is $[z_j, z_{j+1}]$.
3. **Skin loop.** The closed mid ring of the shell graph at a station, walked as one
   ring from the partition boundary nearest the trailing edge (TE). Its normalised
   arc length is $u \in [0, 1)$; each partition holds a $u$ interval.
4. **Mesh line.** A curve along the span on which a node sits at every station: a
   web foot, a partition boundary with no web foot on it, or a sub-partition band
   edge ([ADR 0016](../decisions/0016-property-only-sub-partitions.md)).
5. **Sagitta budget.** $\varepsilon = 0.0015\,c$ (`EPS_OVER_C`): the largest
   distance allowed between a straight element edge and the curve it replaces.
6. **Element data.** Each element records `surface` (skin, web, rib, tip closure),
   `partition`, `thickness`, `eccentricity`, `layers`, and the bay it is in.

## 3. Derivation

### 3.1 Target edge and span bays

Given $h$, $h/c$, or both, the edge at $z$ is

\begin{equation*}
s(z) = \min\big(h,\ (h/c)\,c(z)\big),
\tag{R9.1}
\end{equation*}

taking only the term that is given; a call with neither (and no station count) uses
$h/c = 0.05$. The stations start from the **anchors**, the topology events: the
root and tip, the forced stations of (R8.8), every rib, the start and end of every
partial region, and the observed span events of Section 3.2 (a web that enters or
leaves the section, a cap that meets or leaves the trailing-edge closure, a key
crossing). A defining station where nothing starts or stops is not an anchor
(BG-069): it samples a smooth loft, and the span sagitta (R9.15) adds a station
wherever the loft bows between two mesh stations. The section sample, from which
the mesh's cuts are placed, still keeps every defining station. A gap of length $D$ between anchors gets $n$ equal bays with the
step closest to $s$ inside $[s/2, s]$; the step $D/n$ falls as $n$ grows, so the
closest is the smallest admissible $n$:

\begin{equation*}
n = \max\Big(1,\ \Big\lceil \frac{D}{s} \Big\rceil\Big),
\qquad
\frac{s}{2} < \frac{D}{n} \le s \quad (n > 1),
\tag{R9.2}
\end{equation*}

with $s = \min(s(z_a), s(z_b))$ at the gap ends. The lower bound follows from
$n < D/s + 1 \le 2D/s$ for $D > s$.

### 3.2 Span events: where the section's topology changes

Every change of the section's topology along the span is a row of the mesh
(decision 0052, rule 3). The events are of two kinds. An **authored** event has its
$z$ in the inputs: the root and tip, a rib, the end of a web's, stringer's, ply
drop's or sub-partition's span window, a forced station. An **observed** event
follows from the geometry and has to be found:

* a web enters or leaves the section. A web frozen at the leading edge (LE) or pitch
  axis is dropped, not slid, where the inner mould line no longer holds it (R5.3),
  and it can enter again further out, so a web can have several such events;
* a spar cap meets or leaves the trailing-edge closure (Section 3.18): on one side
  of the event the closure and the cap share a node, on the other a strip of skin
  lies between them;
* two keys of the skin loop swap order (a key crossing).

The search samples the section at the knots of every span law and at four points in
each interval between knots, so a change is bracketed wherever two changes of the
same state are at least a quarter of an interval apart. Each bracket
$[z_a, z_b]$ with different states at its ends is halved, keeping the state at each
end, until

\begin{equation*}
z_b - z_a \le 10^{-7} \max(z_{\mathrm{tip}} - z_0,\ 1).
\tag{R9.3}
\end{equation*}

The event keeps its bracket. Its station is the end of the bracket on which the two
features share a node or the web is absent: the first cut known to be without the
web, and the contact side of a cap and closure. A half-step whose section cannot be
built leaves the bracket unresolved; it is reported as a `fallback` event and gives
no row.

**Events that share a row.** With `e = Tolerances.mesh_line` (0.1), an observed
event at $z_e$ that has another row within

\begin{equation*}
|z_r - z_e| \le e\, s(z_e)
\tag{R9.26}
\end{equation*}

takes that row $z_r$ in place of its own: the nearest row that is not an observed
event's, else the first observed event of its cluster. So a web that leaves the
section 3 mm from a rib ends on the rib's row, and the span has no bay shorter than
$e\,s$ from a pair of events. The web's strip is taken from the live end of the
event's bracket and reaches the shared row. The move is an accurate construction
with a stated bound (decision 0048): the feature's end stands at most $e\,s$ from
where the geometry has it, and each move is a `clamp` event with its distance. An
authored station or rib is never moved, and neither is a key crossing, whose two
lines must meet on a row until rule 1 of decision 0052 makes them one line.

The end of a band's span window (`sub_partitions`, a layer extent) is authored and
is a row of its own, unless another row stands within (R9.26) of it: a station, a
rib, or the end of another window nearer the root. Then it takes that row, with the
same bound and the same `clamp` event (BG-216). The band's lines begin and end on
the row its end stands on. A layer's share of an element (Section 3.12) is judged at
the element's centroid along the span, so the layer covers whole bays up to that row.

Explicit stations (`zs=`) are used as given and the events are added to them
exactly; (R9.26) applies to automatic stations only, where $s$ is known.

### 3.3 Chordwise element size

**Sagitta edge.** A chord of length $\ell$ on a circle of radius $R = 1/\kappa$ is
at most $\delta = R(1 - \cos(\ell/2R)) = \ell^2/(8R) + O(\ell^4/R^3)$ from the arc.
Setting $\delta = \varepsilon$:

\begin{equation*}
\ell_{\mathrm{sag}} = \sqrt{\frac{8\varepsilon}{\kappa}},
\qquad
\ell_0 = \min(h,\ \ell_{\mathrm{sag}}),
\tag{R9.4}
\end{equation*}

where $\kappa \le 10^{-12}$ gives $\ell_{\mathrm{sag}} = \infty$. The neglected term
makes the true height smaller than $\varepsilon$ by $\varepsilon\,\kappa^2\ell^2/48$:
1.2 % at a 15 mm edge on a 20 mm nose radius, 0.15 % on a 0.5 m radius.

**Windowed curvature.** $\kappa$ is the turn of the tangent angle $\theta(s)$ over a
window $w = 0.02\,c$ of arc, divided by the window (clipped at the ends of the run):

\begin{equation*}
\hat\kappa(s) = \frac{\big|\theta(s + w/2) - \theta(s - w/2)\big|}{w},
\tag{R9.5}
\end{equation*}

with $\theta$ linear between segment mid-points. On a circle of radius $R > w$ it
is $1/R$; a single kink of angle $\alpha$ gives $\alpha/w$ instead of $\alpha$ over
one short segment, so a polyline glitch does not shrink the mesh. Each partition
is measured on its own points, so a sharp TE or any other partition end is a mesh
line, not a curvature.

A bonded (`trailing_edge="medial"`) blunt face lower than two plies $t_{\min}$ has no closing
wall (decision 0030, amendment 1), and each skin runs on over its half of the face. That end piece is past
a corner, a turn of more than 30° at one vertex. No edge length makes a corner smooth, so
where the piece is at most $t_{\min}$ long $\hat\kappa$ is measured on the run without it. The chord that
cuts the corner is then at most $t_{\min}$ from the outline, the height below which the section models no wall either.
Each row's edges are then those of the row before the wall stopped, where the corner was the skin's end (BG-318).

**Grading.** The edge is then limited so that it grows by at most $g = 0.25$ per
metre of arc, by one forward and one backward sweep over the run's points:

\begin{equation*}
\ell_i \leftarrow \min(\ell_i,\ \ell_{i-1} + g\,\Delta s_{i-1}),
\qquad
\ell_i \leftarrow \min(\ell_i,\ \ell_{i+1} + g\,\Delta s_i).
\tag{R9.6}
\end{equation*}

The forward sweep makes $\ell_i - \ell_{i-1} \le g\,\Delta s_{i-1}$ and the
backward sweep, which only lowers values, makes $\ell_i - \ell_{i+1} \le g\,\Delta s_i$
without breaking the first bound, so $\ell$ is $g$-Lipschitz in arc length and never
above $\ell_0$. The refinement at the nose spreads into the flatter skin over a
length $(h - \ell_{\min})/g$.

### 3.4 Edge measure and node placement

The number of edges that fit between the start of a run and arc length $s$ is

\begin{equation*}
W(s) = \int_0^s \frac{\mathrm{d}\sigma}{\ell(\sigma)},
\qquad
W_{i+1} = W_i + \frac{\Delta s_i}{2}\Big(\frac{1}{\ell_i} + \frac{1}{\ell_{i+1}}\Big),
\tag{R9.7}
\end{equation*}

by the trapezoidal rule on the run's points; on the ring, the partitions' measures
are laid end to end. Between two consecutive mesh lines at $u_a < u_b$, segment $k$
gets the largest count any station needs, and its nodes are at equal steps of $W$:

\begin{equation*}
\begin{gathered}
n_k = \max_j \big\lceil W_j(u_b) - W_j(u_a) \big\rceil,
\\
u_{k,i} = W_j^{-1}\Big(W_j(u_a) + \frac{i}{n_k}\big(W_j(u_b) - W_j(u_a)\big)\Big),
\end{gathered}
\tag{R9.8}
\end{equation*}

$i = 0, \dots, n_k$. Each step is at most one unit of $W$, so every edge is at most
the local graded edge (to the trapezoidal rule's accuracy), and the count of each
segment is the same at every station, which makes the patch a structured grid.
Webs get the same treatment with $\ell = h$ (no curvature term). If the whole loop
has fewer than 8 edges, edges are added one at a time to the segment with the
longest edge, so a rib or the tip always has a ring to fill
([ADR 0007](../decisions/0007-rib-cells-as-triangles.md)).

**Columns faired along the span.** (R9.8) places each station's nodes by that
station's measure alone. Where a refinement comes and goes along the span (a
corner near the trailing edge that sharpens over a few rows), two neighbouring
rows put their nodes at different places across the segment: the columns lean,
and a column that moves $\Delta$ round the ring over a bay of length $\Delta z$
shears the quads beside it by $\arctan(\Delta/\Delta z)$. In a bay where the
segment's count changes, the columns beside a pattern lean by the pattern's own
mismatch, about one edge. Over every run of stations on which a segment has
width, with $f^0_{j,i} \in [0, 1]$ the place of node $i$ across the segment by
(R9.8) and $w_j$ the segment's width, the nodes are placed at the minimiser of

\begin{equation*}
\sum_{j,i} \big(f_{j,i} - f^0_{j,i}\big)^2
+ \lambda^2 \sum_{j} \sum_{(a, b) \in J_j} \Big(\frac{f_{j+1}(b) - f_{j}(a)}{z_{j+1} - z_j}\Big)^2 ,
\qquad
\max_{j,\ (a,b) \in J_j}\ \frac{|f_{j+1}(b) - f_{j}(a)|\,\tfrac12 (w_j + w_{j+1})}{\alpha_{ab}\,(z_{j+1} - z_j)} \le \tan\theta ,
\tag{R9.34}
\end{equation*}

where $J_j$ is the set of joins of bay $j$: places on its two rows that face each
other. In a bay of one count, node $i$ faces node $i$ and $\alpha = 1$. In a bay
where the count changes, a node that runs through faces its node on the other row
with $\alpha = 2$, and a node that ends in a pattern faces the place on the narrow
edge it stands under (a third or two thirds along it for (R9.28), its middle for
(R9.32)), free of the bound. $\tan\theta = 0.5$, so a plain column is held to about
$27^\circ$ and a column through a count change to $45^\circ$; a tighter bound there
presses the pattern's own quads out of shape. The fairing length $\lambda$ is the
smallest of half the shortest bay doubled $0, 1, 2, \dots$ times for which the bound
holds, and the doubling stops where a faired edge would leave $[0.75, 1.3]$ times
the edge (R9.8) gave it. A segment that meets the bound as placed is left as placed,
node for node. The system is $(I + \lambda^2 G^{\mathsf T} G) f = f^0$ with $G$ the
joins' difference quotients, solved once per $\lambda$ with every segment's two
mesh lines held. Where every bay has one count it parts by column, its matrix is a
symmetric M-matrix whose rows sum to one, and every faired row is a weighted mean of
the placed rows: the nodes keep their order and each column keeps its mean place
over the run. Through a count change the edge bounds keep the order. The lean a
pattern leaves is shared between the lean itself, shorter edges on the wide row and
a longer edge on the narrow row. The bound is on the move across the segment; the
lean the surface itself gives a column (taper, twist) is not counted.

A web's segments are faired the same way, each over every run of stations on which
the web has the same segments, with $w_j$ the segment's length on the web's section
line: the columns beside a web's count change lean as a skin's do, and without the
fairing the gallery's worst web quads (scaled Jacobian 0.585, at a change from nine
columns to seven in a bay half an edge long) were the plain quads beside that
pattern.

### 3.5 Mesh lines that exist only on part of the span

Every web foot is a mesh line at every station, so the number of lines round the
loop never changes. Where the web is absent, its foot is held at the station $r$
nearest that has the web, at the same fraction of the gap between the two
neighbouring lines that exist at both stations:

\begin{equation*}
u_{\mathrm{here}} = u^{-}_{\mathrm{here}}
+ \frac{u_{\mathrm{ref}} - u^{-}_{\mathrm{ref}}}{u^{+}_{\mathrm{ref}} - u^{-}_{\mathrm{ref}}}
\big(u^{+}_{\mathrm{here}} - u^{-}_{\mathrm{here}}\big),
\tag{R9.9}
\end{equation*}

where $u^{\pm}$ are the nearest shared lines above and below (the ring start and
end if there is none). The held line moves with its neighbours and cannot cross
them. Web feet are held first, among the feet alone, and keep that place when the
other lines are held: a partition boundary is told apart by the foot line before it,
held feet included, so the feet must stand where that was read. A boundary that is
there can then pass a held foot between two stations, where no web is: the foot is moved to the
side of the boundary it has at the station nearest to where its web is, just beside the boundary,
and runs straight on from the boundary's end, so the boundary keeps one key and a partition's
edge is one mesh line (BG-247). A foot that is there is never moved. Several lines may stand on
one point at the reference station, as where a cap edge has run onto a web foot, and
(R9.9) then needs their order to tell the neighbour. The foot decides first: a boundary
that follows an earlier foot is before it, one that follows it is after it. Then the
nearest station where the two lines are known and apart decides, then their order at the
station next to it. The same rule lists the lines round the ring. A partition boundary with a web foot on it is that foot's line; one without is
a line of its own. A cap edge that moves from one web foot to another where a web
ends therefore moves between two existing lines. The lines must come in the same
order, and two lines that meet (share a node) must meet, at every station;
otherwise the mesher raises `PartitionMeshError` and `shell_mesh` falls back to the
ruled-strip mesher.

**Counts follow the width** (decision 0052, rule 2). A segment between two mesh
lines has a column count at each station, the count its width needs there: with
$W_j$ the segment's length in local edges at station $j$ (Section 3.4) and
$p = \min_j \lceil W_j \rceil \bmod 2$,

\begin{equation*}
n_j = \lceil W_j \rceil + \bigl((\lceil W_j \rceil - p) \bmod 2\bigr) ,
\tag{R9.28}
\end{equation*}

so the counts keep one parity along the span and an edge is between half the local
edge and the local edge wherever the segment is at least one edge wide. The sagitta
edge of (R9.4) is sized by the curvature at a point, so where the curvature changes
along an edge the chord can stand further off the section than $\varepsilon$. On
the skin $\lceil W_j \rceil$ is therefore raised, by up to four columns, until the
middle of every chord of the segment is within $1.02\,\varepsilon$, $\varepsilon = $ `EPS_OVER_C` $c_j$,
of the ring's smooth curve at station $j$ (the edge measure aims at $\varepsilon$ itself, and the 2 % keeps
round-off about it from changing a count): the chordal tolerance holds station by
station, not through a finer count carried over from another station. A width
that wavers about a whole number of edges must not change the count (a twisted
blade of one section has the same ring at every station, and its widths differ
only by round-off), so a station may take up to
$m_j = \lceil (1 + \sigma)\, W_j \rceil$ columns, with the slack
$\sigma = 0.1$ (`_COUNT_SLACK`), an edge no shorter than $1/(1+\sigma)$ of
the half-edge bound above. Walking the span, a run of stations keeps one count for as
long as one count of the parity lies in $[n_j, m_j]$ at each of them, and takes the
largest $n_j$ of the run. Of the two parities the mesher takes the one that least
often gives a strip of one column a second one, then the one with fewer changes of
count, then the one with fewer columns; (R9.28) is the count without the slack. A
segment the trailing-edge closure covers at some stations only is one run through those
stations and the open ones beside them, so the bay where the closure ends is plain quads
where the count allows; in such a segment a count the parity would lift past $m_j$ drops
by one instead where $n_j - 1 \ge \lceil W_j / (1 + \sigma) \rceil$, an edge no longer
than $1 + \sigma$ of the one asked for. A dip in
$n_j$ shorter than three stations is filled, and two neighbouring rows differ by at
most twice the smaller count. The pattern's inside edges are a third of the narrow row's
one edge, so a row of three beside a row of one narrower than $3e(1 + \sigma)$ local edges takes
one column itself where that is no longer than the contract's 1.5 edges. A bay between rows of $n$ and $n - 2t$ columns is
quads only: $t$ of the narrow row's edges each face three of the wide row's, with
three quads on the wide row, one on the narrow row and two nodes inside the bay
(origin `"transition"`). Walking the narrow row, an edge carries the pattern where
the wide row's third node ahead is nearer the edge's end than its next node, so the
patterns stand where the two rows' spacings part and the plain quads beside them
are not sheared. An inside node stands between its wide node $x_w$ and the point
$x_n$ at a third (two thirds) of the narrow edge,

\begin{equation*}
x = (1 - d)\, x_w + d\, x_n , \qquad
d = \min\!\Bigl(\max\!\Bigl(1 - \frac{\ell_n / 3}{|x_n - x_w|},\ \tfrac12\Bigr),\ \tfrac{999}{1000}\Bigr) ,
\tag{R9.29}
\end{equation*}

with $\ell_n$ the narrow edge's length: one wide edge short of the narrow row, which
keeps the pattern's corners open in a bay much longer than its edges. The node is
then moved onto the member's own section at its span position (the closest point of
the loop, or of the web's run, in a cut there), so it is on the geometry to the
cut's accuracy like a station node. Webs follow the same rule across their height. With `section_curve="spline"` an
inside node is on the cut's polyline, within the polyline's sagitta of the spline
the station nodes are on. `mesh.column_shell_mesh` keeps one count along the span
(the largest any station needs) and leaves held lines where they were; the layered
solid mesher builds on it (R14).
The trailing-edge closure keeps its own counts and its triangles (decision 0030).
Each element's `element_quality["target_edge"]` is the local edge the rule asked
for, the measure the sizing contract's bounds are taken against. A station's own
count now sets the chord height its edges leave, which the sagitta rule of
Section 3.4 bounds to first order in the edge.
A member narrower than that edge is its own size (decision 0052): the target of a
web element is at most the web's height at the two stations of its bay, and that of
an element in a strip of one column between two lines that are both there, or in the
trailing-edge closure, is at most the strip's width. Where held lines split the gap
between two lines that are there into strips of one column each, the size is that of the
whole gap: the held lines are the mesh's, not the member's.

**Counts solved together** (an option, plan row SS7). With
`column_shell_mesh(..., counts="solve")` the counts of a segment along the span are
one problem, the interval assignment of structured grids. Neighbouring segments share
a line but no count, so the problem separates by segment, and each segment's is a
shortest path: the count at station $j$ is a state $n_j \ge$ its need, a bay joins
two states its pattern can fill ($|n_{j+1} - n_j|$ a multiple of the step and at most
the step times the smaller), and the path minimises

\begin{equation*}
\sum_j \Big(\frac{n_j - \max(w_j, 1)}{w_j}\Big)^2
+ \sum_{j:\ n_{j+1} \ne n_j} \Big(c_0 + c_1\, t_j + c_2\, \big|\ln \frac{\Delta z_j}{e_j}\big| + c_3\, r_j\Big) ,
\tag{R9.33}
\end{equation*}

with $w_j$ the width in edges of the size asked for, $t_j$ the number of patterns in
the bay, $e_j$ the wide row's edge, $\Delta z_j$ the bay's length and $r_j = 1$ where
the bay touches a rib row. The first sum keeps the size close to the one asked for and
a strip narrower than an edge in one column; the second puts changes where the cells
are closest to square and away from ribs. Dynamic programming finds the least path
exactly; if no path satisfies the bounds the per-segment rule above is used and a
`fallback` event says so. On the eighteen gallery layouts at $h$ = 120 mm the solve
meets the sizing contract with the same worst scaled Jacobian as the per-segment
rule and between 1 % more and 6 % fewer elements, with up to eight more changing bays; it is not
better in quality, so the per-segment rule stays the default.

**Pentagon transitions** (an option, plan row SS8). With
`shell_mesh(..., transitions="pentagon")` a count changes by one, not by two: the
counts keep no parity, $n_j$ of (R9.28) with the slack and the run rule as above,
and two neighbouring rows differ by at most the smaller count. A bay between rows
of $n$ and $n - t$ columns has $t$ five-sided elements and $n - 2t$ quads: $t$ of
the narrow row's edges each face two of the wide row's and are one element with
them,

\begin{equation*}
P = (w_i,\ w_{i+1},\ w_{i+2},\ n_{q+1},\ n_q) ,
\tag{R9.32}
\end{equation*}

three nodes on the wide row and two on the narrow one, all five of them station
nodes: no node is made inside the bay, so no cut is taken there. Walking the narrow
row, an edge carries the change where the wide row's second node ahead is nearer
the edge's end than its next node, the rule of the quad pattern with two in place
of three. The element is a five-node entry of `elements` on the skin or a web; its
nodes run round it the way its surface's quads do, and `ShellMesh.pentagon_rows`
gives the two rows. Its reference shape is two squares side by side, not the regular
pentagon: its scaled Jacobian and condition number in `element_quality` are those of
the two quads it makes when the narrow side is cut at its middle, the worse of the
two (Section 3.16). The strict check asks that it is such a pair of rows and that
both those quads have their corners turning one way. A consumer needs a five-sided shell element, or a split of its own, to analyse
such a mesh; the quadratic mesher refuses it. The default stays `"quad"`, and one
mesh has one kind of transition. Lines that meet still end their strip in a
triangle (R9.30), and the trailing-edge closure keeps its own counts.

**A held line keeps clear** (decision 0052, rule 1). A line whose member is absent
at a station is held at the fraction of the gap it had where the member ended. A
web that ends as it nears another line would leave its foot held a hair from that
line for the rest of the span. A held line marks no feature there, so each run of
held lines between two lines that are present is spread to stand at least half a
local edge from its neighbours, or evenly where the gap is shorter than that. Held
lines that meet another line stay on it, and so do the closure's own lines at the
stations where the closure is.

Moved clear in one step, the line would take the columns beside it sideways in the bay
after the member's end, and that bay can be a sixth of an edge long. So the move grows
along the span. With $d_j$ the move wanted at station $j$ in metres round the loop
(zero where the line is there) and $\Delta z$ the distance along the span, the move made is

\begin{equation*}
\tilde d_j = \min_i \big( d_i^{+} + \lambda\, |z_i - z_j| \big)
- \min_i \big( d_i^{-} + \lambda\, |z_i - z_j| \big),
\qquad d^{\pm} = \max(\pm d, 0),
\tag{R9.41}
\end{equation*}

the largest that is nowhere more than wanted and changes by at most $\lambda$ = `LEAN` = 0.5
metres across per metre of span, the bound (R9.34) sets for a column. Two passes over the
stations compute it.

**A boundary keeps its line** (decision 0052, rule 1). The partition boundaries between the
same two kinds of partition, after the same web foot, are the same lines in the same order
at two neighbouring stations when there are as many of them at both and none moves more
than $\lambda\,\Delta z$ round the loop. Otherwise each is the nearest such line within 3 % of the
loop, or a new one. A cap edge that crosses a web foot ends as one line and starts as
another. At a station where it stands on the foot itself it is neither; the line it was
one station before, or is one station after, is held on the foot there, within the same
bound, so the partitions of both bays end where the section's runs do. An edge that leaves
the foot again on the side it came from, one station later or several, is still the same line. The end of the
trailing-edge closure is treated alike: where a cap takes the skin's place beside it, the
line that ends is held on the one that begins, and an end that leaves a foot beside another
partition than it came with keeps its line.

**Lines closer than $e\,h$ are one line** (decision 0052, rule 1). A section can put
a partition boundary a few micrometres from a web foot: the cap's edge and the skin's
edge at the foot are separate boundaries of the section, and round-off or half a web
thickness parts them. As separate lines each gap is a column far thinner than $h$.
With `e = Tolerances.mesh_line`, a partition boundary $a$ takes the place of a line
$b$ when, at every station $j$ where $a$ is real, $b$ is real too and

\begin{equation*}
|u_a^j - u_b^j|\, L_j \le e\, h ,
\tag{R9.27}
\end{equation*}

with $L_j$ the ring's length. Lines are taken in the order web feet, partition
boundaries, then by key, a line only takes the place of one that keeps its own, and
of several candidates the nearest is taken. The two lines then share a node at every
station and no column lies between them; both keep their keys in the skeleton. The
boundary's mesh line stands at most $e\,h$ from the boundary, each move is a `clamp`
event with its largest distance, and the section's regions keep the exact boundary
(decision 0048: an accurate construction with a stated bound). Two kinds of line do
not move: a web foot (two feet that close are a web that is ending, Section 3.2) and a
boundary of the trailing-edge closure, which shuts onto the ring start by its own
rule (Section 3.18). And no line moves over a web foot, held feet included: it is
told apart by the foot before it. A sub-partition band edge follows (R9.36) in Section 3.12. A boundary that is within
$e\,h$ of another line along part of its span only also keeps its place: joining the
two there changes the number of columns between two rows, which is rule 2 of the
decision.

**Lines that meet along part of the span.** A strip between two lines that narrows
to nothing (a cap edge that runs onto a web foot, the skin between the aft web and
the trailing edge) is a column of slivers from where it is thinner than $e$ local
edges. With $W_j(u)$ the edge measure of station $j$ (Section 3.4), two neighbouring
lines $a$, $b$ meet at station $j$ when

\begin{equation*}
0 < W_j(u_b^j) - W_j(u_a^j) < e ,
\tag{R9.30}
\end{equation*}

a condition per station, in local edges, so it follows the graded edge near a nose
or a junction. The line that marks less takes the other's place there: a held line
(Section 3.5, a feature absent at that station) before a band edge, a band edge
before a partition boundary, a partition boundary before a web foot; a web foot, the ring's ends and the lines of a
shut closure stay. A held line is measured in the longer of the edge at its station and
the edge at the station before, which is what the bay between is asked for. The move is at most $e$ local edges, at most $e\,h$, and is one
`clamp` event per pair of lines with the span over which they meet. The two lines
share a node where they meet. The segment between them has count 0 there and follows
the width (R9.28) on each run of stations where it is open, so in the bay where the
lines part it goes from 0 to its count: one triangle per edge, one where the strip
is one column wide. These are the only skin triangles outside the trailing-edge
closure (maintainer decision of 22 Dec 2026, decision 0052). A web within $e$ edges
of another line along its whole height is not merged, since its two feet would then
share a node: it stays a narrow member (Section 6).

**A web with more than one run.** A blade that narrows and widens again can lose a
web over its narrow part. The web's feet are one pair of mesh lines along the whole
span, held across the gap as before a web starts; the web itself is one strip per
unbroken run of stations, each with its own end rows, counts and block-graph member
(`shear_web_2`, `shear_web_2#2`). Each run reaches one row past its last station,
so two runs need three rows between them (BG-149).

### 3.6 Span grading

Curvature sizing shortens the skin edges near the nose. Without a matching span
step the quads there would be long in span and short across it. With $\bar\ell_j$
the typical loop edge at station $j$, the median of the graded edge over the loop's
arc length (half the loop's length has an edge at least that long), a bay is
split evenly into

\begin{equation*}
n = \Big\lceil \frac{z_{j+1} - z_j}{1.25\,\min(\bar\ell_j, \bar\ell_{j+1})} \Big\rceil,
\quad\text{reduced while}\quad \frac{z_{j+1} - z_j}{n} < \frac{h}{2},
\tag{R9.10}
\end{equation*}

in one pass. A skin edge shorter than $h/2$ is the geometry (a tight nose), and the
span step does not chase it.

An event row can stand much closer to another row than the target edge (a web that
starts 26 mm from the root). The bay between them is the geometry; the bays beside
it are graded so two neighbouring bays differ by at most $g = 2$ (decision 0052,
rule 4). A gap beside a bay of length $d$ shorter than half the target edge $s$ is
filled by equidistribution of the size function

\begin{equation*}
\sigma(z) = \min\bigl(s,\ d_a + \ln g\,(z - a),\ d_b + \ln g\,(b - z)\bigr) ,
\qquad n = \Bigl\lceil \int_a^b \frac{dz}{\sigma} \Bigr\rceil ,
\tag{R9.31}
\end{equation*}

with $d_a$, $d_b$ the short bays at its ends $a$, $b$ (a term is left out where that
bay is not short): the rows stand at equal steps of $\int dz / \sigma$. A pitch that
grows by $\ln g$ per unit of distance in bays grows by the factor $g$ per bay, and
no bay is longer than $s$. A gap with no short bay beside it keeps the equal bays of
Section 3.1. Where events stand so close that two bays side by side still differ by more
than $g$, the longer is halved, until none do; no bay gets shorter than the shortest there.

### 3.7 Quads and their data

Between stations $j$ and $j+1$, node $i$ of a row joins node $i$ of the next, so the
skin quad is $(a_i, a_{i+1}, b_{i+1}, b_i)$, and likewise on each web present at both
stations. A quad takes the partition that holds its mid-parameter at the lower
station, so a cap that ends at a station ends on that row (`owner_z`). Its wall is that
partition's in one section, half-way along the bay (`wall_z`):

\begin{equation*}
t_e = t_P\big(\tfrac12(z_j + z_{j+1})\big), \qquad P = P(z_j) \text{ at } \tfrac12(u_i + u_{i+1}),
\tag{R9.11}
\end{equation*}

and the same for the eccentricity $e$, the layers and their thicknesses. One section gives
them all, so a stack and its offset belong together (BG-067). The section is the middle one
because the wall's volume over the bay is then the midpoint rule: a gauge that runs
straight along the bay has its mean, and the error falls with the square of the bay's length. Read at the lower station it was out by half a bay times the change of gauge,
always on one side (BG-340). A change that starts and ends inside the bay is still seen only
if it is there half-way. Where the section half-way does not have the partition the lower
station's wall stands. An element of a count change that lies in one part of a bay has the
bay's wall too. The trailing-edge bond has a thickness per node of its section; an element
takes the mean at its two edges' places on it. Web feet are not welded: a web's end node
*is* the skin node on its foot line, by index, so the junction is conforming by
construction.

### 3.8 Ribs and the tip closure

At a rib station, and at the tip, the webs split the station's skin ring into $n+1$
cells (R6.17), each bounded by skin and web nodes of that station. Each cell is
filled with triangles whose boundary nodes are those nodes, so only interior nodes
are new. The fill places seeds about $r$ apart (`polygon_size`, default $h$): a
jittered lattice of candidates is kept if it is inside the cell and at least
$0.62\,r$ from its boundary, and then thinned by dart throwing on a background grid
of cell size $r/\sqrt2$, so that no two kept seeds are closer than $r$ (a grid cell's
diagonal is $r$, so it holds at most one seed, and a $5\times5$ block of cells covers
the disk of radius $r$) {cite:p}`bridson2007`. The cloud is triangulated by Delaunay
{cite:p}`bowyer1981,watson1981`, its boundary edges are recovered by flips, and up
to four Laplacian passes move each interior seed to the mean of its neighbours,

\begin{equation*}
\mathbf{p}_i \leftarrow \frac{1}{|N(i)|}\sum_{k \in N(i)} \mathbf{p}_k
\quad\text{if}\quad \mathbf{p}_i^{\mathrm{new}} \in \Omega
\ \text{and}\ d(\mathbf{p}_i^{\mathrm{new}}, \partial\Omega) \ge 0.35\,r,
\tag{R9.12}
\end{equation*}

with a new triangulation after each pass. Where the ring's nodes are much closer
than $r$ (the nose, sized by the sagitta edge), the lattice has no point near
them and the fill would close them as flat ears of three ring nodes. So each
ring node whose mean edge $e$ is below $0.62\,r$ also sends seeds inward along
its bisector, the first $0.87\,e$ in (the apex of an equilateral triangle) and
each next spacing 1.5 times the last, until the spacing reaches $0.62\,r$; a
seed of spacing $s$ is kept if it is inside the cell, at least $0.6\,s$ from
its boundary and $0.8\,s$ from every kept seed. A ring node beside a repeated
one (a closed trailing edge) sends none. Triangles whose centroid is outside the
cell, or whose area is below $10^{-16}$, are dropped, and so are slivers on three
collinear ring nodes. Each cell is then a triangulated disk: $V - E + F = 1$, and
the triangle areas sum to the area of its boundary ring.

### 3.9 Orientation

Element normals follow the right-hand rule on the node order. The skin is first made
consistent: walking the sheet across shared edges, a neighbour that runs a shared
edge the same way is reversed. The sign of the whole sheet then follows from the
divergence theorem. For the field $\mathbf{F} = (x - c_x,\ y - c_y,\ 0)$,
$\nabla\cdot\mathbf{F} = 2$; on the end faces of a bay, whose normals are along $z$,
$\mathbf{F}\cdot\mathbf{n} = 0$. So for outward normals the lateral surface of a
bay of volume $V$ gives, with $\mathbf{A}_e$ the vector area of element $e$ and
$\bar{\mathbf{x}}_e$ its vertex mean,

\begin{equation*}
\Phi = \sum_e \mathbf{A}_e\cdot(\bar{\mathbf{x}}_e - \mathbf{c})_{xy}
\approx \oint \mathbf{F}\cdot\mathbf{n}\,\mathrm{d}A = 2V > 0,
\tag{R9.13}
\end{equation*}

whatever the concavity of the section. The constant $\mathbf{c}$ (any point of the
station) cancels, since the in-plane vector areas of a closed band sum to zero. The
sheet is reversed if $\Phi < 0$. A web element is reversed if
$\mathbf{A}_e\cdot(\mathbf{x}_{\mathrm{TE}} - \bar{\mathbf{x}}_e) < 0$, so it faces
the TE; a rib or tip triangle is reversed if $A_{e,z} < 0$, so it faces $+z$.

### 3.10 Hard invariants and the ruled-strip mesher

A finished mesh satisfies, for every mesh the kernel means to build
(`check_shell_mesh`, `shell_mesh(strict=True)`): one entry per element in every
per-element field; at least three distinct nodes per element, all in range; finite
nodes and data with positive thickness; every node used and no two closer than
$10^{-9}$ of the bounding-box diagonal; no duplicate or zero-area element; and, for
each surface kind, every edge $\{a, b\}$ shared by two elements is run in opposite
directions:

\begin{equation*}
(a \to b) \in e_1 \ \Rightarrow\ (b \to a) \in e_2 ,
\tag{R9.14}
\end{equation*}

while an edge used by one element lies on the root station, on a web or on a
stringer. Given the blade, `check_junctions` adds the junction invariant of
decision 0017: a station node $\mathbf{x}$ shared by the skin and a web or stringer
lies on both mid-lines of the section at its span, $d_\text{skin}(\mathbf{x}) \le
\tau$ and $d_\text{web}(\mathbf{x}) \le \tau$ with the same $\tau$. The partition
mesher meets it by construction: every node row is a cut, and a web foot is the
point where the web's mid-line meets the skin's (offsets of order $10^{-15}$ m on
the test blades), so no Newton solve is needed while nodes lie on the section
mid-lines; `shell_mesh(strict=True)` checks it on partition meshes. The ruled-strip
mesher's feet sit micrometres off the cut and are not checked.

A partition mesh also carries its skeleton (decision 0015): one tagged line per
web foot, partition boundary, band edge, free member edge and the loop seam, with
its node id at each station (`ShellMesh.skeleton`, `skeleton.csv` in the mesh
tables). `check_skeleton`, run by `check_shell_mesh` whenever the lines are
present, holds each line to being a mesh line: its node $n_j$ at station $j$ lies
at $z_j$, the pair $\{n_j, n_{j+1}\}$ is an element edge, a loop line's node is on
skin elements, and a junction's node is on its member's elements wherever the
member is meshed and the line is not held.

The ruled-strip mesher (`method="ruled"`, removed in 0.9.9; kept here as the
derivation it followed) was used when the mesh was sized by `n_span`, $h/c$,
`region_h` or `refine`, or when the partition mesher refused the blade. It placed stations by (R9.1)–(R9.3) and (like the partition mesher, when
it chooses its own stations) adds a station at the middle
of any bay whose leading or trailing edge bows past the budget: with $\mathbf{a}$,
$\mathbf{b}$ the edge points at the bay ends and $\mathbf{m}$ the one at mid-bay,

\begin{equation*}
\Big|\mathbf{m} - \mathbf{a} - \frac{(\mathbf{m} - \mathbf{a})\cdot(\mathbf{b} - \mathbf{a})}{|\mathbf{b} - \mathbf{a}|^2}(\mathbf{b} - \mathbf{a})\Big|
> \varepsilon(z_m),
\tag{R9.15}
\end{equation*}

for up to eight rounds, unless the bay is shorter than $s/2$. The skin between the two
edges is held to the same budget. A blade whose thickness, camber or twist changes
along the span can bow there while both edges run straight. With $\mathbf{x}_i(z)$ the
placed outline at the $i$-th chord fraction, $\mathbf{a}_i$, $\mathbf{b}_i$ its points
at the bay ends and $\mathbf{n}_i$ the skin's unit normal at mid-bay, the bay is also
split where

\begin{equation*}
\max_i \Big| \Big(\mathbf{x}_i(z_m) - \frac{\mathbf{a}_i + \mathbf{b}_i}{2}\Big)\cdot\mathbf{n}_i \Big|
> \varepsilon(z_m) .
\tag{R9.39}
\end{equation*}

Only the part along the normal counts: a chord fraction that slides along the skin
leaves the surface where it is. So the row pitch follows the span curvature by the
budget the columns follow round the section. The ruled mesher then lofted named
region polylines with mapped counts through topology events. Each skin region's
edge count is its graded edge measure $W$ (R9.4)–(R9.7) on the station's mid
ring, rounded up to an even number, and its nodes sit at equal steps of $W$, so
a nose or trailing-edge corner refines its neighbourhood and not the whole region
(BG-068). Its strip construction is not derived here; it is kept for one release
after the switch (ADR 0015).

**Grading along the span.** The edge a row asks for at ring position $u$ is also
bounded by its neighbours': with $e_j(u)$ the edge of row $j$ from (R9.4)–(R9.7) and
$g$ the grading of (R9.6) per metre,

\begin{equation*}
e_j(u) \le e_{j \pm 1}(u) + g\,|z_{j \pm 1} - z_j| ,
\end{equation*}

applied in one pass up the span and one down, so the size field is graded in both
surface directions and a refinement that one row has and the next has not (a panel
whose curvature falls below the floor of the sagitta rule between them) fades over
several bays (BG-236). The ends of layers' span windows are rows before the regular
rows are placed, so the bays beside them are graded like the bays beside any other
event (BG-224, BG-234). A change of count is not made in a bay shorter than three
quarters of the segment's edge, where the transition pattern of Section 3.24 is
flat: it is made in the first longer bay on the side of the smaller count, and the
rows up to it take the larger count, so no edge grows.

### 3.11 Junction refinement

`junction_refine` $= r$, with $0 < r \le 1$, refines the mesh at every web foot
that is real at a station (a held foot is not refined). Let $\varphi$ be the
foot's in-plane web-to-skin angle there (the skeleton's `phi_deg`, the nearest
station's where the web's end station takes its foot from just inside the span).
In the corner between web and skin, a point at distance $s$ from the foot along
one surface is $s\,|\sin\varphi|$ from the other, so an element of edge
$\ell$ at the foot spans the gap across the corner at $\ell/|\sin\varphi|$.
Holding that at $r\,h$ gives the edge at the foot

\begin{equation*}
\ell_J = r\,h\,\max\big(|\sin\varphi|,\ 0.25\big),
\qquad
\ell(s) \leftarrow \min\big(\ell(s),\ \ell_J + g\,|s - s_J|\big),
\tag{R9.16}
\end{equation*}

where $s_J$ is the foot's arc length (round the ring either way on the skin,
along the web from that end), $g = 0.25$ the grading of (R9.6), and the floor
$0.25$ (about $14.5^\circ$) keeps a nearly tangent web from driving the edge to
zero. $\varphi$ and $180^\circ - \varphi$ give the same edge, as the corner on the
other side of the web is the obtuse one. The cone is $g$-Lipschitz, so the capped
edge still satisfies (R9.6), and (R9.7)–(R9.8) place the nodes as before: the edge
at the foot is $\ell_J$ to within the rounding of the count. Only the chordwise
edge changes; the span bays of (R9.10) do not, because a junction's stress
gradients run across the junction, not along it, so the quads at a foot are
longer in span than across (aspect up to about $1/r$ there). Every node row is
still a station cut, so the feet lie on both mid-lines exactly as before
(`check_junctions`). With `junction_refine=None` (the default) nothing changes.

### 3.12 Sub-partition lines

A sub-partition ([ADR 0016](../decisions/0016-property-only-sub-partitions.md))
on host $P$ is a band $t_0(z) \le t \le t_1(z)$, $z_a \le z \le z_b$, where each
$t_k$ is a number or a span law. Its properties step at its edges, so the
mesher puts an element edge on each: every end of the span window inside the
blade is a station, and at station $z_j$ each $t$ edge is a mesh line at

\begin{equation*}
u_k(z_j) = u_P\big(t_k(\bar z_j)\big),
\qquad
\bar z_j = \min\big(\max(z_j, z_a), z_b\big),
\tag{R9.17}
\end{equation*}

with $u_P$ the host's map from its own $t$ to ring $u$ (Section 3.4). On the loop the
line is real only for $z_a \le z_j \le z_b$ and held by (R9.9) elsewhere; on a web
it keeps its window-end value, as a web has no held lines. Each quad then lies wholly
inside or wholly outside every band, so `assign_sub_partitions` reports no
straddles, but where an edge moves by (R9.36) or crosses a line (R9.37) below. A band of constant width $w$ in metres beside a web foot at $t_J(z)$
(`blade.foot_sub_partitions`: bond flange either side, wedge on the acute side
$\varphi < 90^\circ$ ahead of the foot or $\varphi > 90^\circ$ behind it, web foot
along the web) has $t_1 - t_0 = w / L_P(z)$, with $L_P$ the host's mid-line length,
sampled at stations and linear between them; it is clipped at the host's ends.

**A band edge close to another line stands on it.** Plies step by a few millimetres,
and a layer is drawn to end a few millimetres from a web foot or a cap edge. A line
per edge is then a column far thinner than $h$. A band edge $a$ takes the place of a
line $b$ when, at every station $j$ where both are real,

\begin{equation*}
|u_a^j - u_b^j|\, L_j \le e\, h ,
\tag{R9.36}
\end{equation*}

on the loop with $L_j$ the ring's length, on a web with its height and its two ends as
lines. $u_a$ is always the edge's own authored place, so edges do not chain: plies
stepped by $e\,h/3$ stand on every third or fourth edge, each within $e\,h$ of where it
was drawn. The nearest line is taken. An edge that crosses $b$ along the span is drawn
on $b$'s feature by another arc measure, and lines cannot cross, so there the bound is
the larger of $e\,h$ and 1 % of the chord. Where a band edge is close to a line on part
of the span only, the two meet there by (R9.30), as long as the edge stays within
$e\,h$ of its own place. The two edges of one band never share a line, unless the band
closes to nothing somewhere: a layer narrower than $e\,h$ is a narrow member with its
own size, and no layer is lost.

Each line's distance from its feature's own place, in metres along the member, is on
the record at every station (`SkeletonLine.offset`), with one `clamp` event per line.
`assign_layer_extents` reads it. An element that a moved edge crosses carries the layer
at the share of its width the extent covers, as with `mesh_lines="span"`, and a share
within 1 % of none or all is none or all. The share is one of area in the host's
$(t, z)$: with $E$ the element's polygon there and the extent's edges linear in $z$ across
it,

\begin{equation*}
s = \frac{|E \cap \{t_0(z) \le t \le t_1(z)\}|}{|E|} ,
\tag{R9.38}
\end{equation*}

found by clipping $E$ by one edge, then the other; it holds for the quads of a count
transition and for triangles, which have a row with one node. So a layer's meshed area is its own area to
1 % of an element's width along each edge, where standing the whole layer on the line
would be out by up to $e\,h$ along each. The properties of a sub-partition step on the
line itself, so its area is within $e\,h$ along each edge.

**The share's rate with an edge.** A ply edge that moves in its host changes the share at
a rate found without a difference. Let the edge $t_k(z)$ move by $\delta(z)$ metres along
the host towards $+t$, linear in $z$ between the element's two rows $z_0$ and $z_1$, with
$N_0$, $N_1$ the linear weights of the rows and $L_P$ the host's length. Then

\begin{equation*}
\delta s = \sum_{j=0}^{1} r_j\, \delta(z_j),
\qquad
r_j = \frac{\pm 1}{L_P(z_j)\,|E|} \int_{(t_k(z),\,z)\, \in\, E} N_j(z)\, \mathrm{d}z ,
\tag{R9.47}
\end{equation*}

$+$ for the end edge, $-$ for the start edge: the edge sweeps area along the part of it
inside $E$. On a section cut the element is a segment of length $\ell$ and $r = \pm 1/\ell$
for the segment that holds the edge. The rate is continuous but where the edge runs along a
side of $E$: there it moves into $E$ in one direction and out of it in the other, so
`mesh.layer_share_rates` and `SectionJet.layer_share_rates` give both one-sided values,
labelled by direction. An edge that only touches a corner has one value. At the end of its
host an edge has nothing to cover outwards, and that rate is 0; the two edges of a layer do
not pass each other, so one of no width has only the rates that open it. The host and the
mesh are held. A mesh built again with `mesh_lines="all"` follows the edge, its nodes move
and the shares do not (Section 3.12, the record's `mesh_follows`): a consumer adds either
(R9.47) or the motion of the nodes. The rates belong to the share of (R9.38), not to the
share rounded to none or all (`rounded`). A layer whose thickness varies with $t$ has one
more term in its smeared thickness, the change of the thickness where it is sampled.

$L_P$ is read as a metric edge is resolved, at the mesh's stations and with $1/L_P$ linear
between them, so an `Inset` that grows by a metre moves its edge by just that. An element
that covers a second partition (R9.42) has on each the rate of (R9.47) times its share of
the element. A layer hosted on a region in pieces (R9.43) has its $t$ and its $L_P$ from the
region, the pieces' summed length where the region is in pieces at every station; no mesh
line stands on its edges on a piece, so `mesh_follows` is false there, and its share is
rounded near none and all with either `mesh_lines`.

Where an end of the layer's span window lies inside an element, on the row beside it (R9.45),
the rate is (R9.47) times the element's share of the window, rounded as the layer's is: a
layer rounded to none along the span has no rate there. The edge stands beyond the window as
at its end, so the two positions $z_j$ are held inside the window, and a motion that varies
along the span is read there.

**A band edge that crosses another line is a new line on the far side.** A ply that
follows a cap passes the foot of a web that does not, and mesh lines cannot cross. The
edge $a$ changes side of a line $b$ (a web foot, there or held; a boundary; another band
edge) at each station $j$ with

\begin{equation*}
\operatorname{sign}(u_a^j - u_b^j) \ne \operatorname{sign}(u_a^{j-} - u_b^{j-}) ,
\tag{R9.37}
\end{equation*}

$j-$ the last station before $j$ at which the two were apart. From $j$ on the edge is a
new line, its next run, keyed `("band", name, k, n)`, and each run is held on its own
side by (R9.9) where the other is real, as a partition boundary that passes a web foot
is. In the one bay between two runs the edge is on no mesh line, so its elements carry
the layer at its covered share and `straddles` is true for them. An edge that stays
within the bound of (R9.36) of $b$ wherever both are real stands on $b$ instead.

### 3.13 Smooth section curves

With `section_curve="spline"` the station nodes go on smooth curves instead of the
cut's polyline mid-lines ([ADR 0017](../decisions/0017-analytic-surface-derivatives.md)).
At station $z_j$ the skin loop is one closed curve $\mathbf{c}_j$ (R4.32) through the
ring's vertices, smooth across partition boundaries and split only at corners
(a sharp trailing edge), checked by (R4.34) with $\varepsilon_{\mathrm{r}}$ =
`section_rtol`; each web or stringer is an open curve $\mathbf{w}_j$ through its own
vertices (a straight web stays a line), continued along its end tangents. Nodes keep
their ring coordinate $u$ from (R9.8), and the web feet move to where the curves meet:

\begin{equation*}
\mathbf{x} = \mathbf{c}_j(u L_j),
\qquad
\phi_{\mathbf{c}_j}(\mathbf{x}_J) = \phi_{\mathbf{w}_j}(\mathbf{x}_J) = 0,
\tag{R9.18}
\end{equation*}

with $L_j$ the ring's length and $\mathbf{x}_J$ found by (R4.28) on the two analytic
distance fields, started at $\mathbf{c}_j(u_J L_j)$. A web node at web coordinate
$t$ is $\mathbf{w}_j(t\,\ell_j)$. The node count, element connectivity, skeleton and
element data are those of the polyline mesh; each node moves by at most the
polyline's sagitta (about $10^{-5}$ m on a 1 m chord at $h = 0.12$ m), and the
junction invariant (R9.14) is measured against the same curves. On a circular
section the nodes' radial error falls from $2.4\times10^{-5}$ m to
$2.4\times10^{-7}$ m.

### 3.14 Frozen topology and node Jacobians

Every skin, web and stringer node of a partition mesh lies on a station cut
$z_j$ at a fraction $t$ of its partition's run (Section 3.3). `mesh.morph_mesh`
keeps $(z_j, t)$ and the node id and evaluates the run of a changed blade there;
interior rib and tip nodes follow their station's moved nodes by inverse-distance
weights $w_i = 1/|\mathbf{x} - \mathbf{x}_i|^2$:

\begin{equation*}
\mathbf{X}_k(p) = \mathbf{r}_{P,j}(t_k;\,p),
\qquad
\frac{\partial\mathbf{X}}{\partial p} \approx \frac{\mathbf{X}(p + \delta) - \mathbf{X}(p - \delta)}{2\delta},
\tag{R9.19}
\end{equation*}

with the connectivity, partitions and skeleton of the mesh made at $p$
(`node_jacobian`). The Jacobian exists while the topology does not change between
$p \pm \delta$: a partition that appears or vanishes, or a held line becoming real
(ADR 0018), is a point where it does not. A node on the skin follows the skin, so
web feet stay on the skin run. Nodes go back on the cut's polyline
mid-lines, so a mesh made with `section_curve="spline"` (Section 3.13) is
morphed as its polyline twin.

The parameter $p$ is any named scalar input of the blade (`blade.parameters`): a
constant skin, cap or web thickness, or one station's chord, twist, pitch axis,
span position or offset. `blade_family(geo, name)` is $p \mapsto$ the blade with
that one input changed, the form `node_jacobian` takes. On the skin
$|\partial\mathbf{X}/\partial t_\mathrm{skin}| = 1/2$ away from the trailing edge,
as the mid-surface lies $t/2$ inside the outer mould line (R6); it is larger where
the trailing edge retreats.

### 3.15 Curvature metric and metric quality

A flat edge $\mathbf{e}$ on the surface lies off it by about
$|\mathbf{e}^\mathsf{T}\mathrm{II}\,\mathbf{e}|/8$. Holding that below a chordal
tolerance $\varepsilon$ asks for a length $\sqrt{8\varepsilon/|k_i|}$ along each
principal direction $\mathbf{d}_i$ (R8.20), which is the metric

\begin{equation*}
\mathsf{M} = \sum_{i=1}^{2} \lambda_i\, \mathbf{d}_i \mathbf{d}_i^\mathsf{T},
\qquad
\lambda_i = \min\!\Big(\max\!\Big(\frac{|k_i|}{8\varepsilon},\ \frac{1}{h_\mathrm{max}^2}\Big),\ \frac{1}{h_\mathrm{min}^2}\Big),
\qquad
\lambda_i \leftarrow \max\!\Big(\lambda_i,\ \frac{\max_j \lambda_j}{A^2}\Big),
\qquad
\ell_\mathsf{M}(\mathbf{e}) = \sqrt{\mathbf{e}^\mathsf{T}\mathsf{M}\,\mathbf{e}},
\tag{R9.20}
\end{equation*}

with the optional aspect bound $A$ (`mesh.shell.sizing.curvature_metric`). An
element conforms to $\mathsf{M}$ when every edge has $\ell_\mathsf{M}$ near 1; its
metric aspect, longest over shortest $\ell_\mathsf{M}$, is 1 for an element shaped
as the metric asks however stretched it is in metres (`metric_quality`, at each
element's $(t, z)$ centroid). The chordwise sagitta rule (R9.4) is this metric
along the chord with $\varepsilon = \epsilon_c\, c$, and the span rule (R9.15)
along the span; the metric also carries the twist term of $\mathrm{II}$, which
turns $\mathbf{d}_i$ off $t$ and $z$. It measures a mesh; the partition mesher
does not yet place nodes by it.

### 3.16 Element Jacobian quality

Corner angles, skew and aspect describe a flat element's outline; they do not
see a curved element that folds inside while its corners look fine. The
Jacobian measures do. At a point $(\xi, \eta)$ of an element let
$\mathsf{J} = [\mathbf{x}_{,\xi}\ \mathbf{x}_{,\eta}]$ be its $3 \times 2$
tangent matrix and $\mathsf{W}$ the same matrix of the ideal element of its kind
(a square for quads, an equilateral triangle for triangles, the regular $n$-gon
for a polygon). With $\mathsf{T} = \mathsf{J}\,\mathsf{W}^{-1} = [\mathbf{t}_0\ \mathbf{t}_1]$
and $\mathbf{n}$ the element's unit Newell normal,

\begin{equation*}
\hat{J} = \frac{(\mathbf{t}_0 \times \mathbf{t}_1)\cdot\mathbf{n}}{\lvert\mathbf{t}_0\rvert\,\lvert\mathbf{t}_1\rvert},
\qquad
\kappa_J = \frac{\lVert\mathsf{T}\rVert_F\,\lVert\mathsf{T}^{-1}\rVert_F}{2}
       = \frac{\lvert\mathbf{t}_0\rvert^2 + \lvert\mathbf{t}_1\rvert^2}{2\,(\mathbf{t}_0 \times \mathbf{t}_1)\cdot\mathbf{n}},
\tag{R9.21}
\end{equation*}

the scaled Jacobian and the condition number of the target-matrix form
{cite:p}`knupp2001`. Both are 1 exactly where $\mathsf{T}$ is a rotation times a
size, that is where the element has its ideal shape at that point, whatever its
size or position. $\hat{J}$ falls to 0 where the element folds and is negative where it
turns inside out; $\kappa_J$ grows without bound as it degenerates and is taken as
$\infty$ where $\det\mathsf{T} \le 0$. An element reports the smallest $\hat{J}$ and the
largest $\kappa_J$ over its samples:

| Element | Samples |
|---|---|
| 3-node triangle | the three corners (one constant $\mathsf{J}$, read in each corner's frame) |
| 4-node quad | the four corners, $\mathsf{J}$ = the two edges leaving the corner |
| polygon, $n \ge 5$ | the fan of triangles $(\mathbf{c}, \mathbf{p}_k, \mathbf{p}_{k+1})$ from the vertex mean, ideal apex angle $2\pi/n$ |
| 6-node triangle | nodes, centroid and three Gauss points, each in the three corner frames |
| 8-node quad | nodes, centre and the $2 \times 2$ Gauss points |

For linear elements these are the 2D measures of the Verdict library
{cite:p}`stimpson2007`; a polygon measured on its fan from the vertex mean may be
concave and still valid, as long as it is star-shaped about that point. The
curved elements take the normal of their corners' facet, so a mid-side node
pushed through the opposite edge reads $\hat{J} \le 0$ although every corner is square.
The hard invariants (R9.14) include $\hat{J} > 0$ for every linear element
(`check_shell_mesh`) and for every curved one (`check_quadratic_shell_mesh`);
the thresholds a consumer may want on top are in
[V3](../v/V3_mesh_convergence.md#34-element-jacobian-quality).

### 3.17 Node-position tolerances

A blade built from named inputs $\mathbf p \in \mathbb R^n$ (`blade.parameters`:
a constant thickness, one station's chord, twist, pitch axis, span position or
offset) whose spread is stated as a covariance $\boldsymbol\Sigma_p$ moves the nodes
of a partition mesh made at the nominal $\bar{\mathbf p}$. With the topology frozen
(Section 3.14), to first order

\begin{equation*}
\mathbf X_k(\bar{\mathbf p} + \delta\mathbf p) \approx \mathbf X_k(\bar{\mathbf p}) + \mathbf J_k\,\delta\mathbf p,
\qquad
\boldsymbol\Sigma_{kl} = \mathbf J_k\,\boldsymbol\Sigma_p\,\mathbf J_l^{\mathsf T},
\qquad
\mathbf J_k = \frac{\partial\mathbf X_k}{\partial\mathbf p} \in \mathbb R^{3\times n},
\tag{R9.22}
\end{equation*}

with column $j$ of $\mathbf J_k$ from (R9.19) in input $p_j$
(`mesh.node_position_jacobian`). The nominal blade is cut once
and the mesh morphed onto two blades per input. The $(3N)^2$ covariance of all
$N$ nodes is never formed: `NodePositionCovariance` gives a node's $3\times3$
block $\boldsymbol\Sigma_{kk}$, a cross block $\boldsymbol\Sigma_{kl}$, every node's
coordinate standard deviations, the spread $\sqrt{\mathbf u_k^{\mathsf T}\boldsymbol\Sigma_{kk}\mathbf u_k}$
along one direction per node (a surface normal, say), and the share of that
variance owed to each input, as (R7.22) does for section properties; `full(nodes)`
forms the stacked covariance of chosen nodes. Since $z$ is held, the third row of
every $\mathbf J_k$ is zero. The model holds while the nodes move close to
linearly over the band and no partition appears or vanishes inside it; it
gives the spread of positions only, and what a consumer carries it into (mass,
stiffness, a response) is its own chain rule.

### 3.18 Trailing edge: closure, bond and changeover bay

A blade built with `trailing_edge="medial"` (decision
[0030](../decisions/0030-trailing-edge-treatment.md)) has, at each station, either
a `trailing_edge_closure` partition on the skin loop (an aft-facing face taller
than the stacks beside it) or a `trailing_edge_bond` branch from the ring's
trailing-edge vertex to the outer mould line ([R6](R6_midsurfaces_cells.md)
Section 3.9). The partition mesher meshes both on the persistent rows of
Sections 3.4 and 3.5, with four rules of its own.

1. **The ring starts at the trailing-edge vertex.** Where a station has a
   closure, the ring starts at the ring's trailing-edge vertex, the point where
   the suction and pressure runs met before the closure was split out of them
   (`ShellGraph._aft_face_vertex`), not at the closure's first node. The vertex
   moves smoothly along the span; the closure's ends do not. Where a web starts
   aft of the others its cap takes one side of the face in one step, so on a
   four-web layout the closure's first node jumps 0.21 m round a 1.08 m root
   in a bay 26 mm long, and a ring that started there sheared every line pinned
   to its start across that bay (scaled Jacobian $-0.08$). The vertex is inside
   the closure or at one of its ends: inside, the closure holds the ring's first
   segments and its last, and the ring start marks nothing between them (the two
   are one strip for the meeting rule of Section 3.5). Each of the closure's two
   boundaries is one mesh line along the span however far it moves (on a root
   cylinder turning into an aerofoil the aft arc shrinks fast), instead of being
   tracked within the distance of Section 3.5, and a boundary that is there does
   not meet the ring start under (R9.30): the closure keeps its extent until the
   bond takes over.
2. **The closure's count follows its length.** The ring segments inside the
   closure take their own count at each station, $\lceil W 
ceil$ of their edge
   measure there and at least 1, in place of the largest count over the span
   (R9.8): many elements round a root cylinder's aft arc, one on the face near
   the changeover. Where the closure is absent its lines all move to the ring's
   trailing-edge vertex and share its node; its count there is 0.
3. **A bay whose counts differ is zipped.** Walking the two rows of such a
   segment by their fraction along it, a step on both rows is a quad and a step
   on one row a triangle, so the bay has one triangle per edge of difference. In
   the changeover bay, where the closure shuts, it ends in a row of triangles on
   the trailing-edge vertex. These triangles are the closure's, owned by the
   station whose rows have more edges; they are the only skin triangles
   (decision 0030, question 3). The closure's extent may differ from station
   to station: a root arc can reach one web further than the face outboard of
   it. The closure's segments are those it covers at any station; at a station
   where it does not cover one of them that segment is skin, counted and
   meshed as skin (Section 3.5), and a bay is zipped only for the segments
   the closure covers at one of its two stations. A station without a closure
   shuts the segments of the nearest station that has one; between two
   stretches that have one, those that both have.
4. **The bond is a strip with a free edge.** It is meshed as a stringer is, with
   surface `trailing_edge_bond`: rows from its foot on the trailing-edge vertex,
   all quads, starting in the bay after the changeover. Each element takes the
   mean of the section thickness `node_thickness_m` at its two nodes on the
   owning station. Its normal is the in-plane left normal of its run towards the
   trailing edge, the sign chosen for each connected strip by the area-weighted
   sum over it (the run lies along the chord, so the web rule of Section 3.9,
   "towards the trailing edge", does not fix a side). A bond found at one
   station only has no bay and is left out.

The hard invariants (R9.14) add three rules on a mesh with a closure or a bond:
no bay holds both, skin triangles lie in the closure or where two mesh lines meet
(a node two skeleton lines share, R9.30), and each bond row
shares a node with the skin (the Y junction). The curved mesh puts the bond's
junction line on the skin's patch, an edge of the bond along a station on its
mid-line there, and moves every other bond edge across a bay as far as the
junction's mid-side node in that bay: the bond is a few skin thicknesses wide,
and the trailing edge's sagitta across a bay can be wider.

### 3.19 Geometric error of the mesh, a posteriori

A flat element stands in for a piece of curved mid-surface. With the element's mean
edge vectors $\mathbf{d}_1 = \tfrac{1}{2}\big((\mathbf{x}_1 - \mathbf{x}_0) + (\mathbf{x}_2 - \mathbf{x}_3)\big)$
and $\mathbf{d}_2 = \tfrac{1}{2}\big((\mathbf{x}_3 - \mathbf{x}_0) + (\mathbf{x}_2 - \mathbf{x}_1)\big)$
and the surface's curvature tensor $\mathbf{b}$ at its centroid (`element_curvature`,
decision 0029), the normal curvature along $\mathbf{d}_k$ is
$\mathbf{d}_k^{\mathsf T}\mathbf{b}\,\mathbf{d}_k / |\mathbf{d}_k|^2$. A chord of length
$\ell$ across an arc of curvature $\kappa$ stands off it by the sagitta
$\rho(1 - \cos\tfrac{\theta}{2}) = \ell^2|\kappa|/8 + O(\ell^4\kappa^3)$, and the
centroid of a quadrilateral on a surface of second fundamental form
$\mathbf{b}$ stands off by the sum of the two directions' sagittas:

\begin{equation*}
\delta_e \approx \frac{|\mathbf{d}_1^{\mathsf T}\mathbf{b}\,\mathbf{d}_1| + |\mathbf{d}_2^{\mathsf T}\mathbf{b}\,\mathbf{d}_2|}{8},
\qquad
\delta_e^{\triangle} \approx \max_k \frac{|\mathbf{e}_k^{\mathsf T}\mathbf{b}\,\mathbf{e}_k|}{8},
\tag{R9.23}
\end{equation*}

the second for a triangle with edges $\mathbf{e}_k$. Ribs and the tip closure are
planar ($\mathbf{b} = 0$). *Approximation:* (R9.23) is leading order in $\ell|\kappa|$
and takes $\mathbf{b}$ at one point; on a cylinder of radius 0.495 m it is within
2 % (median) and 9 % (worst) of the exact standoff. On a tapered, twisted NACA
blade the measured distance of (R9.24) is 0.39 to 6.7 times the estimate (median
1.05) where the curvature changes across an element, so the estimate is a sizing
guide, not a bound. The measured distance is exact against the blade field: each
element centroid $\mathbf{c}_e$ is located on the field by (R11.18)–(R11.19),

\begin{equation*}
\delta_e = |n(\mathbf{c}_e)|,
\qquad
\mathbf{c}_e = \mathbf{X}_r(t, z) + n\,\mathbf{N},
\tag{R9.24}
\end{equation*}

to the inverse map's tolerance, and the field is within its own
`report.max_gap` of the builder the nodes lie on, so the field is built with a
fidelity below the distances measured.

### 3.20 Correlated random fields

The tolerances of Section 3.17 move every node with a few named inputs. A
manufacturing deviation that varies over the surface, a skin thickness or a waviness
that is correlated over some length $\ell$ and independent far apart, is a random
field $f(\mathbf x)$ of mean zero and covariance
$C(\mathbf x, \mathbf y) = \sigma^2\rho(|\mathbf x - \mathbf y|/\ell)$, with $\rho$
exponential $e^{-r}$, squared exponential $e^{-r^2/2}$ or Matérn 5/2
$(1 + \sqrt5 r + \tfrac53 r^2)e^{-\sqrt5 r}$ (`mesh.shell.random_field.KERNELS`). Its
Karhunen–Loève expansion {cite:p}`ghanem1991` is the eigen-expansion of the covariance
operator on the mid-surface $\Omega$:

\begin{equation*}
f(\mathbf x) = \sum_k \sqrt{\lambda_k}\,\xi_k\,\phi_k(\mathbf x),
\qquad
\int_\Omega C(\mathbf x, \mathbf y)\,\phi_k(\mathbf y)\,\mathrm dA(\mathbf y) = \lambda_k\phi_k(\mathbf x),
\qquad
\mathbf W^{1/2}\mathbf C\,\mathbf W^{1/2}\mathbf v_k = \lambda_k\mathbf v_k,\quad
\boldsymbol\phi_k = \mathbf W^{-1/2}\mathbf v_k,
\tag{R9.25}
\end{equation*}

with $\xi_k$ independent of mean zero and unit variance (standard normal for a
Gaussian field). The third form is the Nyström discretisation on the nodes: $\mathbf C$
is the kernel between nodes and $\mathbf W$ the diagonal of lumped node areas (each
element's area shared equally among its nodes, `node_areas`). The symmetric form keeps
the modes orthonormal in area, $\boldsymbol\Phi^{\mathsf T}\mathbf W\boldsymbol\Phi = \mathbf I$,
and the trace of the operator is the total variance $\sigma^2 A$. The expansion is cut
at the fewest modes whose eigenvalues reach a share `energy` of $\sigma^2 A$ (or at a
given number), and `KarhunenLoeve.variance_fraction` reports the share kept; the
truncated field's variance at a node is at most $\sigma^2$. A field of normal offsets
moves node $k$ by $f_k\mathbf n_k$, so its position covariance is
$\operatorname{Var}(f_k)\,\mathbf n_k\mathbf n_k^{\mathsf T}$ and nodes $k$, $l$
covary by $C_{kl}\,\mathbf n_k\mathbf n_l^{\mathsf T}$ (`offset_covariance`), the
field counterpart of (R9.22). *Approximation:* the Nyström eigenvalues converge at the
quadrature's order, $O(h^2)$ for lumped areas and an exponential kernel, whose kink at
$r = 0$ limits any rule; all modes together rebuild $\mathbf C$ at the nodes to
round-off. Geometry only: what the field perturbs, and the response, are the caller's.

### 3.21 Quality by curvature class

A structured grid is judged by the surface under it. A flat or a developable
block can hold quads that are undistorted in the surface; a doubly curved one
cannot, and a shape measured in space mixes the distortion of the grid in the
surface with the bend of the surface under the element. With the principal
curvatures $k_1, k_2$ at an element's centroid (`element_curvature`, decision
0029) and its mean edge $\bar e$, the element's class counts the principal
directions along which the surface turns across it,

\begin{equation*}
n_\kappa = \#\{\, i : |k_i|\,\bar e > \vartheta \,\}, \qquad \vartheta = 0.02,
\tag{R9.35}
\end{equation*}

flat for $n_\kappa = 0$, singly curved for 1, doubly curved for 2
(`mesh.shell.curvature_class.curvature_classes`). $\vartheta$ is about one degree,
a sagitta of $\bar e / 400$: the class is a property of the surface at the size of
the mesh, so a gently curved skin is flat to a fine mesh. The scaled Jacobian
(R9.21) of each class is reported twice (`quality_by_class`): of the element as it
is, and of the element laid on the tangent plane at its centroid, which is its
shape in the surface's own metric to first order in $|k|\bar e$. An element that
spans a crease (its own normal more than $30^\circ$ from the surface normal, as
across a sharp trailing edge) has no tangent plane and is left out of the second.

Measured at the default settings (the 18 gallery layouts at $h = 0.12$ m on the
12 m blade; a cylinder, a barrel and a waist of circular sections, 2 m long with
radii between 0.5 and 0.75 m, at $h = 0.08$ m, with the 2D-F-LC-0R and 0A-LC-0R
layouts):

| Blades | Class | Quads per mesh | Worst scaled Jacobian | Worst, in the surface | Quads under 0.6 |
|---|---|---|---|---|---|
| 18 gallery layouts | flat (webs, 88 %) | 0 to 1,862 | 0.608 | 0.608 | 0 |
| | singly curved (skin) | 3,517 to 4,388 | 0.543 | 0.542 | 1 |
| | doubly curved | 0 to 96 | 0.608 | 0.608 | 0 |
| Cylinder | flat, singly curved | 550 and 1,100 to 1,200 | 1.000 | 1.000 | 0 |
| Barrel | doubly curved | 944 to 1,004 | 0.757 | 0.758 | 0 |
| | flat, singly curved | 466 to 674 | 0.732 | 0.732 | 0 |
| Waist | doubly curved | 756 to 760 | 0.772 | 0.772 | 0 |
| | flat, singly curved | 530 to 714 | 0.730 | 0.730 | 0 |

Three results follow. The gallery blades are ruled between their stations, so
their skins are singly curved at the size of a mesh and their webs flat: fewer than
1 % of their quads are doubly curved, and those come from twist and taper. The
doubly curved class is therefore measured on the barrel and the waist, where it
holds a third to two thirds of the quads, and it keeps the floor of the other
classes. The two measures agree to 0.003 in every class, so at these sizes the
quality of the grid is the quality in the surface, and the worst quads are a
matter of how counts and columns run (Limit 12), not of curvature. Before the webs'
columns were faired (Section 3.4), eight of the nine gallery quads under 0.6 were
flat web quads; the one left is a skin quad of a pattern.

### 3.22 Mid-side nodes of the curved mesh

The curved mesh (`quadratic_shell_mesh`) has one node on the surface for each edge of
the linear one. An isoparametric edge keeps an even parameter along itself when that
node is at its middle; as the node slides along the edge the Jacobian at one corner
falls, and it is zero with the node at a quarter of the edge
{cite:p}`henshell1975`. So an edge $\mathbf{a}\mathbf{b}$ along a station takes the
arc midpoint of its partition's mid-line, and an edge across a bay the point of the
partition's patch $\mathbf{P}(t, z)$ at mid-bay that is closest to its own middle,

\begin{equation*}
\mathbf{q} = \mathbf{P}(t^*, z_m), \qquad
t^* = \operatorname*{arg\,min}_{t \in [0, 1]} \left\lvert \mathbf{P}(t, z_m) - \tfrac12(\mathbf{a} + \mathbf{b}) \right\rvert,
\qquad z_m = \tfrac12 (z_a + z_b) .
\tag{R9.40}
\end{equation*}

An edge with both corners on one end of the partition stays on that end, which is a mesh
line. The mean $\bar t = \tfrac12(t_a + t_b)$ of the corners' parameters is the same
point where the partition's extent changes little across the bay. Where its end jumps,
as a cap edge can near the tip, one $t$ names two places on the two stations, and a patch
through them leaves the surface: where the arc from $\mathbf{P}(\bar t, z_m)$ to
$\mathbf{q}$ is over a quarter of the edge the patch is not used, and the node is the
closest point of the section's own mid-line at $z_m$. On the gallery at $h$ = 0.12 m no
curved skin or web quad is then worse than its linear one by more than 0.09 of scaled
Jacobian, and the worst of each layout is within 0.01 of the linear mesh's (0.54 to
0.66); with the mean parameter five layouts had folded quads.

### 3.23 An element's shares of the partitions it covers

Rule 1 of decision 0052 puts a mesh line on its neighbour where the strip between them
is narrower than $e$ local element edges (R9.30). The strip then has no elements, and
the elements beside it cover it. An element is named after one partition, but its wall
must be what it covers, or the strip's material is gone at a coarse $h$ and back at a
fine one.

The partitions of a section tile the skin loop's arc $a$ (decision 0037), and every
skin node has its arc position at its station (decision 0038). An element's edge along
station $j$ is the interval $[a^-_j, a^+_j]$, and partition $q$ holds $[a^q_{0j}, a^q_{1j}]$
there. The partitions' edges and the mesh's lines both run straight in $(a, z)$ between
two stations, so the element's share of its area on $q$ is

\begin{equation*}
\sigma_q = \frac{\sum_j \big\lvert [a^-_j, a^+_j] \cap [a^q_{0j}, a^q_{1j}] \big\rvert}{\sum_j \big(a^+_j - a^-_j\big)},
\qquad \sum_q \sigma_q = 1 ,
\tag{R9.42}
\end{equation*}

the sums over the element's stations (one for a triangle's base, two for a quad). The
element's wall is each partition's wall at its share: thickness
$\sum_q \sigma_q\, t_q$, eccentricity $\sum_q \sigma_q\, \varepsilon_q$, and every layer of
$q$ at $\sigma_q$ of its thickness, the stacks merged from the outer mould line in, which
the partitions share. A layer extent given on $q$ covers the element at $\sigma_q$ times
its covered share (R9.38) of the element's part on $q$. So the volume of a partition's
wall and of each layer on it does not depend on $h$, but for the chord error of flat
elements on a curved skin (Section 3.19): on a blade whose caps run 36 mm past a web's
foot, at $h$ = 0.5 m, each cap's volume is within 0.03 % of the section's times the span,
where 5.6 % of it was skin.

**Bays where the layout changes.** Where the partitions at the two rows of a bay
and half-way between them are not all the same, the layout changes inside the bay: a web
has dropped out and the caps are laid anew. The rows alone do not tell: a layout can change
just before a row and be back on it (BG-281). Nor do the names: a partition can keep its
name where its width jumps. So the layout also changes where a partition half-way is not as
wide as the mean of its widths on the rows, by more than the fidelity tolerance times the
loop. The partitions at the root row are then not the bay's,
and (R9.42) on the two rows does not hold. Every skin element of such a bay is cut at levels of the span
instead: eight equal steps from a solve tolerance past the root row to one short of the
tip row (a row where a member ends still has it, Section 3.9), and the span positions
of any nodes inside the bay. At a level $z_l$ the element covers the arc
$[a^-_l, a^+_l]$ between the feet, on the section at $z_l$, of the points where its
edges cross the level, and partition $q$ holds $[a^q_{0l}, a^q_{1l}]$; between two levels
with the same partitions both run straight, and the share is the area the two
trapezoids have in common, summed over the slabs, over the element's own:

\begin{equation*}
\sigma_q = \frac{\sum_l \int_{z_l}^{z_{l+1}} \big\lvert [a^-(z), a^+(z)] \cap [a^q_0(z), a^q_1(z)] \big\rvert \, dz}
{\sum_l \int_{z_l}^{z_{l+1}} \big(a^+(z) - a^-(z)\big) \, dz} .
\end{equation*}

The integrals are exact: what two trapezoids have in common is a polygon. Arcs are
read from the element's own first point at each level, so a loop whose start moves
between two levels (a trailing-edge closure that ends) moves nothing. Between two
levels that do not have the same partitions each level's partitions, and the element
as it stands there, are held to halfway; the step where the layout changes is first
halved six times, so that halfway stands for 1/1024 of the bay. A share under the fidelity tolerance, $10^{-3}$, is the
chord error of a straight mesh line beside a partition's edge and is none. A partition that is not in the section at the
section half-way along the bay gives its wall from the first level of the bay that has it.
On the gallery layout whose third web drops out, at $h$ = 0.12 m, the bay where the
caps are laid anew carried 21 % more cap than the section has and now carries it within
2 %, the tolerance of flat elements and eight levels.

A layer in such a bay is measured the same way, on every host. A partition can keep its
name there and not its edges (the panel beside a cap, where a web ends), and $t$ on it then
jumps inside the bay, so the edges on the element's rows do not say where the layer is.
At each level the layer holds $[a^q_0 + t_0 (a^q_1 - a^q_0),\; a^q_0 + t_1 (a^q_1 - a^q_0)]$ of partition
$q$, with its window $[t_0, t_1]$ read at the level, through (R9.43) where its host is in pieces; its
covered share of the element's part on $q$ is its area over $q$'s. A section whose list of caps
itself flips within millimetres of span (BG-241) is still carried as cut.

**Elements of a count change.** In a bay with one layout an element with a node between the
rows is measured in the same way, at the two rows and at the span positions of the bay's inside nodes
(BG-281). In both kinds of bay a foot is looked for only on the part of the loop that runs the way the element does
(BG-304):
near a thin tip the skin nearest a point inside an edge can be the other side's. Which turn of the loop a
partition's edge is read on is chosen by its place as a part of each level's own loop, because the loop
of a tip can halve inside one bay.

Web, rib and tip elements are wholly their own partition's. An edge that
crosses the loop's start, or ends on it, is measured round the loop. `ShellMesh.partition_shares` records the shares, and is empty where no
element covers a second partition; such a mesh is unchanged.

Two things read the shares besides the wall. `area_report` counts an element on each partition at
its share, so a partition's meshed area is compared with its own patch. `surface_tensors` at
centroids samples such an element at its own centroid on its partition's patch; at Gauss points the
corners stay on the partition, so the element integrates the partition's part of it.

A wall whose layers are not one thickness each cannot be stacked with another: the trailing-edge
closure's wall names both bonded skins and has one thickness. An element that covers part of such a
wall takes its own partition's wall for that part and keeps its other shares (BG-282); the closure's own
elements keep their wall whole. A `fallback` event gives the number of these elements and the largest
share left out.

### 3.24 The two kinds of transition compared

Every gallery layout at $h$ = 0.12 m on the 12 m blade, with the three-to-one quad
pattern (R9.28) and with pentagons (R9.32), quad first. Worst and lowest 1 % are of the
scaled Jacobian (R9.21) over the skin's and webs' elements of four and five nodes; a
pentagon has that of its two halves. A pattern changes a count by two and a pentagon by
one. Every mesh passes the strict check.

| Layout | Elements | Transitions | Worst | Lowest 1 % | Longest edge / $h$ |
|---|---|---|---|---|---|
| 2D-F-LC-0R | 5028 / 4751 | 20 / 38 | 0.61 / 0.64 | 0.76 / 0.93 | 1.38 / 1.17 |
| 2D-F-LC-4R | 5028 / 4751 | 20 / 38 | 0.61 / 0.64 | 0.76 / 0.93 | 1.38 / 1.17 |
| 2D-F-LC-10R | 4346 / 4085 | 24 / 42 | 0.62 / 0.81 | 0.75 / 0.92 | 1.21 / 1.13 |
| 2D-F-LE-0R | 4162 / 3912 | 29 / 55 | 0.66 / 0.84 | 0.73 / 0.93 | 1.42 / 1.18 |
| 2D-F-LE-4R | 4896 / 4654 | 29 / 55 | 0.54 / 0.64 | 0.73 / 0.92 | 1.38 / 1.19 |
| 2D-F-LE-10R | 4585 / 4310 | 31 / 59 | 0.62 / 0.81 | 0.73 / 0.91 | 1.30 / 1.12 |
| 2D-F-PA-10R | 4600 / 4282 | 39 / 80 | 0.61 / 0.81 | 0.72 / 0.91 | 1.23 / 1.12 |
| 3D-F-LC-10R | 5009 / 4591 | 28 / 57 | 0.63 / 0.83 | 0.76 / 0.93 | 1.17 / 1.09 |
| 3D-F-LE-10R | 5015 / 4625 | 40 / 78 | 0.60 / 0.83 | 0.73 / 0.92 | 1.19 / 1.15 |
| 3D-F-PA-10R | 5084 / 4469 | 41 / 81 | 0.62 / 0.83 | 0.72 / 0.91 | 1.21 / 1.09 |
| 4D-F-PA-10R | 5799 / 5131 | 42 / 90 | 0.64 / 0.79 | 0.72 / 0.93 | 1.20 / 1.13 |
| 5D-F-PA-10R | 6221 / 5461 | 47 / 93 | 0.62 / 0.83 | 0.72 / 0.93 | 1.20 / 1.10 |
| 0A-LC-0R | 4402 / 4374 | 10 / 14 | 0.64 / 0.64 | 0.81 / 0.92 | 1.43 / 1.15 |
| 0B-LC-0R | 4208 / 3939 | 16 / 34 | 0.64 / 0.64 | 0.76 / 0.93 | 1.28 / 1.16 |
| 1B-F-LC-10R | 4275 / 3938 | 28 / 47 | 0.61 / 0.81 | 0.72 / 0.92 | 1.16 / 1.13 |
| 2A-F-LC-10R | 4348 / 4087 | 24 / 42 | 0.62 / 0.81 | 0.75 / 0.92 | 1.21 / 1.13 |
| 2C-F-LC-10R | 4882 / 4523 | 20 / 43 | 0.61 / 0.81 | 0.78 / 0.93 | 1.21 / 1.12 |
| 2D-CN-LC-10R | 4429 / 4168 | 21 / 42 | 0.62 / 0.83 | 0.76 / 0.92 | 1.25 / 1.09 |

The pentagon meshes have 1 % to 12 % fewer elements and no node inside a bay, no layout
has an element under 0.6, and the lowest 1 % is over 0.9 everywhere, where the pattern
holds it at 0.72 to 0.81: the pattern's own quads are that 1 %. Where the two worst values
agree (0A and 0B) the worst element is no transition. The pentagon needs a five-node
shell element, or a split, in the solver, which the quad does not; the default stays
`"quad"` (maintainer decision of 22 Dec 2026). The table is printed by
`python tests/mesh/test_shell_pentagon_transitions.py`.

### 3.25 A layer on a region that is in pieces

A web's foot that falls inside a spar cap splits the cap's partition, at the stations
where it does, into pieces named `<region>:<piece>`; a skin is in pieces between its
caps and webs at every station. A layer extent hosted on the region's own name covers
the pieces. With the pieces $p = 1, \dots, m$ in the order their points run on from
one another and $\ell_p$ their arc lengths at the station, a point at $t$ of piece
$p$ is at

\begin{equation}
t_{\text{region}} = \frac{\sum_{q < p} \ell_q + t\,\ell_p}{\sum_q \ell_q}
\tag{R9.43}
\end{equation}

of the region, and the extent's window and thickness are read there. What lies between
two pieces (a cap between two skin panels) has no $t$ on the region. An extent's edge
that falls inside a piece is no mesh line of the piece, so the elements it crosses take
the layer at the covered share (R9.38). A layer given on a piece itself stands
for that layer there: the region's extent of the same layer key is not added to it. A fibre
rule that needs only the place's own frame (a direction) is read on a piece as anywhere; one
that follows paths on its host (geodesic tows) is refused where the layer reaches a piece,
because a path is not carried from one piece to the next. A bay in which the pieces join, or the
region splits into them, has elements on both (Section 3.23): each is read at its share of
the element, and the layer at the covered share (R9.38) of each. The layer's place is read at the
bay's levels, on the layout that stands there (Section 3.23): a cap laid anew where its pieces join need
not begin where the first piece did. So a layer over the whole region is on every element at the sum of the element's shares of
the region and its pieces. The
section's layer report (`layer_assignment`, `point_layers`) reads the same map, for
a layer hosted on a skin's region; a cut does not split a cap (BG-239).

### 3.26 An ear of a face mesh against its corner

A tip closure or a rib is meshed inside the boundary it is given, the skin's nodes on
that row, and no node may be added on it. At a corner of the boundary sharper than a
triangle's own (a sharp trailing edge) the two boundary edges that meet there are two
sides of one triangle in every triangulation, an *ear*. With $\theta$ the corner's angle
and $a \ge b$ the two edges, the ear's shape is fixed by $\theta$ and $a/b$ alone. Its
scaled Jacobian $J$ (R9.21) is therefore set beside the best a triangle with that corner
can have, that of the triangle with $a = b$:

\begin{equation}
\rho = \frac{J(\theta, a/b)}{J(\theta, 1)} \le 1 .
\tag{R9.44}
\end{equation}

$J(\theta, 1)$ is what the corner allows, 1 at 60 degrees and 0.34 at 10 degrees; $\rho$
below 1 is the share lost to unequal edges, which the skin's spacing on that row sets.
`mesh.quality.ear_quality` reports $\theta$, $a/b$, $J$, $J(\theta, 1)$ and $\rho$ for
every ear of a face (BG-228). A thin ear at a sharp corner with $\rho$ near 1 is the
outline's shape and no fault of the mesh.

### 3.27 A span window's end that shares a mesh row

A layer extent's span window ends on a mesh row. Where the end is within $e\,h$ of a row
that is there for another reason (a rib, another window's end), rule 1 of decision 0052
gives it no row of its own: it stands on that row, and so lies inside the elements of the
bay on one side of it. An element of that bay, between rows at $z_0 < z_1$, takes a layer
whose window is $[z_a, z_b]$ at the share of its span the window covers,

\begin{equation}
\sigma_z = \frac{\min(z_1, z_b) - \max(z_0, z_a)}{z_1 - z_0} ,
\tag{R9.45}
\end{equation}

times its share across the chord where it has one (R9.38), with the same floor: a share
within 1 % of none or all is none or all. The layer's volume is then what the window
gives, whether its end is just before the row or just past it, and the element is not
straddling: the end is on a mesh row, as an edge across the chord that stands on a mesh
line near it is on that line (R9.36). An end further than $e\,h$ from both rows of an
element was given no row by the mesher (a mesh built without the extent), and the element
is flagged as straddling as before (BG-243).

A section is cut at $z$ rounded to nine decimals, and an element takes its wall from the
cut of the row at its bay's root. A row placed for a window's end therefore stands on the
cut at or just outboard of the end, less than a nanometre from it: the wall of the bay that
starts on the row is then the wall past the end, whichever way the end rounds (BG-245).

A section cut and a point follow the same side (decision 0061). A layer with the window $[z_0, z_1]$ is in the
cut at $z$ where

$$ z_0 \le z < z_1, \qquad\text{or}\quad z = z_1 \ \text{and the layer's wall ends at } z_1 $$

both to the coincidence tolerance. Every wall ends at the tip of the blade; a web, a cap or
a bay of the skin ends where the section just outboard has no partition of that name. A cut
there has the layers that reach the wall's end, since nothing is outboard of it, unless a layer given
to the whole region begins over it. Everywhere else the cut on an end has the
layers just outboard, as the element that starts on that row does. With both ends in the
window, a cut where one layer ends and another begins had the two of them (BG-336). An element
of a mesh built without the extents, whose middle is on an end, follows the same rule.

### 3.28 The wall of an element a window's end lies inside

The blade's own wall may step at the end of a layer's span window: a skin one ply
thinner past the end of that ply. An element takes its wall from the section at its
owning row, so an element the end lies inside (Section 3.27) would carry the wall of
one side of the end, whole, while its layers follow the covered share (R9.45). The wall
follows the same share. With $t^-$ and $t^+$ the thickness of the element's partition in
the sections just inboard and just outboard of an end at $z_e$, and $\sigma_z$ the share
of the element's span inboard of the end, with the 1 % floor,

\begin{equation}
t = \sigma_z\,t^- + (1 - \sigma_z)\,t^+ ,
\tag{R9.46}
\end{equation}

applied as a change to the wall the element has: by $(1-\sigma_z)(t^+ - t^-)$ where the
section its wall is read at is inboard of the end, and by $-\sigma_z(t^+ - t^-)$ where it is outboard. The
eccentricity and the wall's own layer thicknesses move the same way. The
end is looked for in the element's bay: an element of a count change that lies on one side
of it has $\sigma_z$ 0 or 1. Where a web's foot splits a cap at the end and not on the row,
each piece has the step of the cap, and an element that covers several partitions
(Section 3.23) takes each one's wall this way before they are mixed (BG-291). A wall with no step
at the end is not changed, so a wall that only tapers keeps the value half-way along the bay.
The wall and the layers of an element then agree, for an end just before the row and
just past it (BG-242).

### 3.29 Quality by element class

A corner of a wall quad is off square for one of three reasons. A plain element follows
the blade's own lines: its corners lean as the outline and the partition lines do. An
element of a count change is one of the pattern's own; an all-quad pattern that stands on
one edge of the narrow row inside one bay has a node of that row carrying three quads on
one side, so with the row straight and the column through the node upright its corners
are at best

\begin{equation}
90^\circ - \tfrac{1}{2}\,90^\circ = 45^\circ \quad\text{off square, and}\quad 90^\circ - \tfrac{1}{3}\,180^\circ = 30^\circ
\tag{R9.48}
\end{equation}

where the column may lean and its neighbours take the lean. An element beside a count
change, in the same bay of the same partition, takes the sideways shift the change
brings. These do not share a limit, so `mesh.quality.element_classes` names each
element's class (`plain`, `beside_change`, `in_change`, `closure` for a rib or the tip
closure) and `class_quality` reports each class apart: the worst and the median corner
error (a corner's angle from the regular one), the longest edge over the shortest, the
size jump to a neighbour, and the counts over 10 and 30 degrees. `ClassLimits` gives a
class limits of its own; with none given nothing is judged.

A plain element's corner error holds the outline's own lean: a taper, a twist, a
trailing edge that steps at a ply's end. In a bay with no count change the first and the
last column of a partition are the partition's edges, with leans
$\lambda_0$ and $\lambda_n$ from the normal to the row. Columns that keep their share of
the partition's width lean by the two blended across it, so column $k$ at the share
$\xi_k$ of the root row's arc leans beyond the outline by

\begin{equation}
\Delta\lambda_k = \bigl|\lambda_k - \bigl((1-\xi_k)\,\lambda_0 + \xi_k\,\lambda_n\bigr)\bigr| ,
\tag{R9.49}
\end{equation}

and an element by the larger of its two columns' (`lean_beyond_outline`). This is
what the spacing of the columns between the edges adds to a plain element's lean, and the
measure a limit on plain elements is set on (`ClassLimits.lean`).

**A partition edge that steps in one bay.** Lean beyond the outline is silent where a
partition's edge itself steps, and the elements there lean with it. Two things can do
that. The blade's definition may step: a wall whose thickness drops at a ply's end moves
the mid-surface and the point where the two skins meet within one bay. Or the mesher may
join the edge across the bay to a point off the edge's own line (BG-247, #640). An edge
leans much the same from one bay to the next otherwise, so the step of a partition's
edge in bay $b$ is how far its lean stands from its lean in the nearer of the two bays
beside it, and an element takes the two edges' steps blended as in (R9.49):

\begin{equation}
\sigma_k = (1-\xi_k)\,\min_{b'=b\pm1}\bigl|\lambda_0^{b}-\lambda_0^{b'}\bigr|
 + \xi_k\,\min_{b'=b\pm1}\bigl|\lambda_n^{b}-\lambda_n^{b'}\bigr|
\tag{R9.50}
\end{equation}

(`outline_step`). The nearer bay is taken so that the bays beside a step are not blamed
for it; where a partition has no plain bay on both sides the step is not
judged. The measure does not say which of the two causes a step has: compare the edge with
the blade's own line at the bay's two rows. A step of the definition is cured there (a
thickness that tapers over a length); a step the definition does not have is a fault of
the mesh. The report keeps the step apart from the lean between the edges: `step_max` and
`lean_max`, with a limit for each.

## 4. Algorithm

`shell_mesh(geo, h=h)` with the partition mesher:

1. Stations by (R9.1)–(R9.3) and the span sagitta (R9.15), plus every rib and
   every sub-partition span-window end (R9.17); the cut's shell graph at each; the span split by (R9.10).
2. Check that the loop is closed at every station; otherwise fall back to the
   ruled-strip mesher. Partitions may appear, vanish or renumber along the span
   (decision 0018); stringers are meshed as strips from their foot to a free edge.
3. Build the ring of each station from the TE partition boundary, with its graded
   edge measure (R9.4)–(R9.7).
4. Collect the mesh lines: web feet (from the web's skeleton junctions, or projected
   from a section just inside the span where a web ends on a station), partition
   boundaries with no foot, band edges by (R9.17); hold every absent line by (R9.9), carried
   one station at a time from its neighbour station. Check order at every station,
   and meeting at every station where both lines are real. With `junction_refine`,
   cap the ring's and each web's edge at every real foot by (R9.16) and rebuild
   the edge measure.
5. Count each ring segment and web segment by (R9.8); add edges until the loop has
   at least 8.
6. Build the block graph (`mesh.shell.BlockGraph`): every member's mesh lines, where
   each stands at each station, whether it is held, where the closure has a segment,
   and the count of every segment. A block is a member between two neighbouring lines
   over one bay; it is a strip (one count), a transition (two counts, by (R9.28) or
   (R9.32)), a zip (two counts met by triangles, Section 3.18) or shut. Check it:
   members at one run of stations, lines in order, no column on no width, at least
   three edges round the ring, and every transition's two counts within what its
   pattern takes in one bay. A failure names the block and the row. No node exists
   yet; the graph stays on the mesh as `ShellMesh.blocks`.
7. Place nodes, each segment's columns faired along the span by (R9.34); join rows into quads with data (R9.11). With
   `section_curve="spline"`, place them on the smooth curves and solve each web
   foot onto both by (R9.18).
8. Fill rib and tip cells by Section 3.8. With `trailing_edge="medial"`, steps 3
   to 7 follow Section 3.18 at the trailing edge.
9. Orient by Section 3.9; measure quality; assemble the edge and corner tables.

## 5. Implementation

| Result | Function |
|---|---|
| (R9.1) | `mesh.shell.stations._target_edge`, `TIP_H_OVER_C` |
| (R9.2) | `mesh.shell.stations._n_bays`, `_fill_gaps`, `mesh_stations`; `blade.topology.anchor_stations` |
| (R9.3) | `blade.topology.crossings.web_events`, `closure_events`, `_bracket_change`, `shell_events`, `_key_crossings` (read by `mesh.shell.stations`) |
| (R9.4)–(R9.7) | `blade.topology.sizing.window_kappa`, `_past_a_corner`, `graded_edge`, `edge_measure`, `mesh.shell.partition_mesh._edge_measure`; `blade.topology.sizing.EPS_OVER_C` |
| (R9.8) | `mesh.shell.partition_mesh._ts_between`, `_StationLoop`, and the counts in `partition_mesh` |
| (R9.9) | `mesh.shell.partition_mesh._held_u`, `_hold_absent`, `_hold_among_feet`, `_ring_breaks`; the order on one point: `mesh.shell.line_order._ring_order` |
| Section 3.18 | `mesh.shell.partition_mesh._start_at_te`, `_collapse_closure`, `_skin_bay`, `_segment_fractions`; `mesh.shell.orient._oriented`, `_in_plane_direction`; `mesh.shell.invariants._check_trailing_edge`; `mesh.shell.quadratic.quadratic_shell_mesh` |
| (R9.10) | `mesh.shell.partition_mesh._grade_span`, `_typical_loop_edge` |
| (R9.11) | `mesh.shell.partition_mesh.partition_mesh` (element rows) |
| (R9.12) | `mesh.fill.delaunay.triangulate_ring`, `_unstructured_seeds`, `_boundary_layer_seeds`, `_smooth_interior`, `_recover_boundary`; `partition_mesh._cells` |
| (R9.13) | `mesh.shell.orient._oriented` |
| (R9.14) | `mesh.shell.invariants.check_shell_mesh`, `assert_shell_mesh`, `check_junctions`, `junction_offsets`, `check_skeleton` |
| (R9.16) | `mesh.shell.partition_mesh.junction_edge`, `_foot_phi`, `_cone_cap`, `_end_cap`, `_StationLoop.refine_at` |
| (R9.19) | `mesh.morph_mesh`, `mesh.node_jacobian`; `blade.parameters.available_parameters`, `parameter_value`, `with_parameter`, `blade_family`; `BladeGeometry.inputs`, `with_inputs` |
| (R9.22) | `mesh.node_position_jacobian`, `NodePositionJacobian`, `node_position_covariance`, `NodePositionCovariance` |
| (R9.23), (R9.24) | `mesh.shell.fields.geometric_error` (estimate from `element_curvature`; measured with `field=`, `BladeField.locate`) |
| (R9.25) | `mesh.karhunen_loeve`, `mesh.shell_karhunen_loeve`, `KarhunenLoeve` (`sample`, `covariance`, `variance`, `offset_covariance`); `mesh.shell.random_field.node_areas`, `KERNELS` |
| (R9.26) | `mesh.shell.stations._share_rows`, `mesh.shell.stations._window_rows` (`Tolerances.mesh_line`); `mesh.shell.partition_mesh._shared_event_run` |
| (R9.27) | `mesh.shell.partition_mesh._snap_close_lines` (`Tolerances.mesh_line`) |
| (R9.28) | `mesh.shell.partition_mesh._follow_width`, `_COUNT_SLACK`, `_chord_height`, `_space_held_lines`; `element_quality` column `target_edge` |
| (R9.29) | `mesh.shell.partition_mesh._quad_transition`, `_transition_edges`, `_web_bay`; node origin `transition` |
| (R9.30) | `mesh.shell.partition_mesh._meet_close_lines`; `mesh.shell.invariants._check_trailing_edge` |
| (R9.31) | `mesh.shell.stations._graded_rows`, `_fill_gaps`, `_level_rows`, `_PITCH_GROWTH` |
| (R9.32) | `mesh.shell.partition_mesh._pentagon_transition`, `_pentagon_edges`, `_TRANSITIONS`; `ShellMesh.pentagon_rows`; `mesh.shell.invariants._check_pentagons` |
| (R9.33) | `mesh.shell.counts.solve_counts`, `CHANGE`, `PATTERN`, `SQUARE`, `BESIDE`; `partition_mesh(..., counts="solve")` |
| (R9.34) | `mesh.shell.span_fairing.fair_strip`, `same_columns`, `LEAN`, `KEEP`, `GROW`; `mesh.shell.partition_mesh._fair_run`, `_pattern_joins`, `_CHANGE_LEAN` |
| Block graph (Section 4, step 6) | `mesh.shell.blocks.BlockGraph`, `BlockMember`, `ShellBlock`, `BlockGraph.check`; `ShellMesh.blocks` |
| (R9.42) | `mesh.shell.partition_shares.partition_shares`, `shared_wall`, `with_shared_walls`; `ShellMesh.partition_shares`; `mesh.shell.fields.assign_layer_extents` |
| (R9.39) | `mesh.shell.spanwise._skin_bow`, `_skin_points`, `_sagitta_pending` |
| (R9.41) | `mesh.shell.partition_mesh._space_held_lines`; the lines of boundaries `_track_boundaries`, `_ends_on_feet` |
| (R9.40) | `mesh.shell.quadratic._place_across`, `_section_mid` |
| (R9.47) | `mesh.layer_share_rates` (`mesh.shell.share_rates._edge_rates`); `SectionJet.layer_share_rates` (`blade.cut_layers._cut_layer_share_rates`) |
| (R9.38) | `mesh.shell.fields._covered_share`, `_clip` |
| (R9.45) | `mesh.shell.fields._span_share`, `_row_reach` |
| (R9.46) | `mesh.shell.span_walls.SpanEnds`, `mesh.shell.partition_shares.with_shared_walls` |
| (R9.48) | `mesh.quality.classes.element_classes`, `class_quality`, `class_failures` |
| (R9.49) | `mesh.quality.classes.lean_beyond_outline` |
| (R9.50) | `mesh.quality.classes.outline_step` |
| (R9.37) | `mesh.shell.close_lines._split_crossing_edges` |
| (R9.36) | `mesh.shell.close_lines._merge_close_lines` (`Tolerances.mesh_line`), `SkeletonLine.offset`; `mesh.shell.fields._edge_offsets`, `_covered_share` |
| (R9.35) | `mesh.shell.curvature_class.curvature_classes`, `quality_by_class`, `TURN`, `CLASSES` |
| (R9.20) | `mesh.shell.sizing.curvature_metric`, `CurvatureMetric`, `metric_quality` |
| (R9.21) | `mesh.quality.linear_jacobian_quality`, `curved_jacobian_quality`; `element_quality` columns `scaled_jacobian`, `condition`; `mesh.shell.check_shell_mesh`, `check_quadratic_shell_mesh`, `quadratic_shell_mesh(strict=True)` |
| (R9.17) | `mesh.shell.partition_mesh._band_t`, `_breakpoints`; `structure.SubPartition.t_window`; `blade.foot_bands.foot_sub_partitions` |
| (R9.15) | `mesh.shell.spanwise._freeze_sagitta` (called by `mesh.shell.partition_mesh.partition_mesh`) |
| (R9.18) | `blade.section_curves.ring_curve`, `member_curve`, `foot_on_both`; `mesh.shell.smooth_section.check_curve`, `UnderSampledSection`; `partition_mesh(section_curve=...)`, `station_ring_points`; `invariants.junction_offsets` |

## 6. Limits

1. **Mesh lines keep their order.** The partition mesher needs a closed loop and
   its mesh lines in the same order at every station; a web may start and stop
   once. Other blades use the ruled-strip mesher.
2. **Span sagitta.** The partition mesher applies (R9.15) and (R9.39) when it chooses
   the stations, not when `zs` is given. A bay under half the target edge is not
   split, so at a coarse $h$ a tight span curve can stay past $\varepsilon$ (a barrel
   of radius ratio 1.5 over 2 m at $h$ = 0.4 m: 1.35 $\varepsilon$). A line that moves
   across the skin along the span (a web foot, a cap edge) is not checked in the
   surface, where it is straight between stations.
3. **Partition ends are not refined.** Curvature is measured on each partition
   alone (R9.5), so the mesh is not refined towards a corner. The corner is a mesh
   line, so the geometry is exact there; a consumer that wants a finer mesh near a
   sharp TE passes a smaller $h$.
4. **Edge bound.** "At most the local edge" in (R9.8) holds for the trapezoidal
   measure (R9.7), not exactly for the true integral.
5. **Rib nodes by coordinate.** A rib triangle's corners are matched to the cell's
   nodes by coordinates rounded to $10^{-12}$ m after the fill's projection to the
   cell plane and back. A miss would add a node coincident with a ring node; the
   strict invariants (R9.14) would report it. None has been seen on blades.
6. **Seeds** use a fixed random seed, so the rib fill is reproducible but depends on
   the cell's bounding box.
7. **The trailing edge (Section 3.18).** The changeover bay's triangles are as
   thin as the face is short against the bay, and a bond a few millimetres long
   gives strip elements of high aspect; the ADR's minimum closure height and
   minimum bond length are not applied yet. Where the trailing edge moves
   farther across a bay than its skin elements are wide, curved skin elements
   there can fold; a pinched trailing edge folds more often on the same blades.
8. **Smooth curves are per station.** (R9.18) smooths each station's section; along
   the span a bay is still ruled, and the quadratic mesh's mid-side nodes come from
   the partition patches (each partition splined on its own), which agree with the
   station curves to the polyline's sagitta, not to round-off. Rib and tip cells
   are filled on the moved nodes, so their unstructured fill may differ from the
   polyline mesh's.
9. **Geometric error.** (R9.23) is a leading-order estimate, not a bound (Section
   3.19); (R9.24) measures at the element centroid only, and a curved element is
   measured through its corner facets.
10. **Straight-line distances.** (R9.25) measures $|\mathbf x - \mathbf y|$ in space,
   not along the surface, so the two skins either side of a thin trailing edge, or of
   a thin root wall, are correlated as if adjacent. Where $\ell$ exceeds the local
   thickness the field is smoother across the wall than a geodesic kernel would make
   it; a geodesic distance would also need the kernel checked for positive
   definiteness, which is not guaranteed on a curved surface.
11. **Narrow members.** A web that stands within $e$ local edges of the trailing
   edge, or is itself a few millimetres tall near the tip, is meshed where it is:
   (R9.30) does not move a web foot onto a line that stays, since the web's two feet
   would then share a node. The quads beside and on such a web are thinner than $e$
   edges; the sizing contract's test records the layouts that hold them (plan row
   SS4c).
12. **Lean beside a count change.** (R9.34) holds a column through a count change
   to $45^\circ$ where the edge bounds allow, not to the $27^\circ$ of a plain
   column: the plain quads beside a three-to-one pattern stay the most sheared of
   the mesh. Where (R9.10) splits a bay (the typical edge is under $h / 1.25$, near
   a small tip) the bay is half an edge long and the bounds are met first; the
   gallery layouts keep four or five quads with a scaled Jacobian between 0.58 and
   0.6 there. Web strips are not faired.
13. **Curvature classes.** (R9.35) reads the curvature at an element's centroid, so
   an element that spans a crease is classed by the curvature beside the crease. A
   partition that is on one mesh station only (a cap beside its end near the tip, 24
   to 125 quads on the gallery layouts whose webs are placed by the pitch axis) has
   no patch to take a curvature from and is reported as `unset`. The measurement
   The measurement
   covers surfaces whose sections are convex loops; no smoothing of doubly curved
   blocks is built, since the table of Section 3.21 shows no shortfall there (plan
   row SS11).
14. **A curved triangle in a corner of a smooth ring.** A rib or tip triangle with two
   edges on the skin has a corner on a smooth curve, where the curved element's angle is
   $180^\circ$ and its Jacobian about zero whatever the mid-side nodes. The fill avoids
   such triangles where it has room (R9.12); a cell of three nodes, as a rib has between
   the nose and a web a millimetre behind it, is one. Three gallery layouts have one such
   triangle ($\hat{J}$ = -0.04 at that corner), which `FoldedElementsWarning` names and
   `strict=True` refuses.

## 7. Verification

Every result of this document is checked in [V1, Section
3.9](../v/V1_analytic_checks.md#39-r9--shell-mesh-generation), which lists for each
one the closed form or independent computation it is checked against, the largest
error measured, the bound CI asserts, and the example check or test that runs it.
Whole meshes under refinement, and the defects that study found, are in
[V3](../v/V3_mesh_convergence.md).

```{figure} ../../examples/blade/20_shell_mesh_checks/figures/shell_mesh_checks.png
:alt: Top left, the chordwise edge round the root skin loop, with the sagitta edge and the graded edge dipping at the nose; top right, the root station's skin and web nodes with the shared web feet; bottom left, suction-side skin quads from root to mid-span in planform with the rib station; bottom right, a rib fill of an ellipse with its seeds
:width: 100%

**Figure R9.1.** Top left: the edge round the root skin loop of a 2D-F blade at
$h = 0.08$ m: $\min(h, \ell_{\mathrm{sag}})$ (R9.4) and the graded edge (R9.6);
grey lines are partition ends. Top right: the root station's nodes; the web feet are
skin nodes. Bottom left: suction-side skin quads from the root to mid-span, with the
rib anchor. Bottom right: the unstructured fill (R9.12) of an ellipse at
$r = 0.06$ with its seeds. Drawn by
`examples/blade/20_shell_mesh_checks/shell_mesh_checks.py`.
```

## 8. References

The mid-surfaces are those of [R6](R6_midsurfaces_cells.md) and the members those of
[R8](R8_loft_members.md). Delaunay triangulation is by the Bowyer–Watson algorithm
{cite:p}`bowyer1981,watson1981` (or Qhull when SciPy is present); the seed spacing
follows Poisson-disk sampling {cite:p}`bridson2007`. The Karhunen–Loève expansion
of (R9.25) is that of {cite:t}`ghanem1991`. Full bibliography entries are
in [R0](R0_notation.md#bibliography).
