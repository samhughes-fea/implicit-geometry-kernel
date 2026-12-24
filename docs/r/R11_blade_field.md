# R11 · Blade field and section probe

## 1. Problem

`blade.BladeField` builds one three-dimensional description of the blade's walls
from the 2D section builder's cuts at a set of span stations, and `blade.probe`
reads a section of it at arc length $s$ along the reference axis, in the plane of
constant $z$ or in the plane normal to the axis. The section it returns, a
`SectionJet`, carries the section's placement, its walls as curves with arc
length, tangent and curvature, its cells, thin-wall integrals and solid regions,
the through-thickness metric of each wall, its span rates and its topology
context. The field also inverts itself (`locate`: a point in space gives its run,
parameters and normal distance), gives a signed distance to the walls, and carries
the reference direction for ply angles. This document derives each of those
results from the station cuts
([decision 0041](../decisions/0041-a-section-is-a-probe-of-one-blade-field.md) to
[0046](../decisions/0046-ply-angle-reference-field.md)). The rigid part of the span
rates, the frames and their interpolation on $SO(3)$ are derived in
[R12](R12_frames_rates.md); the field's design derivatives and their errors in
[R13](R13_sensitivities.md).

## 2. Definitions and assumptions

1. **Run.** One open curve of a cut's shell graph ([R8](R8_loft_members.md),
   Section 3.8): a skin partition of the mid ring, a web, or a stringer (a branch
   from its foot on the skin to its free edge or far foot, present inside its span
   extent; `blade.field.field_runs`). A run $r$ at station
   $z_j$ is a polyline $\mathbf{P}_{r,j} = (\mathbf{p}_0, \dots, \mathbf{p}_m)$ in
   blade $(x, y)$, with consecutive duplicates removed.
2. **Run parameter.** $t \in [0, 1]$, the normalised chord length along
   $\mathbf{P}_{r,j}$: $t_0 = 0$, $t_i = \sum_{k<i}|\mathbf{p}_{k+1}-\mathbf{p}_k| / \ell$,
   with $\ell$ the polyline's length (`blade.skeleton.run_t`). It is not material: it
   slides when an end of the run (a web foot, a cap edge) moves.
3. **Stations.** $Z = \{z_0 < \dots < z_m\}$: the blade's defining stations and the
   stations the field adds. A *bay* is $[z_j, z_{j+1}]$.
4. **Signature and intervals.** $\sigma(z)$ is the set of run names at $z$ (R8.9). A
   bay is *smooth* when $\sigma(z_j) = \sigma(z_{j+1})$. An *interval of constant
   topology* is a maximal chain of smooth bays
   ([decision 0039](../decisions/0039-topology-signature-along-the-span.md)).
5. **Axis arc length.** $s(z)$ of (R8.27), with inverse $z(s)$; past the door every
   span position is $s$ ([decision 0044](../decisions/0044-span-position-is-s.md)).
6. **Tolerances.** The classes of `tolerance.Tolerances`: fidelity $\varepsilon$
   (default $10^{-3}$ m), gap $g$ ($10^{-4}$), solve ($10^{-6}$) and coincident
   ($10^{-9}$ times a length scale).
7. **Plane.** $\Pi_z(s)$, the plane of constant $z = z(s)$, or $\Pi_n(s)$, the plane
   through the axis point $\mathbf{r}(z)$ normal to the unit tangent
   $\mathbf{d}_3(z)$, with the rotation-minimising basis $\mathbf{u}_1, \mathbf{u}_2$
   of (R8.26).
8. **Assumption: the builder is continuous in $z$ inside an interval.** Within an
   interval of constant topology every run moves continuously with $z$. The field
   measures how far it departs from the builder; it does not prove the builder is
   smooth. A jump in the builder (a clamp switching, a morph switch) shows up as a
   bay that refinement cannot close (Section 6).

## 3. Derivation

### 3.1 The field across a run

At station $z_j$ the field across run $r$ is the not-a-knot cubic spline through
the run's own points, by $t$ ([decision 0017](../decisions/0017-analytic-surface-derivatives.md)),
the same spline as the partition patch (R8.12):

\begin{equation*}
\mathbf{C}_{r,j}(t) = a\,\mathbf{p}_i + b\,\mathbf{p}_{i+1}
+ \big((a^3 - a)\,\mathbf{m}_i + (b^3 - b)\,\mathbf{m}_{i+1}\big)\frac{h_i^2}{6},
\qquad
a = \frac{t_{i+1} - t}{h_i},\ b = 1 - a,\ h_i = t_{i+1} - t_i,
\tag{R11.1}
\end{equation*}

for $t \in [t_i, t_{i+1}]$, with $\mathbf{m}_i$ the spline's second derivatives.
At a knot $a$ or $b$ is zero and the cubic term vanishes, so
$\mathbf{C}_{r,j}(t_i) = \mathbf{p}_i$ exactly: **at a station the field is the
builder**, vertex for vertex.

### 3.2 The field along the span

Between stations each fixed $t$ follows the blade's span interpolation, inside the
interval of constant topology $I \ni z$ only. With
$w = (z - z_j)/(z_{j+1} - z_j)$, a linear blade gives

\begin{equation*}
\mathbf{X}_r(t, z) = \big((1 - w)\,\mathbf{C}_{r,j}(t) + w\,\mathbf{C}_{r,j+1}(t),\ z\big),
\tag{R11.2}
\end{equation*}

and a blade built with `span_interp="pchip"` the cubic Hermite form of (R3.7) on the
stations of $I$, applied to each component of $\mathbf{C}_{r,k}(t)$ with slopes
$\mathbf{d}_k$ from `structure.laws.pchip_slopes` {cite:p}`fritsch1980`:

\begin{equation*}
\mathbf{X}_r(t, z) = \big(H_{00}(u)\,\mathbf{C}_{r,k} + H_{10}(u)\,h\,\mathbf{d}_k
+ H_{01}(u)\,\mathbf{C}_{r,k+1} + H_{11}(u)\,h\,\mathbf{d}_{k+1},\ z\big),
\qquad u = \frac{z - z_k}{h},\ h = z_{k+1} - z_k,
\tag{R11.3}
\end{equation*}

with $H_{00} = 2u^3 - 3u^2 + 1$, $H_{10} = u^3 - 2u^2 + u$, $H_{01} = -2u^3 + 3u^2$,
$H_{11} = u^3 - u^2$. The third component is $z$ itself: the field is a surface
$(t, z) \mapsto \mathbf{X}_r$ in B for every run, and its span coordinate is the
plane's, not interpolated.

### 3.3 The gap to the builder and refinement

The field is accurate where it agrees with the builder run afresh at $z$. With
$\mathbf{P}_r(z)$ the builder's run at $z$ and $t_k = k/64$, $k = 0, \dots, 64$
(`samples=65`), the gap at $z$ is

\begin{equation*}
G(z) = \max_{r \in \sigma(z)} \max\Big(
|\mathbf{X}_r(0, z) - \mathbf{p}^{\,\mathrm{first}}_r(z)|,\
|\mathbf{X}_r(1, z) - \mathbf{p}^{\,\mathrm{last}}_r(z)|,\
\max_k \operatorname{dist}\big(\mathbf{X}_r(t_k, z),\ \mathbf{P}_r(z)\big)
\Big).
\tag{R11.4}
\end{equation*}

The first two terms hold the run's ends (web feet, cap and band edges) to the
builder; the third is the distance from the field's curve to the builder's
polyline, which is not a parameter-matched difference, so a sliding $t$ does not
count as a gap. The field measures $G$ at the middle of each smooth bay and, while
any bay exceeds $\varepsilon$, adds the midpoints of the worst bays, up to
`max_stations`:

\begin{equation*}
G\big(\tfrac{1}{2}(z_j + z_{j+1})\big) > \varepsilon
\;\Rightarrow\;
Z \leftarrow Z \cup \{\tfrac{1}{2}(z_j + z_{j+1})\}.
\tag{R11.5}
\end{equation*}

Why the middle. For a run that is $C^2$ in $z$ the linear interpolant (R11.2) has
the error $\tfrac{1}{2}w(1-w)\,h^2\,\partial_{zz}\mathbf{X} + O(h^3)$, largest at
$w = \tfrac{1}{2}$ with value $h^2|\partial_{zz}\mathbf{X}|/8$. The midpoint gap is
therefore the bay's largest gap to leading order, halving a bay divides it by four,
and a length $L$ of run with curvature-in-span $\chi = |\partial_{zz}\mathbf{X}|$
needs about $L\sqrt{\chi/(8\varepsilon)}$ bays. *Approximation:* the midpoint is the
maximum only to leading order in $h$, and only for (R11.2); for (R11.3) the error
is $O(h^3)$ where the data are monotone and its maximum need not lie at the middle.
`FieldReport.bay_gaps` reports the measured midpoint gaps, not a proven bound.

### 3.4 Topology events

A bay whose ends carry different signatures holds an event. It is bisected, each
new station a builder cut, until it is no wider than the gap tolerance:

\begin{equation*}
k = \Big\lceil \log_2 \frac{z_{j+1} - z_j}{g} \Big\rceil
\quad\text{bisections},
\qquad z_1^{e} - z_0^{e} \le g,
\tag{R11.6}
\end{equation*}

and the event is reported as $(z_0^e, z_1^e)$ with the runs gained and lost
(`FieldEvent`). Bisection assumes one change in the bay; two events in one bay are
found as two once a station falls between them. No patch crosses an event: (R11.2)
and (R11.3) use the stations of one interval only, and a $z$ inside the bracket is
read on the bay of the nearer side.

### 3.5 Span rates at fixed $t$

The rate of a run point at fixed $t$ is the analytic $z$-derivative of (R11.2) or
(R11.3) ([decision 0017](../decisions/0017-analytic-surface-derivatives.md)):

\begin{equation*}
\partial_z\mathbf{X}_r^{\mathrm{lin}} = \frac{\mathbf{C}_{r,j+1}(t) - \mathbf{C}_{r,j}(t)}{z_{j+1} - z_j},
\qquad
\partial_z\mathbf{X}_r^{\mathrm{pchip}} = \frac{H'_{00}\,\mathbf{C}_{r,k} + H'_{01}\,\mathbf{C}_{r,k+1}}{h}
+ H'_{10}\,\mathbf{d}_k + H'_{11}\,\mathbf{d}_{k+1},
\tag{R11.7}
\end{equation*}

with primes $\mathrm{d}/\mathrm{d}u$ ($H'_{00} = 6u^2 - 6u$, $H'_{10} = 3u^2 - 4u + 1$,
$H'_{01} = -H'_{00}$, $H'_{11} = 3u^2 - 2u$), in-plane components only. Per metre
of axis arc it is $\partial_s\mathbf{X} = \partial_z\mathbf{X}/(\mathrm{d}s/\mathrm{d}z)$.
At a station the rate is the bay towards the tip (the bay `point` reads there), so
it is one-sided where the field has a knot: a linear field's rate steps at every
station, a PCHIP field's is continuous.

### 3.6 Placement of a probe

A probe at $s$ sits at $z = z(s)$ on the axis point $\mathbf{r}(z)$ with the axis
section frame D of decision 0035, rows $\mathbf{d}_1, \mathbf{d}_2, \mathbf{d}_3$ in
B, its Darboux vector $\boldsymbol\kappa$ in D per metre of arc and
$\mathrm{d}s/\mathrm{d}z$, all from (R8.26)–(R8.29). The plane's origin and basis are

\begin{equation*}
\Pi_z:\ \mathbf{o} = \mathbf{0},\ (\mathbf{b}_1, \mathbf{b}_2, \mathbf{b}_3) = (\mathbf{e}_x, \mathbf{e}_y, \mathbf{e}_z);
\qquad
\Pi_n:\ \mathbf{o} = \mathbf{r}(z),\ (\mathbf{b}_1, \mathbf{b}_2, \mathbf{b}_3) = (\mathbf{u}_1, \mathbf{u}_2, \mathbf{d}_3),
\tag{R11.8}
\end{equation*}

and a plane coordinate pair $\boldsymbol\xi = (\xi_1, \xi_2)$ is the blade point
$\mathbf{o} + \xi_1\mathbf{b}_1 + \xi_2\mathbf{b}_2$ on $\Pi_n$ and $(\xi_1, \xi_2, z)$
on $\Pi_z$ (`SectionJet.to_blade`). On $\Pi_n$ the basis is the untwisted RMF, so the
section's twist is in its coordinates, not in its basis.

### 3.7 A run point on the normal plane

On $\Pi_z$ the jet's point of run $r$ at $t$ is $\mathbf{X}_r(t, z)$. On $\Pi_n$ the
point at fixed $t$ lies at the span position $\zeta$ where the run's span line
$\zeta \mapsto \mathbf{X}_r(t, \zeta)$ meets the plane:

\begin{equation*}
f(\zeta) = \big(\mathbf{X}_r(t, \zeta) - \mathbf{o}\big)\cdot\mathbf{d}_3 = 0,
\qquad
\zeta_1 = z - \frac{f(z)}{d_{3,z}},
\qquad
\zeta_{k+1} = \zeta_k - f(\zeta_k)\,\frac{\zeta_k - \zeta_{k-1}}{f(\zeta_k) - f(\zeta_{k-1})},
\tag{R11.9}
\end{equation*}

a secant iteration from $\zeta_0 = z$ whose first step is the Newton step of the
straight span line $\partial_\zeta\mathbf{X} \approx \mathbf{e}_z$. It stops at
$|f| \le$ the coincidence tolerance at the blade's length scale, and refuses the
point when $|f|$ is still above $10^3$ times that after 60 steps (the plane leaves
the field). The plane coordinates are then

\begin{equation*}
\boldsymbol\xi = \big((\mathbf{X}_r(t, \zeta) - \mathbf{o})\cdot\mathbf{b}_1,\
(\mathbf{X}_r(t, \zeta) - \mathbf{o})\cdot\mathbf{b}_2\big),
\tag{R11.10}
\end{equation*}

and the point's span position $\zeta$ is kept (`JetRun.z`). On a straight axis
$\mathbf{d}_3 = \mathbf{e}_z$, $f(\zeta) = \zeta - z$, the first step is exact and the
two planes give the same section measured from different origins.

### 3.8 Run curves in the plane

The jet keeps each run as its points $\boldsymbol\xi_i$ at the builder's own $t_i$
(Definition 2). Its arc length is the chord sum of the jet's own polyline, and its
tangent and signed curvature are those of the cubic (R11.1) through
$(t_i, \boldsymbol\xi_i)$, differentiated in $t$:

\begin{equation*}
a_i = \sum_{k < i} |\boldsymbol\xi_{k+1} - \boldsymbol\xi_k|,
\qquad
\mathbf{T} = \frac{\boldsymbol\xi'}{|\boldsymbol\xi'|},
\qquad
\kappa = \frac{\xi_1'\xi_2'' - \xi_2'\xi_1''}{|\boldsymbol\xi'|^3},
\tag{R11.11}
\end{equation*}

so $\kappa > 0$ where the run turns anticlockwise in the plane
([decision 0037](../decisions/0037-position-around-the-wall.md) for $a$,
[decision 0029](../decisions/0029-curvature-contract-for-shell-elements.md) for
$\kappa$). The curvature is independent of the parametrisation, so the non-uniform
$t$ does not bias it; its accuracy is that of the spline through the run's points
(Limit 6 of R8).

### 3.9 Mid-surface vertices, cells and the walls' data

The builder's cut at $z$ gives the mid-surface graph (vertices, segments, layer keys)
and the cells. Each vertex is matched to a run it lies on, within the coincidence
tolerance, and moved to that run's field point at its own $t$ by Section 3.7. A
vertex on no run keeps the builder's position (projected along $\mathbf{d}_3$ onto
$\Pi_n$) and is counted in `JetProvenance.unmatched`. Cells are moved the same way
and their areas are the shoelace areas (R7.1) of the moved loops. **The field moves
positions, not structure:** wall kinds, labels, thicknesses, layer keys and the
layer report are the builder's at $z$ on either plane.

### 3.10 Thin-wall integrals of the jet

Each layer of each mid-surface segment is a straight strip $[\mathbf{a}_i, \mathbf{b}_i]$
of gauge $t_i$ at its own depth. The mid-surface is the skin's mid-line, so a skin's
strip is its segment. A spar cap bonded inside a skin of gauge $t_s$ lies at depth
$\tfrac12 t_s + \tfrac12 t_c$ along the inward normal $\mathbf{n}$, its ends moved along
the vertex normals of the loop so that the strip is the offset of the mid-line. A web
stops at the inner face of the wall it stands on (the skin's, and the cap's where the
cap runs through under the foot); a layer that ends at a web's foot stops at the web's
face. A strip whose trimmed end passes its other end keeps its length with a negative
gauge, so the trim is taken from its neighbour.
Each strip is then a quadrilateral between its two side lines and its two end faces,
and the integrals are the exact area, centroid and second moments of those
quadrilaterals (R7.24, `integration.strip_integrals`):

\begin{equation*}
A = \sum_i A_i,
\qquad
\bar{\boldsymbol\xi} = \frac{1}{A}\sum_i \mathbf{S}_i,
\qquad
\mathbf{J} = \sum_i \mathbf{J}_{O,i} - A\,\bar{\boldsymbol\xi}\bar{\boldsymbol\xi}^{\mathsf T},
\tag{R11.12}
\end{equation*}

with $A_i$, $\mathbf{S}_i$, $\mathbf{J}_{O,i}$ the polygon sums (R7.1)–(R7.5) of
strip $i$ and the R0 names $I_{xx} = J_{22} = \int \xi_2^2$,
$I_{yy} = J_{11} = \int \xi_1^2$. The end faces are: the bisector of the corner where
a layer goes on round a vertex (a mitre, which is the curvature of the wall across
its thickness); the web's face where a layer ends on a web; the inner face of the
wall where a web ends on it; and the direction square to the chord where a layer
stops between webs, as the section builder cuts it. With them the strips are the
solid wherever the section is a stack of offset layers: on six layouts at 4 mm skins
$I_{xx}$ is within $6\times10^{-6}$ of the exact regions. *Approximation:* the
trailing-edge wedge is no strip: the two skins overlap in it and the bond is left
out, a relative error $O((t/c)^2)$ in the area and in $I_{yy}$ with or without spar
caps and webs ($1.5\times10^{-5}$ and $1.1\times10^{-4}$ at 4 mm skins; R6, Section
3.5; bug log BG-116, IN-002). `SectionJet.regions` gives the exact solid integrals instead.
`integrals(eccentric=False)` puts every layer on the mid-surface and runs the webs
foot to foot, for a consumer that carries the cap eccentricity in its own laminate
([decision 0004](../decisions/0004-cap-on-skin-mid-surface.md)); that sum is first
order in the gauge where a section has caps or webs (on a `2D-F` box with caps of
$3t$, $I_{xx}$ is 5, 11 and 23 % high at $t$ = 2, 4 and 8 mm, example blade/28).

### 3.11 Solid regions on the jet's plane

`SectionJet.regions` takes the solid regions of the builder's cut at $z$
([decision 0042](../decisions/0042-section-regions-tile-the-section.md)) and
integrates each with the boundary (Green) moments of its rings, (R7.1) with holes and parts
as in R7, Section 3.2. On
$\Pi_z$ they are exact for the cut. On $\Pi_n$ each ring vertex $\mathbf{q}$ at $z$ is
taken to the plane along $\mathbf{d}_3$:

\begin{equation*}
\boldsymbol\xi(\mathbf{q}) = \big((\mathbf{q} - \mathbf{o})\cdot\mathbf{b}_1,\ (\mathbf{q} - \mathbf{o})\cdot\mathbf{b}_2\big).
\tag{R11.13}
\end{equation*}

*Approximation:* (R11.13) is exact for a blade swept straight along its own axis; a
point at distance $\delta$ from $\Pi_n$ is otherwise off by $\delta$ times its span
rate (Section 3.5). On a prism leaning by $\theta$ every point keeps $\xi_1$ and
$\xi_2$ shrinks by $\cos\theta$, so the area shrinks by $\cos\theta$, as the
normal cut of R8.28 does. The regions tile the material, so their areas and first
moments add to the whole section's.

### 3.12 The through-thickness metric

At a point of run $r$ the record gives the unit tangent $\mathbf{T}$, the laminate
normal $\boldsymbol\nu$ (out of the section on a skin run, the left normal
$\mathbf{T}^{\perp} = (-T_2, T_1)$ on a web) and the curvature signed so that the
parallel curve at $n$ is shorter where the wall turns towards $\boldsymbol\nu$. The
parallel curve $\boldsymbol\gamma_n(a) = \boldsymbol\gamma(a) + n\,\boldsymbol\nu(a)$
has, by the plane Frenet formula $\mathrm{d}\boldsymbol\nu/\mathrm{d}a = -\kappa_\nu\mathbf{T}$,

\begin{equation*}
\frac{\mathrm{d}\boldsymbol\gamma_n}{\mathrm{d}a} = (1 - n\,\kappa_\nu)\,\mathbf{T},
\qquad
\kappa_\nu = \operatorname{sign}(\boldsymbol\nu\cdot\mathbf{T}^{\perp})\,\kappa,
\tag{R11.14}
\end{equation*}

with $\kappa$ of (R11.11). The *metric* $1 - n\kappa_\nu$ is the length of the
parallel curve per unit $a$ (`PointRecord.metric`), the in-plane form of the
shifter of (R8.20). The area of a band $n_0 \le n \le n_1$ per unit $a$ is its
integral:

\begin{equation*}
\frac{\mathrm{d}A}{\mathrm{d}a} = \int_{n_0}^{n_1}(1 - n\,\kappa_\nu)\,\mathrm{d}n
= (n_1 - n_0) - \tfrac{1}{2}\kappa_\nu\,(n_1^2 - n_0^2),
\tag{R11.15}
\end{equation*}

exact for the metric (`PointRecord.band_area`, `layer_areas`); it holds while
$1 - n\kappa_\nu > 0$ on the band, inside the focal distance $1/|\kappa_\nu|$. On a
circle of radius $\rho$ with $\boldsymbol\nu$ outward, $\kappa_\nu = -1/\rho$ and the
metric is $1 + n/\rho$, the ratio of radii.

### 3.13 Normal and tangential rates

Let $\mathbf{v} = \partial_s\boldsymbol\xi$ at fixed $t$ (Section 3.5 on $\Pi_z$,
(R12.9) on $\Pi_n$). A reparametrisation $t \mapsto t + \delta t(s)$ adds
$\boldsymbol\xi_t\,\mathrm{d}\delta t/\mathrm{d}s$, which is along $\mathbf{T}$, so
only the normal part is geometric:

\begin{equation*}
v_n = \mathbf{v}\cdot\mathbf{T}^{\perp},
\qquad
v_t = \mathbf{v}\cdot\mathbf{T},
\qquad
\mathbf{v} = v_t\,\mathbf{T} + v_n\,\mathbf{T}^{\perp}.
\tag{R11.16}
\end{equation*}

$v_n$ is the normal velocity of the wall, the same for every parametrisation; $v_t$
only says how $t$ slides. The ends' full velocities $\mathbf{v}(0)$, $\mathbf{v}(1)$
are kept (`RunRates.ends`): an end is a material point of the partition (a web
foot, a cap edge), so its tangential rate is real. The wall gauge's rate is a
centred difference of the builder's gauges a step $h = g\max(1, |z|)$ either side,
one-sided at a station:

\begin{equation*}
\partial_s t_r \approx \frac{t_r(z + h) - t_r(z - h)}{2h\,\mathrm{d}s/\mathrm{d}z},
\tag{R11.17}
\end{equation*}

with truncation error $O(h^2)$ inside a bay and $O(h)$ one-sided.

### 3.14 The inverse map

`BladeField.locate` finds, for a point $\mathbf{p}$, the run, $(t, z)$ and the
signed normal distance $n$ with $\mathbf{p} = \mathbf{X}_r(t, z) + n\,\mathbf{N}$.
For each candidate run it minimises $\tfrac{1}{2}|\mathbf{X}_r(t, z) - \mathbf{p}|^2$
by Gauss–Newton from the nearest of 65 samples at the point's own $z$, clamped to
$[0, 1] \times [z_0, z_m]$:

\begin{equation*}
\mathsf{J} = \big[\mathbf{X}_t\ \ \mathbf{X}_z\big],
\qquad
\begin{pmatrix}\delta t\\ \delta z\end{pmatrix}
= -\big(\mathsf{J}^{\mathsf T}\mathsf{J}\big)^{-1}\mathsf{J}^{\mathsf T}(\mathbf{X}_r - \mathbf{p}),
\tag{R11.18}
\end{equation*}

with $\mathbf{X}_t = ((1 - w)\mathbf{C}'_{r,j} + w\,\mathbf{C}'_{r,j+1}, 0)$ inside a
linear bay (a central difference of step $10^{-6}$ in $t$ otherwise) and
$\mathbf{X}_z = (\partial_z\mathbf{X}_r, 1)$ from (R11.7). It stops when the step
moves the foot less than the coincidence tolerance. A fixed point satisfies
$\mathsf{J}^{\mathsf T}(\mathbf{X}_r - \mathbf{p}) = 0$: the residual is normal to the
surface, so the foot is a closest point. The nearest foot over the runs wins, and

\begin{equation*}
\mathbf{N} = \frac{\mathbf{X}_t\times\mathbf{X}_z}{|\mathbf{X}_t\times\mathbf{X}_z|},
\qquad
n = (\mathbf{p} - \mathbf{X}_r)\cdot\mathbf{N},
\qquad
s = s(z).
\tag{R11.19}
\end{equation*}

Gauss–Newton drops the second-order term $\sum_k (\mathbf{X}_r - \mathbf{p})_k\nabla^2 X_k$
of the Hessian, so it converges quadratically for a point on the field ($n = 0$) and
linearly, at a rate of order $|n|$ times the surface's curvature, off it. A point off
the end of a run projects onto the end, where the residual is not normal.

### 3.15 Distance to the walls

With $g_r(z)$ the run's wall gauge, linear between the bay's station cuts, the
signed distance of a point from the wall's faces is

\begin{equation*}
d(\mathbf{p}) = |n| - \tfrac{1}{2}g_r(z),
\tag{R11.20}
\end{equation*}

negative inside the wall. The two faces are the parallel surfaces at
$n = \pm g/2$, which share the mid-surface's normals, so for a uniform gauge and
$|n| < 1/|\kappa|_{\max}$ (R11.20) is the exact distance to the nearer face. A gauge
that varies along the wall tilts the faces by $\tfrac{1}{2}|\nabla g|$, and (R11.20)
is then exact to first order in that slope.

### 3.16 The ply-angle reference field

At $(t, z)$ on run $r$ ([decision 0046](../decisions/0046-ply-angle-reference-field.md)),
with $\mathbf{N}$ of (R11.19) and $\mathsf{P} = \mathsf{I} - \mathbf{N}\mathbf{N}^{\mathsf T}$,

\begin{equation*}
\mathbf{e}_3 = \mathbf{N},
\qquad
\mathbf{e}_1 = \frac{\mathsf{P}\,\mathbf{d}_3(z)}{|\mathsf{P}\,\mathbf{d}_3(z)|},
\qquad
\mathbf{e}_2 = \mathbf{e}_3\times\mathbf{e}_1,
\qquad
\mathbf{f}(\theta) = \cos\theta\,\mathbf{e}_1 + \sin\theta\,\mathbf{e}_2.
\tag{R11.21}
\end{equation*}

The frame is right-handed and orthonormal by construction, local and path
independent. It is undefined where $|\mathsf{P}\mathbf{d}_3| \le$ the solve tolerance
(the axis is normal to the wall), and the call raises there. It is the laminate frame
E's $\mathbf{e}_1$ of (R8.22): $\mathbf{d}_3$ projected (decision 0044), which on a
straight axis is $\mathbf{e}_z$ projected.
$\theta$ is always the caller's.

### 3.17 Global reach of an offset

The shifter check $\det(\mathsf{I} - \zeta\mathsf{S}) > 0$ of (R8.20), applied in
`SurfaceTensors.offset`, is local: it keeps $\zeta$ inside every radius of curvature
at the point, but two parts of the blade that are far apart along the surface and
close in space (the two skins near a thin trailing edge, a skin facing a web) can
have parallel surfaces that cross while each part is flat. The offset
$\mathbf{x} + \zeta\mathbf{n}$ is one-to-one while $|\zeta|$ is below the distance
from $\mathbf{x}$ to the medial axis on that side, the radius of the largest ball
tangent at $\mathbf{x}$ that holds no other point of the surface.

For a sample $\{\mathbf{p}_i\}$ with unit normals $\mathbf{n}_i$, a ball of radius
$r$ tangent at $\mathbf{p}$ on the side of $\mathbf{n}$ has centre
$\mathbf{c} = \mathbf{p} + r\mathbf{n}$, and with $\mathbf{d} = \mathbf{q} - \mathbf{p}$,
$|\mathbf{c} - \mathbf{q}|^2 - r^2 = |\mathbf{d}|^2 - 2r\,\mathbf{d}\cdot\mathbf{n}$.
So $\mathbf{q}$ lies strictly inside exactly when $\mathbf{d}\cdot\mathbf{n} > 0$ and
$r(\mathbf{q}) < r$, where

\begin{equation*}
r(\mathbf{q}) = \frac{|\mathbf{q} - \mathbf{p}|^2}{2\,(\mathbf{q} - \mathbf{p})\cdot\mathbf{n}},
\qquad
r_{\pm}(\mathbf{p}) = \min\Big(\min_{\mathbf{q}:\,\pm\mathbf{d}\cdot\mathbf{n} > 0} r_{\pm}(\mathbf{q}),\ \frac{1}{\max(\pm\kappa_1, \pm\kappa_2, 0)}\Big),
\tag{R11.22}
\end{equation*}

with $r_-$ taken with $-\mathbf{n}$ and the second term the focal distance on that
side from the principal curvatures (positive towards $\mathbf{n}$). The sample term
is the bottleneck, the focal term the local limit, computed analytically from the
patch. `blade.medial_radii` finds the sample term by the shrinking-ball iteration
on a k-d tree: start from $r = r_{\max}$, find the samples nearest the centre, and
replace $r$ by the smallest $r(\mathbf{q})$ among them while that is below $r$. By
the equivalence above the iteration stops only when no sample is inside, so it
returns the minimum over the sample, not an estimate, whatever the number of
neighbours looked at; it also returns the sample that bounds each ball.
`mesh.shell_medial_radii` applies it to a shell mesh's nodes with the laminate
normal $\mathbf{e}_3$ of (R11.21) and the patch curvatures signed to it. An offset
is one-to-one where $0 \le \zeta < r_+$ or $0 \le -\zeta < r_-$ at every node
(`MedialRadii.check_offset`, which names the node and the sample that bounds it).

At a sharp trailing edge the two skins meet, so the inside reach there is zero;
the sample's reach is set by the nodes nearest the edge and falls in proportion to
the mesh size.

## 4. Algorithm

`BladeField(geo, zs=None, *, tolerances, refine=True, max_stations=257, samples=65)`:

1. Cut the builder at every station of `zs` (default: the defining stations) and keep
   each run's points and $t$ (Definitions 1 and 2).
2. Bisect every bay whose two signatures differ down to width $g$ (R11.6) and record
   its event.
3. Measure $G$ at the middle of every smooth bay (R11.4). Stop when none exceeds
   $\varepsilon$, when `refine=False`, or when the field has `max_stations` stations
   (`FieldReport.cap_hit`). Otherwise add the midpoints of the worst bays (R11.5),
   repeat step 2 for any event they reveal, and repeat this step.
4. Record `FieldReport`: stations, defining stations, the bays' midpoint gaps, the
   cap flag, the number of builder cuts, build time and events.

`probe(field, s, plane="z")`:

1. $z = z(s)$; placement from (R8.26)–(R8.29); origin and basis by (R11.8).
2. Take the builder's cut at $z$ (cached) and the runs of the bay holding $z$.
3. Move every mid-surface vertex and cell vertex to the field (Section 3.9), points
   on $\Pi_n$ by (R11.9)–(R11.10).
4. Build each run's curve (R11.11) at the builder's $t$.
5. Topology context: the nearest event either side and whether $z$ is inside a
   bracket; provenance: `gap_bound_m` = the bay's midpoint gap (zero at a station on
   $\Pi_z$), the bay's stations, the fidelity and the unmatched count.

## 5. Implementation

| Result | Function |
|---|---|
| (R11.1) | `blade.field.RunCurve.at`, `spline_derivatives`; spline second derivatives `blade.patch._spline_second` |
| (R11.2), (R11.3) | `BladeField.point` |
| (R11.4), (R11.5) | `BladeField.gap`, `bay_gap`; refinement loop in `BladeField.__init__`; `FieldReport` |
| (R11.6) | `BladeField._locate_events`, `events`; `FieldEvent` |
| (R11.7) | `BladeField.point_rate` |
| (R11.8) | `blade.probe`; `JetPlacement`; `SectionJet.to_blade` |
| (R11.9), (R11.10) | `blade.probe._Plane.points`, `_solve` |
| (R11.11) | `blade.probe._jet_runs`; `JetRun` |
| Section 3.9 | `blade.probe._match_vertices`, `_move`; `SectionJet.mid_surface`, `wall`, `walls`; `JetCell`; `JetProvenance.unmatched` |
| (R11.12) | `SectionJet.thin_wall_strips`, `SectionJet.integrals`; `integration.strip_integrals`, `ThinWallIntegrals` |
| (R11.13) | `SectionJet.regions`, `_plane_xy`; `JetRegion`; moments `integration.boundary.green.raw_moments` |
| (R11.14), (R11.15) | `SectionJet.point_record`; `PointRecord.metric`, `band_area`, `layer_areas` |
| (R11.16) | `SectionJet.rates`; `RunRates.normal`, `tangential`, `ends` |
| (R11.17) | `SectionJet._gauge_rates`; `RunRates.thickness` |
| (R11.18), (R11.19) | `BladeField.locate`, `_tangents`; `FieldLocation` |
| (R11.20) | `BladeField.wall_distance`, `gauge` |
| (R11.21) | `BladeField.reference_frame`, `fibre_direction` |

## 6. Limits

1. **Midpoint gap, not a bound.** (R11.4) is measured at bay midpoints on 65 values
   of $t$; Section 3.3 shows it is the bay maximum to leading order for a linear
   field only. `gap_bound_m` reports this measure.
2. **Builder jumps.** A bay across which the builder itself jumps (a clamp that
   switches, a morph switch, a threshold) cannot be closed by refinement; it ends at
   `max_stations` with `cap_hit` set (Assumption 8).
3. **Structure from the $z$ cut.** On $\Pi_n$ the wall kinds, gauges, layer keys and
   the layer report are those of the cut at $z = z(s)$, not re-sliced in the normal
   plane, and solid regions are projected by (R11.13).
4. **One-sided rates at stations.** (R11.7) and (R11.17) take the bay towards the tip
   at a station; a linear field's rates step there.
5. **Thin-wall integrals.** (R11.12) is exact for the layers as strips with their end
   faces; it leaves out the trailing-edge wedge, where the two skins overlap and the
   bond is missing, $O((t/c)^2)$ in the area and $I_{yy}$. A web foot or a layer
   end that meets its wall at less than about 12 degrees is left on the mid-surface,
   and an end face more than 60 degrees from square is made square (R7.24).
6. **Inverse map.** (R11.18) is local: it starts from the nearest sample on each run
   at the point's own $z$ and can stop in a local minimum for a point far from the
   walls or near a centre of curvature. Ends are clamped.
7. **Topology frozen inside an event bracket.** A $z$ within $g$ of an event reads
   the nearer side; the jet reports `one_sided`.
8. **Reach of a sample.** (R11.22) is exact for the sample. Between samples the
   surface can enter a ball by at most the sagitta $h^2\kappa/8$ of the spacing $h$,
   so the reach of the continuous surface is the sample's to $O(h^2)$; where nodes
   scatter about a smooth surface, the sample term between near neighbours is
   sensitive to the scatter, which is why the focal term comes from the patch.
   Radii above $r_{\max}$ (by default the sample's bounding-box diagonal) are
   reported unbounded.
9. **Stringers are runs, not walls.** The field carries a stringer as a run, so its
   ends are events and a jet has its points and rates (bug log BG-118). The
   mid-surface graph and the solid regions are the closed section's walls: (R11.12)
   and (R11.13) leave the stringer out, and its area is its gauge times its run
   length. A stringer's foot is the skin vertex nearest its chord position, so it
   moves in steps of the skin's sampling along the span. The trailing-edge bond is
   placed from the two skins it joins and is not a run of the field.

## 7. Verification

| Result | Check | Test |
|---|---|---|
| (R11.1) at a station | a probe at a station equals the builder's cut vertex for vertex, `gap_bound_m = 0` | `tests/blade/test_field_probe.py::test_a_probe_at_a_station_is_the_builder`; `tests/canonical/test_section_probe.py::test_the_field_is_the_builder_at_its_stations` |
| (R11.4), (R11.5) | refinement reaches $\varepsilon$ with a bounded number of stations; between stations every vertex is within $\varepsilon$ of the builder | `test_the_field_is_refined_to_its_fidelity_within_a_runtime_budget`, `test_a_probe_between_stations_is_within_its_bound`; canonical `test_between_stations_the_field_is_within_eps_of_the_builder` |
| (R11.6) | each event is bracketed within $g$; patches do not cross it; the cut count is bounded | `test_the_field_brackets_each_topology_event_within_the_gap_tolerance`, `test_patches_do_not_cross_an_event`, `test_the_event_costs_a_bounded_number_of_builder_cuts` |
| (R11.7) | analytic rates equal centred differences of the field | `tests/blade/test_jet_rates.py::test_rates_close_on_centred_differences_of_the_field` |
| (R11.8)–(R11.10) | on a straight axis the two planes give the same section; on a prebent axis every point lies in its plane | `test_on_a_straight_axis_the_normal_and_z_probes_are_the_same_section`, `test_a_normal_probe_lies_in_its_plane_and_meets_every_run` |
| (R11.11) | arc length, unit tangent and curvature of every run | `test_runs_carry_arc_length_tangent_and_curvature` |
| Section 3.9, (R11.12) | cell areas tile the enclosed area; integrals match the walls | `test_cells_tile_the_enclosed_area_and_integrals_match_the_walls` |
| (R11.12) | against the exact regions the area and $I_{yy}$ error (the trailing-edge wedge) falls fourfold per halving of the gauge on six layouts with caps and webs and is under $2\times10^{-4}$ at 4 mm skins; $I_{xx}$ is under $10^{-5}$ (BG-116, IN-002) | `tests/blade/test_jet_integrals_order.py` |
| (R11.13) | regions are the cut's with their shoelace values; they add up to the section; a leaning prism's area shrinks by $\cos\theta$ | `tests/blade/test_jet_regions.py` |
| (R11.14), (R11.15) | on a tube the normal points out and the metric is $1 + n/\rho$; layer areas equal the areas of the offset regions | `tests/blade/test_point_record.py` |
| (R11.16), (R11.17) | gauge rates follow a tapering skin | `test_wall_gauge_rates_follow_a_tapering_skin` |
| (R11.18), (R11.19) | random $(r, t, z, n)$ round trip to $10^{-7}$ in parameters and $10^{-9}$ m in $n$ | `tests/blade/test_field_locate.py` |
| (R11.20) | the faces of a wall are its zero level | `tests/blade/test_wall_distance.py` |
| (R11.22) | the shrinking ball equals the minimum over every pair; a circle and two plates exactly; curvature caps each side; on a pinched trailing edge the other skin bounds the inside and the reach halves with $h$; a cylinder's inside radius is its radius | `tests/blade/test_reach.py`, `tests/mesh/test_shell_reach.py` |
| (R11.21) | orthonormal, $\mathbf{e}_1$ along the projected axis; equals the mesh's laminate frame | `tests/blade/test_field_reference_frame.py` |

```{figure} ../../examples/blade/28_blade_field_probe/figures/blade_field_probe.png
:alt: A probed section with its exact regions and mid-surface runs, the midpoint gap of every bay of the refined field, and the thin-wall integrals' error against the exact regions for three skin gauges
:width: 100%

**Figure R11.1.** A field refined to 1 mm on a three-station blade: (a) the jet at
$s = 1.37$ m, its exact regions (R11.13) and mid-surface runs; (b) the measured midpoint
gap of each bay (R11.4) with the defining and added stations; (c) the thin-wall
integrals (R11.12) against the exact regions at 2, 4 and 8 mm skins. A skin-only
section and one with spar caps and webs both stay under $2\times10^{-4}$, the
$O((t/c)^2)$ of Limit 5 down to the field's own gap; the dashed line is the sum on the
mid-surface (`eccentric=False`), linear in $t$ (bug log BG-116). Drawn by `examples/blade/28_blade_field_probe/blade_field_probe.py`.
```

```{figure} ../../examples/blade/29_curved_axis_sections/figures/curved_axis_sections.png
:alt: A prebent reference axis with the plane of constant z and the plane normal to the axis at two span positions, the walls cut on each plane, and the ratio of the normal to the z wall area against the cosine of the axis slope
:width: 100%

**Figure R11.2.** A blade prebent by $0.02 z^2$: (a) the plane of constant $z$ and the
plane normal to the axis (R11.8) at $s$ = 2 and 6 m; (b) the walls on each plane at
$s$ = 6 m, where the $z$ plane reads the prebend as section motion; (c) the normal wall
area over the $z$ wall area against $\cos$ of the axis slope (R11.13). Drawn by
`examples/blade/29_curved_axis_sections/curved_axis_sections.py`.
```

```{figure} ../../examples/blade/31_topology_along_the_span/figures/topology_along_the_span.png
:alt: The topology signature along the span with its events, the skeleton curves in plan view, the dihedral of each web foot, and a section with its skeleton nodes
:width: 100%

**Figure R11.3.** Topology along the span (decision 0039, Section 3.4): (a) the
signature as a step function of z, with the events `topology_events` locates; (b) the
skeleton curves of `blade_skeleton`; (c) the dihedral of every web foot from
`joint_angles`; (d) the section at z = 4 m with its skeleton nodes. The field brackets
the web's end and the stringer's two ends within 0.08 mm (bug log BG-118). Drawn by
`examples/blade/31_topology_along_the_span/topology_along_the_span.py`.
```

## 8. References

The span laws are those of [R3](R3_span_laws.md), the PCHIP slopes
{cite:t}`fritsch1980`'s, the not-a-knot spline {cite:t}`deboor2001`'s and the
surface geometry {cite:t}`docarmo2016`'s. The reference axis, its rotation-minimising
frame and the section twist are derived in [R8](R8_loft_members.md), Sections 3.13
and 3.14; rates in the moving frame, screws and frame interpolation in
[R12](R12_frames_rates.md); design derivatives and covariance in
[R13](R13_sensitivities.md). Gauss–Newton and secant iterations are as in
{cite:t}`nocedal2006`.
