# R8 · Spanwise members and the loft

## 1. Problem

A `BladeGeometry` holds stations, a layout and span laws. From them it builds the
section at any span position $z$ in the blade frame, the members that run along the
span or sit at one station, and smooth surfaces through the walls of successive
sections. This document derives the placement of a section in the blade frame and
its inverse, the scaling that builds thin walls, the tilted and anchored webs, the
cap edges given on the outer surface, the stations the members force, the locked
resampling that lofts named walls through topology changes, the partition patch
with its curvature and projection, and the vertex-normal offset of the skin.

The scalar laws (chord, twist, pitch axis, offset) and the aerofoil morph are
derived in [R3](R3_span_laws.md); the layout and the web stations along the span
in [R5](R5_section_layout.md), Section 3.7; the mid-surfaces and cells of one
section in [R6](R6_midsurfaces_cells.md).

## 2. Definitions and assumptions

1. **Cut frame.** A `SectionCut` stores $(x, y, z)$: $x$ along the chord towards
   the trailing edge (TE), $y$ towards the suction side, origin on the pitch axis,
   $z$ along the span. This is the swapped B frame of (R1.11).
2. **Unit section.** $(\xi, \eta)$ are chord-normalised aerofoil coordinates: the
   leading edge (LE) at $(0, 0)$, the TE at $\xi = 1$. $\eta_u(\xi)$ and
   $\eta_l(\xi)$ are the suction and pressure surfaces, sampled at the same $\xi_j$.
3. **Station laws.** At $z$: chord $c$, twist $\tau$ (degrees, nose up positive
   under `twist_sense="nose_up"`; `"nose_down"` negates the input), pitch-axis
   fraction $p$ and in-plane offset $\mathbf{o} = (o_x, o_y)$, all from R3.
4. **Thicknesses.** Skin $t_s$, cap height $h$ and web thickness $t_w$ at $z$, from
   the thickness laws; manufacturing minima $t_s^{\min} = 2.5$ mm,
   $t_w^{\min} = 4$ mm and $h^{\min} = 5$ mm (`section.layout.thickness_limits`).
5. **Run.** A named open polyline of the shell graph of a cut ([R6](R6_midsurfaces_cells.md),
   Section 3.8): a skin partition of the mid ring between two partition points, or
   a web. Its normalised arc length is $t \in [0, 1]$.
6. **Signature.** The ordered names of the loftable runs (skin, web, core and insert
   surfaces) of a cut. Ribs and stringers are not in it.

## 3. Derivation

### 3.1 Placement in the blade frame

A unit-section point is scaled by the chord, moved so that the pitch axis is the
origin, turned by the twist (R1.12) and shifted by the offset:

\begin{equation*}
\begin{pmatrix} x \\ y \end{pmatrix}
= \mathbf{Q}(\tau)\, c \begin{pmatrix} \xi - p \\ \eta \end{pmatrix} + \mathbf{o},
\qquad
\mathbf{Q}(\tau) = \begin{pmatrix} \cos\tau & \sin\tau \\ -\sin\tau & \cos\tau \end{pmatrix},
\tag{R8.1}
\end{equation*}

with $z$ unchanged. The outer mould ring is (R8.1) applied to the suction surface
from TE to LE followed by the pressure surface from LE to TE; a repeated TE point is
dropped once and the ring is closed by repeating its first point. Because
$\mathbf{Q}$ is a rotation (R1.5), the ring's area is $c^2$ times the unit
section's. Solving (R8.1) for $(\xi, \eta)$ with $\mathbf{Q}^{-1} = \mathbf{Q}^{\mathsf T}$:

\begin{equation*}
\begin{pmatrix} \xi \\ \eta \end{pmatrix}
= \frac{1}{c}\,\mathbf{Q}(\tau)^{\mathsf T}\big(\mathbf{x} - \mathbf{o}\big)
+ \begin{pmatrix} p \\ 0 \end{pmatrix}.
\tag{R8.2}
\end{equation*}

### 3.2 Thin walls by similarity

The section builder refuses walls thinner than the minima of Definition 4. A cut
whose walls are thinner is built at a larger scale. Every length of a section built
from a chord $c$ and wall thicknesses $t_i$ is a homogeneous function of degree one
in $(c, t_i)$ and the metre-valued layout inputs, so building with all of them
multiplied by $k$ and dividing the result by $k$ reproduces the section exactly. The
kernel takes

\begin{equation*}
\begin{gathered}
k = \max\Big(1,\ \max_i \frac{t_i^{\min}}{t_i}\Big)\,(1 + 10^{-9}) \quad (k > 1),
\\
\mathbf{x} = \mathbf{x}^{(k)}/k, \qquad A = A^{(k)}/k^2, \qquad t = t^{(k)}/k,
\end{gathered}
\tag{R8.3}
\end{equation*}

where the factor $1 + 10^{-9}$ keeps the scaled walls strictly above the minima. The
chord, the thicknesses, the web offsets and every metre-valued field of the layout
(`web_stations_m`, `web_axes_m` and a fixed cap half-width) are scaled; before the
fix of [BG-058](../d/D7_bug_log/blade.md#bg-058) the layout's own fields were not, and
landed at $1/k$ of their value.

### 3.3 Tilted webs

A web given by one chord fraction $f$ and a tilt $\beta$ (`web_tilt_deg`) is the line
through a pivot $(f, \eta_0)$ at angle $\beta$ from the thickness direction, in the
unit section. With $\theta = -\beta$, its points satisfy

\begin{equation*}
r(\xi, \eta) = (\xi - f)\cos\theta - (\eta - \eta_0)\sin\theta = 0,
\qquad
\mathbf{d} = (-\sin\beta,\ \cos\beta),
\tag{R8.4}
\end{equation*}

where $\mathbf{d}$ is the direction from the pressure end towards the suction end.
A positive tilt therefore puts the pressure foot aft of the suction foot
(a code comment that said the opposite was corrected,
[BG-061](../d/D7_bug_log/blade.md#bg-061)). The pivot is on the chord line,
$\eta_0 = 0$ (`web_tilt_anchor="chord"`), or on one surface, $\eta_0 = \eta_u(f)$ or
$\eta_l(f)$, which keeps that foot at $f$. Since (R8.1) scales both axes by $c$ and
rotates, the angle is the same in the cut.

A foot is where (R8.4) meets a surface polyline. On a segment $j$ where $r$ changes
sign, linear interpolation of $r$ gives the crossing

\begin{equation*}
u = \frac{r_j}{r_j - r_{j+1}},
\qquad
\xi_{\mathrm{foot}} = \xi_j + u\,(\xi_{j+1} - \xi_j),
\tag{R8.5}
\end{equation*}

and of several crossings the highest is taken on the suction side and the lowest on
the pressure side. If the line meets no segment, the foot stays at $f$.

A two-foot web (`web_positions` as pairs) is the line through the outer-mould points
at its two feet. Its axis points are moved $2t_s$ inward from each foot along the
line, inside the skin mid-surface for webs within about $75^\circ$ of the skin
normal, and the section builder extends the web from them to the mid ring
([R6](R6_midsurfaces_cells.md), (R6.13)). Between feet closer than $4t_s$ two such
points would pass each other, so there each is moved a quarter of the distance between
the feet, which is still more than half a skin thickness. Feet no further apart than
$2t_s$ leave no clear height between the two skins and are refused.

### 3.4 Anchors in metres

Webs frozen in metres, stringers given by `position_m`, and cap edges given by
`cap_x_from_pitch` are converted to chord fractions at each $z$. A distance $\xi_k$
from the pitch axis, or $x_k$ from the LE, gives

\begin{equation*}
f_k(z) = p(z) + \frac{\xi_k}{c(z)} \quad\text{(pitch axis)},
\qquad
f_k(z) = \frac{x_k}{c(z)} \quad\text{(leading edge)},
\tag{R8.6}
\end{equation*}

which is (R5.18) and (R5.17) solved for the fraction. The same law gives the web
identity used by the loft (`_web_chord_frac_law`), so a run keeps its name while
its fraction changes along the span.

### 3.5 Cap edges given on the outer surface

With `cap_edge_reference="outer"`, a cap edge at fraction $f$ is measured on the
outer mould line. The cap mid-surface lies $t_s + h/2$ inside it
([R6](R6_midsurfaces_cells.md), (R6.11)). The kernel moves the outer point
$\mathbf{x}_A = c\,(f, \eta(f))$ along the unit normal $\boldsymbol\nu$ of the
surface and keeps the chordwise coordinate:

\begin{equation*}
f' = \frac{1}{c}\Big(\mathbf{x}_A + \big(t_s + \tfrac{h}{2}\big)\,\boldsymbol\nu\Big)\cdot\mathbf{e}_\xi ,
\tag{R8.7}
\end{equation*}

where the tangent is the central difference over $f \pm 10^{-3}$, and
$\boldsymbol\nu$ is the inward normal to it: the left normal of the surface
traversed from the leading edge on the pressure side, its negative on the suction
side. The shift is $f' - f = (t_s + h/2)\,\nu_\xi / c$, of the order of
$(t_s + h/2)\,\eta'(f)/c$. The side fixes the sense without a reference point,
which also holds where a pressure surface lies above the chord line (an earlier test
against $(c/2, 0)$ did not, [BG-059](../d/D7_bug_log/blade.md#bg-059)).

### 3.6 Members and forced stations

A rib or bulkhead (`TransverseMember`) is a plane member at one station $z_r$; the
tip closure is the face at the last station, carries the skin thickness unless given
its own, and is not a rib. A stringer exists on the cut where $z$ lies in its
`extent`; its position and depth follow their laws or (R8.6). Webs may start or end
inside the span (R5, Section 3.7). The stations where a member starts, ends or sits,

\begin{equation*}
\begin{gathered}
F = \{z_0, z_1 \text{ of each partial web}\} \cap (z_{\mathrm{root}}, z_{\mathrm{tip}})
\ \cup\ \{z_r \text{ of each rib}\}
\\
\cup\ \{\text{ends of each stringer extent}\}
\ \cup\ \{z_0, z_1 \text{ of each ply drop}\},
\end{gathered}
\tag{R8.8}
\end{equation*}

are returned sorted and unique by `forced_stations()`. A spanwise mesh that
contains them changes topology only at a station. The ply-drop ramps of (R3.19) end
at $z_0 - \ell$ and $z_1 + \ell$; those kinks of the thickness are not in $F$.

### 3.7 Loft zones and locked resampling

The strip loft that lofted runs between cuts by (R8.9) and (R8.11) went in 0.9.12
(#236); the shell mesh (R9) holds web feet and partition ends on persistent mesh lines
instead ([decision 0018](../decisions/0018-terminations-on-persistent-mesh-lines.md)).
The derivation is kept for the record; (R8.10) is still the kernel's open resample.

Lofting a run between two cuts joins its samples by index, so the run must exist on
both cuts and carry the same number of samples on each. Let $\sigma(z)$ be the
signature of the cut at $z$. A zone is a maximal run of consecutive stations with

\begin{equation*}
\sigma(z_i) = \sigma(z_{i+1}) = \dots = \sigma(z_j),
\tag{R8.9}
\end{equation*}

and a name present on only part of the stations starts or ends where it appears or
disappears: it is never interpolated across a missing station. Each run is
resampled to $n$ points equally spaced in arc length. With cumulative lengths $s_m$
at its vertices and total $L$, sample $i$ is at $\bar s_i = iL/(n-1)$, between the
vertices $m$ and $m+1$ with $s_m \le \bar s_i < s_{m+1}$:

\begin{equation*}
\mathbf{x}(\bar s_i) = \mathbf{x}_m + \frac{\bar s_i - s_m}{s_{m+1} - s_m}\,(\mathbf{x}_{m+1} - \mathbf{x}_m),
\qquad i = 0, \dots, n-1 .
\tag{R8.10}
\end{equation*}

Both ends are kept exactly, and adjacent skin partitions get their shared partition
point as an end. A web foot that lies inside a skin run must stay a vertex of the
run (SG-035). For pins at vertex indices $j_1 < \dots < j_M$, the output index of
pin $m$ is the rounded arc-length position, held inside the run and in order:

\begin{equation*}
\begin{gathered}
k_m = \min\big(\max(\rho_m,\ k_{m-1} + 1),\ n - 2 - (M - m)\big),
\\
\rho_m = \operatorname{round}\Big(\frac{s_{j_m}}{L}(n-1)\Big),
\qquad k_0 = 0,
\end{gathered}
\tag{R8.11}
\end{equation*}

and each piece between consecutive pins is resampled by (R8.10) with $k_{m+1} - k_m + 1$
points. This needs $n - 2 \ge M$. The web ends are then snapped to the nearest skin
sample, which is the pin itself; a gap larger than $10^{-9}$ of the section's size
is an error.

### 3.8 The partition patch

`PartitionPatch` rebuilds one run as a surface $\mathbf{x}(t, z)$. Across the run,
the points of each station are splined by their normalised arc length $t_j$ with a
not-a-knot cubic spline. Its knot second derivatives $M_j$ solve, with $h_j = t_{j+1} - t_j$
and $\delta_j = (\mathbf{x}_{j+1} - \mathbf{x}_j)/h_j$,

\begin{equation*}
\begin{gathered}
h_{j-1}M_{j-1} + 2(h_{j-1} + h_j)M_j + h_j M_{j+1} = 6(\delta_j - \delta_{j-1}),
\\
h_1 M_0 - (h_0 + h_1)M_1 + h_0 M_2 = 0,
\end{gathered}
\tag{R8.12}
\end{equation*}

for the interior knots $0 < j < n-1$, and the mirror image of the last row at the
other end. The end rows say that the
third derivative is continuous at the second and second-last knots, so the end
curvature is not forced to zero. Three knots give the parabola,
$M = 2(\delta_1 - \delta_0)/(h_0 + h_1)$, and two a line. On $[t_j, t_{j+1}]$, with
$a = (t_{j+1} - t)/h_j$ and $b = 1 - a$,

\begin{equation*}
\mathbf{x}(t) = a\mathbf{x}_j + b\mathbf{x}_{j+1}
+ \big((a^3 - a)M_j + (b^3 - b)M_{j+1}\big)\frac{h_j^2}{6},
\tag{R8.13}
\end{equation*}

whose derivatives in $t$ follow by differentiating $a$ and $b$. A cubic is
reproduced exactly. Each station's spline is sampled at $n_t$ equally spaced
$t_i$; along the span, each row $\mathbf{x}(t_i, \cdot)$ is a PCHIP law in $z$
(R3.3)–(R3.9), density-checked by (R3.12), or linear (a ruled bay). At any $z$ the
rows give a column $\mathbf{c}(z) = (\mathbf{x}(t_i, z))_i$, which is splined in $t$
again by (R8.12)–(R8.13). The spline is linear in its data, so it commutes with
differentiation in $z$:

\begin{equation*}
\partial_z^m \mathcal{S}[\mathbf{c}]\,(t) = \mathcal{S}[\partial_z^m \mathbf{c}]\,(t),
\qquad m = 0, 1, 2,
\tag{R8.14}
\end{equation*}

where $\mathcal{S}$ is the spline operator. $\mathbf{x}_z$, $\mathbf{x}_{tz}$ and
$\mathbf{x}_{zz}$ are therefore exact derivatives of the patch, with no finite
differences.

The unit normal is $\mathbf{n} = \mathbf{x}_t \times \mathbf{x}_z / |\mathbf{x}_t \times \mathbf{x}_z|$.
With the first and second fundamental forms {cite:p}`docarmo2016`,

\begin{equation*}
\begin{gathered}
\mathrm{I} = \begin{pmatrix} \mathbf{x}_t\cdot\mathbf{x}_t & \mathbf{x}_t\cdot\mathbf{x}_z \\
\mathbf{x}_t\cdot\mathbf{x}_z & \mathbf{x}_z\cdot\mathbf{x}_z \end{pmatrix},
\qquad
\mathrm{II} = \begin{pmatrix} \mathbf{x}_{tt}\cdot\mathbf{n} & \mathbf{x}_{tz}\cdot\mathbf{n} \\
\mathbf{x}_{tz}\cdot\mathbf{n} & \mathbf{x}_{zz}\cdot\mathbf{n} \end{pmatrix},
\\
\mathrm{II}\,\mathbf{v} = \kappa\,\mathrm{I}\,\mathbf{v},
\end{gathered}
\tag{R8.15}
\end{equation*}

the principal curvatures $\kappa_1 \le \kappa_2$ are the eigenvalues of
$\mathrm{I}^{-1}\mathrm{II}$, positive where the surface bends towards
$\mathbf{n}$, and the principal directions are $v_t\mathbf{x}_t + v_z\mathbf{x}_z$.
Curvatures below `curvature_tol` are set to zero and name the point flat, singly or
doubly curved, or umbilic. On a cylinder of mid radius $r_m$, $|\kappa| = 1/r_m$
across the run and 0 along the span.

For shell elements the mesh fields state the sign against a chosen normal
(decision 0029): with `orient="mesh"` the normal is turned to agree with each
element's own normal, and where it turns the curvatures become
$(-\kappa_2, -\kappa_1)$ with the directions swapped. The fields also give the
principal directions as unit vectors $\mathbf{d}_1$ (along increasing $t$) and
$\mathbf{d}_2 = \mathbf{n}\times\mathbf{d}_1$ in the blade frame and the curvature
tensor $\mathbf{b} = \kappa_1\mathbf{d}_1\mathbf{d}_1^{\mathsf T} + \kappa_2\mathbf{d}_2\mathbf{d}_2^{\mathsf T}$,
whose components in any tangent frame $\mathbf{R}$ are $\mathbf{R}^{\mathsf T}\mathbf{b}\mathbf{R}$.

The closest point to $\mathbf{p}$ minimises $\tfrac12|\mathbf{x}(t, z) - \mathbf{p}|^2$.
With $\mathbf{r} = \mathbf{x} - \mathbf{p}$, Newton's method on its gradient takes
the step $\Delta$ from

\begin{equation*}
\begin{pmatrix}
\mathbf{x}_t\cdot\mathbf{x}_t + \mathbf{r}\cdot\mathbf{x}_{tt} & \mathbf{x}_t\cdot\mathbf{x}_z + \mathbf{r}\cdot\mathbf{x}_{tz} \\
\mathbf{x}_t\cdot\mathbf{x}_z + \mathbf{r}\cdot\mathbf{x}_{tz} & \mathbf{x}_z\cdot\mathbf{x}_z + \mathbf{r}\cdot\mathbf{x}_{zz}
\end{pmatrix}\Delta
= -\begin{pmatrix} \mathbf{r}\cdot\mathbf{x}_t \\ \mathbf{r}\cdot\mathbf{x}_z \end{pmatrix},
\tag{R8.16}
\end{equation*}

clipped to $[0, 1] \times [z_0, z_{\mathrm{end}}]$. At convergence $\mathbf{r}$ is
normal to the patch, the signed distance is $(\mathbf{p} - \mathbf{x})\cdot\mathbf{n}$,
and its gradient at $\mathbf{p}$ is $\mathbf{n}$.

### 3.9 The vertex-normal skin offset

`offset_rings` moves every vertex of a placed outer mould ring a distance $d$ along
its vertex normal, the normalised sum of the unit normals $\boldsymbol\nu_{i-1,i}$
and $\boldsymbol\nu_{i,i+1}$ of its two edges, oriented by the sign of the ring's
signed area $A$, since the left normal points into a counter-clockwise ring:

\begin{equation*}
\begin{gathered}
\mathbf{n}_i = \frac{\boldsymbol\nu_{i-1,i} + \boldsymbol\nu_{i,i+1}}{|\boldsymbol\nu_{i-1,i} + \boldsymbol\nu_{i,i+1}|},
\qquad
s_i = \operatorname{sign} A,
\\
\mathbf{x}_i' = \mathbf{x}_i + d\,s_i\,\mathbf{n}_i .
\end{gathered}
\tag{R8.17}
\end{equation*}

$\mathbf{n}_i$ bisects the turning angle $\alpha_i$ at the vertex, so it makes the
angle $\alpha_i/2$ with each edge normal. The edge between two moved vertices is
therefore displaced by

\begin{equation*}
d_{\mathrm{edge}} = d\cos\frac{\alpha_i}{2} = d\Big(1 - \frac{\alpha_i^2}{8} + O(\alpha_i^4)\Big),
\tag{R8.18}
\end{equation*}

$d\cos(\pi/N)$ on a regular $N$-gon, against $d$ for an exact offset (R6.2): the
error is second order in the turning angle, so it vanishes as the sampling is
refined except at true corners such as a sharp TE. One sign per ring is right at
every vertex; an earlier test against the vertex mean failed on thin cambered
sections ([BG-060](../d/D7_bug_log/blade.md#bg-060)).

### 3.10 Surface tensors, parallel surfaces and Gauss–Bonnet

`PartitionPatch.tensors(t, z)` returns, at many points at once, the two forms of
(R8.15), the shape operator $S = \mathrm{I}^{-1}\mathrm{II}$ (the Weingarten map), the
mean and Gaussian curvatures and the area element:

\begin{equation*}
H = \tfrac12\operatorname{tr} S = \tfrac12(\kappa_1 + \kappa_2),
\qquad
K = \det S = \kappa_1\kappa_2,
\qquad
\mathrm{d}A = \sqrt{\det \mathrm{I}}\;\mathrm{d}t\,\mathrm{d}z .
\tag{R8.19}
\end{equation*}

The parallel surface $\mathbf{x}_\zeta = \mathbf{x} + \zeta\mathbf{n}$ (the outer
mould line at $\zeta = \pm t/2$, a cap stack's mid-plane at its eccentricity) has the
same normal, and since $\mathbf{n}_{,a} = -\mathbf{x}_{,b}S^b{}_a$ its tangents are
$\mathbf{x}_{,b}\,\mu^b{}_a$ with the shifter $\mu = \mathbf{1} - \zeta S$ {cite:p}`docarmo2016`:

\begin{equation*}
\mathrm{I}_\zeta = \mu^{\mathsf T}\,\mathrm{I}\,\mu,
\qquad
\mathrm{II}_\zeta = \mathrm{II}\,\mu,
\qquad
\frac{\mathrm{d}A_\zeta}{\mathrm{d}A} = \det\mu = 1 - 2H\zeta + K\zeta^2,
\tag{R8.20}
\end{equation*}

valid while $\det\mu > 0$, that is while $\zeta$ stays inside every radius of
curvature (`SurfaceTensors.offset`, `area_ratio`). The principal curvatures become
$\kappa_i/(1 - \zeta\kappa_i)$. Nodes never move (ADR 0004); this reports geometry only.

A patch over $[0, 1]\times[z_0, z_1]$ is a disc, so its curvature, the geodesic
curvature $\kappa_g$ of its four boundary curves and the turning angles
$\varepsilon_i$ at its corners satisfy Gauss–Bonnet:

\begin{equation*}
\iint K\,\mathrm{d}A + \oint \kappa_g\,\mathrm{d}s + \sum_{i=1}^{4}\varepsilon_i = 2\pi,
\qquad
\kappa_g\,\mathrm{d}s = \frac{\boldsymbol\gamma''\cdot(\mathbf{n}\times\boldsymbol\gamma')}{|\boldsymbol\gamma'|^2}\,\mathrm{d}u,
\tag{R8.21}
\end{equation*}

with the boundary run anticlockwise about $\mathbf{n}$ ($\boldsymbol\gamma' = \pm\mathbf{x}_t$
or $\pm\mathbf{x}_z$, $\boldsymbol\gamma'' = \mathbf{x}_{tt}$ or $\mathbf{x}_{zz}$).
Every term uses only first and second derivatives, so `PartitionPatch.gauss_bonnet`
checks that they agree with each other. It integrates with Gauss–Legendre points
on every spline interval in $t$ and every station bay in $z$, where the patch is
one polynomial piece; `PartitionPatch.area` integrates $\mathrm{d}A$ the same way.
On the cylinder and on twisted, tapered NACA 0018 skin, cap and web patches the
residual is below $10^{-12}$.

### 3.11 Geometric frames

A frame at a point of a partition is a rotation $Q = [\,\mathbf{e}_1\;\mathbf{e}_2\;\mathbf{e}_3\,]$.
`mesh.shell.frames.reference_frames` takes $\mathbf{e}_3$ as the patch normal turned to
agree with the mesh's element normals, and projects a reference axis $\mathbf{a}$ onto
the tangent plane. By default $\mathbf{a}$ is the blade's reference axis tangent
$\mathbf{d}_3$ at the point's $z$ (decision 0044), which is $+z$ on a straight axis; a
given `axis=` is one fixed global direction:

\begin{equation*}
P = \mathbf{1} - \mathbf{e}_3\mathbf{e}_3^{\mathsf T},
\qquad
\mathbf{e}_1 = \frac{P\mathbf{a}}{|P\mathbf{a}|},
\qquad
\mathbf{e}_2 = \mathbf{e}_3 \times \mathbf{e}_1 .
\tag{R8.22}
\end{equation*}

Where $|P\mathbf{a}| < 10^{-3}|\mathbf{a}|$ (the axis is nearly normal, as $+z$ is on
a rib), and under the default axis at every point of a rib or the tip closure, a
fallback axis is projected and the point flagged. The default fallback is the
chord of the section at the point's $z$, as placed, $(\cos\tau, -\sin\tau, 0)$ with
$\tau$ the placement twist (`chord_directions`, decision 0026), so a rib or the tip
closure takes the twisted chord of the section it lies in. The
frame reports the angle from the partition's own $\mathbf{x}_t$ to $\mathbf{e}_1$; a
consumer turns it into a ply angle (decision 0001). The same oriented normal is
the shell director: `nodal_directors` gives one per node per partition, so every
element of a partition sees the same director at a shared node. `check_seams`
reports the angle between the two partitions' directors along every skin partition
boundary of the skeleton, where the outer surface is smooth.

Along the reference axis $\mathbf{r}(z) = (o_x(z), o_y(z), z)$ the frame $R(z)$ has
$\mathbf{e}_3 = \mathbf{r}'/|\mathbf{r}'|$ and $\mathbf{e}_1$ the placed chord
direction projected normal to it. Its Darboux vector, in the frame,

\begin{equation*}
\boldsymbol\kappa_0 = \operatorname{axial}\!\Big(R^{\mathsf T}\frac{\mathrm{d}R}{\mathrm{d}s}\Big),
\qquad
\operatorname{axial}(W) = (W_{32},\, W_{13},\, W_{21}),
\tag{R8.23}
\end{equation*}

is the initial curvature ($\kappa_{0,1}$, $\kappa_{0,2}$) and twist rate ($\kappa_{0,3}$,
right-handed about $\mathbf{e}_3$, so minus the nose-up twist rate on a straight
axis) of a geometrically exact beam (`blade.reference_axis_frames`). The derivative
is a central difference inside the station bay that holds $z$, so a law's kink at
a station is not smeared.

### 3.12 Fibre paths: geodesics and fixed-angle curves

A curve $\mathbf{u}(s) = (t(s), z(s))$ on a partition patch, in arc length $s$, is
a **geodesic** when its tangent turns only with the surface:

\begin{equation*}
\ddot u^k + \Gamma^k_{ij}\,\dot u^i \dot u^j = 0,
\qquad
\Gamma^k_{ij} = g^{kl}\,(\mathbf{x}_{,ij}\cdot\mathbf{x}_{,l}),
\tag{R8.24}
\end{equation*}

with $g$ the first fundamental form of (R8.19) and the second derivatives
$\mathbf{x}_{,ij}$ of the patch (decision 0017). Where the patch is ruled between
stations, $\mathbf{x}_{,z}$ jumps at a station and the surface has a crease along
$\mathbf{x}_{,t}$: the geodesic keeps its component along the crease and the size of the
one across it, as on the unfolded surface. A **fixed-angle** curve holds angle
$\alpha$ to a reference axis $\mathbf{a}$ projected onto the tangent plane,

\begin{equation*}
\mathbf{x}_{,k}\,\dot u^k = \cos\alpha\,\mathbf{e}_1 + \sin\alpha\,\mathbf{e}_2,
\qquad
\mathbf{e}_1 = \frac{\mathbf{a} - (\mathbf{a}\cdot\mathbf{n})\mathbf{n}}{|\mathbf{a} - (\mathbf{a}\cdot\mathbf{n})\mathbf{n}|},
\quad \mathbf{e}_2 = \mathbf{n}\times\mathbf{e}_1,
\qquad
\kappa_g = \mathbf{T}'\cdot(\mathbf{n}\times\mathbf{T}).
\tag{R8.25}
\end{equation*}

Both are integrated by fourth-order Runge–Kutta until they leave the patch. The
geodesic curvature $\kappa_g$ is zero on a geodesic; on a fixed-angle curve it is
the in-plane steering a tow must take to hold the ply angle. On a cylinder the two
coincide as a helix; on a taper the ply angle needs steering and the geodesic's
angle drifts (Clairaut). `blade.geodesic_path`, `blade.fixed_angle_path`
(`FibrePath`). Whether a fabric can follow a path, and the shear it takes to drape
onto it, are material questions left downstream.

**The Darboux frame.** Along a path with unit tangent $\mathbf{T}$, the frame
$(\mathbf{T}, \mathbf{B} = \mathbf{n}\times\mathbf{T}, \mathbf{n})$ turns as

\begin{equation*}
\mathbf{T}' = \kappa_g\,\mathbf{B} + \kappa_n\,\mathbf{n},
\qquad
\mathbf{n}' = -\kappa_n\,\mathbf{T} - \tau_g\,\mathbf{B},
\qquad
\kappa_n = \mathrm{II}(\boldsymbol\alpha, \boldsymbol\alpha),
\quad
\tau_g = \mathrm{II}(\boldsymbol\alpha, \boldsymbol\beta),
\tag{R8.30}
\end{equation*}

where $\mathbf{x}_{,k}\alpha^k = \mathbf{T}$, $\mathbf{x}_{,k}\beta^k = \mathbf{B}$ and
$\mathrm{II}$ is the second form of (R8.19), by Weingarten's
$\mathbf{n}' = -\mathsf{S}\mathbf{T}$. The normal curvature $\kappa_n$ is the tow's
bending out of the tangent plane (Euler's $\kappa_1\cos^2\phi + \kappa_2\sin^2\phi$ at
angle $\phi$ from the first principal direction), the geodesic torsion $\tau_g$ the
twist of the surface normal about the tow ($(\kappa_2 - \kappa_1)\sin\phi\cos\phi$),
which a flat tape must take by twisting. All three come from the patch's
derivatives at each sample: on a geodesic from the integrator's $\dot{\mathbf{u}}$ and
$\ddot{\mathbf{u}}$, $\kappa_g = (\mathbf{x}'\times\mathbf{x}'')\cdot\mathbf{n}/|\mathbf{x}'|^3$
with $\mathbf{x}' = \mathbf{x}_{,k}\dot u^k$ and
$\mathbf{x}'' = \mathbf{x}_{,ij}\dot u^i\dot u^j + \mathbf{x}_{,k}\ddot u^k$, which (R8.24)
makes zero to round-off; on a fixed-angle path $\mathbf{T} = \cos\alpha\,\mathbf{e}_1 +
\sin\alpha\,\mathbf{e}_2$ and, as $\mathbf{a}$ is constant and only $\mathbf{n}$ moves in
$\mathbf{e}_1$,

\begin{equation*}
\kappa_g = (\nabla_{\mathbf{T}}\mathbf{e}_1)\cdot\mathbf{e}_2
= \frac{\mathbf{a}\cdot\mathbf{n}}{|\mathbf{a} - (\mathbf{a}\cdot\mathbf{n})\mathbf{n}|}\,\mathrm{II}(\boldsymbol\alpha, \boldsymbol\gamma),
\qquad \mathbf{x}_{,k}\gamma^k = \mathbf{e}_2,
\tag{R8.31}
\end{equation*}

zero where the axis lies in the tangent plane (a cylinder about it) and the steering
of the ply angle on a taper. On a cylinder of radius $R$ a helix at angle $a$ from the
axis has $\kappa_g = 0$, $\kappa_n = \sin^2 a / R$ and $\tau_g = \sin a\cos a / R$.
`FibrePath.normal_curvature`, `FibrePath.geodesic_torsion`.

**Tows over partition edges.** The tows of a `GeodesicFrom` rule
([decision 0051](../decisions/0051-fibre-rules-are-geometry.md)) are marched together in
$z$, so with $p = \mathrm{d}t/\mathrm{d}z$ (R8.24) becomes
$p' = -c^t + p\,c^z$, $c^k = g^{kl}\,\mathbf{x}_{,l}\cdot(\mathbf{x}_{,tt}p^2 + 2\mathbf{x}_{,tz}p + \mathbf{x}_{,zz})$.
Two partitions share the edge curve and so $\mathbf{x}_{,z}$ on it. With
$\hat{\mathbf{s}} = \mathbf{x}_{,z}/|\mathbf{x}_{,z}|$, the tangent
$\mathbf{T} = \mathbf{x}_{,t}p + \mathbf{x}_{,z}$ has $a = \mathbf{T}\cdot\hat{\mathbf{s}}$ along the
edge and $c = \pm|\mathbf{T} - a\hat{\mathbf{s}}|$ across it (the sign of $p$). Unfolded about the
edge the surface is smooth, so both carry over, and in the next partition

\begin{equation*}
p^{+} = \frac{c}{\lambda\,\beta},
\qquad
\lambda = \frac{a - c\,\alpha/\beta}{|\mathbf{x}_{,z}|},
\qquad
\alpha = \mathbf{x}^{+}_{,t}\cdot\hat{\mathbf{s}},
\quad
\beta = |\mathbf{x}^{+}_{,t} - \alpha\hat{\mathbf{s}}| .
\tag{R8.32}
\end{equation*}

`blade.fibre_rule_angles` reads the angle at a place between the two tows either side of
it. On a cone every tow keeps Clairaut's $r\sin a$ whichever partitions it crosses
(`tests/test_fibre_rules.py`).

### 3.13 Rotation-minimising frames along the reference axis

The frame of (R8.23), `frame="projected"`, projects the *twisted* chord onto the normal
plane: on an axis bent by $\theta$ it shortens the twist $\tau$ to
$\arctan(\cos\theta\tan\tau)$, and where prebend and sweep combine (a non-planar
axis) it picks up twist that is in no law. Decision 0024 makes the frame of
record the rotation-minimising frame (RMF) turned by the twist, which decision
0035 takes as the section twist (R8.29),
`frame="rmf"` (`blade.reference_axis(geo).frames`). With
$\mathbf{t} = \mathbf{r}'/|\mathbf{r}'|$, the RMF basis $\mathbf{u}_1$ is carried
from the root, where it is $+x$ projected normal to $\mathbf{t}$, by double
reflection over each step $\mathbf{x}_i \to \mathbf{x}_{i+1}$ of a grid that holds
every law knot {cite:p}`wang2008`:

\begin{equation*}
\begin{gathered}
\mathbf{v}_1 = \mathbf{x}_{i+1} - \mathbf{x}_i, \quad
\mathbf{u}^L = H_{\mathbf{v}_1}\mathbf{u}_{1,i}, \quad
\mathbf{t}^L = H_{\mathbf{v}_1}\mathbf{t}_i, \quad
\mathbf{v}_2 = \mathbf{t}_{i+1} - \mathbf{t}^L, \quad
\mathbf{u}_{1,i+1} = H_{\mathbf{v}_2}\mathbf{u}^L,
\\
H_{\mathbf{v}}\mathbf{a} = \mathbf{a} - \frac{2\,\mathbf{v}\cdot\mathbf{a}}{\mathbf{v}\cdot\mathbf{v}}\,\mathbf{v},
\qquad
\mathbf{e}_1 = \cos\tau\,\mathbf{u}_1 - \sin\tau\,\mathbf{u}_2,
\quad \mathbf{u}_2 = \mathbf{t}\times\mathbf{u}_1,
\quad \mathbf{e}_3 = \mathbf{t},
\end{gathered}
\tag{R8.26}
\end{equation*}

so on a straight axis $\mathbf{e}_1 = (\cos\tau, -\sin\tau, 0)$, the placed chord,
as before. The RMF turns with angular velocity
$\boldsymbol\omega = \mathbf{t}\times\mathrm{d}\mathbf{t}/\mathrm{d}s$, which has no
component along $\mathbf{t}$, so the Darboux vector of (R8.23) is, analytically,

\begin{equation*}
\boldsymbol\kappa_0 = \big(\boldsymbol\omega\cdot\mathbf{e}_1,\;
\boldsymbol\omega\cdot\mathbf{e}_2,\; -\tfrac{\mathrm{d}\tau}{\mathrm{d}s}\big),
\qquad
\frac{\mathrm{d}\mathbf{t}}{\mathrm{d}s} =
\frac{\mathbf{r}'' - (\mathbf{r}''\cdot\mathbf{t})\,\mathbf{t}}{|\mathbf{r}'|^2},
\qquad
s(z) = \int_{z_0}^{z} |\mathbf{r}'|\,\mathrm{d}z,
\tag{R8.27}
\end{equation*}

with $\mathbf{r}'$, $\mathbf{r}''$ and $\mathrm{d}\tau/\mathrm{d}z$ from the laws'
own derivatives (decision 0017): a PCHIP law is C1, so $\mathbf{r}''$ and the
bending curvature may step at its knots; a linear law is straight inside each bay
and kinks at its knots, which `ReferenceAxis.kinks` lists. An offset given as a
callable is differentiated by central differences of step $h$. The arc length is
three-point Gauss–Legendre on each grid step, and `ReferenceAxis.z_at` inverts it
by Newton.

**The section twist** (decision 0035). The angle $\tau$ in (R8.26) is the twist of the
section cut normal to the axis (Section 3.14), not the authored angle about $z$. The
leading- and trailing-edge rulings $\mathbf{p}_L(z)$, $\mathbf{p}_T(z)$ of the chord
line meet the plane through $\mathbf{r}(z_0)$ normal to $\mathbf{t}(z_0)$ at
$z_e$, found by Newton on $g_e = (\mathbf{p}_e(z_e) - \mathbf{r}(z_0))\cdot\mathbf{t}(z_0) = 0$,
and with $\mathbf{c} = \mathbf{p}_T(z_T) - \mathbf{p}_L(z_L)$,

\begin{equation*}
\tau = -\operatorname{atan2}(\mathbf{c}\cdot\mathbf{u}_2,\ \mathbf{c}\cdot\mathbf{u}_1),
\qquad
\frac{\mathrm{d}z_e}{\mathrm{d}z_0} =
\frac{\mathbf{r}'\cdot\mathbf{t} - (\mathbf{p}_e - \mathbf{r})\cdot\mathbf{t}'}{\mathbf{p}_e'\cdot\mathbf{t}},
\qquad
\mathbf{u}_1' = -(\mathbf{u}_1\cdot\mathbf{t}')\,\mathbf{t},
\tag{R8.29}
\end{equation*}

so $\mathrm{d}\tau/\mathrm{d}z_0$ follows from $\mathbf{c}' = \mathbf{p}_T'\,\mathrm{d}z_T/\mathrm{d}z_0 - \mathbf{p}_L'\,\mathrm{d}z_L/\mathrm{d}z_0$
and $\mathbf{u}_1'$, $\mathbf{u}_2' = \mathbf{t}'\times\mathbf{u}_1 + \mathbf{t}\times\mathbf{u}_1'$,
with $\mathbf{p}_e'$ from the chord, pitch-axis, twist and offset laws' own
derivatives. On a straight axis $z_e = z_0$ and $\tau$ is the placed twist; on a
bent one they differ (by 0.5° to 1.1° at 17° slope on a 4 m test blade, BG-100),
and $\tau$ is the angle the normal cut recovers. `ReferenceAxis.section_twist`
and `section_twist_rate` give it; `placed_twist` stays the authored input.

### 3.14 Sections cut normal to the reference axis

`section_at(z)` cuts in the plane of constant $z$. Decision 0024 adds, opt in, the
cut in the plane $\Pi$ through the axis point $\mathbf{r}(z_0)$ normal to the
tangent $\mathbf{t}(z_0)$ (the builder's normal cut, private since 0.9.14; the public
normal section is `blade.probe(field, s, plane="normal")`, decision 0041). The loft is
ruled along the span: each chordwise sample $x_j$ of the upper and lower surface,
and the two ends of the chord line, trace a ruling $\mathbf{p}_j(z)$ placed by
(R8.1). The cut re-slices these rulings, inverts the placement in the plane, and
runs the unchanged 2-D builder on the result:

\begin{equation*}
\begin{gathered}
d_j(z) = \big(\mathbf{p}_j(z) - \mathbf{r}(z_0)\big)\cdot\mathbf{t}(z_0) = 0
\;\Rightarrow\; z_j,
\qquad
(u_j, v_j) = \big(\mathbf{p}_j(z_j) - \mathbf{r}(z_0)\big)\cdot(\mathbf{u}_1, \mathbf{u}_2),
\\
c_\Pi = |\mathbf{q}_{\mathrm{TE}} - \mathbf{q}_{\mathrm{LE}}|,
\quad
\tau_\Pi = -\operatorname{atan2}(q_{\mathrm{TE},v} - q_{\mathrm{LE},v},\; q_{\mathrm{TE},u} - q_{\mathrm{LE},u}),
\quad
(x, y)_j = \frac{R(\tau_\Pi)^{-1}\,(\mathbf{q}_j - \mathbf{q}_{\mathrm{LE}})}{c_\Pi},
\quad
p_\Pi = -\frac{\big(R(\tau_\Pi)^{-1}\mathbf{q}_{\mathrm{LE}}\big)_u}{c_\Pi},
\end{gathered}
\tag{R8.28}
\end{equation*}

with $\mathbf{q}_j = (u_j, v_j)$, $\mathbf{u}_1, \mathbf{u}_2$ the RMF of (R8.26) at
$z_0$ and $R$ the placement rotation of (R8.1). Each root $z_j$ is bracketed on 41
samples of a window $\pm1.5\,\rho\tan\theta$ about $z_0$ ($\rho$ the largest radius of
the outline from the axis point, $\theta$ the slope) and found by four steps of
regula falsi on the loft itself. The surfaces at the authored $x_j$ are interpolated
from $(x, y)_j$; the wall thicknesses, layout, web and cap positions are those of
$z_0$. The cut is a `NormalSectionCut`: its `cut` is an ordinary `SectionCut` in plane
coordinates, so on a straight axis ($\theta = 0$) it is `section_at(z0)` less the
offset, and on a prism leaning by $\theta$ every ruling meets $\Pi$ at
$(x, y\cos\theta)$. A cut is refused when the axis is not C1 (a linear offset law
kinks, and planes either side of a kink cross inside the section), when the window
leaves the blade, or when a ruling crosses $\Pi$ more than once in it.

## 4. Algorithm

`BladeGeometry.section_at(z)`:

1. Round $z$ to $10^{-9}$, clamp it to the blade, and return the cached cut if there
   is one (least recently used, 256 cuts).
2. Interpolate the station laws and the aerofoil at $z$ (R3), and the layout at $z$:
   web fractions or two-foot webs, metre anchors by (R8.6), cap windows (converted by
   (R8.7) when they are given on the outer surface).
3. Find $k$ by (R8.3). For tilted webs find the feet by (R8.4)–(R8.5); for two-foot
   webs set the axis points of Section 3.3 at scale $k$.
4. Build the section at chord $kc$ with thicknesses $kt_i$ and web offsets $kx_k$,
   with midlines and cell loops (R5, R6).
5. Bond caps to the skin and split skins at cap footprints; place every midline and
   cell loop by $1/k$ and (R8.1); store wall thicknesses $t/k$ and cell areas $A/k^2$.
6. Attach the ribs, stringers and tip closure that exist at $z$ (Section 3.6), the
   dropped webs, and the realised web count and family. With
   `merge_cap_and_skin=True`, replace the stacked walls by one wall per shell-graph run.

## 5. Implementation

| Result | Function |
|---|---|
| (R8.1) | `blade.loft.span_place.place_oml`, `place_chord_normal`; `BladeGeometry.oml_polyline`, `oml_polylines`; `blade.cut._twist_offset` |
| (R8.2) | `blade.loft.span_place.to_chord_normal` |
| (R8.3) | `blade.loft.loft_cut._min_thickness_scale`, `_scale_gauge`; `place` in `LoftCutMixin.section_at` |
| (R8.4), (R8.5) | `blade.loft.loft_cut._tilted_feet`, `_surface_crossing`; two-foot axes `_with_web_axes` |
| (R8.6) | `blade.concepts.web_anchoring.chord_fraction_from_pitch`; `LoftLayoutMixin._web_chord_frac_law`, `_stringer_on_chord`, `_cap_metres_at` |
| (R8.7) | `LoftLayoutMixin._outer_fraction_to_midplane`, `_cap_windows_from_outer_surface` |
| (R8.8) | `BladeGeometry.forced_stations`; `_transverse_at`, `_stringers_at`, `_tip_closure_at`; `blade.loft.loft._split_tip_closure` |
| (R8.9) | none since 0.9.12 (the strip loft, #236) |
| (R8.10) | `blade.loft.span_place.resample_open_many`; `blade.loft.locked_loft.arc_resample_open` |
| (R8.11) | none since 0.9.12 (the strip loft, #236) |
| (R8.12), (R8.13) | `blade.patch._spline_second`, `_spline_eval` |
| (R8.14)–(R8.16) | `blade.patch.PartitionPatch.derivatives`, `at`, `closest` |
| (R8.17) | `blade.loft.span_place.offset_rings` (checked in example `blade/19_loft_checks`) |
| (R8.19) | `blade.patch.PartitionPatch.tensors`, `SurfaceTensors`; on a mesh `mesh.shell.fields.surface_tensors` |
| (R8.20) | `SurfaceTensors.offset`, `SurfaceTensors.area_ratio` |
| (R8.22) | `mesh.shell.frames.reference_frames`, `nodal_directors`, `check_seams`; `mesh.shell.fields.node_frame(orient="mesh")` |
| (R8.23) | `blade.reference_axis.reference_axis_frames` |
| (R8.24), (R8.25) | `blade.fibre_paths.geodesic_path`, `fixed_angle_path`, `FibrePath` |
| (R8.30), (R8.31) | `FibrePath.tangent`, `geodesic_curvature`, `normal_curvature`, `geodesic_torsion` |
| (R8.32) | `blade.tows.tow_angles`, `blade.fibre_rule_angles` |
| (R8.26), (R8.27) | `blade.reference_axis(geo)`: `ReferenceAxis.rmf`, `frames`, `arc_length`, `z_at`, `kinks`; `reference_axis_frames(..., frame="rmf")` |
| (R8.28) | `blade.normal_cut._section_normal_at` (private since 0.9.14), `NormalSectionCut`; `blade.probe(field, s, plane="normal")`; the 2-D builder `LoftCutMixin._build_cut` |
| (R8.21) | `PartitionPatch.gauss_bonnet`, `PartitionPatch.area`; on a mesh `mesh.shell.fields.area_report` |

## 6. Limits

1. **Vertex-normal offset** (R8.17) is not yet on a production path.
2. **Tilted feet** (R8.5) are on the linear interpolant of the surface samples;
   a line that misses a surface leaves the foot at $f$ without a warning.
3. **Outer-surface tangent** (R8.7) is a central difference of step $10^{-3}$ on
   the linear interpolant; its error is of the order of the sample spacing.
4. **Forced stations** (R8.8) omit the outer ends of ply-drop ramps.
5. **Locked resampling** (R8.11) went with the strip loft in 0.9.12.
6. **Partition patch.** The run's points set its accuracy: on a circle the
   curvature is within about 0.1 % of $1/r_m$ away from the ends; a vertex the
   section inserted near an end (a cap edge or web foot) can move the end curvature
   by several per cent. The run must have the same orientation at every station.
   A PCHIP row is C1, so $\mathbf{x}_{zz}$ jumps at stations; a linear row has
   $\mathbf{x}_{zz} = 0$ inside a bay.
7. **Newton projection** (R8.16) converges from a start near the foot; the
   Hessian is singular where $\mathbf{p}$ is at a centre of curvature.
8. **Normal cut** (R8.28) re-slices the rulings at the loft's chordwise samples, so
   its outline is as fine as `n_airfoil_points`; thicknesses, webs and caps are those
   of $z_0$, not re-sliced; and a cut is $C^0$ across an aerofoil morph station that
   the plane straddles. Its cost is about 0.35 s against one `section_at`, and it is
   not cached.

## 7. Verification

Every result of this document is checked in [V1, Section
3.8](../v/V1_analytic_checks.md#38-r8--spanwise-members-and-the-loft), which lists
for each one the closed form or independent computation it is checked against, the
largest error measured, the bound CI asserts, and the example check or test that
runs it.

```{figure} ../../examples/blade/19_loft_checks/figures/loft_checks.png
:alt: Top left, a unit aerofoil, the same scaled about the pitch axis, and twisted and offset; top right, three tilted webs through their pivots on a symmetric section; bottom left, the patch curvature on a cylinder against the exact value; bottom right, a NACA 4406 offset inward by vertex normals
:width: 100%

**Figure R8.1.** Top left: placement (R8.1) of a NACA 2418 with $c = 1.7$ m,
$p = 0.3$, $\tau = 12^\circ$ and an offset. Top right: webs tilted about $(f, 0)$
(R8.4). Bottom left: $|\kappa|\,r_m$ on the skin patch of a cylinder (R8.15).
Bottom right: the vertex-normal offset (R8.17) of a NACA 4406; every vertex moves
inward although the vertex mean lies outside the section. Drawn by `examples/blade/19_loft_checks/loft_checks.py`.
```

```{figure} ../../examples/blade/32_fibre_paths/figures/fibre_paths.png
:alt: Geodesic and fixed-angle paths on a cylinder and a cone; the geodesic's angle drift and Clairaut constant on the cone; the steering curvature of the fixed-angle path; its normal curvature and geodesic torsion against Euler's formulas
:width: 100%

**Figure R8.2.** Fibre paths (R8.24, R8.25) at $-30^\circ$ on the leading-edge skin
patch of a cylinder and a cone. (a) The geodesic and the fixed-angle path coincide on
the cylinder and part on the cone. (b) On the cone the geodesic's angle drifts and
$r\sin\alpha$ stays constant (Clairaut); the fixed-angle path holds its angle. (c) The
steering $\kappa_g$ that holding the angle takes. (d) $\kappa_n$ and $\tau_g$ of
(R8.30) against Euler's formulas from the principal curvatures; the rise past
$s = 0.55$ m is the patch end of Limit 6. Drawn by
`examples/blade/32_fibre_paths/fibre_paths.py`.
```

## 8. References

The placement uses the frames of [R1](R1_frames.md), the span laws of
[R3](R3_span_laws.md) and the layout of [R5](R5_section_layout.md). The fundamental
forms and the shape operator are as in {cite:t}`docarmo2016`; the not-a-knot spline
is that of {cite:t}`deboor2001`; the rotation-minimising frame's double reflection is
{cite:t}`wang2008`'s. Full bibliography entries are in
[R0](R0_notation.md#bibliography).
