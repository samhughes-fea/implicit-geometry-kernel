# R3 · Planform and span laws

## 1. Problem

A blade is given at a few spanwise stations $z_0 < z_1 < \dots < z_N$: at each, a
chord, a twist, a pitch-axis fraction, an offset and an aerofoil. Between stations,
and for every member dimension that varies along the span (thicknesses, web and cap
positions), the kernel needs a value at any $z$. This document derives the three
interpolants it uses (constant-ended linear tables, the shape-preserving cubic
PCHIP, and the airfoil morph), the test that decides whether a set of stations is
dense enough for PCHIP, and the composite laws built from them. The frames in which
the interpolated section is then placed are in [R1](R1_frames.md), and the aerofoil
operators in [R2](R2_aerofoils.md).

## 2. Definitions and assumptions

1. **Knots** $(z_k, v_k)$, $k = 0,\dots,N$, with $z_k$ strictly increasing: the
   stations, or the rows of a `(z, values)` table.
2. **Bay** $k$: the interval $[z_k, z_{k+1}]$, of length $h_k = z_{k+1} - z_k$,
   with secant slope $\delta_k = (v_{k+1} - v_k)/h_k$.
3. **Span law** $v(z)$: a scalar function of the span (`SpanLaw`). Outside
   $[z_0, z_N]$ every law holds its end value.
4. **Planform scalars**: chord $c(z)$, twist $\tau(z)$, pitch-axis fraction $f(z)$
   and offset $(o_x, o_y)(z)$ of `BladeGeometry`.
5. **Assumption A1.** The stations bound the blade: `BladeGeometry` refuses
   $z < z_0$ or $z > z_N$, so the hold-end rule of item 3 applies only to member
   laws, never to the planform.

## 3. Derivation

### 3.1 Bay and weight

The bay that contains $z$ and the position within it are

\begin{equation*}
k = \min\big(\max\{\,j : z_j \le z\,\},\ N - 1\big),
\qquad
w = \frac{z - z_k}{h_k} \in [0, 1] .
\tag{R3.1}
\end{equation*}

Every interpolant below is a function of $k$ and $w$ alone.

### 3.2 Linear tables

The linear law (`TableLaw`, and a `(z, values)` table with `span_interp="linear"`)
is

\begin{equation*}
\begin{gathered}
v(z) = (1 - w)\,v_k + w\,v_{k+1},\\
v(z) = v_0 \ (z < z_0),\qquad v(z) = v_N \ (z > z_N).
\end{gathered}
\tag{R3.2}
\end{equation*}

It reproduces the knots, never leaves $[\min(v_k, v_{k+1}), \max(v_k, v_{k+1})]$
within a bay, and keeps a run of equal knots flat. Its slope is $\delta_k$ in bay
$k$, so it jumps by $\delta_k - \delta_{k-1}$ at each interior knot. Neighbouring
equal knots give the ply-drop shape: constant, a linear ramp, constant.

### 3.3 Cubic Hermite form

PCHIP is a cubic on each bay fixed by the two end values and two end slopes
$d_k, d_{k+1}$. With the Hermite basis

\begin{equation*}
\begin{aligned}
H_{00} &= 2w^3 - 3w^2 + 1, & H_{10} &= w^3 - 2w^2 + w,\\
H_{01} &= -2w^3 + 3w^2, & H_{11} &= w^3 - w^2,
\end{aligned}
\tag{R3.3}
\end{equation*}

the law on bay $k$ is

\begin{equation*}
v(z) = H_{00}(w)\,v_k + H_{10}(w)\,h_k d_k + H_{01}(w)\,v_{k+1} + H_{11}(w)\,h_k d_{k+1} .
\tag{R3.4}
\end{equation*}

Since $\mathrm{d}w/\mathrm{d}z = 1/h_k$, differentiating (R3.3) term by term gives
the slope and curvature that `PchipLaw.derivative` returns:

\begin{equation*}
\begin{aligned}
v'(z) = \frac{1}{h_k}\Big[&(6w^2 - 6w)(v_k - v_{k+1})\\
&+ (3w^2 - 4w + 1)\,h_k d_k + (3w^2 - 2w)\,h_k d_{k+1}\Big],
\end{aligned}
\tag{R3.5}
\end{equation*}

\begin{equation*}
v''(z) = \frac{(12w - 6)(v_k - v_{k+1}) + (6w - 4)\,h_k d_k + (6w - 2)\,h_k d_{k+1}}{h_k^2} .
\tag{R3.6}
\end{equation*}

At $w = 0$, (R3.4) and (R3.5) give $v_k$ and $d_k$; at $w = 1$, $v_{k+1}$ and
$d_{k+1}$. The value and slope at a knot are the same from both bays, so the law is
$C^1$. Evaluating (R3.6) at $w = 1$ of bay $k-1$ and $w = 0$ of bay $k$ gives two
different curvatures in general, so the law is not $C^2$: its curvature jumps at
the knots.

### 3.4 Interior slopes

The slopes make the cubic *shape-preserving*. Where the data turn (an extremum) or
stop (a plateau), the slope is zero; elsewhere it is a weighted harmonic mean of the
two neighbouring secants {cite:p}`fritsch1984`:

\begin{equation*}
d_k =
\begin{cases}
\dfrac{w_1 + w_2}{w_1/\delta_{k-1} + w_2/\delta_k}, & \delta_{k-1}\,\delta_k > 0,\\[2ex]
0, & \text{otherwise},
\end{cases}
\tag{R3.7}
\end{equation*}

with weights $w_1 = 2h_k + h_{k-1}$ and $w_2 = h_k + 2h_{k-1}$.

**Bound.** Take $\delta_{k-1}, \delta_k > 0$ (the negative case is the mirror image).
Dropping one positive term from the denominator of (R3.7) can only increase the
quotient, so $d_k < \delta_{k-1}(1 + w_2/w_1)$ and $d_k < \delta_k(1 + w_1/w_2)$.
Both weight ratios lie strictly between $\tfrac12$ and 2 for any positive $h$, hence

\begin{equation*}
0 < d_k < 3\min(\delta_{k-1}, \delta_k) .
\tag{R3.8}
\end{equation*}

### 3.5 End slopes

At the ends there is one secant on each side to use. The slope is the one-sided
three-point estimate, limited so the end bay keeps the sign of its secant and does
not exceed three times it {cite:p}`moler2004`:

\begin{equation*}
\begin{gathered}
\hat d_0 = \frac{(2h_0 + h_1)\,\delta_0 - h_0\,\delta_1}{h_0 + h_1},
\\
d_0 =
\begin{cases}
0, & \operatorname{sign}\hat d_0 \ne \operatorname{sign}\delta_0,\\
3\delta_0, & \operatorname{sign}\delta_0 \ne \operatorname{sign}\delta_1 \text{ and } |\hat d_0| > 3|\delta_0|,\\
\hat d_0, & \text{otherwise},
\end{cases}
\end{gathered}
\tag{R3.9}
\end{equation*}

and symmetrically at $z_N$. With two knots $d_0 = d_1 = \delta_0$. When $\delta_0$
and $\delta_1$ have the same sign, $\hat d_0 < (2h_0 + h_1)\delta_0/(h_0+h_1) < 2\delta_0$
for $\delta_0 > 0$, so the cap of (R3.9) is needed only when they differ. Either way
$0 \le d_0/\delta_0 \le 3$.

**Limiting case: straight data.** If every $\delta_k = \delta$, (R3.7) gives
$d_k = \delta(w_1+w_2)/(w_1+w_2) = \delta$ and (R3.9) gives
$\hat d_0 = \delta$. Substituting $d_k = d_{k+1} = \delta$ in (R3.4), and
$v_{k+1} = v_k + h_k\delta$, the cubic and quadratic terms cancel:

\begin{equation*}
v(z) = v_k + w\,h_k\,\delta = v_k + (z - z_k)\,\delta .
\tag{R3.10}
\end{equation*}

PCHIP through collinear knots is the line itself, at any spacing.

### 3.6 Monotonicity and no overshoot

On bay $k$ let $\alpha = d_k/\delta_k$ and $\beta = d_{k+1}/\delta_k$. Fritsch and
Carlson show that the cubic (R3.4) is monotone on the bay if $\alpha, \beta \ge 0$
and either $\alpha + \beta \le 2$ or $(\alpha, \beta)$ lies inside the ellipse
$(\alpha-1)^2 + (\alpha-1)(\beta-1) + (\beta-1)^2 = 3(\alpha + \beta - 2)$, and
that this region contains the square $[0, 3]^2$, whose corners $(0,3)$, $(3,0)$ and
$(3,3)$ lie on the ellipse {cite:p}`fritsch1980`. (R3.8) at knots $k$ and $k+1$, and
(R3.9) at the ends, put both ratios in $[0, 3]$, so

\begin{equation*}
\begin{gathered}
\delta_k \ne 0:\ \ v \text{ monotone on bay } k,\ \
\min(v_k, v_{k+1}) \le v \le \max(v_k, v_{k+1});
\\
\delta_k = 0:\ \ v \equiv v_k .
\end{gathered}
\tag{R3.11}
\end{equation*}

The second case follows because $\delta_k = 0$ sets $d_k = d_{k+1} = 0$ by (R3.7),
and (R3.4) with equal end values and zero end slopes is the constant. No bay
overshoots its knots, and plateaus stay flat. The law is
`PchipLaw`; its slopes agree with SciPy's `PchipInterpolator`, which implements the
same rules.

### 3.7 Whether the knots are dense enough

A linear loft between sparse stations is wrong only between them; a cubic one can
also invent curvature that no station supports. Decision
[0014](../decisions/0014-smooth-authored-span-laws.md) therefore admits a PCHIP law
only if each interior knot can be predicted from the others. Let $v^{(-i)}$ be the
PCHIP law through every knot except $i$. The leave-one-out error and its tolerance
are

\begin{equation*}
\begin{gathered}
e_i = \left|\,v^{(-i)}(z_i) - v_i\,\right| \le \varepsilon,\qquad 1 \le i \le N - 1,\\
\varepsilon = \varepsilon_a + \varepsilon_r\left(\max_k v_k - \min_k v_k\right),
\end{gathered}
\tag{R3.12}
\end{equation*}

with defaults $\varepsilon_a = 0$, $\varepsilon_r = 5\times10^{-3}$. End knots
are not tested. The report also lists the largest $|v - v_{\text{linear}}|$ in each
bay: the geometry PCHIP adds over a linear loft.

**At a smooth extremum.** Near a maximum, let the knots sample
$v = v_i - \tfrac12\kappa(z - z_i)^2$ at a uniform spacing $h$, with $\kappa > 0$
the curvature. Dropping knot $i$ leaves $z_i \pm h$ with equal values. The secants
next to them have opposite signs, so (R3.7) sets both slopes to zero, and the bay
between them is the constant $v_i - \tfrac12\kappa h^2$ by (R3.11). Hence

\begin{equation*}
e_i = \tfrac12\,\kappa\,h^2,
\qquad\text{and the check passes only for}\qquad
h \le \sqrt{2\varepsilon/\kappa} .
\tag{R3.13}
\end{equation*}

The flattening that keeps PCHIP from overshooting makes it a second-order predictor
at an extremum, so laws with an interior maximum (chord is the usual one) need much
denser stations near it than elsewhere. For a chord law of range 1.5 m peaking with
$\kappa = 0.083\ \mathrm{m^{-1}}$, (R3.13) asks for $h \le 0.42$ m around the peak;
away from it, 1 m spacing passes.

### 3.8 Which law each quantity uses

`BladeGeometry(span_interp=...)` builds the chord, twist, offset and pitch-axis
fraction from the stations (or from a `(z, values)` table) as follows:

* `"linear"`: (R3.2) for all of them, the loft before 0.9.6. Tabulated inputs
  (windIO, CSV) and `from_section` use it.
* `"pchip"`: (R3.4)–(R3.9) for all of them. A law that fails (R3.12) raises
  `UnderSampledSpanLaw`, or with `span_sampling="flag"` is listed by `validate()`.
* `"auto"` (default): PCHIP for each law that passes (R3.12) and linear for each that
  fails; `BladeGeometry.span_law_interp` records the choice per quantity.

A constant offset or pitch-axis fraction stays constant. Callables pass through
unchanged. The aerofoil is not a scalar law: it is morphed between the two stations
of its bay (Section 3.9), with the weight $w$ of (R3.1) whatever the scalars use.
On the `from_section` path the stations already carry the consumer's blend, and
surfaces and scalars are interpolated linearly in $w$.

### 3.9 Airfoil morph

The section at $z$ in bay $k$ blends the upper and lower surfaces of the bounding
station aerofoils $a$ and $b$ at the same chord fractions, by one of three rules.

**Linear.** (R2.22) with $s = w$.

**Smoothstep.** (R2.22) with

\begin{equation*}
s = S(w) = w^2(3 - 2w),
\tag{R3.14}
\end{equation*}

for which $S(0) = 0$, $S(1) = 1$, $S'(0) = S'(1) = 0$ and $S(\tfrac12) = \tfrac12$.
The zero end slopes make the section change slowly near both stations; it is used
between a root circle and an aerofoil, whose shapes differ most.

**Thickness.** The target thickness ratio is linear in $w$, and the surfaces are
blended and then rescaled to it. With $t_a, t_b$ the largest vertical thicknesses
(R2.19) of the parents,

\begin{equation*}
t^\ast = (1 - w)\,t_a + w\,t_b,\qquad
s = \frac{t^\ast - t_a}{t_b - t_a} = w \quad (t_a \ne t_b),
\tag{R3.15}
\end{equation*}

so the blend weight of `interpolate_by_thickness` is exactly the span weight, and
the rule is (R2.22) at $s = w$ followed by (R2.20) with

\begin{equation*}
\lambda = \frac{t^\ast}{\max_x \delta_w(x)},\qquad
\delta_w = (1 - w)\,\delta_a + w\,\delta_b .
\tag{R3.16}
\end{equation*}

Because a maximum of a sum is at most the sum of the maxima,
$\max \delta_w \le (1-w)\max\delta_a + w\max\delta_b = t^\ast$, so

\begin{equation*}
\lambda \ge 1,
\tag{R3.17}
\end{equation*}

with equality when both parents peak at the same $x$. The rescale restores the
thickness that a plain blend loses when the two thickest points are at different
chord fractions.

**Choice of rule.** With `airfoil_morph="auto"`, a parent counts as near-circular
if its thickness ratio is at least 0.6 or its name contains "ellipse". Smoothstep is
used when exactly one parent is near-circular, linear when both are, and thickness
when neither is. The other settings force one rule on every bay.

**Trailing edge.** After any rule, the TE gap is reset about the blended mid-point
to the parents' gaps blended with the weight $s$ the rule used ($s = w$ for the
linear and thickness rules, $s = S(w)$ for smoothstep):

\begin{equation*}
\delta(1) = (1 - s)\,\delta_a(1) + s\,\delta_b(1) .
\tag{R3.18}
\end{equation*}

For the linear and smoothstep rules this is what (R2.22) already gives at $x = 1$;
for the thickness rule it undoes the rescale (R3.16) at the TE, so a flatback gap is
blended, not scaled. Before 0.9.6 the gap followed $w$ under smoothstep too, which
put the last point $(w - S(w))\Delta$ off its neighbours
([BG-057](../d/D7_bug_log/blade.md#bg-057), fixed).

**Following a thickness law (`relative_thickness`).** A blade definition may give the
section's thickness ratio along the span, $T(z)$ (windIO's `rthick`, which windIO
says governs the blend). The span weight $w$ is then replaced, in each bay, by the
weight that makes the section's peak thickness ratio move from one parent to the
other as $T$ does:

\begin{equation*}
f(z) = \frac{T(z) - T(z_a)}{T(z_b) - T(z_a)},\qquad
\max_x \delta(x, z) = (1 - f)\,t_a + f\,t_b .
\tag{R3.21}
\end{equation*}

The parents are kept: where $T(z_a)$ differs from $t_a$ (a published file's `rthick`
against its own coordinates), the bay follows $T$'s shape between the two aerofoils,
and the section is continuous at the station. For the thickness rule the peak is
linear in the weight by (R3.15), so the weight is $f$. For the linear and smoothstep
rules the peak $\max_x[(1-s)\delta_a + s\,\delta_b]$ is a maximum of functions
linear in $s$, so convex in $s$; it is inverted on its monotone envelope from $s = 0$
(129 samples, then 30 bisections), and a smoothstep bay's weight is
$w = S^{-1}(s) = \tfrac12 - \sin\!\big(\tfrac13\arcsin(1 - 2s)\big)$. A tabulated $T$ is
read through a PCHIP. Where $T(z_a) = T(z_b)$ the bay keeps $w$. Without $T$ nothing
changes ([BG-180](../d/D7_bug_log/blade.md#bg-180)). The PCHIP rule below blends all
stations at once and refuses a thickness law.

**Across all stations (`airfoil_morph="pchip"`).** Every rule above blends one bay
from its two parents, so $\partial_z y$ jumps at a station and the surface is only
$C^0$ there. The PCHIP rule instead takes, at each chord sample $x_i$ of the cosine
grid, the station surfaces as knots of one shape-preserving cubic in $z$:

\begin{equation*}
y_{u,l}(x_i, z) = \mathcal{P}_{\{z_k\},\,\{y^{(k)}_{u,l}(x_i)\}}(z),
\tag{R3.20}
\end{equation*}

with $\mathcal{P}$ the Hermite cubic (R3.4)–(R3.6) on the slopes (R3.7)–(R3.9). So the
surface is $C^1$ in $z$, each station aerofoil is reproduced exactly, and by (R3.10)
$y(x_i, z)$ stays between its two neighbouring station values: no thickness or
camber beyond the stations' is invented at any $x_i$. The TE point is a sample like
any other, so the gap follows (R3.20) too. Shape preservation is per $x$, not of
the section's shape as a whole, so the station peaks of $t/c$ and the TE gaps
must pass the leave-one-out check (R3.12) with the blade's `span_rtol` and an
absolute floor of $10^{-6}$ (of chord); otherwise the blade raises
`UnderSampledSpanLaw` (or, with `span_sampling="flag"`, `validate()` lists it).
Two stations give the linear blend. The near-circle smoothstep is not applied:
the cubic's flat slopes at a local extremum of $y(x_i)$ play that part.

### 3.10 Composite laws and thickness fields

`ScaledLaw`, `SumLaw` and `ProductLaw` evaluate $\lambda v(z) + \mu$,
$v_1(z) + v_2(z)$ and $v_1(z)\,v_2(z)$ pointwise. A ply drop adds a thickness
$\Delta t$ inside a window $[z_0, z_1]\times[s_0, s_1]$ of span and chord fraction,
ramped linearly over a taper length $\ell > 0$ on every side ($\ell = 0$ gives a
step):

\begin{equation*}
\begin{gathered}
t_{\mathrm{drop}}(z, s) = \Delta t\,\min\big(\rho(z; z_0, z_1),\ \rho(s; s_0, s_1)\big),
\\
\rho(x; a, b) = \operatorname{clip}\!\left(\min\!\left(\frac{x - a + \ell}{\ell}, \frac{b + \ell - x}{\ell}\right), 0, 1\right).
\end{gathered}
\tag{R3.19}
\end{equation*}

`GridThickness` holds a thickness table over the run coordinate $t\in[0,1]$ across
a partition and the span; each row is a span law (linear or PCHIP, checked by
(R3.12)), and rows are blended linearly in $t$.

### 3.11 A windIO file's planes

A windIO 2 file may give a web, or the middle of a spar cap, as a plane (`plane_intersection`, `plane_type1`)
beside the arcs of its ends. With `anchor_source="planes"` the reader works the arcs out from the planes; by
default it reads the arcs of the file. windIO fixes a plane in the frame of the blade root, whose $x$ points to
the suction side, $y$ to the trailing edge and $z$ along the span. The blade is first turned about $z$ by the
plane's angle $\rho$ (`rotation`, positive by the right-hand rule), so a point with section coordinates
$(x_s, y_s)$ after chord, twist and offset ([R1](R1_frames.md), (R1.12); $x_s$ is windIO's $y$ and $y_s$ its $x$) has

\begin{equation*}
y' = x_s\cos\rho + y_s\sin\rho .
\tag{R3.23}
\end{equation*}

Let $(y'_0, z_0)$ and $(y'_1, z_1)$ be the two points of the reference axis named by `anchors_nd_grid`, with
$m = (y'_1 - y'_0)/(z_1 - z_0)$. The plane holds the line through them and the $x$ direction. The file moves it
along its normal, towards the trailing edge, by the offset $d(\sigma)$ given at nondimensional span $\sigma$, so
it holds the points

\begin{equation*}
\big(y'_p, z_p\big) = \Big(y'_0 + m\,(z(\sigma) - z_0) + \frac{d(\sigma)}{\sqrt{1 + m^2}},\;
z(\sigma) - \frac{m\,d(\sigma)}{\sqrt{1 + m^2}}\Big).
\tag{R3.24}
\end{equation*}

Where $d$ is a line in $\sigma$ this is a flat plane; otherwise it is a ruled surface whose rulings are along
$x$. Either way it meets the section at $z$ in the line $y' = y'_p(z)$, and a foot is where the outline
crosses it. With the outline's vertices $q_i$ at arcs $s_i$ and $h_i = y'(q_i) - y'_p(z)$,

\begin{equation*}
s = s_i + (s_{i+1} - s_i)\,\frac{h_i}{h_i - h_{i+1}} \quad\text{where } h_i \ge 0 > h_{i+1} \text{ or } h_i < 0 \le h_{i+1} ,
\tag{R3.25}
\end{equation*}

which is exact on the polygon. A web takes the crossing before the leading edge as its start and the one after
it as its end. A cap takes the crossing on its own side as its middle, and ends half its `width` (m) to either
side along the outline. Without $\rho$ a plane leans by the twist in the section's own frame, so a
web's feet move apart along the chord as the twist grows.

**Rows.** The arcs are tables along the span, read linearly between their rows. The rows are those of the
offset and the width, and of chord, twist, pitch axis, reference axis, `rthick` and the aerofoil positions,
where the arcs may bend. A piece between two rows is then tried at its two thirds and divided into three until the arcs there are
within $10^{-5}$ of the outline's length of a straight line. An error that is a cubic with zeros at both
rows is at most $1.3$ times the larger of its values at the thirds, so an arc is within
$1.3\times10^{-5}$ of the outline's length of its plane (0.3 mm on 20 m). A piece shorter than $10^{-5}$ of the span is a
step and is left. One trial at the middle is not enough: an error that changes sign there is not seen.

## 4. Algorithm

`BladeGeometry.interpolate(z)`:

1. Refuse $z$ outside $[z_0, z_N]$ (A1); find $k$ and $w$ by (R3.1).
2. If the blade came from `from_section`, blend the two stored samples linearly in
   $w$ and stop.
3. Otherwise morph the two station aerofoils by Section 3.9 on the cosine grid
   (R2.4) of `n_airfoil_points` points.
4. Evaluate chord, twist and offset from their span laws (Section 3.8) and the
   pitch-axis fraction from its law.
5. Hand the result to the section build, which scales, places and twists it
   ([R1](R1_frames.md), (R1.12)).

`interpolate_many` does the same for many $z$, sampling each pair of parents once per
bay.

## 5. Implementation

| Result | Function (`implicit_geometry_kernel` unless stated) |
|---|---|
| (R3.1) | `BladeGeometry.interpolate`, `interpolate_many` (`blade.loft.loft_cut`) |
| (R3.2) | `structure.TableLaw`; `blade.loft.loft_tables._as_span_table` (linear branch) |
| (R3.3)–(R3.6) | `structure.laws._hermite`; `PchipLaw.__call__`, `PchipLaw.derivative` |
| (R3.7)–(R3.9) | `structure.laws.pchip_slopes`, `_pchip_end` |
| (R3.12) | `structure.check_pchip_sampling`, `SamplingReport`, `UnderSampledSpanLaw` |
| Section 3.8 | `BladeGeometry.__init__` (`span_interp`, `span_sampling`, `span_rtol`), `BladeGeometry._pchip_factory`, `span_law_interp` |
| (R3.14)–(R3.18) | `blade.loft.loft_tables._morph_surfaces`, `_morph_surfaces_many`, `_smoothstep`, `_near_circle` |
| (R3.19) | `PlyDrop.extra`, `PlyDrop.extra_many` |
| (R3.20) | `blade.loft.loft_tables.PchipMorph`, `_pchip_columns`, `_hermite_columns`; `LoftCutMixin._pchip_morph` |
| (R3.23)–(R3.25) | `blade.windio_planes.arcs_from_planes`, reached with `blade_from_windio(..., anchor_source="planes")` |
| Section 3.10 | `structure.ScaledLaw`, `SumLaw`, `ProductLaw`, `GridThickness` |

## 6. Limits

1. **Stations near an extremum.** By (R3.13), the default tolerance refuses a
   smooth maximum unless the stations near it are closer than
   $\sqrt{2\varepsilon/\kappa}$. Under `span_interp="auto"` most chord laws given at
   ordinary station spacing therefore stay linear. This is the intended effect of
   decision 0014: add stations near the maximum, or accept the linear loft.
2. **The aerofoil is not smooth across stations** under the bay rules: the morph is
   linear (or smoothstep) in $w$ within each bay, so surfaces are only $C^0$ in $z$
   at a station, even when the planform scalars are PCHIP. `airfoil_morph="pchip"`
   (R3.20) makes them $C^1$; it is opt-in, as the default must not move the
   golden numbers, and it needs stations dense enough for the $t/c$ check.
3. **The near-circle test** reads the aerofoil's name. A thick section named
   otherwise is classified by its thickness ratio alone.
4. **Member laws hold their end values** outside their knots (item 3, Section 2);
   a law given over part of the span is constant beyond it, not zero.
5. **Planes of a windIO file** (Section 3.11). A plane has to meet the section once on each side it names; one
   that misses it or meets a side twice is refused. Only `plane_type1` on the reference axis is known, the
   bound on the arcs between rows holds where their error is no more than a cubic, and the outline is the
   blade's polygon, so a foot is as good as the number of aerofoil points.

## 7. Verification

Every result of this document is checked in [V1, Section
3.3](../v/V1_analytic_checks.md#33-r3--planform-and-span-laws), which lists for each
one the closed form or independent computation it is checked against, the largest
error measured, the bound CI asserts, and the example check or test that runs it.

```{figure} ../../examples/blade/18_pchip_span_laws/figures/pchip_span_laws.png
:alt: A chord law through ten stations, linear, PCHIP and natural spline; its slope; and a circle morphed into a flatback aerofoil
:width: 100%

**Figure R3.1.** Top: a chord law through ten stations by (R3.2), by PCHIP
(R3.4)–(R3.9) and by a natural cubic spline, which overshoots the plateau and the
root. Bottom left: the slope, continuous for PCHIP and stepped for the linear table.
Bottom right: the smoothstep morph (R3.14) from a circle to a NACA 2418 flatback.
Drawn by `examples/blade/18_pchip_span_laws/pchip_span_laws.py`.
```

## 8. References

{cite:t}`fritsch1980` for the monotonicity region, {cite:t}`fritsch1984` for the
harmonic-mean slopes, and {cite:t}`moler2004` for the end slopes. Full entries are
in [R0](R0_notation.md#bibliography).
