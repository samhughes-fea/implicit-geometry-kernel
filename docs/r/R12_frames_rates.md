# R12 · Frames and rates on SO(3) and SE(3)

## 1. Problem

A section of the blade field ([R11](R11_blade_field.md)) is placed on the reference
axis with a frame, and its walls move as $s$ advances. This document derives how the
kernel represents a frame as a rotation, how it joins two frames without Euler
angles (the exponential and logarithm of $SO(3)$ and geodesic interpolation), how
the rate of a rigid placement is one screw (an element of the Lie algebra
$\mathfrak{se}(3)$: an angular velocity and a velocity), and how
`SectionJet.rates` splits a wall point's span rate into the rigid motion of the
section and its shape rate, on the plane of constant $z$ and on the plane normal to
the axis ([decision 0035](../decisions/0035-one-twist-and-one-exchange-frame.md),
[decision 0041](../decisions/0041-a-section-is-a-probe-of-one-blade-field.md)). The
frames themselves (B, S, D, the rotation-minimising frame and the section twist) are
derived in [R1](R1_frames.md) and [R8](R8_loft_members.md), Sections 3.13 and 3.14.

## 2. Definitions and assumptions

1. **Frame as a rotation.** A frame is a $3\times3$ matrix $\mathsf{F}$ whose rows are
   its unit axes in a global right-handed basis G: `xyz` for the axis frames and
   section jets (`AxisFrames.frame`, `JetPlacement.frame`, R1.11). A vector with G
   components $\mathbf{v}$ has frame components $\mathsf{F}\mathbf{v}$, and frame
   components $\mathbf{c}$ have G components $\mathsf{F}^{\mathsf T}\mathbf{c}$. The
   functions of `frames.transforms.rotations` work in any such G.
   $\mathsf{F}\mathsf{F}^{\mathsf T} = \mathsf{I}$ and $\det\mathsf{F} = +1$
   ([decision 0025](../decisions/0025-B-is-right-handed.md)).
2. **Hat and vee.** For $\mathbf{w} \in \mathbb{R}^3$,
   $\hat{\mathbf{w}}\mathbf{a} = \mathbf{w}\times\mathbf{a}$; $(\cdot)^\vee$ is its
   inverse on skew matrices.
3. **Placement.** A pair $(\mathsf{F}, \mathbf{r})$: a frame and the point it sits at,
   an element of $SE(3)$. Along the axis both depend on the arc length $s$.
4. **Darboux vector.** $\boldsymbol\kappa$, the angular velocity of the frame per
   metre of arc in the frame's own components (R8.23, R8.27); for the axis section
   frame D its components are bending, bending and twist rate.
5. **Assumption: rates per metre of arc.** Every rate in this document is
   $\mathrm{d}/\mathrm{d}s$ at fixed run parameter $t$, with $s$ the axis arc length
   ([decision 0044](../decisions/0044-span-position-is-s.md)).

## 3. Derivation

### 3.1 The exponential map

A rotation by angle $\theta = |\mathbf{w}|$ about the unit axis
$\mathbf{k} = \mathbf{w}/\theta$ is $\exp(\hat{\mathbf{w}})$. Since
$\hat{\mathbf{k}}^3 = -\hat{\mathbf{k}}$, the series collapses to Rodrigues'
formula {cite:p}`murray1994`:

\begin{equation*}
\exp(\hat{\mathbf{w}}) = \mathsf{I} + \frac{\sin\theta}{\theta}\,\hat{\mathbf{w}}
+ \frac{1 - \cos\theta}{\theta^2}\,\hat{\mathbf{w}}^2
\quad (\theta > 0),
\qquad
\exp(\hat{\mathbf{w}}) \approx \mathsf{I} + \hat{\mathbf{w}} + \tfrac{1}{2}\hat{\mathbf{w}}^2
\quad (\theta < 10^{-6}).
\tag{R12.1}
\end{equation*}

*Approximation:* the small-angle branch is the series to second order; its error is
$O(\theta^3) < 10^{-18}$, below round-off, and it avoids $0/0$.

### 3.2 The logarithm

Taking the trace and the skew part of (R12.1) gives
$\operatorname{tr}\mathsf{R} = 1 + 2\cos\theta$ and
$\mathsf{R} - \mathsf{R}^{\mathsf T} = 2\sin\theta\,\hat{\mathbf{k}}$, so with
$\mathbf{v} = (\mathsf{R} - \mathsf{R}^{\mathsf T})^\vee$ and
$c = (\operatorname{tr}\mathsf{R} - 1)/2$

\begin{equation*}
\sin\theta = \tfrac{1}{2}|\mathbf{v}|,
\qquad
\theta = \operatorname{atan2}\!\left(\tfrac{1}{2}|\mathbf{v}|,\ c\right) \in [0, \pi],
\qquad
\log\mathsf{R} = \frac{\theta}{|\mathbf{v}|}\,\mathbf{v}
\quad (10^{-6} \le \theta,\ c \ge 0),
\qquad
\log\mathsf{R} \approx \tfrac{1}{2}\mathbf{v}
\quad (\theta < 10^{-6}).
\tag{R12.2}
\end{equation*}

Both the sine and the cosine are read from $\mathsf{R}$, so $\theta$ is accurate to
round-off at every angle. An angle from $\arccos c$ alone is off by
$\epsilon/\sin\theta$ near $\pi$, and dividing $\mathbf{v}$ by the sine of that angle
made an error of $\epsilon/(\pi - \theta)^2$ (bug log CF-006).

Past a quarter turn ($c < 0$) $|\mathbf{v}| = 2\sin\theta$ shrinks to zero at a half
turn and $\mathbf{v}/|\mathbf{v}|$ is off by $\epsilon/\sin\theta$. The symmetric part
holds the axis exactly at every angle:

\begin{equation*}
\mathsf{S} = \tfrac{1}{2}(\mathsf{R} + \mathsf{R}^{\mathsf T}) - c\,\mathsf{I} = (1 - c)\,\mathbf{k}\mathbf{k}^{\mathsf T},
\qquad
\mathbf{k} = \frac{\mathsf{S}_{:,i}}{|\mathsf{S}_{:,i}|},\ i = \arg\max_j S_{jj},
\qquad
\log\mathsf{R} = \theta\,\operatorname{sign}(\mathbf{k}\cdot\mathbf{v})\,\mathbf{k}
\quad (c < 0),
\tag{R12.3}
\end{equation*}

taking the column with the largest diagonal, at least $(1 - c)/3 \ge 1/3$, so the
division is well conditioned; $\mathbf{v}$ gives only the sign. At exactly
$\theta = \pi$ the sign is arbitrary: both rotation vectors give the same rotation.
The round trip $\exp(\log\mathsf{R})$ is exact to $10^{-15}$ at every angle.

### 3.3 Geodesic interpolation of frames

With rows as axes, the rotation that carries frame $\mathsf{F}_0$'s axes onto
$\mathsf{F}_1$'s, in G, is $\mathsf{Q} = \mathsf{F}_1^{\mathsf T}\mathsf{F}_0$: indeed
$\mathsf{Q}\mathbf{e}^0_i = \mathsf{F}_1^{\mathsf T}\mathsf{F}_0\mathbf{e}^0_i = \mathsf{F}_1^{\mathsf T}\boldsymbol\delta_i = \mathbf{e}^1_i$.
Turning by the fraction $w$ of $\log\mathsf{Q}$ turns every axis by
$\exp(w\,\widehat{\log\mathsf{Q}})$, and with rows as axes

\begin{equation*}
\mathsf{F}(w) = \mathsf{F}_0\,\exp\!\big(w\,\widehat{\log\mathsf{Q}}\big)^{\mathsf T},
\qquad
\mathsf{Q} = \mathsf{F}_1^{\mathsf T}\mathsf{F}_0,
\qquad
\mathsf{F}(0) = \mathsf{F}_0,\ \mathsf{F}(1) = \mathsf{F}_1.
\tag{R12.4}
\end{equation*}

$\mathsf{F}(w)$ is orthonormal for every $w$ (a product of rotations), turns about
one fixed axis $\mathbf{k}$ at the constant rate $\theta$ per unit $w$, and is the
shortest path between the two frames on $SO(3)$ under the bi-invariant metric
{cite:p}`shoemake1985`. It needs no Euler order and is exact for any two frames
whose relative rotation is below $\pi$. Interpolating the components of
$\mathsf{F}$ instead leaves $SO(3)$ by $O(\theta^2)$.

### 3.4 The screw of a placement

Differentiating $\mathsf{F}\mathsf{F}^{\mathsf T} = \mathsf{I}$ shows that
$\mathsf{F}^{\mathsf T}\,\mathrm{d}\mathsf{F}/\mathrm{d}s$ is skew. Each axis then
turns as $\mathrm{d}\mathbf{e}_i/\mathrm{d}s = \boldsymbol\omega\times\mathbf{e}_i$
with one angular velocity $\boldsymbol\omega$ in G, whose frame components are the
Darboux vector:

\begin{equation*}
\hat{\boldsymbol\omega} = \frac{\mathrm{d}\mathsf{F}^{\mathsf T}}{\mathrm{d}s}\,\mathsf{F},
\qquad
\boldsymbol\kappa = \mathsf{F}\boldsymbol\omega,
\qquad
\boldsymbol\omega = \mathsf{F}^{\mathsf T}\boldsymbol\kappa.
\tag{R12.5}
\end{equation*}

The rate of the placement $(\mathsf{F}, \mathbf{r})$ is the *screw*
$(\boldsymbol\omega, \mathbf{v})$ with $\mathbf{v} = \mathrm{d}\mathbf{r}/\mathrm{d}s$,
an element of $\mathfrak{se}(3)$. On the reference axis $s$ is arc length, so
$\mathbf{v} = \mathbf{d}_3$, the unit tangent, and the screw of a jet is
$(\mathsf{F}^{\mathsf T}\boldsymbol\kappa,\ \mathbf{d}_3)$ (`JetRates.screw`). A point
carried rigidly with the placement, at $\mathbf{p}$, moves with

\begin{equation*}
\mathbf{u}(\mathbf{p}) = \mathbf{v} + \boldsymbol\omega\times(\mathbf{p} - \mathbf{r}).
\tag{R12.6}
\end{equation*}

These $(\boldsymbol\omega, \mathbf{v})$, read in the frame, are the initial
curvature and stretch of a geometrically exact beam {cite:p}`simo1985`.

### 3.5 The constant screw between two placements

Two placements a distance $\Delta s$ apart are joined by the screw that turns at a
constant rate and moves the point along the chord:

\begin{equation*}
\boldsymbol\omega = \frac{\log\big(\mathsf{F}_1^{\mathsf T}\mathsf{F}_0\big)}{\Delta s},
\qquad
\mathbf{v} = \frac{\mathbf{r}_1 - \mathbf{r}_0}{\Delta s}.
\tag{R12.7}
\end{equation*}

The rotation part is exact for (R12.4) with $w = (s - s_0)/\Delta s$. The
translation is the chord, so (R12.7) is the first-order (midpoint) estimate of the
screw of a curved path, with error $O(\Delta s)$ against the screw at either end and
$O(\Delta s^2)$ at the middle. It is not the $SE(3)$ exponential, which couples the
two parts; the kernel interpolates frames on $SO(3)$ and points along the axis's own
laws, so the coupled form is not needed.

### 3.6 Rigid and shape rates on the plane of constant z

Let $\mathbf{X}$ be a wall point on $\Pi_z(s)$ and $\mathbf{w} = \partial_s\boldsymbol\xi$
its in-plane span rate at fixed $t$ (R11.7). Carrying the point rigidly with the
section's placement moves it by (R12.6) in three dimensions, while the plane
$z = z(s)$ moves at $\mathrm{d}z/\mathrm{d}s = d_{3,z}$. The carried point leaves the
plane by $(u_z - d_{3,z})\,\mathrm{d}s$; following it back to the plane along the
section's generator $\mathbf{d}_3$ gives the rigid in-plane rate

\begin{equation*}
\mathbf{w}^{\mathrm{rig}} = \mathbf{u}_{xy} - \frac{u_z - d_{3,z}}{d_{3,z}}\,\mathbf{d}_{3,xy},
\qquad
\mathbf{w}^{\mathrm{shape}} = \mathbf{w} - \mathbf{w}^{\mathrm{rig}},
\tag{R12.8}
\end{equation*}

with $\mathbf{u}$ of (R12.6) at $\mathbf{p} = (\boldsymbol\xi, z)$ and
$\mathbf{r}$ the axis point; $d_{3,z}$ is floored at the solve tolerance. A blade
whose section is the same along $\mathbf{d}_3$ apart from the placement (a prism,
straight or twisting, on a straight axis) is generated by exactly this motion, so its
shape rate is zero; $\mathbf{w}^{\mathrm{shape}}$ is the rate the section itself
changes by: taper, thickness change, morphing and layout motion. Its normal part
$\mathbf{w}^{\mathrm{shape}}\cdot\mathbf{T}^{\perp}$ is the quantity decision 0041
names.

### 3.7 Rates on the normal plane, in the moving basis

On $\Pi_n(s)$ the plane coordinates are measured in the rotation-minimising basis
$(\mathbf{u}_1, \mathbf{u}_2)$ from the axis point (R11.8). That basis turns with
$\boldsymbol\omega^{\mathrm{rmf}} = \mathbf{d}_3\times\mathrm{d}\mathbf{d}_3/\mathrm{d}s$,
which has no component along $\mathbf{d}_3$ (R8.27): bending of the axis turns and
moves the plane with the section, so a rigidly carried section changes its
coordinates only by the twist. The axis section frame D is the RMF turned by
$-\tau$ (R8.26), so in the basis $(\mathbf{u}_1, \mathbf{u}_2)$ D's axes turn at
$\kappa_3 = -\mathrm{d}\tau/\mathrm{d}s$, and

\begin{equation*}
\mathbf{w}^{\mathrm{rig}} = \kappa_3\,(-\xi_2,\ \xi_1),
\qquad
\mathbf{w} \approx \frac{\boldsymbol\xi(s + h) - \boldsymbol\xi(s - h)}{2h},
\qquad h = g\max(1, |s|),
\tag{R12.9}
\end{equation*}

where $\boldsymbol\xi(s \pm h)$ are the run's points at the same $t$ on the planes at
$s \pm h$, each solved by (R11.9)–(R11.10), and $g$ is the gap tolerance; at a
station the difference is one-sided towards the tip. *Approximation:* the centred
difference has truncation error $h^2|\boldsymbol\xi'''|/6$ and a round-off part
$\epsilon/h$ from the plane solve's stopping tolerance $\epsilon$ (the coincidence
tolerance at the blade's length, R11.9); with $h = 10^{-4}s$ and $\epsilon = 10^{-9}L$
the second is of order $10^{-5}L/s$ and dominates. On a straight axis
$\mathbf{u}_1 = \mathbf{e}_x$, $\mathbf{u}_2 = \mathbf{e}_y$ and (R12.9) equals the
$z$-plane rate of (R12.8).

## 4. Algorithm

`SectionJet.rates()`:

1. Screw: $\boldsymbol\omega = \mathsf{F}^{\mathsf T}\boldsymbol\kappa$ and
   $\mathbf{v} = \mathbf{d}_3$ from the placement (R12.5).
2. Gauge rates of every run (R11.17).
3. On $\Pi_z$: for each run, $\mathbf{w}$ from (R11.7) divided by
   $\mathrm{d}s/\mathrm{d}z$; normal and tangential parts (R11.16); rigid and shape
   rates (R12.8); end rates $\mathbf{w}(0)$, $\mathbf{w}(1)$.
4. On $\Pi_n$: read the run's points on the planes at $s \pm h$ (R12.9), split as in
   step 3 with the twist rotation as the rigid part.

## 5. Implementation

| Result | Function |
|---|---|
| (R12.1) | `frames.so3_exp` (also `frames.transforms.rotations._hat`) |
| (R12.2), (R12.3) | `frames.so3_log` |
| (R12.4) | `frames.interpolate_frames` |
| (R12.5), (R12.6) | `frames.Screw`, `Screw.in_frame`, `Screw.point_velocity`; `JetRates.screw` |
| (R12.7) | `frames.screw_between` |
| (R12.8) | `SectionJet.rates` ($z$ plane); `RunRates.total`, `shape` |
| (R12.9) | `SectionJet._normal_rates` |

## 6. Limits

1. **Half turns.** (R12.4) follows the shorter way round; two frames a half turn
   apart have two geodesics and (R12.3) picks one by the sign of a vanishing vector.
   Frames along a blade are never that far apart within one bay.
2. **Chord translation.** (R12.7) takes the chord, not the coupled $SE(3)$ screw.
3. **Generator along $\mathbf{d}_3$.** (R12.8) follows a rigidly carried point back
   to the $z$ plane along $\mathbf{d}_3$; it is exact for a section swept along its
   axis and otherwise leaves an $O(|\boldsymbol\omega|\,\rho)$ part of the bending
   in the shape rate ($\rho$ the point's distance from the axis). Use the normal
   plane for a bent axis.
4. **Normal-plane rates are differenced.** (R12.9) is a centred difference of plane
   solves; its error is dominated by the solve tolerance over the step. The
   $z$-plane rates are analytic.
5. **One-sided at stations.** As R11, Limit 4.

## 7. Verification

| Result | Check | Test |
|---|---|---|
| (R12.1), (R12.2) | $\exp(\log\mathsf{R}) = \mathsf{R}$ for random rotations, including near $0$ and $\pi$ | `tests/blade/test_jet_rates.py::test_so3_log_inverts_exp` |
| (R12.2), (R12.3) | $\log\exp(\theta\mathbf{k}) = \theta\mathbf{k}$ to $10^{-14}$ and the round trip to $10^{-14}$ from $\pi/2$ to $\pi - 10^{-12}$ (CF-006) | `tests/blade/test_jet_rates.py::test_so3_log_is_exact_up_to_a_half_turn` |
| (R12.4) | interpolated frames equal the axis frames on a straight twisting axis | `test_interpolated_frames_match_the_axis_frames_on_a_straight_twisting_axis` |
| (R12.6), (R12.8) | on a twisting prismatic blade the skins move rigidly (zero shape rate) | `test_on_a_twisting_prismatic_blade_the_skins_move_rigidly` |
| (R12.8) | analytic rates equal centred differences of the field | `test_rates_close_on_centred_differences_of_the_field` |
| (R12.9) | on a straight axis normal-plane rates equal $z$-plane rates; on a bent prism bending carries no rate | `test_on_a_straight_axis_normal_plane_rates_are_the_z_plane_rates`, `test_in_the_normal_plane_bending_carries_no_rate` |

```{figure} ../../examples/frames/03_rotations_and_typed_tensors/figures/rotations_and_typed_tensors.png
:alt: Frames along a bent twisting axis; the error of geodesic interpolation and of the screw against the axis frames falling as the square of the interval, with the logarithm's round-trip error near a half turn inset; the rigid and shape rates of a twisting prism's section; second moments in two frames
:width: 100%

**Figure R12.1.** (a) The frames D along an axis bent by $(0.03z^2, 0.04z^2)$ and
twisting by $-3^\circ$/m. (b) The geodesic midpoint (R12.4) and the screw (R12.7)
against the axis frame and its Darboux vector at $z = 2$ m, both $O(\mathrm{d}z^2)$;
inset, the round trip of (R12.2)–(R12.3) near a half turn, exact to round-off (bug log CF-006). (c) On
a twisting prism the skins' rate is the rigid twist and only the webs roll
(R12.8). (d) A jet's second moments as a typed tensor in B and in S. Drawn by
`examples/frames/03_rotations_and_typed_tensors/rotations_and_typed_tensors.py`.
```

## 8. References

The exponential and logarithm of $SO(3)$ and the screw are as in
{cite:t}`murray1994`; geodesic interpolation of rotations is {cite:t}`shoemake1985`'s;
the screw read in the frame is the initial curvature of {cite:t}`simo1985`'s
geometrically exact beam. The frames are those of [R1](R1_frames.md) and the
reference axis of [R8](R8_loft_members.md).
