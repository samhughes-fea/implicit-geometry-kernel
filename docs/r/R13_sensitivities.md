# R13 · Design sensitivities and uncertainty

## 1. Problem

`BladeField.derivative(p)` gives the derivative of the blade field
([R11](R11_blade_field.md)) with respect to a named blade parameter $p$ (a chord, a
twist, a thickness, a pitch axis), and every image of the field reads its derivative
from it: run points, mesh nodes through their run parameters, a section jet's points,
thin-wall integrals and solid regions
([decision 0045](../decisions/0045-design-derivatives-of-the-field.md)).
`BladeField.jet_covariance` and `region_covariance` push a parameter covariance
through the same Jacobian. This document derives what the derivative is, why the
station set and topology are frozen, which part of a point's derivative is
geometric, the error of the central difference, its Richardson extrapolation and
error estimate, and the first-order covariance.

## 2. Definitions and assumptions

1. **Parameter.** A scalar $p$ from `blade.available_parameters(geo)`, read by
   `parameter_value` and set by `with_parameter`, which replaces the value in the
   blade's definition record (`BladeGeometry.definition`, decision 0054) and builds it.
2. **Frozen field.** $\mathbf{X}_r(t, z; p)$ is the field (R11.2), (R11.3) built at
   the *base* field's stations $Z$ with no refinement, for the blade at $p$.
3. **Step.** $h > 0$, by default $g\max(|p|, 1)$ with $g$ the gap tolerance
   (`Tolerances.gap`, $10^{-4}$).
4. **Assumption: one topology.** For $|\delta p| \le h$ (or $2h$ with Richardson) the
   signature at every station of $Z$ is unchanged, and the section's region names at
   the probed $s$ are unchanged. A step that breaks this is refused.
5. **Assumption: smoothness in $p$.** Within one topology the builder's walls move
   smoothly with $p$. Section 3.3 shows this holds for the walls' *normal* positions
   but not for the run parameter $t$.

## 3. Derivation

### 3.1 The derivative of the frozen field

The design derivative is the derivative of Definition 2 at fixed $(r, t, z)$ and
fixed $Z$:

\begin{equation*}
\mathrm{D}_p\mathbf{X}_r(t, z) = \frac{\partial}{\partial p}\mathbf{X}_r(t, z; p)\Big|_{Z},
\qquad
\big(\mathrm{D}_p\mathbf{X}_r\big)_z = 0.
\tag{R13.1}
\end{equation*}

Freezing $Z$ matters: refinement (R11.5) adds a station wherever a midpoint gap
crosses $\varepsilon$, so the refined field is a discontinuous function of $p$, and
its difference quotient would measure station jumps. The $z$ component vanishes
because the field's span coordinate is the plane's (R11.2). For a linear field
(R11.2) is linear in the station curves, so

\begin{equation*}
\mathrm{D}_p\mathbf{X}_r(t, z) = (1 - w)\,\partial_p\mathbf{C}_{r,j}(t) + w\,\partial_p\mathbf{C}_{r,j+1}(t),
\tag{R13.2}
\end{equation*}

and the derivative is the interpolation of the station runs' derivatives. A PCHIP
field is not linear in its data (the slopes $\mathbf{d}_k$ are harmonic means), so
(R13.2) does not hold there; the difference quotients below differentiate the
whole map either way.

### 3.2 Mesh nodes and jets read the same derivative

A mesh node carries its run, $t$ and station
([decision 0038](../decisions/0038-mesh-nodes-carry-their-parameters.md)), so its
derivative is (R13.1) at those parameters. A section jet's run points at the base
jet's $t$ are read on the neighbouring fields' planes by (R11.9)–(R11.10), and its
integrals and regions are those of the neighbouring jets (Section 3.6). One object
holds the neighbouring fields, so an optimiser, a tolerance study and a mesh see
one $\mathrm{d}\mathbf{X}/\mathrm{d}p$.

### 3.3 Which part of a point derivative is geometric

Split (R13.1) along the run's unit tangent $\mathbf{T}$ and in-plane normal
$\mathbf{N} = \mathbf{T}^{\perp}$ as in (R11.16):

\begin{equation*}
\mathrm{D}_p\mathbf{X}_r = V_n\,\mathbf{N} + V_t\,\mathbf{T},
\qquad
V_n = \mathbf{N}\cdot\mathrm{D}_p\mathbf{X}_r .
\tag{R13.3}
\end{equation*}

$V_n$ is the normal velocity of the wall, the quantity Hadamard's formula (R7.19)
integrates, and is independent of how $t$ is laid along the run. $V_t$ is how $t$
slides: $t$ is the normalised chord length of the builder's polyline (R11,
Definition 2), and a change of $p$ moves the builder's vertices along the wall by
amounts set by its discretisation, not by the geometry. *Measured* on the 4 m test
blade of `tests/blade/test_field_derivative.py` at $z = 1.7$ m: the normal part of
the derivative with respect to `chord[1]` agrees to $10^{-9}$ across steps from
$10^{-5}$ to $10^{-3}$ of $p$, while the full vector at fixed $t$, at steps of 5 %
to 20 % of $p$, differs from the small-step value by $2\times10^{-3}$ m per m, a
thousand times the normal part's truncation error. **The design derivative of a wall is therefore
defined as $V_n$ at interior points together with the full velocities of the
partition's ends** (web feet, cap and band edges, which are material points of the
partition, as for the span rates of R11.16); `FieldDerivative.normal_velocity`
returns $V_n$, with the run tangent $\mathbf{X}_t$ of (R11.18). $V_t$ at interior
points is a parametrisation artefact and is not reported as a derivative.

A closed form checks $V_n$. The skin mid-surface lies at depth $t_s/2$ inside the
outer mould line (R6.1), so with respect to the skin thickness
$V_n = \mp\tfrac{1}{2}$ on every skin run away from its ends, the sign set by the
run's direction. The test above meets $|V_n| = 0.5$ to $10^{-3}$.

### 3.4 The central difference and its error

`FieldDerivative` differences two frozen fields:

\begin{equation*}
D_h = \frac{\mathbf{X}(p + h) - \mathbf{X}(p - h)}{2h}
= \mathbf{X}' + \frac{h^2}{6}\mathbf{X}''' + \frac{h^4}{120}\mathbf{X}^{(5)} + O(h^6),
\tag{R13.4}
\end{equation*}

by Taylor expansion of both terms about $p$; the even terms cancel. The builder's
output also carries noise $\eta$: round-off and the stopping tolerances of its
solves, the GEOS Booleans, vertex snapping. A noise of size $\eta$ in each term
adds up to $\eta/h$ to $D_h$, so the total error is about

\begin{equation*}
E(h) \approx \frac{h^2}{6}|\mathbf{X}'''| + \frac{\eta}{h},
\qquad
h^\ast = \Big(\frac{3\eta}{|\mathbf{X}'''|}\Big)^{1/3},
\tag{R13.5}
\end{equation*}

minimised at $h^\ast$ {cite:p}`nocedal2006`. The default step $10^{-4}\max(|p|, 1)$ is
small. It suits run-point normals, where $\eta$ is near round-off, but for the jet's
integrals $\eta$ is larger, because every mid-surface vertex placement enters them
(Section 3.6), and the noise term can dominate.

### 3.5 Richardson extrapolation and the error estimate

With `richardson=True` the fields at $p \pm 2h$ are built too. From (R13.4),
$D_{2h} = \mathbf{X}' + \tfrac{2}{3}h^2\mathbf{X}''' + O(h^4)$, and eliminating the
$h^2$ term {cite:p}`richardson1911` gives

\begin{equation*}
R_h = \frac{4D_h - D_{2h}}{3} = \mathbf{X}' - \frac{h^4}{30}\mathbf{X}^{(5)} + O(h^6).
\tag{R13.6}
\end{equation*}

Subtracting the two differences isolates the leading error of $D_h$:

\begin{equation*}
D_{2h} - D_h = \frac{h^2}{2}\mathbf{X}''' + O(h^4)
\quad\Rightarrow\quad
|D_h - \mathbf{X}'| \approx \frac{|D_h - D_{2h}|}{3} =: \hat e_h,
\qquad
|R_h - \mathbf{X}'| \le \hat e_h \ \text{(to leading order, for } h \text{ in the asymptotic range)}.
\tag{R13.7}
\end{equation*}

$\hat e_h$ is the error of the central difference and a conservative error for the
extrapolated value; `point_error` and the `"error"` entry of `jet()` report it, per
component and per quantity. It is valid while truncation dominates noise in
(R13.5). The test is the ratio: halving $h$ should divide $\hat e_h$ by four. When it
does not, the step is in the noise range, and a larger step is needed.

*Measured* on the normal part $V_n$ of `chord[1]` (the run `spar_cap_suction_surface`
at $z = 1.7$ m, seven values of $t$), against a reference $R_h$ at $h = 0.025\,p$:

| $h/p$ | error of $D_h$ | $\hat e_h$ (R13.7) | error of $R_h$ |
|---|---|---|---|
| 0.2 | $5.5\times10^{-6}$ | $5.9\times10^{-6}$ | $6.2\times10^{-7}$ |
| 0.1 | $1.4\times10^{-6}$ | $1.4\times10^{-6}$ | $2.4\times10^{-8}$ |
| 0.05 | $3.4\times10^{-7}$ | $3.4\times10^{-7}$ | $1.5\times10^{-9}$ |

$\hat e_h$ matches the true error of $D_h$, both fall by four per halving, and the
extrapolated value is better by the $h^2$ the theory predicts.

### 3.6 Derivatives of the jet's integrals and regions

The jet's thin-wall integrals (R11.12) and region properties (R11.13) are smooth
functions of the walls' normal positions but are evaluated on the builder's
polylines, so they inherit part of the vertex noise of Section 3.3: a vertex sliding
along a curved wall changes a polyline integral by an amount of the order of the
segment sagitta. Their derivatives are the same difference quotients applied to the
neighbouring jets' values $Q(p \pm h)$:

\begin{equation*}
\frac{\mathrm{d}Q}{\mathrm{d}p} \approx \frac{Q(p + h) - Q(p - h)}{2h},
\qquad Q \in \{A, \bar\xi_1, \bar\xi_2, I_{xx}, I_{yy}, I_{xy}\},
\tag{R13.8}
\end{equation*}

per section and per solid region, and (R13.6)–(R13.7) apply to each. Because of
the noise below, a jet-integral derivative is to be read together with its error
estimate: make the derivative with `richardson=True` and a step in the asymptotic
range, and check the `"error"` entry. *Measured:* at
$s = 1.3$ m the derivative of the jet area with respect to `twist[0]`, which is zero
for a rigid rotation, comes out as $2.2\times10^{-7}$ m²/rad at the default step, the
noise term of (R13.5). At $h = 0.05$ rad Richardson gives $-2.7\times10^{-8}$, ten
times closer to zero, with $\hat e_h = 6\times10^{-9}$: the remainder is still above
$\hat e_h$, so the noise floor, not truncation, limits it. For
section-property derivatives free of vertex noise, the Hadamard derivatives of R7,
Section 3.11, integrate $V_n$ on the exact boundary.

### 3.7 First-order covariance

For parameters $\mathbf{p}$ with covariance $\boldsymbol\Sigma_p$ and a quantity vector
$\mathbf{q}(\mathbf{p})$ with Jacobian $\mathsf{J} = \partial\mathbf{q}/\partial\mathbf{p}$
built column by column from (R13.8),

\begin{equation*}
\mathbf{q}(\bar{\mathbf{p}} + \delta\mathbf{p}) \approx \mathbf{q}(\bar{\mathbf{p}}) + \mathsf{J}\,\delta\mathbf{p},
\qquad
\boldsymbol\Sigma_q = \mathsf{J}\,\boldsymbol\Sigma_p\,\mathsf{J}^{\mathsf T},
\tag{R13.9}
\end{equation*}

the same sandwich as the mesh nodes' (R9.22). A vector of variances stands for a
diagonal $\boldsymbol\Sigma_p$. *Approximation:* (R13.9) is first order; it holds while
$\tfrac{1}{2}|\partial^2 q/\partial p^2|\,\sigma_p \ll |\partial q/\partial p|$ for
each parameter's standard deviation $\sigma_p$, and the spread never crosses a
topology change (Assumption 4). An error $\hat e$ in a column of $\mathsf{J}$ adds
about $2\,|\mathsf{J}_{:,i}|\,\hat e\,\sigma_{p_i}^2$ to the variances it feeds.

## 4. Algorithm

`BladeField.derivative(p, *, step=None, richardson=False)`:

1. $h$ = `step` or $g\max(|p|, 1)$.
2. Rebuild the blade at $p \pm h$ (and $p \pm 2h$ with Richardson) by
   `with_parameter`, and build each field at the base stations $Z$ with
   `refine=False`.
3. Refuse the step if any station's run names differ from the base field's.
4. `point` returns $D_h$ (R13.4), or $R_h$ (R13.6); `point_error` returns $\hat e_h$
   (R13.7).
5. `jet(s, plane)` probes the base and the neighbouring fields at $s$, differences
   run points at the base jet's $t$, mid-surface vertices, integrals and regions
   (R13.8), refuses a step that changes the region names, and with Richardson adds
   the `"error"` entry.

`BladeField.jet_covariance(s, parameters, cov)` and `region_covariance` build
$\mathsf{J}$ from step 5 for each parameter and apply (R13.9).

## 5. Implementation

| Result | Function |
|---|---|
| (R13.1), (R13.2) | `BladeField.derivative`, `FieldDerivative`, `FieldDerivative.point`; neighbour blades `blade.parameters.with_parameter`, `parameter_value`, `available_parameters` |
| (R13.3) | `FieldDerivative.normal_velocity` ($V_n$ and, with Richardson, its error); end velocities from `point` at $t = 0, 1$ |
| (R13.4) | `FieldDerivative.point`, `FieldDerivative.jet` |
| (R13.6), (R13.7) | `FieldDerivative(..., richardson=True)`, `point`, `point_error`, the `"error"` entry of `jet` |
| (R13.8) | `FieldDerivative.jet` (`area`, `centroid`, `ixx`, `iyy`, `ixy`, `regions`, `runs`, `points`) |
| (R13.9) | `BladeField.jet_covariance`, `region_covariance`; `section.properties.tolerance.propagate_covariance` |

## 6. Limits

1. **Finite differences.** Every derivative is a difference of rebuilt blades: two
   (or four) builds of the field's stations per parameter. Complex-step and
   forward-mode differentiation need an analytic path through the builder, which
   runs GEOS Booleans; a closed-form or forward-mode $\mathrm{d}\mathbf{X}/\mathrm{d}p$
   per parameter can replace the differences later without changing the interface
   (decision 0045), and the differences of this document then stay as its
   verification.
2. **Tangential part at fixed $t$.** $V_t$ (R13.3) is not smooth in $p$ and carries
   the builder's vertex placement; error estimates on it are not meaningful.
3. **Noise floor of the integrals.** (R13.8) inherits vertex noise (Section 3.6);
   the default step can be noise dominated for the jet's integrals.
4. **Frozen topology.** A parameter whose step changes the runs at a station, or the
   region names at $s$, is refused; derivatives across a topology change are not
   defined.
5. **First order.** (R13.9) ignores curvature in $p$.
6. **Span laws are kept, not re-chosen.** With `span_interp="auto"` the choice of
   PCHIP or linear for a law depends on the knot values. `with_parameter` passes the
   nominal blade's choice per law to the blade at $p \pm h$ (bug log BG-117), so
   the derivative is of one law. A smooth law kept past the point where its moved
   knots fail the sampling check (R3.13) is built and reported in
   `span_sampling_reports`; a PCHIP law is not linear in its knots, so the
   Richardson estimate (R13.7) needs a smaller step there than for a linear field.

## 7. Verification

| Result | Check | Test |
|---|---|---|
| (R13.1), (R13.8) | chained jet derivatives equal central differences of rebuilt, refined blades; region derivatives add up and equal rebuilt blades; the two planes agree on a straight axis | `tests/blade/test_field_derivative.py::test_chained_derivatives_equal_finite_differences_of_rebuilt_blades`, `test_region_derivatives_add_up_and_equal_rebuilt_blades`, `test_the_two_planes_agree_on_a_straight_axis` |
| (R13.1) | a point derivative lies in the section plane | `test_a_point_derivative_is_in_the_section_plane` |
| (R13.3) | the skin mid-surface moves by half the skin thickness change | `test_the_skin_mid_surface_moves_by_half_the_skin_thickness_change` |
| (R13.3), (R13.7) | `normal_velocity` is the normal part of `point`, with its own error | `test_normal_velocity_is_the_normal_part_with_its_own_error` |
| (R13.6), (R13.7) | the estimate equals the central difference's error to 20 %; the extrapolated value is ten times better | `test_richardson_estimates_the_error_of_the_central_difference` |
| (R13.7) | a Richardson jet carries an error entry of its own shape | `test_a_richardson_jet_carries_an_error_of_the_same_shape` |
| (R13.9) | covariance is the Jacobian sandwich | `test_jet_covariance_is_the_jacobian_sandwich`, `test_region_covariance_is_the_jacobian_sandwich` |

```{figure} ../../examples/blade/30_design_derivatives/figures/design_derivatives.png
:alt: Richardson error estimates against the step for a wall's normal velocity, Ixx and the area of the jet; the node velocity of the shell mesh in the middle twist; the Karhunen-Loeve spectrum and the first mode on the skin
:width: 100%

**Figure R13.1.** (a) The Richardson estimate (R13.7) against the step: the normal
velocity of the suction cap in `twist[1]` and the jet's $I_{xx}$ in `chord[1]` fall by
four per halving (slope 2); the jet area's estimate does not, its derivative being in
the noise range of Section 3.6. (b) $|\mathrm{d}\mathbf{X}/\mathrm{d}p|$ of every shell
mesh node in `twist[1]` (R9.22). (c), (d) the Karhunen-Loeve spectrum of a 1 mm field
with a 0.5 m correlation length on the skin and its first mode (R9.25). Drawn by
`examples/blade/30_design_derivatives/design_derivatives.py`.
```

## 8. References

Finite-difference error and the choice of step are as in {cite:t}`nocedal2006`;
the extrapolation is {cite:t}`richardson1911`'s. Shape derivatives of section
properties are derived in [R7](R7_section_properties.md), Section 3.11, and the
mesh-node covariance in [R9](R9_shell_mesh.md), (R9.22).
