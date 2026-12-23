# bug_log — integration

**Audience: internal.** Maintainer notes; not part of the library manual.

↑ [`integration`](../../u/U7_packages/integration.md) · [R7](../../r/R7_section_properties.md)

## Role

Package debug log for `implicit_geometry_kernel.integration` (shoelace and quadtree
quadrature). Identifiers are `IN-nnn`. Cross-link
[D7 section log](section.md) (`SG-`),
[D7 blade log](blade.md) (`BG-`),
[D7 frames log](frames.md) (`CF-`) and
[D7 sdf log](sdf.md) (`SD-`) when a defect spans packages.

## Index

| ID | Title | Status |
|---|---|---|
| [IN-001](#in-001) | Quadtree interior leaves carry the wrong product moment | Fixed (#124) |
| [IN-002](#in-002) | The thin-wall integrals leave out the curvature of the wall across its thickness | Fixed (#PRNUM) |

## IN-001

**Symptom.** A circle of radius 0.2 centred at $(0.2, 0.1)$ has $I_{xy} = 0$ about
its centroid; the quadtree backend returns $-5.8\times10^{-4}$, against
$I_{xx} = 1.26\times10^{-3}$. Area, first moments, $I_{xx}$ and $I_{yy}$ converge as $h^2$; $I_{xy}$
does not converge to zero.

**Evidence.** Found while deriving [R7](../../r/R7_section_properties.md), (R7.9).
`examples/integration/02_property_quadrature` check 5 evaluates the leaf $[1, 2]^2$: $\int xy\,dA = 1.75$ against the exact 2.25; check 7
prints the circle case. Existing tests use sections centred on the origin or
symmetric about an axis, where the error cancels.

**Root cause.** `_rectangle_moments` and `_rectangle_moments_batch` in
`integration/quadtree/moments.py` evaluate
$A\,(x_0 y_0 + \tfrac12(x_0 y_1 + x_1 y_0) + x_1 y_1)/4$. The integral of $xy$ over a
rectangle factors, $\int_{x_0}^{x_1}x\,dx \int_{y_0}^{y_1}y\,dy$, so the exact value
is $A\,(x_0 + x_1)(y_0 + y_1)/4$ (R7.9): the cross terms carry weight 1, not
$\tfrac12$. The error is $-A\,(x_0 y_1 + x_1 y_0)/8$ per interior leaf, so it grows
with the distance of the section from the origin.

**Scope.** The quadtree backend and the residual labels (LE and TE inserts) that the
hybrid backend integrates with the quadtree. The hybrid wall properties use the
shoelace (R7.1)–(R7.6) and are not affected.

**Fix (#124).** Both functions evaluate $A\,(x_0 + x_1)(y_0 + y_1)/4$. The circle
now gives $I'_{xy} = -1.5\times10^{-16}$; `tests/integration/test_quadtree_quadrature.py`
checks one leaf against the factored integral and an off-axis circle against zero.

## IN-002

**Symptom.** A ring of radius $R$ and thickness $t$ has second moment
$\pi R^3 t + \pi R t^3/4$ about a diameter. `integration.thin_wall_tensors` returned
$\pi R^3 t + \pi R t^3/12$: of the $t^3$ part it had a third. `SectionJet.integrals()`
had the same gap on every curved wall, and `geometric_integrals` had no $t^3$ part
at all. On a NACA 2418 skin section at 4 mm, $I_{xx}$ of the jet was $3.9\times10^{-5}$
low against the exact regions; with spar caps and webs the missing term was hidden by
an error of the other sign at the caps' ends.

**Evidence.** Found while choosing one name for the three thin-wall integrals
(#462): the strip's area element is $(1 - q\kappa)\,\mathrm{d}q\,\mathrm{d}s$, and
the three implementations all used $\mathrm{d}q\,\mathrm{d}s$. Comparing the jet's
strips with the exact regions bin by bin along the chord showed the difference at
every skin vertex, and a second one where a cap ends on a web.

**Root cause.** Each implementation summed a strip's own second moment
$t^3/12$ along its normal (R7.18, the former R11.12) on top of the centre-line sum.
Both are parts of one integral (R7.24), whose third part,
$-\kappa t^3/12\,(\mathbf{r}\boldsymbol\nu^{\mathsf T} + \boldsymbol\nu\mathbf{r}^{\mathsf T})$,
is of the same order and on a ring twice the size. On a polygon that term is the
mitre at each corner: square-ended strips overlap inside the turn and leave a gap
outside it. The jet's layer strips were also square-ended where a cap ends on a
web's face and where a web ends on the skin's inner face, which are slanted.

**Scope.** `integration.thin_wall_tensors`, `SectionJet.integrals(eccentric=True)`
and whatever reads them (`BladeField.derivative`, `jet_covariance`).
`geometric_integrals` is a centre-line sum by its own statement.
`integrals(eccentric=False)`, the exact regions and the section properties are not
affected.

**Fix (#PRNUM).** One routine, `integration.thin_wall_integrals`, integrates (R7.24)
whole; straight strips are exact quadrilaterals between their end faces
(`strip_integrals`), mitred where they turn. `SectionCut.integrals()` and
`SectionJet.integrals()` call it. On six layouts at 4 mm skins the jet's $I_{xx}$ is
within $6\times10^{-6}$ of the exact regions; the trailing-edge wedge remains (R11
Limit 5). `tests/integration/test_thin_wall_integrals.py` checks the ring, a ring at
depth, a half ring's centroid and a square frame against closed forms.
