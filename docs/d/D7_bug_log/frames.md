# bug_log — coordinate_frames

**Audience: internal.** Maintainer notes; not part of the library manual.

↑ [`coordinate_frames`](../../u/U7_packages/frames.md)

## Role

Package debug log. Identifiers are `CF-nnn`. Cross-link
[D7 section log](section.md) (`SG-`) and
[D7 blade log](blade.md) (`BG-`) when a defect spans packages.

## Index

| ID | Title | Status |
|---|---|---|
| [CF-001](#cf-001) | No shared planar rotation harness for B-consuming packages | **Fixed** (2026-09-25) |
| [CF-002](#cf-002) | `transform_stiffness_B_to_Sprime` invented 1e-6 / 1e-12 EI | **Fixed** (2026-09-26) |
| [CF-003](#cf-003) | `transform_second_moments_S_to_B` wrong Ixy sign on `Ixx_B` | **Fixed** (2026-11-05) |
| [CF-004](#cf-004) | `transform_moments_S_to_B` / `B_to_S` rotate by the opposite twist to points and forces | **Fixed** (2026-11-22) |
| [CF-005](#cf-005) | Handedness of B left open (R1.15 $\pm$); no map for pseudo-vectors from the swapped Cartesian order | **Fixed** (2026-12-03) |
| [CF-006](#cf-006) | `so3_log` loses accuracy as 1/(pi - theta)^2 just outside its half-turn branch | **Fixed** (2026-12-18) |

---

<a id="cf-001"></a>
## CF-001 — No shared planar rotation harness for B-consuming packages

**Status:** Fixed — 2026-09-25
**Area:** `coordinate_frames/testing/invariance.py`

### Symptom
B-consuming packages each invented (or skipped) rotation checks. Three Stage 0
defects (SG-014, SG-015, SL-008) were chord-first code on B-frame input or an
adapter that mirrored without converting handedness.

### Evidence
Exactness programme item 2 survey: few package-local tests; no shared property
harness that rotates a section and requires topology / stiffness / loads to
transform correctly.

### Root cause
`coordinate_frames` owned the transforms but not a reusable invariance test
surface for consumers.

### Fix
`testing/invariance.py` exports `rotate_midlines_in_b`,
`assert_planar_pierce_rotates` and `assert_scalar_invariant_under_rotation`, all
gated on `FRAME_B` / `require_frame_tag`. Pinned by
`tests/test_frame_invariance_harness.py` on the thin-wall shear centre and `GJ`.

### Verification
`pytest …/coordinate_frames/tests/test_frame_invariance_harness.py` green.

---

<a id="cf-002"></a>
## CF-002 — Silent 1e-6 / 1e-12 EI invent in B→S′ transform

**Status:** Fixed — 2026-09-26
**Area:** `section_frames/stiffness.py`

### Symptom
`except Exception` on shoelace / polygon failure wrote `EI_edge_B = 1e-6` or
`I = 1e-12/E`; `n_points < 3` skipped or used pivot EI; negative centroid I was
clamped to `1e-12`. Missing `EI_edge_B` used `Ixx_S` as if it were `Ixx_B`.

### Fix
Raise with CF-002. Derive missing edge EI via `transform_second_moments_S_to_B`.
No 1e-12 clamp.

### Verification
`tests/test_cf002_sp001_exactness.py`

---

<a id="cf-003"></a>
## CF-003 — Wrong Ixy sign in `Ixx_B` / `Iyy_B` under twist

**Status:** Fixed — 2026-11-05
**Area:** `frames.tensors.inertia` (`transform_second_moments_S_to_B` /
`transform_second_moments_B_to_S`)

### Symptom
Rotating second moments S→B did not match integrating the outline after
`rotate_S_to_B`. `Ixx_B + Iyy_B` drifted with twist (trace not invariant).

### Evidence
`tests/frames/unit/test_second_moments_rotate_with_points.py` (added with the
fix): five twists on a NACA 2418 outline; tensor transform must agree with
shoelace on the rotated polygon, and `Ixx + Iyy` must match the S-frame sum.
Logged in `CHANGELOG.md` 0.4.0; missing from this package log until now.

### Root cause
Point rotation is \(X_B = c X_S + s Y_S\), \(Y_B = -s X_S + c Y_S\). Substituting
into \(I_{xx}=\int Y^2\) gives a **minus** \(2 I_{xy} s c\) term. The transform
used **plus** \(2 I_{xy} \sin\cos\) on `Ixx_B` (and the opposite error on
`Iyy_B`), so the product-moment contribution had the wrong sign.

### Fix
`Ixx_B = Ixx_S cos² + Iyy_S sin² − 2 Ixy_S sin cos` (and the matching `Iyy_B` /
`Ixy_B` forms) in `inertia.py`. Inverse `B→S` uses the same convention.
Commit `52aa320`.

### Verification
`pytest tests/frames/unit/test_second_moments_rotate_with_points.py` green;
`Ixx_B + Iyy_B ≈ Ixx_S + Iyy_S` at every twist in that suite.

---

<a id="cf-004"></a>
## CF-004 — Moment vectors rotate by the opposite twist to points and forces

**Status:** Fixed — 2026-11-22 (found the same day while deriving [R1](../../r/R1_frames.md))
**Area:** `frames.tensors.moments` (`transform_moments_B_to_S`,
`transform_moments_S_to_B`)

### Symptom
For a non-zero twist, `transform_moments_S_to_B` returns a different moment from the
one obtained by moving the loaded points to B with `rotate_S_to_B` and taking the
moments there. Points (`rotate_S_to_B`), forces (`transform_forces_S_to_B`) and
second moments (`transform_second_moments_S_to_B`) all agree with each other; the
moment transform agrees with them only if the sign of the twist is reversed.

### Evidence
Fifty axial forces \(F_z\) at random points in S, twist 20°. The in-plane moments
\(M_X=\sum Y F_z\), \(M_Y=-\sum X F_z\) computed in B after `rotate_S_to_B`:
\((M_{X_B}, M_{Y_B}) = (-1.2027, -7.6630)\). `transform_moments_S_to_B` with
`twist_deg=20`: \((4.0044, -6.6432)\). With `twist_deg=-20`: \((-1.2027, -7.6630)\),
equal to 1e-15. The derivation in R1, (R1.15)–(R1.16), gives
\(\mathbf{M}_B=\mathbf{Q}(\theta)\mathbf{M}_S\), the same rotation as points.

### Root cause (diagnosis)
The moment functions take their components in the order \((M_Y, M_X)\) but apply the
matrix written for \((X, Y)\) order. Swapping the components reverses the rotation,
\(\mathbf{P}\mathbf{Q}(\theta)\mathbf{P}=\mathbf{Q}(-\theta)\) (R1.10), the same trap
documented on `rotate_S_to_B_swapped_order`. The unit test
`tests/frames/unit/test_coordinate_force_transforms.py::test_matches_moment_transform`
asserts the force and moment transforms agree after passing `M_YB=V_XB`, which pins
the swapped behaviour rather than checking it against the point rotation.

### Fix
`transform_moments_B_to_S` now forms \((M_{X_S}, M_{Y_S}) = \mathbf{Q}(\theta)^{\mathsf{T}}(M_{X_B}, M_{Y_B})\)
with the components written out by name, so the sine terms change sign;
`transform_moments_S_to_B` inverts it. `transform_forces_B_to_S` no longer relies on
the old argument order: it passes \((V_Y, V_X)\) to the moment transform. Signatures
and argument order are unchanged; results change for any non-zero twist (breaking,
recorded in the changelog). No public sibling package calls these functions (checked
2026-11-22). Decided by the maintainer on 2026-11-22.

### Verification
`tests/frames/unit/test_moments_rotate_with_points.py`: moments taken from points
rotated by `rotate_S_to_B` equal `transform_moments_S_to_B` to 1e-12 at eight twists
from −90° to 90°, and B → S inverts it; a unit flapwise moment, force and point
rotate to the same vector. The force–moment agreement test now passes components in
the same \((X, Y)\) order.

---

<a id="cf-005"></a>
## CF-005 — Handedness of B left open; no pseudo-vector map from the swapped order

**Status:** Fixed — 2026-12-03 (found while consumers compared frames)
**Area:** `docs/r/R1_frames.md` (R1.15), `frames`

### Symptom
R1 wrote the in-plane moment as $M_X=\pm Y F_z$, "the sign fixed by the handedness",
without fixing the handedness. Cuts and meshes are built in $(x, y, z)$ with $x$
towards the TE, $y$ towards the suction side and $z$ towards the tip, which is
right-handed, while B lists the same axes as $(X, Y) = (y, x)$. Taken as a triad,
$(X_B, Y_B, Z)$ is then the mirror of $(x, y, z)$, so a consumer that swapped the
components of a moment or rotation from a cut or mesh into B got the wrong sign, and
consumers documented different frames for the same blade.

### Evidence
A cut of a NACA 4418 blade at $z = 4$ m: TE at $x = +1.11$ m, LE at $x = -0.48$ m,
suction skin at mean $y = +0.092$ m, pressure skin at $y = -0.054$ m. The unit test of
CF-004 already took moments by the right-handed rule in B
($M_X=\sum Y F_z$, $M_Y=-\sum X F_z$).

### Root cause (diagnosis)
The handedness was never stated, and the only map between the Cartesian order and B
was the in-plane swap $\mathbf{P}$ of (R1.8), which is right for points and forces
and wrong by a sign for pseudo-vectors.

### Fix
R1 states that B, S and S′ are right-handed (Section 2, item 10), fixes the sign of
(R1.15) to the one the code and tests use, names the Cartesian order (item 11) and
derives the three-dimensional maps (R1.27)–(R1.29). New
`frames.transform_vectors_swapped_to_B` and `transform_vectors_B_to_swapped`
(`pseudo=True` for moments and rotations) and the constant matrices
`SWAPPED_TO_B_VECTOR`, `SWAPPED_TO_B_PSEUDO` and `SWAPPED_TO_B_WRENCH`. No existing
function changes its results. Decision 0025.

### Verification
`tests/frames/unit/test_swapped_to_B.py`: moments by the right-handed cross product
in both orders differ by $-\mathbf{P}_3$ to 1e-12; the in-plane moments follow
(R1.15); the twist of `rotate_S_to_B` is $-\theta$ about $Z_B$ and $+\theta$ about
$z$ at five twists; the maps are their own inverse.

## CF-006 — `so3_log` loses accuracy as 1/(pi - theta)^2 just outside its half-turn branch

**Status:** Fixed — 2026-12-18 (found by example frames/03 the same day)
**Area:** `docs/r/R12_frames_rates.md` (R12.2, R12.3), `frames.so3_log`

### Symptom
`so3_exp(so3_log(R))` differs from `R` by about $2\times10^{-15}/(\pi - \theta)^2$ for
angles between $\pi - 10^{-3}$ and the half-turn branch at $\pi - 10^{-6}$: $2\times10^{-9}$
at $\pi - 10^{-3}$, $2\times10^{-7}$ at $\pi - 10^{-4}$, $2\times10^{-5}$ at
$\pi - 10^{-5}$ and $2\times10^{-3}$ at $\pi - 10^{-6}$, the branch's edge (200 random
axes each). Inside the branch it is about $10^{-7}$. Away
from $\pi$ the round trip is exact to $10^{-16}$.

### Evidence
`examples/frames/03_rotations_and_typed_tensors` (check 1). For one rotation at
$\pi - 10^{-5}$: $\theta$ from `arccos` is off by $2.3\times10^{-11}$ and
$\mathbf{v} = (\mathsf{R} - \mathsf{R}^{\mathsf T})^\vee$ is exact, yet the result is
off by $2\times10^{-5}$.

### Root cause (diagnosis)
(R12.2) divides $\mathbf{v}$ by $2\sin\theta$ with $\sin\theta$ evaluated from the
`arccos` angle. Near $\pi$ an error $\delta\theta \approx \epsilon/\sin\theta$ in that
angle makes $\sin\theta$ wrong by the relative amount $\epsilon/\sin^2\theta$. The
skew part already holds $2\sin\theta\,\mathbf{k}$ accurately.

### Fix
(R12.2) now takes $\sin\theta = |\mathbf{v}|/2$ and
$\theta = \operatorname{atan2}(|\mathbf{v}|/2, c)$, so the angle is exact to round-off
at every angle. Past a quarter turn ($c < 0$) the axis comes from the symmetric part,
$\tfrac12(\mathsf{R} + \mathsf{R}^{\mathsf T}) - c\mathsf{I} = (1 - c)\mathbf{k}\mathbf{k}^{\mathsf T}$
(R12.3), with $\mathbf{v}$ giving only its sign: $\mathbf{v}/|\mathbf{v}|$ is off by
$\epsilon/\sin\theta$ there. The old half-turn branch used $\tfrac12(\mathsf{R} + \mathsf{I})$,
whose skew part is $O(\sin\theta)$, and was the $10^{-7}$ inside the branch.

### Verification
`tests/blade/test_jet_rates.py::test_so3_log_is_exact_up_to_a_half_turn`: from
$\pi/2$ to $\pi - 10^{-12}$ the rotation vector and the round trip are exact to
$10^{-14}$ (50 random axes per angle). Example frames/03 asserts the round trip to
$10^{-12}$ at every angle; it is about $10^{-15}$.
