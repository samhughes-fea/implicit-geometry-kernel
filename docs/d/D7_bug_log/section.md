# bug_log — section_geometry

**Audience: internal.** Maintainer notes; not part of the library manual.

↑ [`docs index`](../../internal/section/modules/README.md) · [`section_geometry`](../../internal/section/modules/README.md)

## Role

Worker debug log for this package. Each entry records the **symptom** as
observed, the **evidence** that pinned it, the **root cause**, and — once
fixed — the **verification**. Entries stay in the log after they close, per
[`DOCUMENTATION_STANDARDS`](../D2_contributing/documentation_standards.md);
superseded conclusions are struck through or narrated rather than deleted,
because several of these were mis-attributed on first pass and the correction is
the useful part.

**Identifiers.** Entries here are `SG-nnn`, local to this package. Sibling logs
are [D7 blade log](blade.md) (`BG-nnn`) and
[D7 frames log](frames.md) (`CF-nnn`). Historical `BL-nnn`
ids in closed entries are from a retired repo-root log; they are not a live
numbering space.

The grid property backend's `IGK_REDISTANCE` faults (`section/properties/eval_cache.py`) are logged in
the blade log as [BG-321](blade.md#bg-321) and [BG-322](blade.md#bg-322).

**Reference case throughout:** NACA 2412, 1.0 m chord, 200 airfoil points,
6 mm skin / 14 mm spar cap / 8 mm shear web, layouts named by the
[system-type taxonomy](../../u/U10_blade_concepts/taxonomy.md) (`2D-F`, `5D-CN`, …).
Deviations are stated per entry.

## Index

| ID | Title | Status |
|---|---|---|
| [SG-001](#sg-001) | Box-cap (family **D**) midline loses its curvature during topology preparation | **Fixed** (twice — the first fix was a better guess and was superseded) |
| [SG-002](#sg-002) | Shear-web midline kinks at the foot during junction preparation | **Fixed** at the root (emit extent) |
| [SG-003](#sg-003) | Band-cap (**B**) and discrete-cap (**C**) ends are relocated onto the skin | **Fixed** (no relocation at all) |
| [SG-004](#sg-004) | Cap–web junction has no shared node at a cap **end** | **Fixed** at emit |
| [SG-005](#sg-005) | Interior cap–web T-junctions have a node on the **cap** side only | **Fixed** — one solved crossing inserted into both strips |
| [SG-006](#sg-006) | `centerline_mesh` still draws the bounding-box filter SG-001 deleted | **Fixed** — plot mirrors the resampler; the constant is gone |
| [SG-007](#sg-007) | Absolute merge / coincide floors leave a 0.89 µm cap-node residual | **Fixed** — arc-fraction merge; coincide tol 1 nm |
| [SG-008](#sg-008) | Airfoil polygonisation is the package's real exactness floor, and is un-budgeted | **Closed** — polygon *is* the section; documented |
| [SG-009](#sg-009) | Junction detection reads sampled polylines, so exactness fights detectability | **Fixed** — post-resample web-axis × final-cap solve |
| [SG-010](#sg-010) | The surface dividing suction from pressure spar caps is a 33-point polyline | **Fixed** — `n_samples` derived from a 1 µm solid-clip budget |
| [SG-011](#sg-011) | Family-D continuous-box spar caps leave a bay gap against flapwise webs under twist | **Fixed** — CapWall flapwise strip + `c_station` SoT |
| [SG-012](#sg-012) | Constructive CapWall solids split suction/pressure on `y=0`, not cavity midline | **Fixed** — store `camber_xy` on CapWall recipes |
| [SG-013](#sg-013) | Family-C (and B) pads recenter onto `argmax(depth)` instead of the web / band center | **Fixed** — `extent_anchor="band_center"` symmetric half-width |
| [SG-014](#sg-014) | Cell wall loops pair the wrong web ends on B-frame sections and carry no wall membership; every consumer re-guesses it | **Fixed** — loops are faces of the labelled wall graph and carry `wall_labels` |
| [SG-015](#sg-015) | Closed-ring suction/pressure split and the side fallback read chord-first coordinates on B-frame strips | **Fixed** — transposed at the call; side from `X_B` |
| [SG-016](#sg-016) | 50 package tests fail at HEAD (`SparCap._camber_surface`, g-row hardening) | **Fixed** — wrap copies `_camber_surface`; barrel / comment gates cleared |
| [SG-017](#sg-017) | Caps are built from the skin but their bond to it is never emitted | **Fixed** — `bond_caps_to_skin` pairs every cap vertex with the skin; `ShellMidlineStrip.bonds` |
| [SG-018](#sg-018) | Residual nearest / argmin sites vs standing invariant (Exactness item 6 follow-on) | **Classified** (0.9.6) — all 51 sites; one defect fixed (SG-034), three relocating snaps fixed (SG-035) |
| [SG-019](#sg-019) | Family-C constructive cap union omitted pad 0 (canonical label) so hybrid area was half the SDF | **Fixed** — `v0.8.1` union then `v0.8.2` indexed-only after SG-027 |
| [SG-020](#sg-020) | Closed architecture programme still read as open work in maintainer docs | **Fixed** — status table, Shapely/CAD/mesh wording, standing-work list |
| [SG-021](#sg-021) | Gallery scripts still constructed `MultiCellSection` instead of `SectionGeometry` | **Fixed** — `_assemble.assemble_host`; insert demo kept as host extra |
| [SG-022](#sg-022) | windIO chord windows placed as a pitch-centred half-width pad | **Fixed** — `chord_window` interval + deepest clamp |
| [SG-023](#sg-023) | Plots under `src/` tripped Shapely gateway and mypy on 3.11 | **Fixed** — exclude `plotting/` from those gates |
| [SG-024](#sg-024) | Layout catalogue 4×4 only placed `0A` / `0B` | **Fixed** |
| [SG-025](#sg-025) | Catalogue example called `cut.layout.key` on a string | **Fixed** |
| [SG-026](#sg-026) | Contract example swapped xy per strip and broke webs | **Fixed** |
| [SG-027](#sg-027) | Family-C pad `*_0` treated as a distinct merge key from the unindexed canonical pad | **Fixed** — `v0.8.2` index-0 only; no unindexed sibling |
| [SG-028](#sg-028) | `AirfoilSDF.from_naca` via `Airfoil.naca4` broke sdf↔blade and vertex counts | **Fixed** — shared `naca_four_digit_vertices` |
| [SG-029](#sg-029) | A spar cap was silently dropped from the skin loop at a concave skin vertex | **Fixed** — shared feet spread by cap arc length |
| [SG-030](#sg-030) | The skin mid-line folds back on itself at a blunt trailing edge (IEA 15 ~16 % span) | **Fixed** — wrap corners are the thickness-aligned run |
| [SG-031](#sg-031) | A max-gauge rebuild with web_y frozen at the floor skin could not place a web foot | **Fixed** — fast check before the foot search; the raise stays and says how to re-resolve |
| [SG-032](#sg-032) | `classify_trailing_edge` called a twisted flatback sharp | **Fixed** — frame-free test on convex-hull corners |
| [SG-033](#sg-033) | A section twisted exactly 90 degrees cannot place its web feet | **Fixed** (0.9.6) — flapwise webs within 1° of the chord raise `InfeasibleSectionGeometry` |
| [SG-034](#sg-034) | Station key points took LE and TE as the smallest and largest blade-frame x | **Fixed** (0.9.6) — chord fraction in the section frame |
| [SG-035](#sg-035) | Web ends snapped to the nearest skin vertex with no tolerance | **Fixed** (0.9.6) — feet built on the skin; the snaps are coincidence checks that raise |
| [SG-036](#sg-036) | `section_properties_S` on a MultiPolygon lost each part's offset from the combined centroid | **Fixed** (0.9.6) — parts' origin moments add |
| [SG-037](#sg-037) | The OML offset read each tangent from points it had already moved | **Fixed** (0.9.6) — tangents from the unmoved mid-line |
| [SG-038](#sg-038) | `resolve_web_anchors` pads its probe window by 5 % of the chord, so shallow cavities that exist are dropped | **Fixed** (#124) |
| [SG-039](#sg-039) | The cap run-out gate keeps a 2 mm void where the clamp keeps max(1 mm, 0.15 d), and its `h_local` is undefined | **Fixed** (#124) |
| [SG-040](#sg-040) | Web anchors are resolved at the given skin but built at the floored skin; a skin under 1.25 mm raises | **Fixed** (#124) |
| [SG-041](#sg-041) | The run-out gate tests a fixed band at 0.5c and pads at 0.04c, not the band and pads the build uses | **Fixed** (#124) |
| [SG-042](#sg-042) | The skin under a spar cap took the cap's own vertices, leaving sliver segments down to 41 µm | **Fixed** (#227) |
| [SG-043](#sg-043) | A spar cap's bond spills 0.52 mm onto the skin panel past the aft web foot | **Open** (#242) |
| [SG-044](#sg-044) | Flapwise end-bay cores took the wrong side of their web and double-counted the middle bays | **Fixed** (#285) |
| [SG-045](#sg-045) | Twisted spar-cap and core polygons self-intersect: the GEOS validity check always said valid | **Fixed** (#286) |
| [SG-046](#sg-046) | `ensure_polygon` swallowed every error around `make_valid`, including an `AttributeError` on collections | **Fixed** (#391) |
| [SG-047](#sg-047) | A web foot beside a skin vertex leaves a wall segment 5 nm long | **Fixed** (#564) |
| [SG-051](#sg-051) | A per-web cap pad trimmed near the trailing edge changes its width in steps along the blade | **Fixed** |
| [SG-048](#sg-048) | A cap centred on the thickest point moves back and forth along a tapering blade | **Fixed** |
| [SG-050](#sg-050) | A cap window from chord fractions leans off its fractions on a twisted section with flapwise webs | **Fixed** (#571) |
| [SG-049](#sg-049) | The cap fitting never returns where the caps stop fitting exactly at a web's centre | **Fixed** (#574) |

## Standing invariant (established 2026-08-30)

**A wall must emit its mid-surface at its true extent, so junctions
coincide by construction. Topology splits and indexes; it never relocates.**

SG-001 through SG-004 were one failure of this: a strip emitted short or in the
wrong place forces the topology pass to move it, moving it requires guessing a
direction or a tolerance, and each guess is a bug waiting to happen. The
heuristics that exist only to support relocation are the surface area for that
class of bug. Status after applying the invariant to both paths:

| Heuristic | Was | Now |
|---|---|---|
| web foot ← `point_to_open_polyline_nearest` | relocated the foot | **relocation gone** — web emits to the skin mid-surface; the call survives in `split_skin_at_junctions` but only to read an arc length |
| cap end ← `point_to_open_polyline_nearest` + `_CAP_ENDPOINT_ON_WEB_TOL_M` | relocated free ends onto the skin | **gone** — caps pass through `skin_split` untouched, and the constant and its last consumer have since been deleted (SG-004) |
| cap **end** ↔ web node ← mesher `ENDPOINT_TOL_FRAC` (6 mm at 1 m chord) | junction conformed on ~4 mm of margin | **gone** — web emits a vertex at each cap-end junction, coincident to 0.000 µm |
| cap **interior** ↔ web node ← mesher `ENDPOINT_TOL_FRAC` | junction conformed on ~4 mm of margin | **gone** — one solved axis×cap crossing inserted into both strips (SG-005, detection primitive SG-009) |
| cap resample ← `_SKIN_RAY_CAP_BBOX_MARGIN_M` | proximity box with a fixed margin | **gone** — skin vertices selected by declared suction/pressure side, in the resampler and in the plot that draws it; the constant is deleted (SG-001, SG-006) |

The merge tolerance that decides when two skin cuts are one cut is *indexing*,
not relocation, so it stays — but it is now derived from the arc being split
(`_MERGE_S_TOL_FRAC` × half-ring length) instead of being absolute. It was the
only tolerance in the junction path that did not scale: headroom against the
minimum web spacing (`min_web_gap_frac`, 2 % of chord) fell 200x → 48x → 10x
from a 1.0 m to a 0.05 m chord, and is now constant at ~200x. Behaviour at the
1 m reference chord is unchanged (99.93 µm vs the old fixed 100 µm).

### What a grep still finds (verified 2026-09-26, Exactness item 6 follow-on)

The tables above are about *relocation*, not about whether a symbol appears.
This section covers the **whole package plus its downstream callers**, including
`tests/` and `visualisation/` — unlike the tolerance audit below, which excludes
them. Nothing in this list is a defect except where noted, so do not "clean
them up" without reading the linked entry first. Full classification: [SG-018](#sg-018).

`point_to_open_polyline_nearest` — 4 live sites:

| Site | Still there because |
|---|---|
| `midlines/ring_geometry.py` | definition. |
| `midlines/skin_split.py`, in `split_skin_at_junctions` | **indexing only.** The web foot is already the junction; this reads the arc length at which to split the skin. It no longer writes to `arr[row]`. See SG-002. |
| `topology/shell_strip_topology.py` | re-export plus a `_point_to_open_polyline_nearest` compatibility alias. No call. |
| `examples/demos/section/shell_junction_topology_demo.py`, `examples/demos/section/topology_twist_stability_demo.py` | **measurement.** Both demos use it to *report* junction gaps, which is what produced the numbers in SG-002 and SG-005. |

It is **gone** from `topology/cap_web_junctions.py` and from `section_mesh`'s
`centerline_mesh.py`, neither of which imports it any more.

Other production `argmin` / nearest (2026-09-26): `cell_wall_loop_builders._node_of`
is a 1 nm coincidence **raise**; `cap_skin_bonds._foot` constructs SG-017 bonds
(does not relocate); LE `argmin` on `X_B` identifies the polygon LE vertex;
`nearest_on_closed_polyline*` is defined with **no** production callers in this
package. SDF primitive "nearest" is field math, not strip membership.

`_SKIN_RAY_CAP_BBOX_MARGIN_M` — **no live sites.** Deleted with SG-006; the only
surviving mention is a historical sentence in
`tests/test_cap_skin_ray_resample_fidelity.py`.

Deleted during the 2026-08-30 cleanup, 0 references each: `_CAP_ENDPOINT_ON_WEB_TOL_M`,
`_MERGE_S_TOL_M`, `_axis_polyline_crossing_nearest`, `required_cap_bbox_margin_m`,
`_SKIN_RAY_BBOX_MARGIN_SAFETY`, `_SKIN_RAY_CAP_BBOX_MARGIN_M`,
`ShellStripTopologySpec.skin_ray_cap_bbox_margin_m`, and the
`skin_ray_cap_bbox_margin_m` parameter of `shell_mesh_inputs_from_section`.

**Resolution / architecture (2026-08-30 follow-up):** SG-008 closed as
documentation — the discrete airfoil polygon *is* the section. SG-010 budgets
the solids camber clip under that contract. SG-007 drops the absolute merge
floor and tightens `vertex_coincide_tol_m` to 1 nm (the 0.89 µm residual was the
coincide guard skipping a true crossing next to a resampled vertex). SG-009 is
**Fixed**: interiors are solved post-resample as web axis × final cap
(`intersect_web_axis_open_polyline_2d`); cap ends stay at emit.

### One offset operator (hardened 2026-08-30)

Everything above rests on loci at different depths being **parallel by
construction**: the skin mid-surface at `t/2`, the inner cavity at `t`, the cap
slab at `t + h`, the cap mid-surface at `t + h/2`. That holds only while every
one of them comes from the same offset settings — a mitre join is the exact
equidistant point for a locally-convex ring, so interpolation along an offset
polyline stays on the locus, which a different join style would not give.

`buffer(-d, quad_segs=16, join_style=2, mitre_limit=5.0)` used to be hand-written
at **10 sites across 5 files**, so that contract was enforced by copy-paste: one
literal drifting would silently un-parallel two loci and reproduce the SG-001 /
SG-003 class with nothing to catch it. All ten now go through
`constructive/helpers.py::offset_polygon_inward`, which owns the three settings
as private constants. Verified separately that `mitre_limit = 5.0` never falls
back to a bevel (identical geometry against `mitre_limit = 1e6`) across
`n_points` 200/400, chords 1.0 / 0.241 m and depths 0.72–40 mm, so the limit is
not a hidden exactness cliff.

SG-001 through SG-004 were all found while building
`examples/demos/section/` (geometry-to-mesh fly-through is not ported; teaching `05` is the handoff twin),
which draws raw emit and junction-prepared strips side by side at a junction
zoom — the two forms are hard to compare any other way.

## Tolerance audit (2026-08-30)

Sweep of every tolerance-like constant and inline numeric comparison in the
package (**excluding** `tests/` and `visualisation/`), classified by what the
number stands in for. A tolerance is only a defect when it substitutes for a
quantity that is knowable exactly.

**(a) Substituting for a known exact answer — the bug class.**

| Site | Verdict |
|---|---|
| `_SKIN_RAY_CAP_BBOX_MARGIN_M` proximity box | fixed — declared surface side (SG-001) |
| `_CAP_ENDPOINT_ON_WEB_TOL_M` deciding whether to relocate a cap end | fixed, then **deleted** — nothing relocates, so nothing decides (SG-003, SG-004) |
| web foot ← nearest-point projection | fixed — emit extent corrected (SG-002) |
| cap↔web node ← mesher `ENDPOINT_TOL_FRAC` | fixed — cap **ends** at emit (SG-004), cap **interiors** from one solved crossing (SG-005) |
| `_CAP_WEB_JUNCTION_MERGE_ARC_M` / 1 µm `vertex_coincide_tol_m` deciding a crossing is already noded | **fixed** — merge is arc-fraction; coincide default is 1 nm (SG-007) |

**(b) Correctly scaled design rules — not numerical tolerances at all.**

`min_web_gap_frac = 0.02` (webs closer than 2 % of chord collapse into one) and
`min_cavity_depth_m` are structural policy, chord-relative, and belong where
they are.

**(c) Legitimate numerics — correct as they stand.**

- `inner_y_at_x`: 240 samples + 10 bisections to locate inner-skin crossings.
  A polygon-offset crossing has no closed form, so root-finding *is* the exact
  answer available. Convergence, not classification.
- `abs(twist) > 1e-10`, `area > 1e-16`, `1e-9` ring-closure checks,
  `_MIN_SEGMENT_LENGTH_M = 1e-12`, `_SKIN_RAY_T_MIN_M = 1e-9` — floating-point
  is-zero and degenerate-geometry guards.
- `vertex_coincide_tol_m` in `insert_cap_web_interior_junctions` — asks whether a
  strip already has the node. Default was 1 µm and masked SG-007; now 1 nm so it
  is de-duplication of floating-point repeats, not classification of nearby
  geometry.

`_CAP_WEB_JUNCTION_MERGE_ARC_M` was listed here on the same grounds until SG-007
showed it is not: its absolute floor decides that two distinct crossings are one,
which *is* classification. Moved to (a), then fixed by deleting the absolute
floor the same way `_MERGE_S_TOL_M` was removed.

**(d) Scale-dependent but safe — fixed anyway.**

The skin-cut merge tolerance was the only one in the junction path expressed in
absolute metres while everything around it was chord-relative. It is now
`_MERGE_S_TOL_FRAC` × arc length. The absolute `_MERGE_S_TOL_M` constant that
used to sit beside it had no consumers once the derived form landed and has been
deleted; a caller that needs an absolute value still passes `merge_s_tol_m`
explicitly to `split_skin_at_junctions`.

### Cleared by measurement (2026-08-30)

Candidates that looked like sampling error and are not. Recorded so they are not
re-investigated: refining any of these buys nothing.

| Candidate | Measured |
|---|---|
| Cap midline sampling, `n_cap_samples = 80` | **0.00 µm** against a 5000-sample reference (`2D-F` suction cap). The loci are polygon offsets — piecewise linear — and interpolation along a segment stays on the locus, so `n` sets node density, not fidelity. Likewise `n_web_samples = 20` on a straight axis. |
| `inner_y_at_x`, 240 samples + 10 bisections | **<0.005 µm** against 20000 samples / 60 bisections, at x/c = 0.15–0.70. φ is piecewise linear along a vertical line, so the linear interpolation already *is* the exact crossing. |
| `inner_y_at_xs(..., bisection_iters=0)` in `cap_feasibility_clamp` | **0.00 µm** against 60 iterations at the same stations, for the same reason. The shortcut costs nothing, and its comment's "feasibility only needs clamp accuracy" caveat is unnecessary. |
| `mitre_limit = 5.0` silent bevel fallback | **Never triggers** — see "One offset operator" above. |
| Section-properties backend | Defaults to `hybrid`, i.e. constructive polygons integrated by shoelace, which is exact for a polygon, with the quadtree as cross-check. Area parity against dense-grid SDF occupancy is already instrumented in `docs/reports/DUAL_REP_ACCEPTANCE.md`. |

### The trap this class hides

Making one side of a junction exact can break the *other* side's detection.
Placing a web vertex precisely on a cap turns a polyline×polyline crossing into
a tangency, and `intersect_open_polylines_2d` then finds nothing. SG-005 records
the measured swap on `4D-F`: web gap 1570 µm → 0, cap gap 0 → 1056 µm. Junction
exactness has to be established for both participants in the same pass, from one
solved crossing, after both polylines are final. SG-009 removes the class of
trap for *detection* by solving interiors from the web axis rather than from
polyline×polyline crossings; the shared-node insert rule from SG-005 remains.

---

## SG-001

**Box-cap (family D) midline loses its curvature during topology preparation**

**Status:** Fixed — twice; the first fix was a better guess and was superseded
**Found:** 2026-08-30
**Area:** `midlines/cap_skin_ray_resample.py`

### Symptom

The family-**D** box-cap midline loses its curvature between the raw emit and
the junction-prepared strip. The mesh built on it is wrong, not just the picture.

### Evidence

`2D-F`, 6 mm skin / 14 mm cap: the cap goes 105 → **8** points, sagitta
10.139 → **6.121 mm**, and the middle ~80 % of the cap becomes one straight
chord. Mesh nodes sit **5.968 mm** off the true cap midline — **43 % of cap
thickness**. Refining does not help; the elements subdivide the wrong chord.
Only **6 of 24** skin vertices above the cap survive the bbox pre-filter, all
clustered at the cap ends.

### Root cause

`cap_skin_ray_resample.py` rejected skin vertices outside the cap bounding box
plus a **fixed** `_SKIN_RAY_CAP_BBOX_MARGIN_M = 5 mm`, but the skin midline sits
`(skin_t + cap_t)/2` from the cap midline — 10.0 mm at these gauges. The margin
was narrower than the thing it was filtering, so the rays had almost no origins.
Margin sweep: 5 mm → 8 pts / 5.971 mm error; 10 mm → 25 pts / 0.071 mm;
12 mm → 26 pts / 0.002 mm.

### Verification

First fixed by deriving the margin per cap from its own gauge
(`required_cap_bbox_margin_m` = `1.25 × (cap_t + skin_t)/2`): `2D-F` 26 pts,
sagitta 10.139 mm exact, mesh node error **0.0012 mm**.

That was a better *guess*, so it was superseded: the bounding box is gone
entirely, and cap resampling now selects skin vertices by the strips' **declared**
suction/pressure side. `required_cap_bbox_margin_m` and
`_SKIN_RAY_BBOX_MARGIN_SAFETY` have been deleted (0 references).

Pinned by `tests/test_cap_skin_ray_resample_fidelity.py`, which asserts the
*outcome* (prepared cap tracks raw cap) rather than the mechanism, and so
survived the rework unaltered.

### Cleanup, 2026-08-30

`ShellStripTopologySpec.skin_ray_cap_bbox_margin_m` and the matching
`shell_mesh_inputs_from_section(..., skin_ray_cap_bbox_margin_m=...)` parameter
outlived the mechanism they configured. `build_shell_strip_topology` never read
the field, so a caller could set the margin and get silence — the field's own
docstring admitted this, but the handoff signature did not. Both deleted; no
caller passed either. `_SKIN_RAY_CAP_BBOX_MARGIN_M` itself outlived them by one
consumer, a plot, and went with SG-006.

---

## SG-002

**Shear-web midline kinks at the foot during junction preparation**

**Status:** Fixed at the root (emit extent)
**Found:** 2026-08-30
**Area:** `sections/components/shear_web.py` — `ShearWeb.midline_polyline`

### Symptom

The projected segment that reaches the skin is not parallel to the rest of the
web.

### Evidence

The raw web is a capsule axis, straight to **0.000 µm**. After preparation the
last segment leans **1.03–3.43°** off the web axis at zero twist and
**3.92–8.45°** at 15° twist, putting the junction node **0.14–1.19 mm** off the
web axis on an 8 mm web (~15 % of web thickness).

Controls: a symmetric NACA 0012 gives identical error at both ends of a web
(2.14° / 0.297 mm), and `2D-F` ≡ `2D-CN` at zero twist, where flapwise and
chord-normal coincide.

### Root cause

**An emit-extent error, not a topology error.** `ShearWeb.midline_polyline`
interpolated between the two **inner-mould-line anchors** — the right locus for
building the *solid*, but half a skin gauge short of where the web's
**mid-surface** ends. Measured: the anchor sits at exactly 0.000 mm from the IML
and −3.000 mm from the skin mid-surface on a 6 mm gauge.

Because the strip arrived short, `split_skin_at_junctions` had to **relocate**
the foot, and relocating requires guessing a direction. It guessed perpendicular
to the skin (`point_to_open_polyline_nearest`), which equals the web axis only at
exactly 90° — never on a cambered or twisted section.

### Verification

`ShearWeb.midline_polyline` now emits the web mid-surface out to the skin
mid-surface, solving for the step along the web axis (`half_gauge / cos θ`;
measured 3.037–3.042 mm for a 3.000 mm half gauge, θ ≈ 9.6°) rather than
assuming it.

Raw web endpoints now land on the skin mid-surface to **0.000 µm** before any
topology pass, so `split_skin_at_junctions` no longer moves them: it only
*indexes*, finding the arc length at which to split the skin. Measured across
`2D-F`/`5D-F`/`3D-CN` at 0–15° twist: topology relocation **0.00 µm**,
foot-to-skin-node **0.00 µm**, kink **0.0000°**.

Pinned by `tests/test_web_foot_axis_snap.py` — 40 cases
(`test_prepared_web_stays_straight`, 5 layouts × 2 twists × 3 airfoils, plus
`test_web_foot_lands_exactly_on_a_skin_node`, 5 layouts × 2 twists).

~~An earlier fix made topology's *guess* correct, by intersecting the web axis
with the skin instead of projecting perpendicular to it.~~ Superseded by the
above: it removed the symptom, not the need to guess.

### Follow-on, 2026-09-27 (WP6 tip mono)

Confirmatory 2D-F e2e crashed on tip mono_after_redispatch: frozen thin-skin
`web_y` + raised skin (~7 mm) + tip twist made `flapwise_web_sframe_inputs` miss
B-frame IML intercepts and **rotate** the stale anchors; emit then returned a
blind `origin + t/2` foot (~3.5 mm off mid — SG-002 in `build_cell_wall_loops`).

Fix: refuse the rotate fallback (`InfeasibleSectionGeometry`); harden
`_extend_to_skin_mid_surface` (longer oracle / bidirectional SDF; no blind
offset); mono gauge projection keeps prior gauges when raise is infeasible.
Pinned by `test_tip_absolute_2a_f_loops_build_under_twist`,
`test_tip_fractional_2a_f_loops_build_under_twist`, and
`test_stale_frozen_web_y_under_twist_raises_infeasible_not_blind_foot_gap`.

### Cleanup, 2026-08-30

The superseded fix left its implementation behind —
`_axis_polyline_crossing_nearest` in `midlines/skin_split.py`, 45 lines,
defined and never called. Deleted. Its docstring was the clearest statement in
the package of *why* perpendicular projection is wrong, so that reasoning has
been folded into this entry rather than lost with it.

---

## SG-003

**Band-cap (B) and discrete-cap (C) ends are relocated onto the skin**

**Status:** Fixed — no relocation at all
**Found:** 2026-08-30
**Area:** `midlines/skin_split.py` — `split_skin_at_junctions`

### Symptom

Family-**B** and family-**C** cap midlines are displaced and their arc length
inflates during topology preparation. **Not** the same defect as SG-001 —
widening the bbox margin changes nothing here.

### Evidence

`2B-F` suction cap: `split_skin_at_junctions` moves the first point
`X_B 0.06373 → 0.07371` (**+9.98 mm**) and the last `0.06611 → 0.07611`
(**+10.0 mm**); arc **100.05 → 117.67 mm (+17.6 %)**. `2C-F` the same
(81.12 → 99.16 mm). `2D-F` is untouched (105 pts, arc identical).

Displacement ≈ `(skin_t + cap_t)/2` — the cap end is landing **on the skin
midline**. Ray-resample counters confirm it is not the margin: raising it
5 → 25 mm lifts `bbox_pass` 7 → 11 but `ray_hit` stays pinned at **7**, and the
endpoint move happens before the resampler runs. Residual error vs the raw cap
5.6–9.5 mm across gauges, unchanged by margin.

### Root cause

For each cap endpoint, if it was not within `_CAP_ENDPOINT_ON_WEB_TOL_M` of a
web polyline, the code snapped it onto the **nearest skin midline**. Family-D box
caps terminate on webs, so `on_web` was true and they were skipped — which is why
D never showed this. Families B and C terminate mid-bay with free ends, so both
ends got dragged ~`(skin_t + cap_t)/2` outward onto the skin, adding two diagonal
hooks. A free cap end should stay on the cap's own mid-surface; the snap is only
meaningful when the end really is at a junction.

### Verification

The answer was *no relocation at all*. Measurement settled it: a family-D cap end
is already at **0.000 mm** from the web mid-surface, and a B/C free end is
**38.6–148.6 mm** from the nearest web across 0–15° twist. The two populations
are four orders of magnitude apart, so there was never a tolerance to tune — only
a decision not to move anything.

`split_skin_at_junctions` now passes caps through untouched. Cap endpoint
displacement **10 mm → 0.0000 mm**, arc-length inflation **+17.6 % → 0.00 %**,
and B/C cap fidelity vs the raw curve **3.7–9.5 mm → 0.0000–0.0017 mm**.

B and C are now covered by `tests/test_cap_skin_ray_resample_fidelity.py`, which
also pins the invariant directly (`test_topology_never_relocates_a_cap_endpoint`).

Note that the SG-002 fix did **not** transfer: a cap end runs **0.00–0.95° from
parallel** to the skin, so "extend along its own axis to meet the skin" is
undefined for a cap — same call site, opposite correct answer.

---

## SG-004

**Cap–web junction has no shared node at a cap end**

**Status:** Fixed at emit
**Found:** 2026-08-30
**Area:** `midlines/shell_midline_export.py`

### Symptom

The cap end sat on the web mid-surface but between two web vertices. Latent, not
a live defect — output was correct.

### Evidence

Cap end to web **mid-surface** 0.000 mm, but to the nearest web **node**
0.624 mm (`2D-F`), 0.958 mm (`5D-CN`), **1.880 mm** (`3D-F`). The junction held
together only because `section_mesh` clusters endpoints within
`ENDPOINT_TOL_FRAC = 0.006` — **6 mm on a 1 m chord** — leaving `3D-F`
conforming on **4.1 mm of margin**, in a tolerance that scales with *chord*, not
with mesh density. Refining the web, shrinking the chord or raising the web count
erodes it silently, with no error raised.

### Root cause

The web is sampled independently of the caps, so nothing put a vertex where a cap
lands on it. `insert_cap_web_interior_junctions` patched this after the fact,
using `point_to_open_polyline_nearest` a fourth time.

### Verification

`midlines/shell_midline_export.py` (`_insert_web_cap_junction_nodes`) now inserts
a vertex into each web where a cap mid-surface meets it, at emit, where both are
in hand. Exact: a web midline is straight and the cap end already lies on it, so
the inserted vertex changes no geometry. Cap-end-to-web-node
**0.62–1.88 mm → 0.000 µm** across `2D-F`/`2D-CN`/`3D-F`/`4D-F`/`5D-CN`. The
on-axis membership test is a tolerance but not a fragile one — it separates
0.000 mm from 38.6–148.6 mm.

Only the **web** gets nodes at emit. Inserting into the cap there would be undone
by `resample_cap_interiors_from_skin_rays`, which rebuilds the cap interior
afterwards.

### Cleanup, 2026-08-30

Fixing the web side at emit made the cap side of the same junction unreachable.
`insert_cap_web_interior_junctions` carried a cap-endpoint-on-web branch that
inserted the nearest web-midline point for any cap end within
`_CAP_ENDPOINT_ON_WEB_TOL_M` of a web. Both of its guards now always reject:

- a family-D cap end is coincident with a web node to 0.000 µm, so the
  `vertex_coincide_tol_m = 1e-6` guard skips it;
- a family-B/C free end is 38.6–148.6 mm from the nearest web, so the
  `> _CAP_ENDPOINT_ON_WEB_TOL_M` guard skips it.

Confirmed by disabling the branch and diffing strip arrays across **108
configurations** (12 layouts × 3 twists {0°, 15°, a steep root twist} × 3 chords
{1.0 m, a root chord, a tip chord}): **byte-identical output, 0 strips differing**. The
branch and `_CAP_ENDPOINT_ON_WEB_TOL_M` are deleted, and
`cap_web_junctions.py` no longer imports `point_to_open_polyline_nearest`.

This is worth knowing before attacking SG-005: the earlier revision of this log
identified the deleted branch as SG-005's code, which it never was. SG-005 lives
in the **interior segment-intersection** path at the top of the same function.

**Follow-up worth checking:** three `section_shell_fea` cap-tie tests moved from
xfail to xpass (`test_untied_cap_s_and_q_diverge`,
`test_untied_cap_fi_diverges_so_the_test_discriminates`,
`test_connected_components_converge_regardless_of_cap_ties`), all tagged
BL-014 in the repo-root log. They are
`strict=False` and documented as execution-context dependent. That is a signal
to run the **BL-014 triage track** (isolation-vs-suite polluter hunt — see
BL-014 triage), not a claim the
tied-web Hashin FE defect is resolved.

---

## SG-005

**Interior cap–web T-junctions have a node on the cap side only**

**Status:** Fixed
**Found:** 2026-08-30
**Area:** `topology/cap_web_junctions.py` — `insert_cap_web_interior_junctions`

### Symptom

Where a web crosses a cap's **middle** rather than its end, only the cap carries
a node at the crossing.

### Evidence

Exact web-axis × cap-polyline crossings, measured after the full topology pass:

| Layout | Interior crossings | Cap-node gap | **Web-node gap** |
|---|---|---|---|
| `3D-F` | 2 | 0.0 µm | **481.8 µm** |
| `2C-F` | 2 | 0.0 µm | **624.0 µm** |
| `4D-F` | 4 | 0.0 µm | **1569.6 µm** |
| `5D-CN` | 6 | 0.0 µm | **1949.4 µm** |

Widened later to 9 layouts × 3 twists × 3 chords (81 configurations, 789 interior
crossings), the worst web-node gap was **4539.1 µm** — more than twice the worst
in the table above, which had sampled only the 1 m chord.

Conforming only through `section_mesh`'s `ENDPOINT_TOL_FRAC` (6 mm at 1 m
chord) — **4.05 mm of margin at worst**, in a chord-scaled tolerance. Affects
layouts where a web crosses a cap interior: family D with 3 or more webs, and
family C.

### Root cause

Webs and caps are sampled independently. `insert_cap_web_interior_junctions`
closes the cap side by intersecting the two polylines — verified: it inserts
exactly one cap vertex per interior crossing (`3D-F` +1 per cap, `4D-F` +2,
`5D-CN` +3, `2C-F` +1 per cap, `2B-F` +0, which has no interior crossings). But
nothing puts the matching node on the web.

### Why the obvious fix fails

An attempt to insert the web node at emit — alongside the cap-*end* junctions,
which `_insert_web_cap_junction_nodes` does fix — **made it worse and was
reverted**. Placing a web vertex exactly on the cap makes the two polylines
*touch* rather than cross, so `intersect_open_polylines_2d` stops finding the
junction and the cap side regresses. Measured on `4D-F`: web gap 1570 µm → 0,
cap gap 0 → 1056 µm — a clean swap of which side is broken.

The same mechanism is visible in correct output: re-running
`intersect_open_polylines_2d` on prepared strips finds **nothing**, because the
node the pass inserted has already turned every crossing into a tangency. That is
expected, and is not evidence the pass did nothing — but it does mean neither a
verification nor a test may use that detector.

### Fix

`insert_cap_web_interior_junctions` now returns modified **webs as well as caps**.
Each crossing is solved once, and the same point is inserted into both strips, so
the junction is conformal by construction rather than by the mesher clustering
two nearby nodes.

Three things make it exact:

- **Detection runs against the original polylines**, and every insertion is
  applied only afterwards. Because an inserted point already lies on the edge it
  is inserted into, neither strip's shape changes and no crossing is invalidated
  — so the tangency trap above never arises.
- `intersect_open_polylines_2d` now returns the **b-side edge index** as well as
  the a-side. A junction has two participants, and the caller placing a shared
  node needs to know which edge of each the crossing lands on. Recovering the
  second index afterwards would mean searching for the point with a tolerance,
  which is the failure mode this package keeps designing out.
- A crossing earns its web node only if the **cap actually carries it** — the
  pending list is committed against the cap's final polyline. A crossing dropped
  from the cap (slimmed away as too short) would otherwise get a web node alone,
  moving the defect rather than fixing it.

Measured across 9 layouts × 3 twists (0°, 15°, a steep root twist) × 3 chords
(1.0 m, a root chord, a tip chord) — 81 configurations, 789 interior crossings:
worst web-node gap **4539.1 µm → 0.0000 µm**, worst cap-node gap then still
at 0.8924 µm (SG-007 — absolute coincide / merge floors; fixed separately).

Pinned by `tests/test_cap_web_interior_junction_shared_node.py`, 40 cases. It
locates crossings from the **web axis**, deliberately not with
`intersect_open_polylines_2d`: a test built on that detector would pass vacuously
on a correct fix *and* on one that deleted every junction. Verified to
discriminate — against the pre-fix code all 20 web-side cases fail and all 20
cap-side cases pass, which is also independent confirmation that the cap side was
never the broken one.

**Later (SG-009):** production detection switched from
`intersect_open_polylines_2d` to `intersect_web_axis_open_polyline_2d`. The
detect-then-insert / pending-web half-junction rules above still apply; only the
crossing primitive changed. See [SG-009](#sg-009).

---

## SG-006

**`centerline_mesh` still draws the bounding-box filter SG-001 deleted**

**Status:** Fixed
**Found:** 2026-08-30
**Area:** `mesh_utilities/section_mesh/visualisation/centerline_mesh.py`

### Symptom

`_add_skin_inward_rays_class_c_near_caps` is documented as drawing "Class C ray
directions used by cap interior resampling", but it selects which skin vertices
get an arrow by reimplementing the cap bounding box plus
`_SKIN_RAY_CAP_BBOX_MARGIN_M` — the exact 5 mm proximity box that SG-001 proved
was the defect and removed from the resampler.

### Evidence

Skin vertices that would be drawn with an inward ray, old filter vs what the
resampler actually considers (NACA 2412, 1 m chord, zero twist):

| Layout | Skin vertices | Old bbox arrows | Declared-side arrows |
|---|---|---|---|
| `2D-F` | 187 | 16 | 187 |
| `3D-F` | 189 | 45 | 189 |
| `2C-F` | 187 | **6** | 187 |
| `5D-CN` | 193 | 65 | 193 |

`2C-F` drew **6 of 187** — 3 % of the ray origins the resampler uses. That is the
SG-001 failure mode itself, rendered as though it were the algorithm.

Geometry, strips and mesh were unaffected throughout — this code path only emits
arrows.

### Fix

`_add_skin_inward_rays_class_c_near_caps` now mirrors
`_resample_one_cap_interior_from_skin_rays`: a skin vertex contributes a ray when
its declared surface side matches a cap's, aimed inward at that cap's centroid,
with no proximity re-filter. It imports from `cap_skin_ray_resample` directly
rather than through `shell_strip_topology`, so the plot and the algorithm now
share a module as well as a rule. The quiver label changed from "Class C ray dir
(perp tangent, in cap bbox)" to "(perp tangent, declared side)".

With the last consumer gone, `_SKIN_RAY_CAP_BBOX_MARGIN_M` and its re-export from
`topology/shell_strip_topology.py` are deleted — 0 references in code.
Covered by `section_mesh/tests/test_centerline_mesh_plots.py`, which passes
unaltered: it asserts the figure renders, not what it filters.

---

## SG-007

**Absolute merge / coincide floors leave a 0.89 µm cap-node residual**

**Status:** Fixed — arc-fraction merge; coincide tol 1 nm
**Found:** 2026-08-30, while verifying SG-005
**Fixed:** 2026-08-30
**Area:** `topology/cap_web_junctions.py`

### Symptom

On a short / densely resampled cap, an interior web crossing can leave the cap
node **0.89 µm** off the web axis even after SG-005 inserts shared nodes.

### Evidence

Worst case over the SG-005 sweep (81 configurations, 789 interior crossings):
**0.8924 µm**, on `5C-CN` at zero twist, chord 0.241 m,
`spar_cap_suction_surface_1`. Measured identically before and after the SG-005
fix.

On that case the then-production polyline×polyline detector finds one crossing
whose solved point lies **0.89 µm** from an existing skin-ray-resampled cap
vertex. With `vertex_coincide_tol_m = 1e-6` the insert was skipped, so the cap
kept the nearby sample instead of the true junction. Separately, the absolute
merge floor `_CAP_WEB_JUNCTION_MERGE_ARC_M = 1e-6` could also collapse two
crossings closer than 1 µm on a short cap (same absolute-tolerance pattern as
the old `_MERGE_S_TOL_M`).

### Root cause

Absolute 1 µm floors in a path where everything else scales with the section:
`max(1e-7 * arc_total, 1e-6)` for merge, and `vertex_coincide_tol_m = 1e-6` for
“already noded”. On a 19 mm tip-scale cap the intended arc-fraction merge is
~2 nm, so the absolute floor dominated; the coincide guard was the direct cause
of the measured `5C-CN` residual.

### Fix

Two absolute floors were involved:

1. **`_CAP_WEB_JUNCTION_MERGE_ARC_M = 1e-6`** — deleted. Default merge is now
   `_CAP_WEB_JUNCTION_MERGE_ARC_FRAC * arc_total` (`1e-7`), matching the skin-cut
   `_MERGE_S_TOL_FRAC` pattern. Callers that need an absolute window still pass
   `merge_arc_m` explicitly.

2. **`vertex_coincide_tol_m = 1e-6`** — the residual on `5C-CN` was this, not
   merge de-dup. After skin-ray resample, a cap vertex already sat **0.89 µm**
   from the true web×cap crossing; the coincide guard treated that as “node
   already present” and skipped inserting the solved point, leaving the cap
   0.89 µm off the axis. Default lowered to **1 nm** (same order as the pass’s
   `min_seg` and the shared-node test).

Checked against the shell handoff: `section_mesh` rejects only segments shorter
than `_MIN_SEGMENT_LENGTH_M = 1e-12` m, and this pass already refuses insertions
that would create edges shorter than its own `min_seg` default (1 nm). A
sub-µm cap segment between a resampled vertex and the exact crossing is
therefore acceptable. Cap-side shared-node test tightened from 1 µm to 1 nm.

---

## SG-008

**Airfoil polygonisation is the package's real exactness floor, and is un-budgeted**

**Status:** Closed — decision: the polygon *is* the section (reading 1)
**Found:** 2026-08-30
**Closed:** 2026-08-30
**Area:** `sdf/airfoil.py` — `AirfoilSDF.from_naca(..., n_points=...)`, and every
call site that picks `n_points`

### Symptom

Junctions are now exact to 0.000 µm against a shape that is itself tens of
microns away from the aerofoil it claims to be. Nothing in the package measures,
pins or documents that gap, and `n_points` is chosen per call site by habit.

### Evidence

Maximum deviation of the airfoil polygon from the analytic NACA 2412 curve,
1 m chord, in the leading-edge region (x/c < 0.02) where curvature is highest:

| `n_points` | LE deviation |
|---|---|
| 100 | 246.8 µm |
| **200** (the usual default) | **62.1 µm** |
| 400 | 15.5 µm |
| 800 | 3.9 µm |

Clean second-order convergence — halving the step quarters the error, exactly as
a chord approximation of a curve should. So this is discretisation, not a defect
in the sampling.

For scale, 62 µm is **~1 % of a 6 mm skin gauge**, at the most curved part of the
skin, and roughly 70x the worst junction residual that remained while SG-007 was
open (0.89 µm).

Measurements away from the LE are dominated by a trailing-edge closure
difference between the SDF's airfoil and an open-TE analytic reference; that
part is a reference artefact, not a package error, and was excluded.

### Decision

**The polygon *is* the section.** The package's input contract is a discretised
aerofoil; everything downstream is exact with respect to it. The ~62 µm LE gap
at default `n_points=200` is how closely the NACA *generator* matches its closed
form — not a junction defect, and not something the topology path should chase.
Raising `n_points` refines the polygon when a caller wants a finer outline.

Documented in the package README Notes, `sdf/README.md`, and the
`AirfoilSDF.from_naca` docstring. Reading (2) — budget `n_points` against an
analytic LE error — is deliberately not taken; reverse that only with an
explicit product decision.

---

## SG-009

**Junction detection reads sampled polylines, so exactness fights detectability**

**Status:** Fixed — post-resample web-axis × final-cap solve
**Found:** 2026-08-30, generalising SG-005
**Fixed:** 2026-08-30
**Area:** `topology/cap_web_junctions.py`, `midlines/ring_geometry.py`

### Symptom

Making a junction exact destroys the evidence used to find it. Placing a shared
node at a crossing turns two crossing polylines into two *touching* polylines,
and `intersect_open_polylines_2d` — a strict-interior detector — then returns
nothing.

### Evidence

This has now bitten twice, in opposite directions:

- SG-005's first attempt inserted the web node at emit, which made the cap side
  undetectable and swapped the defect (`4D-F`: web 1570 µm → 0, cap 0 → 1056 µm).
- After SG-005 was fixed correctly, re-running the polyline×polyline detector over
  the prepared strips finds **zero** interior crossings across 81 configurations —
  correct behaviour that looks identical to "the pass did nothing".

The second point is the sharper problem: it means neither a verification script
nor a regression test may use polyline×polyline as the existence proof, because
such a test passes on a correct fix *and* on one that deleted every junction.

### Root cause

Interior junctions were recovered from **sampled polylines** via
`intersect_open_polylines_2d` rather than solved from the web axis against the
final (post-resample) cap. Cap interiors cannot close at emit because ray
resample rebuilds them.

### Fix

`insert_cap_web_interior_junctions` now solves interiors with
`intersect_web_axis_open_polyline_2d` (web axis × final cap), then inserts the
same point into both strips — same insertion / pending-web machinery as SG-005.
Cap-end junctions stay at emit (`_insert_web_cap_junction_nodes`).
`intersect_open_polylines_2d` remains for tools; it is not topology truth.

Design record:
[`reports/SG009_JUNCTION_PRIMITIVES_SPIKE.md`](../../internal/section/reports/SG009_JUNCTION_PRIMITIVES_SPIKE.md).

### Verification

- `test_cap_web_interior_junction_shared_node.py` — LAYOUTS × twist × chord, 1 nm
  gaps on both strips; oracle is the same axis×cap primitive.
- Related web-foot / shell-strip / cap-resample fidelity suites green.
- BL-014 triage / tied-web Hashin FI (out of scope for this rewrite).
- Pre-sample analytic offset-ring × axis left out of scope.

---

## SG-010

**The surface dividing suction from pressure spar caps is a 33-point polyline**

**Status:** Fixed — `n_samples` derived from a 1 µm solid-clip budget
**Found:** 2026-08-30
**Fixed:** 2026-08-30
**Area:** `sections/cap_feasibility.py` → `constructive/emitters.py::_camber_clip`
and `sections/components/spar_cap.py::_camber_side_split` (consumed via
`outer_skin.py`)

### Symptom

Which material belongs to the suction cap and which to the pressure cap is
decided by a coarse sampled polyline standing in for the cavity midline.

### Evidence

`cap_feasibility_clamp` samples the cavity depth at `n_samples = 33` stations
across the cap band and returns those stations' midpoints as
`info["camber_xy"]`. That 33-point polyline is then used directly as a clip
boundary — by `_camber_clip` in the constructive path and by
`_camber_side_split` in the SDF path.

Deviation of the 33-segment polyline from a densely sampled cavity midline,
NACA 2412, 6 mm skin, band x/c 0.15–0.65:

| Chord | Deviation |
|---|---|
| 1.0 m | **18.56 µm** |
| 0.241 m | 4.47 µm |

The error is a chord approximation of a curve, so it is systematic rather than
oscillating: it biases area consistently from one cap to the other rather than
cancelling. On a 14 mm cap that is ~0.13 % of cap height.

Both representations consume the *same* 33 points, so the constructive and SDF
paths stay consistent with each other — this is not a dual-rep divergence. Both
are simply that far from the true midline.

Note what is **not** wrong here: the `bisection_iters=0` shortcut used to build
these points costs nothing (0.00 µm — see "Cleared by measurement"). The sampling
density is the whole of the error.

### Why it matters less than it looks, and still matters

The cap **mid-surfaces** exported for shell meshing come from
`_airfoil_offset_arc`, i.e. the offset ring, not from this polyline. So SG-010
does not touch the strip geometry that SG-001 to SG-005 were about. It affects
the cap **solids** — areas, and therefore section properties and mass
distribution.

### Fix

Under the SG-008 polygon contract, the solids clip should not be coarser than
the outline it inherits. Default `n_samples` is now derived from band width so
chord-approximation deviation stays within
`CAMBER_CLIP_DEV_BUDGET_M = 1e-6` (1 µm) — well below the ~62 µm LE polygon
floor. Callers may still pass an explicit `n_samples`. Feasibility clamping
behaviour is unchanged; only the clip polyline densifies.

## SG-011

**Family-D continuous-box spar caps leave a bay gap against flapwise webs under twist**

**Status:** Fixed
**Found:** 2026-09-06
**Fixed:** 2026-09-06
**Area:** `recipes/sdf_ir/spar_cap.py`, `constructive/emitters.py::emit_spar_cap_polygon`,
`sections/build_spar_caps.py` (`continuous_box`)

### Symptom

On `2D-F` with non-zero twist (e.g. section-selection e2e st018, twist ~11°),
constructive wall solids and shell midlines show spar caps floating inside the
box bay — several millimetres clear of one or both shear webs. At twist = 0°
the same gauges look flush.

### Evidence

NACA 2412, chord 1 m, skin 3 mm / spar 11.625 mm / web 4 mm, layout `2D-F`:

| Twist | Solid cap–web gap | Midline end → web mid-surface |
|---|---|---|
| 0° | 0.000 mm | 0.000 mm |
| ~11° (pre-fix) | ~5 mm (one side per cap) | ~8–9 mm |

CapWall already stored `flapwise_nx/ny/c_lo/c_hi`, but recipe emission ignored
them unless `_strip_clip` was attached. CapWall never passes `_strip_clip`, so
`SparCap` IR and `emit_spar_cap_polygon` fell back to `ChordBand(x_start, x_end)`.
At θ = 0, `n = (-1, 0)` so ChordBand coincides with web midplanes; under twist
the webs sit on slanted `c_station` planes and the chordwise band drifts.

Secondary: `continuous_box` recomputed strip bounds from camber at `x_cap`
instead of using assemble SoT `c_station[0]/[-1]` (what sandwich cores already use).

### Root cause

Flapwise strip parameters on CapWall were documentation for the Shapely path but
were not applied unless an explicit `_strip_clip` callable was present. Recipe-
driven solids, properties, and midlines therefore stayed chordwise under twist.

### Fix

1. `SparCap.__init__` derives `_strip_clip` from `flapwise_*` when missing and
   builds the IR clip from that strip (midlines inherit the same `_strip_clip`).
2. `emit_spar_cap_polygon` uses `FlapwiseStrip` whenever `flapwise_*` is set —
   same contract as sandwich cores; no longer requires `_strip_clip`.
3. `build_spar_caps` `continuous_box` sets `c_lo/c_hi` from `c_station[0]/[-1]`.

`export.py` `cap.difference(webs)` unchanged — it only trims overlap after the
strip is authored.

### Verification

- `tests/test_family_d_cap_web_flush_under_twist.py` — solids and midlines flush
  at 0° and 15° (`gap ≤ 1e-6` m).
- Section-selection e2e `2D-F` / a private reference rotor / 8 stations with plots: cross-
  section PNGs show caps flush to both webs.

## SG-012

**Constructive CapWall solids split suction/pressure spar caps on `y=0`, not the cavity midline**

**Status:** Fixed
**Found:** 2026-09-06
**Fixed:** 2026-09-06
**Area:** `recipes/walls.py::CapWall`, `sections/build_spar_caps.py`,
section-selection viz `_rebuild_sized_section_for_viz`

### Symptom

On outboard `2D-F` stations (e.g. section-selection e2e st045 / st054 / tip
st063), suction and pressure spar caps appear to merge across the bay. The
shared boundary sits on a near-horizontal chord line; suction area is ~2.7×
pressure for equal recipe heights. Tip stations with `spar_cap_thickness`
run out (`None`) still plot thick caps.

### Evidence

NACA 2412, chord 0.123 m, skin 3 mm / spar 6.125 mm / web 4 mm, layout `2D-F`,
twist 0°:

| Path | Area ratio su/pr | Shared boundary |
|---|---|---|
| Pre-fix constructive solids | ≈ 2.70 | `y = 0` |
| Post-fix constructive solids | ≈ 1.00 | cavity midline (`camber_xy`) |

`cap_feasibility_clamp` already returned `info["camber_xy"]` (SG-010) and
`_project_cap` attached it to SDF `SparCap` components. CapWall recipes —
the SoT for `emit_wall_solid_polygons` / cross-section plots — never stored
those samples, so `emit_spar_cap_polygon` fell through to
`half_plane_clip(..., y=0)`.

Separately, viz `_rebuild_sized_section_for_viz` replaced a missing/zero spar
DV with `skin_thickness` while keeping the root `2D-F` layout, redrawing caps
after BL-006 run-out.

### Root cause

Camber split lived only on the SDF projection, not on the constructive CapWall
recipe consumed by plot emission. Tip viz invented a spar thickness instead of
stepping to the cap-less sibling layout.

### Fix

1. Store `camber_xy` on `CapWall`; `_cap_wall` freezes feasibility samples into
   the recipe for all placement kinds (`continuous_box`, `fixed_band`,
   `per_web_pads`).
2. CapWall `_component` / `to_boundary_polygon` default to the stored camber so
   constructive emit uses `_camber_clip`.
3. Viz: when the layout has caps but `spar_cap_thickness <= 0`, switch to
   `layout_without_spar_caps` instead of inventing a thickness.

### Verification

- `tests/test_cap_camber_split_constructive.py` — constructive area ratio in
  `[0.75, 1.35]` at 0° and 2.7°; untwisted interface tracks cavity midline.
- `tests/unit/test_retain_mesh.py::test_viz_rebuild_drops_caps_when_spar_dv_missing`
  — no `spar_cap_*` labels when the DV is omitted.

## SG-013

**Family-C (and B) pads recenter onto `argmax(depth)` instead of the web / band center**

**Status:** Fixed
**Found:** 2026-09-07
**Fixed:** 2026-09-07
**Area:** `sections/cap_feasibility.py`, `sections/build_spar_caps.py`

### Symptom

On cambered sections (e.g. section-selection e2e `1C-F` at st038 / z/L≈0.60),
family-C spar caps are visibly skewed about the shear web — more chordwise
extent LE-ward than TE-ward — despite being authored as `web_x ± dhw`.

### Evidence

`cap_feasibility_clamp(..., aft_half_depth_rule=False)` rebuilt the feasible
interval by growing from `nanargmax(depth)`. On NACA 2412 the deepest cavity
sample sits LE-ward of a mid/aft web, so the contiguous feasible island slides
off the web. Taxonomy already requires **Y = C** caps “centred on each web
chord station” (`reference/system_type_xyz_taxonomy.md`).

### Root cause

The `False` branch of `_contiguous_extent` was written as a deepest-point
island grower (legacy unused path) and then wired to B/C under BL-008 without
preserving the authored band midpoint. Family D’s `aft_half_depth_rule=True`
path never touches extent and was not at fault.

### Fix

1. `cap_feasibility_clamp` gains `extent_anchor` (`"band_center"` default,
   `"deepest"` legacy) and optional `center_x`.
2. `"band_center"` finds the largest half-width such that
   `[center − half_w, center + half_w]` is feasible everywhere — equal trim,
   midpoint fixed (SG-013). Collapsed bands scale heights to the worst sample
   in the authored band; a web that cannot carry any centred pad runs out
   (`pad_run_out`, height 0) instead of emitting a zero-width strip.
3. `build_spar_caps` passes `extent_anchor="band_center"` for B/C with
   `center_x` = pitch/max-thickness or each `xs[i]`. Multi-web C re-clamps
   extents after the shared min height, and skips run-out pads when taking that
   min / emitting CapWalls. Family D unchanged.

### Verification

- `tests/test_cap_feasibility_clamp.py` — 2412 band_center midpoint stays on
  `center_x`; deepest drifts LE-ward; D aft-rule bit-identical; B/C tip meshability.
- `tests/test_structural_family.py::test_structural_C_cap_recipes_centered_on_webs`
  — CapWall midpoints match web stations on 2412.

## SG-014

**Cell wall loops pair the wrong web ends on B-frame sections and carry no wall membership; every consumer re-guesses it**

**Status:** Fixed
**Found:** 2026-09-25 (4D-F re-qualification on a private reference rotor; repo BL-040)
**Fixed:** 2026-09-25
**Area:** `cell_wall_loops/`, `section_contract/cell_wall_loop.py`; consumers in
`section_properties.reference_axes.wall_network` and `section_loads.thinwall`

### Symptom

4D-F station 21 (layout 4A-F, four webs, 0.2 m chord) never reached a
closed-section `GJ`: every trial logged `closed-section GJ unavailable (segment 0
is claimed by 3 cells; a wall can bound at most two); polar kept`, so the
torsion gate could not pass however the station was sized.

### Evidence

The failing station's midlines and loops were captured from the campaign
workers. The emitted cell areas summed to **1.71×** the skin-ring area
(0.01133 vs 0.00662 m²): bay 1 spanned `Y_B` −0.069…+0.023 (it had swallowed the
LE cell) and bays 2 and 3 both ran to the TE, so the TE skin sat in cells 2, 3
and 4. The same strips transposed to chord-first gave five correct LE→TE cells
tiling the ring exactly.

A worker sweep (1C, 2D, 3D, 4D in -F and -CN, 2B-F, 3C-F; twist 0–1.2 rad;
chord 1.0 and 0.2 m) found **36 of 80** configurations emitting cells that do not
tile the section — 14 raising "claimed by 3 cells" and **22 solving silently on
overlapping cells**, including 2D-F and 3D-F at moderate twist (area +18 % to
+100 %). Every multi-web layout was affected somewhere; one web never was.

Production audit (a hook on every closed-section solve of the 16-station
private reference rotor campaign at `ad560972`):

| Layout | Solves | On wrong cells | Raised | Σ cell area / ring |
|---|---|---|---|---|
| 2D-F | 113 | 32 | 0 | ≤ 1.28 |
| 3D-F | 121 | 48 | 0 | ≤ 1.67 |

Bredt `GJ` scales with the enclosed area squared, so on those solves the
torsional stiffness was overstated by up to ~2.8× without warning.

### Root cause

Two defects, one of them structural.

1. **The contract dropped what the producer knew.** `build_cell_wall_loops`
   assembled each cell from named pieces — the skin arcs `split_skin_at_junctions`
   cut at the web feet, and specific webs — then emitted only a polyline and an
   area. Every consumer re-derived which walls bound which cell from
   coordinates, each with its own tolerance:
   `section_properties.network_from_midlines_props` took the nearest segment
   midpoint within an absolute 5 cm (over *all* strips, spar caps included), and
   `section_loads` took segment midpoints within 0.25 × median segment length of
   the loop polyline. Both are guesses that fail as walls get close — the class
   of heuristic SG-001…SG-004 removed from the junction pass.
2. **The builder reasoned chord-first on canonical B.** It sorted webs LE→TE on
   `x`, chose each web's top on `y`, and chose the LE/TE skin arcs on `mean_x`.
   In B, `X_B` is flapwise and `Y_B` chordwise. A flapwise web has both ends at
   the same `Y_B`, so "top" was arbitrary per web; a bay joined web *a*'s top to
   web *b*'s top, and when those lay on opposite surfaces the shorter skin arc
   ran round the nose or the tail. When the midlines moved to B,
   `section_loads` gained an explicit `_b_to_chordwise_first` adapter; this
   builder did not, and its unit tests were written chord-first, so nothing
   caught it.

Nothing checked the result: no test that each web bounds two cells, each skin
arc one, and that the cells tile the ring. `section_properties`' log records
that "a segment appearing in two cells **is** a shared wall, so nothing is
re-derived from coordinates" — true of the solver, but the network it was
handed had been re-derived from coordinates.

### Fix

- **Contract.** `CellWallLoop.wall_labels`: the strip labels bounding the cell,
  in loop order. It **is** the membership, and consumers read it.
- **Builder** (`cell_wall_loop_builders.py`, rewritten). The section is a planar
  graph — nodes are the skin-arc junctions, edges the labelled strips — and the
  cells are its bounded faces, found by walking the ring and turning onto a web
  wherever one starts. No coordinate axis is read: web order comes from the
  walk, LE→TE numbering from the leading-edge arcs. A web end must **coincide**
  with a junction to 1 nm (measured ≤ 5×10⁻¹³ m; closest junction pair 4 mm), so
  a web stopping short is refused rather than extrapolated (standing
  invariant). It also refuses two webs on one junction, crossing webs, a skin
  that does not chain, and any result whose cell areas do not tile the ring to
  1×10⁻⁹. `cell_wall_web_attach.py` and the ray/arc helpers are deleted.
- **`section_properties`.** `network_from_midlines_props` builds cells from
  `wall_labels` and refuses a loop without them; the nearest-midpoint match is
  deleted. It now adapts `CellWallLoop` objects itself — before, a DTO passed
  straight in failed on `.get`, and `shear_centre_from_midlines` silently
  returned the elastic centroid, so the BIS `shear_centre_xy` has never been a
  multi-cell shear centre. That value now changes.
- **`section_loads`** — Channel C builds its own cells; logged and fixed in its
  own log.

### Verification

- `tests/test_cell_wall_loops.py` (rewritten in B): 1–5 flapwise webs give
  contiguous LE→TE cells with exact areas; web order and direction are
  irrelevant; membership is invariant under rotation; caps bound nothing;
  short, crossing and coincident webs are refused; the worker sweep (64
  layout × twist × chord cases) tiles every section.
- `section_properties/tests/test_closed_section_torsion.py`: unlabelled loops
  are refused; four flapwise webs on a 0.2 m chord solve with five cells.
- Station 21's captured inputs: five cells, areas 1.53 / 2.39 / 1.90 / 0.77 /
  0.027 ×10⁻³ m², summing to the ring.

## SG-015

**Closed-ring suction/pressure split and the side fallback read chord-first coordinates on B-frame strips**

**Status:** Fixed
**Found:** 2026-09-25 (while fixing SG-014)
**Fixed:** 2026-09-25
**Area:** `midlines/skin_split.py`

### Symptom

`split_skin_at_junctions`, given a single closed skin ring in B, split it at the
wrong points: rotating a box section by 0.3 rad moved the "leading-edge" arcs to
the trailing-edge web.

### Root cause

`_ensure_ss_ps_skins` passed B-frame points to `split_closed_ring_ss_ps`, which
takes the LE as `argmin x` and suction as the higher mean `y` — chord-first
conventions. `_normalise_side`'s geometric fallback likewise classified by
`mean(y) >= 0`, i.e. by LE/TE half rather than by surface. Production is not
affected: multi-web sections emit labelled suction/pressure halves, and
`OuterSkin` calls the splitter in its chord-first authoring frame. The path is
reached by closed or unlabelled skins (legacy inputs, tests).

### Fix

Transpose to chord-first around the `split_closed_ring_ss_ps` call and back; the
side fallback reads `X_B` (suction on `+X_B`).

### Verification

`test_cell_wall_loops.py::test_a_closed_b_frame_skin_is_split_into_suction_and_pressure_by_x_b`.

## SG-016

**50 package tests fail at HEAD (`SparCap._camber_surface`, g-row hardening)**

**Status:** Fixed
**Found:** 2026-09-25
**Fixed:** 2026-09-25
**Area:** `sections/build_spar_caps.py::_wrap_expr_cap`, `sections/cap_ply_snap.py`, package `__all__`

### Symptom
At `ad560972`, `test_spar_cap_midline_offset` failed 48 cases with
`AttributeError: 'SparCap' object has no attribute '_camber_surface'`, and
`test_g_row_hardening` failed on a `laminate` comment and barrel extras.

### Root cause
`_wrap_expr_cap` rebuilds Family-D caps via `SparCap.__new__` and copied
`_camber_xy` but not `_camber_surface`, which `midline_polyline` requires.
Separately, a production comment used the word `laminate`, and
`apply_spar_cap_runout` / `max_spar_from_cavity` were on `__all__` without being
on the G-row allowlist (matrix silent → deep-only).

### Fix
Copy `_camber_surface` in `_wrap_expr_cap`; reword the ply-snap comment; drop the
run-out helpers from the public barrel (lazy deep import remains).

### Verification
`test_spar_cap_midline_offset` + `test_g_row_hardening` — 83 passed. Package
graphify refreshed under `section_geometry/graphify-out/`.

## SG-017

**Caps are built from the skin but their bond to it is never emitted**

**Status:** Fixed
**Found:** 2026-09-25 (thin_wall_section TW-001; section_loads SL-012)
**Fixed:** 2026-09-25
**Area:** `topology/cap_skin_bonds.py` (new), `section_contract.ShellMidlineStrip.bonds` / `StripBond`

### Symptom

Every consumer that needs to know which skin a spar cap is attached to guessed
it: Channel C decided which skin segments a cap "stacks" on by a chordwise
bounding box and a flap tolerance of 15 % of the section's flap span
(section_loads SL-012). The exact thin-wall kernel cannot solve shear with a cap
at all without the attachment (TW-001): the cap's axial rate has to enter the
skin somewhere.

### Root cause

`cap_skin_ray_resample` builds each cap's interior vertices from inward rays cast
from skin vertices, so the correspondence exists while the cap is built — but the
hits are merged and filtered, and only the cap polyline is emitted. As with
SG-014, the producer knew the topology and the contract dropped it.

### Fix

`bond_caps_to_skin`, the last topology pass (nothing after it may move cap or
skin vertices):

- the skin arcs of the cap's declared surface are chained head to tail;
- each cap vertex is paired with its perpendicular foot on that chain, and the
  feet must advance monotonically;
- the cap-to-skin map is piecewise linear between those pairs; every skin vertex
  inside the footprint takes its cap partner **from the same map**. An earlier
  draft projected skin vertices back onto the cap independently; near a web
  junction (a 0.28 mm skin segment beside a 1.2 mm cap segment) the two
  projections are not mutual inverses and interleaved (3D-F and 3C-F at 0.2–1.0 m),
  which the one-map construction rules out;
- a foot within a quarter of the adjacent segment of an existing vertex is paired
  with that vertex — this chooses which points correspond, never where anything
  is; every other foot is inserted **on** its polyline, so no geometry moves;
- one `StripBond` per host skin arc, as coordinate pairs (they survive strip
  reversal in the mesh handoff).

### Verification

60 worker sections (1C-F/CN, 2D-F/CN, 3D-F, 3C-F, 4D-F/CN, 2B-F, 0B × twist 0 /
0.6 / 1.2 rad × chord 1.0 / 0.2 m): every cap bonded one-to-one, and the thin-wall
kernel integrates every unit load back to ≤ 6.4×10⁻¹¹ with the caps at their own
offset.

## SG-018

**Residual nearest / argmin sites vs standing invariant**

**Status:** Logged — 2026-09-26 (no relocation defect)
**Area:** package-wide production nearest / `argmin` (Exactness item 6 follow-on)

### Symptom
Programme item 6 asked for a review of remaining "nearest" sites against
"topology splits and indexes; it never relocates."

### Classification (production, excluding tests/demos unless they drive emit)

| Site | Verdict |
|---|---|
| `split_skin_at_junctions` + `point_to_open_polyline_nearest` | OK — indexes arc-s; does not write the web foot |
| `cell_wall_loop_builders._node_of` | OK — coincidence check; raises above `WEB_FOOT_COINCIDENCE_TOL_M` |
| `cap_skin_bonds._foot` | OK — SG-017 bond construction; inserts on the polyline, does not move existing vertices |
| `recipes/sdf_ir/outer_skin.py`, `sdf/airfoil.py`, `sections/clips.py` LE `argmin` | OK — identify LE vertex on the discrete airfoil polygon |
| `sections/cap_feasibility.py` `argmin` on `xs_q` | OK — seed a design sample, not topology membership |
| `nearest_on_closed_polyline*` | definition only; no production caller |
| `sdf/primitives.py` nearest box | SDF distance, not strip identity |

No site rewrites geometry or invents wall/strip membership when the producer
already knows it. Survivors stay as documented indexing / coincidence / emit
construction.

### Verification
Re-grep of `point_to_open_polyline_nearest`, `nearest_on_closed_polyline`, and
production `np.argmin` under `section_geometry/` (2026-09-26).

Re-checked 2026-11-21 (0.9.3): the listed sites keep the same roles at their new
paths (`section/midlines/ring_geometry.py`, `section/midlines/skin_split.py`,
`section/cells/builders.py`, `section/junctions/cap_skin_bonds.py`).
`nearest_on_closed_polyline` still has no production caller. The package now has
51 `argmin` sites, most added with the shell mesh in `mesh/` and `blade/`.

Classified 2026-11-21 (0.9.6). Snap distances were measured by logging each
site over the fast test suite (about 1,790 tests):

| Site | Verdict |
|---|---|
| `blade/topology/map.py` `station_key_points` LE/TE | **Defect, fixed:** min/max blade-frame x is not LE/TE under twist ([SG-034](#sg-034)) |
| `blade/shell_graph.py` `ShellGraph.with_web_feet_on_loop` | OK since SG-035: coincidence check (1e-9 x scale) that raises; OML feet are built by `outer_surface_loop` |
| `blade/topology/map.py` `_share_adjacent_skin_ends` web-foot snap | OK since SG-035: each foot is matched to a region end before the BG-049 pin (raises if none) and follows that end |
| `blade/loft/locked_loft.py` `resample_locked` web-end snap | OK since SG-035: feet inside a run are pinned vertices of the resample; the end check raises above 1e-9 x scale |
| `blade/shell_graph_build.py` stringer foot and tip | Approximates: nearest skin vertex by chord fraction, off by up to half a vertex spacing; stringers are placed members, not authored topology |
| `blade/topology/map_loft.py` even-node key snap (`_on_chain`) | OK by design: moves a key to an even chain node so all-quad transitions keep even counts; mesh construction, documented in place |
| `blade/topology/map_loft.py` l. 914, 934, 1013; `blade/loft/loft_tables.py` `_match`; `blade/shell_graph_build.py` `_join_polylines` | OK: coincidence checks with a tolerance (1e-8 to 1e-12 m) that raise or skip |
| `blade/topology/map_loft.py` l. 278, 830; `blade/topology/map_walk.py` l. 296, 338; `blade/loft/locked_loft.py` / `shell_graph.py` loop lookups | OK: index a point already on the chain (arc position, roll start) |
| `blade/topology/map_walk.py` l. 179, 380 | OK: chord-fraction extremes and interpolation in the section frame |
| `blade/airfoil.py` Lednicer/Selig LE | OK: parsing in airfoil coordinates |
| `blade/loft/loft_fields.py` curvature | OK: nearest OML vertex for a size-field estimate, not geometry |
| `mesh/shell/orient.py`, `mesh/quality/metrics.py`, `mesh/health/registry.py` | OK: nearest station z for orientation, edge targets and health counts |
| `mesh/shell/section_blend.py` l. 139, 386 | OK: seam start in the chord-normal frame; node lookup at one station |
| `mesh/shell/spanwise.py` `_closest_on_loop*` | OK: projects LE/TE samples onto the loop for span sagitta; diagnostics |
| `mesh/shell/spanwise.py` `_le_te_points` | OK: min/max x of the untwisted airfoil table |
| `mesh/fill/*`, `extract/curves.py`, `sdf/nodes/tagged.py` | OK: fill seeding, ring-hit test with tolerance, TE corner pick, SDF region tag |
| `section/walls/outer_skin.py`, `section/assembly/clips.py`, `sdf/shapes/airfoil.py` LE | OK: chord frame (built before twist); min x is the nose to within the cambered-nose offset already noted in the exactness gaps |

The three relocating snaps were [SG-035](#sg-035), now fixed.

## SG-019

**Family-C constructive cap union omitted pad 0**

**Status:** Fixed
**Area:** `section/boundary/walls.py` `_union_discrete_caps`

### Symptom
Hybrid shoelace area for catalogue **C** (per-web pads) was about half the
quadtree occupancy of the same canonical cap labels (rtol 0.55 in
`test_hybrid_parity`).

### Evidence
On ``2C-CN-LC-0R`` / NACA 2412, each pad SDF occupies ~9.5e-4 m² and the
min-φ union is their sum (~1.91e-3). Hybrid / constructive area was ~9.14e-4
(one pad). ``spar_cap_components_unrotated`` held pad 0 under
``spar_cap_suction_surface`` and pad 1 under ``spar_cap_suction_surface_1``.

### Root cause
``_union_discrete_caps`` skipped the canonical surface key so family **D**
would not treat the continuous box as a pad. Family **C** then stored pad 0 on
that same key, so emit unioned only ``*_1`` onward.

### Verification
`v0.8.1` included the canonical key when indexed siblings existed. Hybrid 2C
suction 9.15e-4 → 1.83e-3; C-family wall solids used the same hybrid/quadtree
rtol as the other families. `v0.8.2` (SG-027) stores pad 0 as `*_0` only, so
the union is indexed pads; the hybrid test is
`tests/section/test_multicell_web_caps_and_bonding.py::test_family_c_hybrid_cap_area_matches_sdf`.

**Commit:** `v0.8.1` (`d01cc90`); residual label split closed in `v0.8.2`.

## SG-020

**Closed architecture programme still read as open work in maintainer docs**

**Status:** Fixed — 2026-11-09
**Area:** `docs/REFACTOR_PLAN.md`, `docs/internal/section/reports/PERFORMANCE_WORK_SUMMARY.md`,
`docs/README.md`, `src/implicit_geometry_kernel/README.md`, glossary / catalogue

### Symptom

Reading the status plan as a to-do list implied further architecture steps.
Phase 2d still described string-prefix wall dispatch as “today”; the efficiency
report said “Shapely remains”; STEP/`[cad]` was still “wait until after step 6”;
the public package map advertised `[mesh]` (`gmsh`) against the written decision
not to advertise it. A reader could also infer a live import of the fork source's
`section_geometry`.

### Evidence

[docs/REFACTOR_PLAN.md](../../internal/REFACTOR_PLAN.md) status table already marked steps
1–8 **Done** and step 9 **Declined**; CHANGELOG 0.7.0 closed the programme.
`pyproject.toml` runtime deps are numpy and numba only. `SectionGeometry` has
one definition (`section/spec/runner.py`).

### Root cause

The status table was the source of truth; the body paragraphs and public extras
diagram were not updated when the work landed. Fork-era names (`section_geometry`,
Shapely gateway) stayed in live maintainer notes.

### Fix

Align the plan body with the status table (Phase 2d done; GEOS not Shapely; CAD
shipped). Add a standing-work list (parked G10/G11, gallery ports, no mesh extra).
Drop `[mesh]` from the public hub mermaid and package README extras table.
Glossary / catalogue: `SectionCut.layout` is the authored concept; realised W/X
are `station_webs` / `station_family`.

### Verification

Grep of live docs: no “Today kinds are still”, no “wait until after step 6”, no
public `mesh extra` edge. One `SectionGeometry` class. No fork-source
import in `src/`.

## SG-021

**Gallery scripts still constructed `MultiCellSection` instead of `SectionGeometry`**

**Status:** Fixed — 2026-11-09 (insert residual demo still a host extra)
**Area:** `examples/demos/section/`

### Symptom

Decision 3 of the refactor plan asked to port `examples/demos/` onto
`SectionSpec` / `SectionGeometry` / `BladeGeometry` / `shell_graph` without
deleting them. Many gallery scripts still called `MultiCellSection.twin_web` /
`.torsion_box` / the constructor, so the gallery taught the assemble host as
the public door.

### Evidence

Scripts including `naca2412_section.py`, `cell_wall_loops_demo.py`,
`system_types_twist_grid.py`, `geometry_from_design_vector.py` imported
`MultiCellSection` and built hosts that way. Teaching `01` already used
`SectionGeometry`.

### Root cause

The worker (`SectionGeometry`) returns the same host on `result.section`. The
gallery never switched construction to that worker after the tree freeze.

### Fix

Shared [`examples/demos/section/_assemble.py`](../../../examples/demos/section/_assemble.py)
(`layout_token`, `assemble_host`) builds through `SectionGeometry.execute()`.
Ported gallery builders use catalogue tokens plus `web_offsets` / `web_fracs`.
`le_te_insert_residual_demo.py` still calls `MultiCellSection.twin_web` because
LE/TE insert windows are not worker kwargs (CI SKIP). Remaining
`build_section_view` benches are the assemble helper, not a second worker class.

### Verification

`python -m py_compile` on the ported scripts; smoke `assemble_host` for 0-web
`0A` and 3-web `3D` (n_webs 0 and 3). Ruff clean on the touched demo files.

## SG-022

**windIO chord windows placed as a pitch-centred half-width pad**

**Status:** Fixed — 2026-11-07
**Area:** `CapPlacementRule` / `build_spar_caps` / `BladeGeometry.cap_windows`

### Symptom

Example 08 published blades showed only a thin red “pinstripe” where the spar
cap should occupy a published chord window (IEA 22 root especially). Cap colour
was present on the conformal loop but covered ~0.22 m of chord on a ~5.8 m
section.

### Evidence

IEA 22 `section_at(0)`: painted `spar_cap_*` runs matched the solid bond length
(~0.23 m), not the YAML `spar_cap_ss` nd_arc window (~0.22–0.27 at 5 % span,
growing outboard). Legend red was correct; the band was wrong.

### Root cause

`CapPlacementRule.from_chord_windows` discarded `(lo, hi)` and returned
`fixed_band(anchor="pitching", half_width=0.5*(hi-lo))`. Assemble centred that
pad on the pitch axis (`extent_anchor="band_center"`), so a published off-pitch
window collapsed into a small bay.

Distinct from [SG-013](#sg-013) (symmetric recenter of an authored band about
its centre): here the authored interval itself was never used as `x_start` /
`x_end`.

### Fix

Store `chord_window=(lo, hi)` on `CapPlacementRule`. When set, `build_spar_caps`
uses `lo*chord`…`hi*chord` with `extent_anchor="deepest"` (do not shrink toward
pitch). Catalogue `fixed_band` / `continuous_box` / `per_web_pads` unchanged.

### Verification

`test_from_chord_windows_stores_published_interval`;
`test_cap_windows_span_published_chord_interval`;
`test_iea22_painted_cap_matches_yaml_window` (root / max-chord). Regenerated
example 08 figures show a wide red spar window on IEA 22 root.

## SG-023

**Plots under `src/` tripped Shapely gateway and mypy on 3.11**

**Status:** Fixed — 2026-11-07
**Area:** `implicit_geometry_kernel.plotting` / import-boundary / mypy

### Symptom

PR #34 (`refactor/plots-into-kernel`) failed CI after the plots tree moved from
repo-root `plotting/` into `src/implicit_geometry_kernel/plotting` behind
`[plots]`. `test_only_the_gateway_imports_shapely` reported
`plotting/plot_section.py` → `shapely.geometry.polygon`. Separately, mypy on
Python 3.11 failed on `figure_io.py` (`rcParams.update` vs matplotlib stub
literals) and several `plot_section.py` operator / `LineCollection` sites.

### Evidence

GitHub Actions `pytest (3.11)` on #34: Shapely AssertionError listing
`plot_section.py`; typecheck exit 1 with 31 errors in two plotting files.
3.12 / 3.13 pytest and examples were green. Root `import plotting` alias also
double-loaded submodules until `sys.modules` keys were copied from the
canonical package (name `plot_section` shadowed the function).

### Root cause

Package gates scanned everything under `src/implicit_geometry_kernel`. Optional
plotting is allowed to use matplotlib (and at the time Shapely for rings); it
is not the GEOS / Shapely geometry gateway and is not part of the core mypy
contract. Moving the tree under `src/` without excluding the extra made those
gates fire.

### Fix

Exclude `plotting/` from the Shapely import-boundary check; set
`[tool.mypy] exclude = ["implicit_geometry_kernel/plotting"]`. Alias shim copies
`implicit_geometry_kernel.plotting.*` into `sys.modules` for root `plotting`
until the alias drop. Later Shapely removal from plotting made the gateway
test a full-repo ban (`test_repository_does_not_import_shapely`).

### Verification

PR #34 green (pytest 3.11–3.13, core-install, examples) then merged; mypy no
longer typechecks the plots extra.

## SG-024

**Layout catalogue 4×4 only placed `0A` / `0B`**

**Status:** Fixed — 2026-11-09
**Area:** `examples/section/01_layout_catalogue/layout_catalogue.py`

### Symptom

The 40-layout gallery looked empty except the two web-less cells.

### Evidence

Placement used `key.startswith("1A-F")` (and similar short prefixes). Catalogue
tokens are `1A-F-LC-0R`, so only `0A` / `0B` matched the web-less branches.

### Root cause

The grid seeder assumed the old short layout token, not `{W}{X}-{Y}-{Z}`.

### Fix

Place by `n = int(key[0])`, family `key[1]`, and `F` vs `CN` in the token.
Web-less keys still use `startswith("0A")` / `0B`.

### Verification

Regenerated `examples/section/01_layout_catalogue/figures/layout_catalogue.png`
shows all 40 layouts. **Fixed.**

## SG-025

**Catalogue example called `cut.layout.key` on a string**

**Status:** Fixed — 2026-11-09
**Area:** `examples/catalogue/01_web_count_cascade/web_count_cascade.py`

### Symptom

`AttributeError: 'str' object has no attribute 'key'` when printing assembled
cuts.

### Evidence

`SectionCut.layout` is the authored concept string (see blade [BG-022](blade.md#bg-022)
sibling-token rewrite). The example treated it as a layout object.

### Root cause

The gallery lagged the cut contract.

### Fix

Print `real.layout` (the token). Realised W/X stay on `station_webs` /
`station_family` if needed.

### Verification

`web_count_cascade.py` runs and prints `layout=<token>`. **Fixed.**

## SG-026

**Contract example swapped xy per strip and broke webs**

**Status:** Fixed — 2026-11-09
**Area:** `examples/contract/01_three_products_dtos/three_products_dtos.py`

### Symptom

Skin midlines looked plausible; webs plotted along the chord (or vanished)
because each strip chose its own axis swap.

### Evidence

A per-polyline test (`Δy > Δx`) swapped skin and web independently. Webs are
tall in \(y\), so they swapped when the skin did not.

### Root cause

The twisted pitch-axis DTO can be chord-first; the swap must be one decision
for the whole figure (from a cell loop or the skin ring), not per artist.

### Fix

One `swap` from the first cell loop (fallback: first strip). Every midline
and loop uses that pair.

### Verification

Regenerated `three_products_dtos.png`: webs span suction–pressure. **Fixed.**


## SG-027

**Family-C pad `*_0` treated as a distinct merge key from the unindexed canonical pad**

**Status:** Fixed — 2026-11-09 (`v0.8.2`)
**Area:** `build_spar_caps` / `_union_discrete_caps` / conformal loop names

### Symptom
After SG-019, pad 0 still lived under `spar_cap_{side}` while later pads used
`spar_cap_{side}_{i}`. Consumers that keyed on the unrotated pad dict, loft
identity, or loop names saw two identities for the same first pad. Hybrid area
could pass while span loft and conformal colour still split on the unindexed
label.

### Evidence
Catalogue **C** (`2C-CN-LC-0R`): unrotated dict mixed `spar_cap_suction_surface`
(pad 0) with `spar_cap_suction_surface_1`. Mapped loft and example 09 CSG
stations treated those as different strips.

### Root cause
Canonical (unindexed) surface keys were reserved so family **D** would not
look like pads. Family **C** reused that slot for pad 0 instead of `*_0`.

### Fix
Store every family-C pad as `spar_cap_{side}_{i}` including `*_0`. Do not emit
an unindexed sibling. `_union_discrete_caps` unions indexed pads only.
Family **D** / chord-window labels stay unindexed `spar_cap_{side}`.

### Verification
`test_family_c_hybrid_cap_area_matches_sdf` (pads `0`–`3`);
`test_one_web_chord_window_keeps_unindexed_cap_name`;
`test_iea10_cap_loft_key_stable_along_span`. Package `v0.8.2`
(`3d7c945`, PR #46).

## SG-028

**`AirfoilSDF.from_naca` via `Airfoil.naca4` broke sdf↔blade and vertex counts**

**Status:** Fixed — 2026-11-06 (0.4.0 airfoil unification)
**Area:** `sdf.shapes.naca` / `AirfoilSDF.from_naca` / `Airfoil.naca4`

### Symptom
Unifying the two NACA generators by making `AirfoilSDF.from_naca` wrap
`Airfoil.naca4(...).to_sdf(...)` failed the sdf import-boundary gate (`sdf`
must not import `blade`) and changed closed-contour vertex counts relative to
the historical `from_naca` path, so demo/test graphs no longer matched.

### Evidence
`tests/test_import_boundary.py::test_sdf_stands_alone` failed when `sdf` pulled
`blade.Airfoil`. Contour length / TE closure differed from the pre-unification
`from_naca` sampler. Found during the 0.4.0 contract pass; not shipped broken.

### Root cause
`Airfoil` lives under `blade`. Routing the SDF adapter through it inverted the
layer rule. The two generators also disagreed on how `n_points` maps onto a
closed Selig loop.

### Fix
One shared leaf: `naca_four_digit_vertices` in `sdf.shapes.naca`. Both
`Airfoil.naca4` and `AirfoilSDF.from_naca` call it; `sdf` still imports nothing
from `blade`. Prefer `Airfoil.to_sdf()` at call sites.

### Verification
`test_sdf_stands_alone`; `tests/sdf/test_naca_single_source.py` (both factories
call the shared generator). Documented in `CHANGELOG.md` 0.4.0.

## SG-029

**A spar cap was silently dropped from the skin loop at a concave skin vertex**

**Status:** Fixed — 2026-11-11 (K7, commit a4096d1)
**Area:** `section.junctions.cap_skin_bonds`

### Symptom
IEA 22 at 9–10 % span (z = 12.4, 13.8 m): the cut had a pressure cap wall, but
the shell graph's skin loop had no `spar_cap_pressure_surface` run.

### Evidence
The cap's `bonds` were empty. `_bond_one_cap` raised "does not run monotonically
along its skin" (one zero step in the feet) and `bond_caps_to_skin` caught the
error and skipped the cap's bonds.

### Root cause
Where the skin is concave seen from the cap, the normal projection is
many-to-one: two cap vertices share one foot at a skin vertex. The strict
monotone check refused it, and the caller swallowed the error.

### Fix
Runs of shared feet are spread along the skin by cap arc length between the
feet either side (`_spread_shared_feet`); geometry does not move. A run at a cap
end is still refused. The catch in `bond_caps_to_skin` remains for genuinely
non-monotone caps; no published blade hits it at 41 stations (scan 2026-11-11).

### Verification
`test_shared_feet_are_spread_by_cap_arc_length`,
`test_cap_bonds_round_a_concave_skin_vertex`, `test_iea22_cap_keys_are_the_cut_cap_edges`.

## SG-030

**The skin mid-line folds back on itself at a blunt trailing edge**

**Status:** Fixed — 2026-11-15
**Area:** TE wrap corners on the skin mid-loop (`blade/topology/map_walk.py`)

### Symptom
IEA 15 at 16.3 % span: the skin mid loop across the TE runs down, back up and
down again (offsets 0.002, −0.073 → 0.012, −0.055 → 0.008, −0.079 m from the
suction corner); at 16.9 % it also repeats a vertex.

### Evidence
`_te_wrap_arc` polylines along 15–17 % span; wrap length jumps between
stations; folded loft quads in the TE wrap ([BG-035](blade.md#bg-035)).

### Root cause
The inward offset ring does not fold, and the shared mitre offset is unchanged.
`_te_corner_indices` took the farthest pair of skin-mid vertices within
`TE_OPEN_BAND` of the trailing chord-fraction extreme. On the IEA 15 MW near
16 % span that pair includes a chordwise hook onto the pressure skin after the
flatback, so the wrap runs down the edge, back along the skin, and down again.
Where the hook drops out, the wrap length jumps (0.12 m to 0.15 m).

### Fix
The corners are the ends of the contiguous thickness-aligned run that contains
the trailing ridge, still limited to that band (`_te_corner_indices` in
`blade/topology/map_walk.py`). A sharp edge has no such run and stays one ridge.

### Verification
`test_te_corners_stop_at_the_flatback`,
`test_flatback_wrap_is_monotone_and_does_not_jump`,
`test_iea15_flatback_wrap_is_monotone_near_16_percent` (skipped without the
catalogue). Catalogue goldens unchanged.

## SG-031

**A max-gauge rebuild with web_y frozen at the floor skin could not place a web foot**

**Status:** Fixed — 2026-11-21 (the raise is kept by design)
**Area:** `section.walls.shear_web.ShearWebComponent._extend_to_skin_mid_surface`

### Symptom
A caller resolves a station's layout at its floor skin (`resolve_station_layout`),
keeps `web_x` and `web_y`, and rebuilds the same section at its maximum skin to
bound the stiffness. Every station raises `InfeasibleSectionGeometry` ("foot
cannot reach the skin mid-surface"), and only after the full foot search (the
offset-ring solve, then a 65-sample axis march with bisection). Over a 64-station
sweep the failed searches were most of the wall clock.

### Evidence
NACA 4418, chord 0.3 m, `1B-CN-LC-0R`, web at x = 0.15 m: resolved at 4 mm skin,
the suction anchor is on that skin's inner surface (cavity SDF 0) and 2 mm inside
its mid-surface. Rebuilt at 12 mm skin, the same anchor is 2 mm outboard of the
new mid-surface (mid-surface SDF +0.002 m). Passing `web_offsets` without
`web_y_coords` at 12 mm builds.

### Root cause
`web_y` is an inner-surface intercept for the skin it was resolved at. A thicker
skin moves its mid-surface inward past the anchor, and the foot walk only goes
outward from the anchor, so no foot exists. Raising is correct:
`test_stale_frozen_web_y_under_twist_raises_infeasible_not_blind_foot_gap`
requires it, so a caller can keep its prior gauges. The defect was that the
raise came only after the whole search, and the message did not say what to do.

### Fix
Before the search, `_extend_to_skin_mid_surface` evaluates the mid-surface SDF
at the anchor. An anchor outboard of the mid-surface raises at once, with the
distance and the remedy: re-resolve `web_y` at this skin by passing the web x
positions without `web_y_coords`, or by running `resolve_station_layout` again.
A cavity thinner than the skin still raises after the search, as before.

### Verification
`test_max_gauge_rebuild_with_frozen_web_y_fails_fast` (no foot search runs for
the stale anchor; web x alone builds at max skin). The existing stale-anchor
tests still pass.

## SG-032

**`classify_trailing_edge` called a twisted flatback sharp**

**Status:** Fixed (0.9.4)
**Area:** `extract/curves.py` `classify_trailing_edge`

### Symptom
A flatback (NACA 0018 with a 2 % or 5 % chord trailing edge) twisted 10 degrees
classified `sharp`, on both the OML ring and the shell-graph loop. Untwisted, the
same section classified `blunt`. The mesh path (`te_blunt_of_cut`) was right in
both cases.

### Root cause
The test took the largest-x point as the trailing edge and looked for a vertical
spread within `blunt_tol` of that x. That is only the trailing edge, and the edge
is only vertical, when the chord lies along +x.

### Fix
The trailing edge is now the sharpest convex-hull corner. It is blunt when a
neighbouring hull corner is also sharper than 150 degrees and lies more than
`blunt_tol` away (the two ends of the flat). A smooth nose has no such corner, so
the test needs no frame.

### Verification
`test_te_classifier_is_frame_free_on_oml_and_loop` (since 0.9.18, when the classifier went, `test_the_trailing_edge_measures_are_frame_free`): NACA 0018 / 2418 / 4412,
sharp and two flatback thicknesses, twist -35 to 60 degrees, OML ring and
shell-graph loop all classify as built.

## SG-033

**A section twisted exactly 90 degrees cannot place its web feet**

**Status:** Fixed (0.9.6)
**Area:** section build, web-foot placement (`section/cells/builders.py` `_node_of`); check in `section/assembly/plan.py`

### Symptom
`BladeGeometry([...twist=90...], "2D-F-LC-0R", ...).section_at(4.0)` raises
"web 'shear_web_0' ends 1.212e-04 m from the nearest skin junction" for NACA
0018, 2418 and 4412, sharp or flatback. Twist 60 builds.

### Reproducer
Two stations (chord 2.0 and 1.0 m, pitch axis 0.3, twist 90), `2D-F-LC-0R`,
skin 4 mm, caps 8 mm, webs 4 mm at 0.18 and 0.48 chord, `pivot_fraction=0.3`.

### Notes
Twist this large is outside normal blade tables (root twist is usually under 20
degrees).

### Root cause
`2D-F` webs are flapwise: they stay plumb in the blade frame whatever the twist.
At 90 degrees the chord is plumb too, so each web runs along the chord instead of
across the section. Its two feet then land on the leading and trailing edges and
the skin cannot be split where they meet it. Between 89.9 and 90 degrees the
failure shows as an open skin ring or a web foot off its junction. Chord-normal
(`CN`) webs turn with the section and build at 90 degrees. So this is a request
with no section, not a search along global x.

### Fix
`plan_section` raises `InfeasibleSectionGeometry` (with `web_index` and `web_x`)
when a flapwise web lies within `FLAPWISE_WEB_MIN_ANGLE_TO_CHORD_DEG` (1 degree) of
the chord, before any foot search. The message points to a chord-normal layout.

### Verification
`tests/section/test_flapwise_twist_limit.py`: 90, -90, 270 and 89.5 degrees raise.
60 and 88.9 degrees still build with `2D-F`, and `2D-CN` builds at 90 degrees.

## SG-034

**Station key points took LE and TE as the smallest and largest blade-frame x**

**Status:** Fixed (0.9.6)
**Area:** `blade/topology/map.py` `station_key_points` (`BladeCut.key_points`, `LoftGeometry.key_points`)

### Symptom
At 30 degrees of twist on a 1.59 m NACA 0018 chord, `key_points()["LE"]` sat
0.028 m from the true leading edge (about 1.7 % of chord). Found while re-checking
the nearest / `argmin` sites for SG-018.

### Root cause
The OML points are in the blade frame. Under twist, the smallest x is a point on
the skin, not the nose.

### Fix
LE and TE are the smallest and largest chord fractions in the section's own
frame (`_chord_fracs`), the rule `map_walk` already used.

### Verification
`tests/test_blade_completeness.py::test_key_points_le_and_te_follow_the_twisted_chord`:
at 30 degrees, LE and TE are the farthest pair of OML points.

## SG-035

**Web ends snapped to the nearest skin vertex with no tolerance**

**Status:** Fixed (0.9.6). Logged 2026-11-21.
**Area:** `blade/shell_graph.py` `with_web_feet_on_loop`, `blade/topology/map.py`
`_share_adjacent_skin_ends`, `blade/loft/locked_loft.py` `resample_locked`

### Symptom
Three sites move a web end to the nearest vertex of a skin chain without checking
the distance. That breaks the standing rule that topology indexes and never
relocates. Measured over the fast suite:

| Site | Calls | Moved | Largest move | Case |
|---|---|---|---|---|
| `with_web_feet_on_loop` | 4,764 | 4 | 8.0 mm | `wall_reference="oml"`: the skin mid moves out by half its thickness and the web end slides to a loop vertex instead of following the web |
| `_share_adjacent_skin_ends` | 10,756 | 3 | 48 mm | NREL 5MW reference mesh: after a zero-length panel is dropped (BG-049), the foot lands on the nearest resampled skin node |
| `resample_locked` | 116 | 18 | 6.7 mm | web drop: the skin is resampled with `arc_resample_open` and the web end goes to the nearest new vertex |

Everywhere else the move is exactly 0: the foot is already a skin vertex.

### Fix
- `wall_reference="oml"`: the skin used to be offset run by run, so every
  junction split (19 mm between run ends on a 2 m ellipse) and the web end then
  slid to whichever loop vertex was nearest. `outer_surface_loop` now offsets the
  whole loop and gives each junction one point: at a web foot, where the web's
  own line crosses the outer skin (the web is extended along itself and the
  crossed run drops the vertices beyond it); elsewhere, the mean of the offset
  ends. On the ellipse the feet land at (0.4, 0.9165), on the OML exactly.
- `resample_locked`: a web foot inside a skin run is kept as a vertex of that
  run's resample (`_resample_with_pins`). The run is resampled piecewise between
  pins at the index the foot's arc position rounds to, so locked counts do not
  change.
- `_share_adjacent_skin_ends`: each web foot is matched to the skin-region end it
  sits on before the BG-049 pin, and follows that end after it. All 14,490 feet
  in the reference-mesh tests were region ends (distance exactly 0) before the
  pin; 95 used to be moved 3 to 47 mm by the nearest-vertex search afterwards.
- Each former snap now raises `ValueError` if a foot is more than 1e-9 x the
  section scale from where it must be. No golden mesh count changed; the fast
  and slow suites pass unchanged.

Tests: `tests/test_wall_reference.py` (junctions shared, feet on the web line)
and `tests/test_locked_loft.py::test_resampling_through_a_web_drop_never_moves_a_web_foot`.
All three fail on 0.9.5.

## SG-036

**`section_properties_S` on a MultiPolygon lost each part's offset from the combined centroid**

**Status:** Fixed (0.9.6)
**Area:** `integration/shoelace.py` `section_properties_S` (public in `implicit_geometry_kernel.integration`)

### Symptom
Two unit squares centred at x = -1.5 and +1.5 gave Iyy = 0.167 m^4 about the
S-frame origin, not 4.667 m^4. Found by a new closed-form test; no test covered
the MultiPolygon branch before.

### Root cause
Each part's moments come back about the origin. The branch subtracted
`A_i c_i^2` and added `A c^2` (the combined centroid), which only gives the right
answer when every part shares the combined centroid.

### Impact
The section property pipeline does not use this branch:
`section/properties/polygons.py` `_origin_moments` sums the parts itself, so
section results and golden numbers do not change. Only direct callers of
`integration.section_properties_S` / `section_properties_Sprime` with a
MultiPolygon got wrong second moments.

### Fix
Sum the parts' origin moments.

### Verification
`tests/test_shoelace_and_csg_kernels.py::test_multipolygon_sums_its_parts`.

## SG-037

**The OML offset read each tangent from points it had already moved**

**Status:** Fixed (0.9.6)
**Area:** `blade/shell_graph_build.py` `_offset_to_outer_surface`

### Symptom
With `wall_reference="oml"`, the outer skin zig-zagged by up to 3 mm on a
2 m ellipse and peaked at r = 0.998 m, not 1.000 m. Found while fixing SG-035.

### Root cause
The loop updated points in place, so the central difference at vertex `i` used
vertex `i - 1` after it had been offset.

### Fix
Tangents come from an unmoved copy of the mid-line. The ellipse's outer skin is
now r = 1.000 m to 5e-7.

## SG-038

**`resolve_web_anchors` pads its probe window by 5 % of the chord**

**Status:** Fixed (#124)
**Area:** `section/assembly/web_layout.py` `resolve_web_anchors`

### Symptom
On a 1 m NACA 0006 at x = 0.8c, webs over cavities 0.4 and 0.6 mm deep are dropped as
`no_inner_skin_intercept`. A dense probe finds both cavities. Found while deriving
R10 (`docs/r/R10_feasibility.md`, (R10.3)).

### Evidence
The probe samples 240 points over the window, so it can miss a cavity shallower than
the spacing Δy = (T + 2p)/239. `_default_y_search` pads by p = max(0.05 T, 0.01 m),
giving Δy = 0.33 mm here. `resolve_web_anchors` builds its own window with
p = max(0.05 W, 0.01 m), where W is the chord extent, giving Δy = 0.67 mm. For six
depths from 0.2 to 2 mm the outcome equals "a sample lies in the cavity" in every
case (section example 06, check 2).

### Root cause
The window uses the x range where the y range was meant.

### Fix
`resolve_web_anchors` takes its window from `_default_y_search`, padded by the
thickness. The 0.4 and 0.6 mm cavities are now kept (section example 06 check 2;
`tests/section/test_r10_fixes.py`). A cavity shallower than Δy can still be missed:
R10 Limits 1.

## SG-039

**The cap run-out gate and the cap clamp keep different voids**

**Status:** Fixed (#124)
**Area:** `section/layout/spar_cap_runout.py` `max_spar_from_cavity`

### Symptom
`max_spar_from_cavity(h_local, t_s, gap_min=0.002)` returns
(h_local − t_s − g)/2. The clamp of `cap_feasibility_clamp` allows
d − max(1 mm, 0.15 d) for both caps together. Read with h_local the mid-to-mid depth
d + t_s, the gate's per-cap ceiling is (d − g)/2: stricter than the clamp below
d = 13.3 mm and more lenient above it. Read with h_local the outer thickness d + 2 t_s,
it is more lenient by t_s/2. `h_local` is not documented. Found while deriving R10
((R10.14)).

### Fix
`h_local` is documented as the depth between the skin mid-surfaces, d = h_local − t_s,
and the gate keeps the clamp's void max(gap_min, 0.15 d). The default `gap_min` is now
the clamp's 1 mm floor, so with defaults the gate equals a(d)/2 (section example 06
check 10; `tests/section/test_spar_cap_runout.py`). Callers that pass `gap_min=0.002`
keep a 2 mm floor and gain the 15 % term, so the gate is stricter in deep cavities
than before.

## SG-040

**Web anchors are resolved at the given skin and built at the floored skin**

**Status:** Fixed (#124)
**Area:** `section/spec/layout_resolution.py` `resolve_station_layout`; `section/assembly/plan.py`

### Symptom
`SectionGeometry(spec).execute()` raises "frozen web_y anchor ... lies outboard of
the mid-surface" for a 2D-F NACA 2412 with a skin under 1.25 mm; 1.3 mm builds.
Found while deriving R10 ((R10.1)).

### Evidence
`resolve_station_layout` probes the inner skin at the skin thickness as given;
`plan_section` floors the skin to 2.5 mm and builds the webs on those frozen anchors.
The anchor lies 2.5/2 − t mm outboard of the built skin's mid-surface: 0.25 mm at
t = 1 mm and 0.05 mm at t = 1.2 mm, equal to the reported offset (section example 06,
check 1). Between 1.25 and 2.5 mm the build succeeds but web drops are decided for a
skin thinner than the one built.

### Fix
`resolve_station_layout` floors the skin with `clamp_skin_thickness_m` before probing.
Skins of 1.0, 1.2 and 1.3 mm build and resolve the same anchors as a 2.5 mm skin
(section example 06 check 1; `tests/section/test_r10_fixes.py`).

## SG-041

**The run-out gate tests a different band from the one the build clamps**

**Status:** Fixed (#124)
**Area:** `section/layout/spar_cap_runout.py` `_placement_buildable_at_gauge`

### Symptom
For `fixed_band` placements the gate centres the band at 0.5c with the rule's
half-width; the build centres it at the pitch axis or maximum thickness (0.300c on
NACA 2412), or uses the published `chord_window`. For `per_web_pads` the gate uses a
half-width of 0.04c; the build uses `discrete_cap_chord_half_width`. The gate can
then pass a cap the build runs out, or run out a cap the build could place. Found
while deriving R10 ((R10.14)).

### Fix
`_placement_buildable_at_gauge` takes the band from `_fixed_bands`, which mirrors
`_caps_fixed_band` (published side windows or window, else the anchor: maximum
thickness, or the pitch axis from the new `pitch_fraction` argument; without it that
band is still tested at 0.5c, with a `DeprecationWarning`). `apply_spar_cap_runout` gains `pitch_fraction` and `pad_half_width`
(default 0.04c, the builder's default). Tests in `tests/section/test_spar_cap_runout.py`.

## SG-042

**The skin under a spar cap took the cap's own vertices, leaving sliver segments**

**Status:** Fixed (#227)
**Area:** `section/junctions/cap_skin_bonds.py` `_bond_one_cap`

### Symptom
On a capped section the skin and cap mid-lines carried sliver segments: on the
NACA 0024 three-cell test blade (`2D-F-LC-0R`, 0.5 mm skin, 8 mm caps, webs at
0.18 and 0.48) cut at `n_airfoil_points=161`, 42 mid-surface segments under 1 mm,
the shortest 41 µm between 3.3 mm ones (4 at 41 points, 14 at 81). A thin-wall
consumer's cross-section distortion modes broke on those walls: spurious modes at
81 points, unordered and partly negative eigenvalues at 161 (issue #226).

### Evidence
Found by a section-analysis consumer building a distortion example. The cap's own
mid-line already had segments down to 15 µm before bonding: `_airfoil_offset_arc`
merges an 80-point uniform grid with the offset locus's vertices and drops only
exact duplicates, so the two spacings beat. Bonding then inserted every cap
vertex's foot on the skin. Merging only the sub-millimetre walls brought the
consumer's lowest distortional eigenvalue to 2.388 1/m⁴ at 41, 81 and 161 points.
The first statement of the issue blamed the bond pass's merge distance; that was
the wrong pass.

### Root cause
`_bond_one_cap` made the cap-to-skin correspondence by inserting each cap vertex's
foot on the skin, so the skin under a cap was the union of its own vertices and
the cap's grid. Under decision 0004 the cap is an eccentric laminate on the skin
mid-surface (`offset_regions()`), so the skin needs none of the cap's vertices.

### Fix
The skin keeps its own vertices: only the feet of the cap's two ends are inserted
on it, and an interior cap vertex with no skin vertex beside it is dropped, so the
cap runs through the partners of the skin vertices (all on its own polyline). At
161 points the capped segments are no shorter than a tenth of their median, and
the consumer's lowest mode is 2.388 at 41 and 81 points. Golden numbers move: the
skin `bay_0` and cap walls of `tests/golden/blade.json` have fewer vertices (for
example 119 to 41); cells and OML are unchanged. Test:
`tests/section/test_cap_footprint_slivers.py` (fails before the fix). Short
segments that remain come from elsewhere: a web foot beside a skin vertex
(0.2 mm) and the trailing-edge closure.

## SG-043

**A spar cap's bond spills 0.52 mm onto the skin panel past the aft web foot**

**Status:** Open (#242)
**Area:** `section/junctions/cap_skin_bonds.py` `_bond_one_cap`, `bond_caps_to_skin`

### Symptom
On `2D-F-LC-0R` (NACA 0024, chord 1 m, pitch axis 0.3, skin 0.5 mm, caps 8 mm,
webs 2 mm at 0.18 and 0.48, cut at z = 3 m) each spar cap is bonded to two skin
panels at 81 and 161 aerofoil points: `bay_0` over 300.86 mm and
`skin_<side>_surface:trailing_edge` over 0.522 mm (3 points). At 41 points only
`bay_0` is a host. The cap ends on the aft web's line (x = 180 mm), but the
perpendicular foot of that end on the sloped skin lands 0.52 mm aft of the web foot,
on the next panel. At 41 points the foot falls within `_PAIR_MERGE_FRACTION` of the
web-foot vertex and is paired with it, so whether the spill appears depends on the
aerofoil discretisation.

### Evidence
Found in the cap-skin bonding deprecation review (2026-12-08), re-measured on main
8a20590 (0.9.9). The script in #242 prints `list(cap.bonds)` at 41 and 81 points.
Host points of the spilled bond: x = 180.52, 180.34 and 180.00 mm on the trailing-edge
skin, paired with cap points at x = 180.00, 179.84 and 179.50 mm.

### Root cause
`_chain` joins every skin arc of the cap's surface into one polyline, and
`_bond_one_cap` projects each cap vertex onto that chain with no bound at the web
feet. A cap that ends at a web projects past the web foot wherever the skin slopes:
the offset is about the cap-to-skin distance (half cap plus half skin, 4.25 mm here)
times the skin slope.

### Impact
- The spilled feet are inserted as vertices on the trailing-edge skin within 0.52 mm
  of the web foot. The mid-surface then has segments of 0.343 mm and 0.180 mm at the
  aft web foot on each side, at 81 and 161 points; at 41 points there are none. These
  are the "web-foot" short walls (about 0.2 mm) that remain once SG-042 is fixed
  (checked on #227's branch), so they are this defect, not a separate web-foot one.
- `SectionWall.bonds` lists the trailing-edge panel as a host. A consumer that takes
  the cap's extent from its bonds extends the cap 0.52 mm past the web foot.
- The shell graph and mesh are not affected: `blade/shell_graph_build._mid_surface`
  drops a bond shorter than the cap thickness on a non-primary host, which hides the
  spill rather than preventing it. Golden numbers are not affected.

### Fix
None yet. Under decisions 0004 and 0016 the cap's footprint ends at the web foot.
Planned with the cap-footprint windows that replace the bond pass (deprecation
review of cap-skin bonding); until then the bond could be clipped to the cap's own
panel.

### Verification
To add with the fix: a test that the cap's footprint has one host panel at 41, 81
and 161 points.

## SG-044

**Flapwise end-bay cores took the wrong side of their web and double-counted the middle bays**

**Status:** Fixed (#285)
**Area:** `section/assembly/members.py` `_flapwise_core`, `section/assembly/clip_algebra.py` `FlapwiseStrip`

### Symptom
In every `F` layout (cores in the bays, all webs flapwise) the core fore of the first
web and the core aft of the last web were on the wrong side of their web. On
`2D-F-LC-0R` (NACA 2412, chord 1 m, no twist) the three cores had 543.3, 288.1 and
389.2 cm², 1220.6 cm² in all, in a cavity that holds 644.3 cm². With one web the two
cores swapped labels.

### Evidence
`emit_constructive_polygons`: `sandwich_core_0` overlapped all of `sandwich_core_1`,
and so did `sandwich_core_2`; core 0's bounds ran from the first web to the trailing
edge.

### Root cause
`flapwise_web_normal` points to the leading edge, so `n·p` falls from fore to aft.
`_flapwise_core` gave the fore bay `half_lt` (`n·p < c`, which is aft of the web) and
the aft bay `half_gt`. The SDF route read the two modes the other way round from the
polygon route (`FlapwiseStrip` `half_lt` was `n·p >= c`), so the SDF cores came out
right and the two routes disagreed.

### Impact
Section properties of every `F` layout with two or more webs counted the middle bays'
cores two or three times; with one web the labels were swapped. Golden numbers carried
it (114 core entries over 19 layouts). Walls, mid-lines, cells, the shell graph and
the mesh were not affected.

### Fix
The fore bay is `half_gt` and the aft bay `half_lt`. `FlapwiseStrip` now reads both
modes as `flapwise_bay_clip` does (`half_lt` is `n·p <= c`), so the SDF and the
polygons agree. Golden numbers moved on purpose (`golden-change`).

### Verification
`tests/section/test_flapwise_core_bays.py`: on `1A`, `2D`, `4D` and `5D` `-F-LC-0R`
at 0° and 15° the cores are pairwise disjoint and ordered from the leading edge, with
web k between cores k and k+1. All eight fail before the fix.

## SG-045

**Twisted spar-cap and core polygons self-intersect: the GEOS validity check always said valid**

**Status:** Fixed (#286)
**Area:** `geos/lib.py` `is_valid`; seen in `section/boundary/cores.py` `emit_constructive_polygons`

### Symptom
`4D-F-LC-0R` (NACA 2412, chord 1 m, golden gauges) at 15° twist: both spar-cap polygons
failed `shapely.is_valid` with a self-intersection near x = 0.38 m, at the first web.
Across the catalogue, 181 constructive polygons were invalid at 15° and 35° (caps and
cores) and none at 0°.

### Evidence
Shoelace areas were close to the untwisted ones (69.4 and 71.2 cm² against 70.5 and
70.3 cm²), but Booleans with a cap were unreliable: GEOS raised `TopologyException`,
and `OPS.intersection` reported a 168.5 cm² overlap with `sandwich_core_1`, more than
the cap. The kernel's own `Polygon.is_valid` said True for the same ring for which
`OPS.explain_validity` said "Self-intersection".

### Root cause
`geos.lib.is_valid` declares `GEOSisValid_r` with `restype = c_char`, so the call
returns one byte, and `bool()` of any one-byte string is True. Every validity check
passed, so `ensure_polygon` never ran `make_valid`. The rings themselves come from
rotating the chord-frame polygons by the twist: a cap cut by a web whose square end
meets the sloping inner skin at one corner keeps a sliver past the web face, and after
the rotation its edges cross at round-off.

### Impact
Invalid rings reached every consumer of `emit_constructive_polygons` (section
properties, the green backend, plots, exports) on twisted sections. Areas and moments
were nearly right, so golden numbers did not show it; Booleans on the regions did.
Blocked `SectionCut.solid_regions()` (plan L10) and the area tiling of decision 0040.

### Fix
`is_valid` compares the returned byte with 1, so an invalid ring is reported and
`ensure_polygon` repairs it. Golden numbers unchanged.

### Verification
`tests/section/test_geos_wrapper.py::test_is_valid_reports_an_invalid_ring` (a bow-tie
is invalid, a box valid) and `tests/section/test_constructive_region_validity.py`
(every region of four layouts at 0°, 15° and 35° is valid and the regions are
pairwise disjoint). Across the catalogue: 0 invalid, 0 overlapping pairs. Both fail
before the fix.

## SG-046

**`ensure_polygon` swallowed every error around `make_valid`, including an `AttributeError` on collections**

**Status:** Fixed (#391)
**Area:** `section/boundary/polygons.py` `ensure_polygon`

### Symptom
Found by the no-masking ratchet (decision 0048, plan RB7), not by a wrong number. The
validity check and repair were wrapped in `try: ... except Exception: pass`, so a
repair was silent and any error inside it vanished.

### Evidence
Removing the `except` made 195 tests fail with
`AttributeError: 'GeometryCollection' object has no attribute 'is_valid'`: an
overlay that returns a collection reached the validity check, raised, and the error
was swallowed.

### Root cause
The check ran on every geometry, but only polygons and multipolygons carry
`is_valid`. A collection is split into its polygonal parts further down, and each part
comes back through `ensure_polygon`, so the swallowed error happened to be harmless.
The same `except` would also have hidden a GEOS failure inside `make_valid`.

### Impact
None on results (golden numbers unchanged). Repairs of invalid polygons were not
recorded anywhere, so a result could not say it had been repaired.

### Fix
Only polygons and multipolygons are checked. An invalid one is repaired with
`make_valid` and a provenance event (`kind="repair"`, with the area before and after).
No `except`.

### Verification
`tests/section/test_repair_events.py`: a bow-tie is repaired with exactly one repair
event that gives its area, and a valid square leaves none. The 195 tests above pass.

## SG-047

**A web foot beside a skin vertex leaves a wall segment 5 nm long**

**Status:** Fixed (#564, issue #549)
**Area:** `section/midlines/skin_split.py` `_open_arc_between`, `split_skin_at_junctions`

### Symptom
A round section (`Airfoil.ellipse(1.0)`, chord 1 m, pitch axis 0.5, `2D-F-LC-0R`,
skin and webs 4 mm) has two mid-surface segments 5.2e-9 m long, one on each skin,
where the aft web's foot stands beside the crown vertex.

### Evidence
A thin-walled section model of that mid-surface, with one 0 degree carbon laminate on
every wall, gives an axial stiffness of 2.1e8 N; with the two points of each pair
merged it gives 3.5e9 N. A skin segment of length `d` put beside one foot changes the
axial stiffness by 6e-3 at `d = 1e-9` m, 2e-5 at 1e-7, 2e-6 at 1e-6 and 3e-9 at 1e-5.

### Root cause
The skin is split at the foot's arc length, and each arc kept every vertex more than
1e-9 m from the split. The web axis crossed the skin 5.2e-9 m from a vertex, so both
points stayed. Any distance above the coincidence tolerance could occur.

### Impact
A consumer that solves the bending of the walls round the section divides by the
segment length, so its stiffness was lost to round-off with no warning. A cap end
beside such a foot was also kept apart from it, because the distance at which
`bond_caps_to_skin` pairs the two is a fraction of the shortest neighbouring segment.

### Fix
A skin vertex within a thousandth of the skin gauge of a web foot gives way to the
foot. The foot does not move, so the standing invariant holds: the web is still
emitted at its true extent. The skin polygon moves by less than that distance times
the sine of its turn at the vertex (under 0.1 micrometre for a 4 mm skin that turns
1 degree). The ends of a skin half-ring keep their vertices.

### Verification
`tests/section/test_web_foot_skin_vertex.py`: with the web 0 to 3 micrometres from the
vertex no segment is shorter than the limit, the foot stays on the web axis and is a
node of the skin, and the cells keep their area. The model above gives 3.5e9 N.

## SG-051

A per-web cap pad trimmed near the trailing edge changes its width in steps along the blade.

### Evidence
On the gallery blade's `5C-F-LC-0R` the aft pad's area falls from 256 to 245 mm² between
z = 11.74 and 11.75 m, and by as much again every 75 mm to the tip; between the steps it
falls by 0.3 mm² per 10 mm. The layered solid took a step for one of the geometry and
refused the chunk from 10 to 12 m (sweep of #480).

### Root cause
`_symmetric_extent_about_center` (family C, and B) trimmed the pad to the nearest of the
33 samples of the cavity's depth at which the two caps do not fit. As the section shrinks
that sample changes, and the end moves by the samples' spacing, 1.2 mm here on each side.

### Impact
A pad that is trimmed was up to one sample spacing too wide on each side, so the void
between the caps fell below its minimum by the change of the depth over that spacing.
Pads that fit untrimmed are not touched.

### Fix
The pad ends where the allowance, linear between the samples, falls to the heights' sum
(R10.9).

### Verification
`tests/test_numeric_degenerate.py::test_symmetric_cap_pad_ends_where_the_allowance_between_samples_falls_to_the_heights`.

## SG-048

A cap centred on the thickest point (family B) moves back and forth along a tapering blade.

### Evidence
On the gallery blade's `1B-F-LC-0R` (chord 2.2 to 2.4 m) the pressure cap's centre, every
40 mm from z = 2.0 m, moves by -8.7, +4.3, -2.2, -2.2, +4.4, -8.9 mm; between 2.68 and
2.80 m by -11.1, +2.9 and -11.2 mm. The thickest point of the blend moves forward smoothly.

### Root cause
`max_thickness_chord_x` took the thickest of 200 samples of the polygon's thickness. The
thickness is level near its maximum, so the largest sample is decided by where the
polygon's vertices fall, and it changes by several samples between near sections.

### Impact
The single cap of the B layouts, and everything built on it: its edges, the shell mesh's
lines and the solid's columns moved in steps. On a NACA four-digit section the station was
off the closed form by 1.6e-3 of the chord.

### Fix
The station is the maximum of a weighted cubic fit to the samples within 2 % of the
largest (R5.13). It is 2e-4 of the chord off the closed form.

### Verification
`tests/section/test_structural_family.py::test_the_thickest_station_moves_smoothly_along_a_blend`
and `test_the_thickest_station_of_a_naca_section_is_the_closed_forms`.

## SG-050

**A cap window from chord fractions leans off its fractions on a twisted section with flapwise webs**

**Status:** Fixed (#571)
**Area:** `section/assembly/build_spar_caps.py` `_caps_fixed_band`

### Symptom
Found by checking the published blades in the data checkout against their own layups
(plan row LT2, V10). Where the webs are live and the twist is large, both spar caps
sat off the file's arcs while keeping their width. Inboard of where the webs begin
they were right. On a synthetic blade (NACA 0024, 2 m chord, pitch axis at 0.3,
`2D-F-LC-0R`, webs at 0.3 and 0.5, `cap_windows=((0.25, 0.55),)`, twist 20 degrees)
the suction cap's mid-surface ran from 0.212 to 0.517 of chord and the pressure cap's
from 0.289 to 0.580. At zero twist, or with chord-normal webs, both were at 0.25 to
0.55.

### Evidence
The error was half the section's depth times `tan(twist)`, with opposite signs on the
two sides. Building the same section untwisted and placing it by the twist once put
the caps on their window, so the cause was in the section, not the loft's placement.

### Root cause
With every web flapwise, a fixed band is the strip between two lines parallel to the
webs (R5.8). The lines went through `(lo, y_c)` and `(hi, y_c)`, with `y_c` the
section's mid-height at the band centre. That keeps a catalogue band centred, but a
window from a blade definition gives where each cap ends on its own side. Lines
parallel to plumb webs through mid-height meet the suction skin `(h/2) tan(theta)`
aft and the pressure skin as far forward.

### Impact
Every blade built with cap windows and flapwise webs at non-zero twist: the windIO
reader (whose per-side windows are the layup's arcs), `cap_windows` and
`cap_x_from_pitch`. The cap moved along the chord, so its share of the flapwise and
edgewise second moments and the flap-edge coupling were wrong inboard. Catalogue
layouts do not use windows: the golden numbers are unchanged.

### Fix
For a window given as chord fractions (`CapPlacementRule.chord_window` or
`side_windows`), each edge line leans with the webs about the cap's own mid-surface at
`lo` and `hi` on that side (`_cap_mid_y`). Catalogue bands keep their mid-height
pivot.

### Verification
`tests/blade/test_cap_windows_twist.py`: the caps' mid-surface ends are on the window
to `1e-4` of chord at twists of 0, 12 and -20 degrees, for `cap_windows`,
`cap_x_from_pitch` and per-side windows, and with chord-normal webs. The six twisted
cases fail before the fix. V10 checks the published blades' cap arcs.
## SG-049

**The cap fitting never returns where the caps stop fitting exactly at a web's centre**

**Status:** Fixed (#574)
**Area:** `section/assembly/cap_feasibility.py` `_symmetric_extent_about_center`

### Symptom
The shell mesh of `5C-CN-PA-0R` on the gallery blade at `h` = 0.12 m with automatic
stations never came back. Nothing was raised.

### Evidence
The sizing contract's survey over the 120 catalogue layouts at three settings: 359
of 360 cases ended, and this one was still in the loop after half an hour. At the cut
it had reached, the web's centre was x = 1.947662994435163 m and the nearest sample at
which the caps do not fit was one rounding step from it.

### Root cause
The pad's half-width was taken down with `nextafter(half, 0)` until the infeasible
samples were outside the pad. The step is the last digit of the half-width, not of the
place. With a half-width of 2.2e-16 m that is about 1e15 steps to move the pad's end by
one rounding step of `c`.

### Impact
The build of a section hangs at isolated span stations of layouts with a pad per web
(families B and C). No result was wrong.

### Fix
The half-width goes down by the spacing of floating-point numbers at the centre, so the
loop ends within a few steps. Where it reaches zero the pad runs out, as it does for a
sample on the centre. The golden sections are unchanged.

### Verification
`tests/test_numeric_degenerate.py::test_a_cap_pad_ends_at_once_where_the_infeasible_sample_is_a_rounding_step_from_its_centre`.
