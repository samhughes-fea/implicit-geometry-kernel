# 0024. Sections may be cut normal to a curved reference axis, with rotation-minimising frames

**Status.** Accepted, 2026-12-03 (maintainer: "Accept as drafted", which takes the
recommended answer to each question at the end). The measurements below come from
[`scripts/prototypes/curved_axis_cuts.py`](../../scripts/prototypes/curved_axis_cuts.py).

*Note, 2026-12-15 (0.9.14, plan CR17):* the public `section_normal_at` (function and
`BladeGeometry` method) is removed; the normal section is
`blade.probe(field, s, plane="normal")` ([decision 0041](0041-a-section-is-a-probe-of-one-blade-field.md)).
The builder's normal cut stays private as the independent measure of the section twist.

**Decision.**

1. The plane a blade is *authored* in stays the plane of constant `z`. Stations,
   aerofoils, twist and offsets keep their meaning, `section_at(z)` keeps cutting
   in that plane, and it stays the default.
2. The kernel gains a second cut, opt in: the section in the plane through the
   axis point `r(s)` normal to the axis tangent. It is made by re-slicing the
   loft's outer mould line in that plane and running the **unchanged** 2-D
   section builder on that outline, so walls, caps, webs, labels and both
   property backends work as they do today.
3. The frame of record along the axis is the **rotation-minimising frame**
   (RMF, by double reflection) turned about the tangent by the authored twist.
   Its Darboux vector is analytic ([0017](0017-analytic-surface-derivatives.md)):
   bending curvature from the axis law, twist rate from the twist law. Today's
   `reference_axis_frames` projects the twisted chord direction onto the normal
   plane instead. On a planar axis that shortens the twist to
   `atan(cos θ tan τ)` (0.008° at most on IEA 15 MW, 0.11° on IEA 22 MW); when
   prebend and sweep combine it also picks up twist that is in no law.
4. Rotations are interpolated on SO(3) by log/exp **only where frames are the
   input**: a list of station frames, frame averaging, a later axis-normal
   authoring mode. The authored twist stays a scalar span law
   ([0014](0014-smooth-authored-span-laws.md)) and is not re-interpolated as a
   rotation.
5. A normal cut needs a C1 axis and enough curvature radius. It is refused when
   the offset law is linear (the knots are kinks) or when the axis's radius of
   curvature is smaller than the section's reach on the concave side, because
   neighbouring cut planes would then cross inside the section.

## Context

Every section is cut normal to `z` ([R1](../r/R1_frames.md), Limit 3;
[U6](../u/U6_limitations_performance.md)). Prebend and sweep only shift each
section sideways, so on a prebent blade the cut is a slanted slice of the shell,
stretched by `1/cos θ` along the direction of the slope `θ`. Since #151 the
kernel already reports a curved, smooth axis: `span_interp="auto"` puts the
offsets of both IEA published blades on PCHIP, and `reference_axis_frames`
returns tangent frames and a Darboux vector along it (its bending curvature
matches the PCHIP axis's with a median relative difference of 3e-9). Only the cut ignores it.

Conventions differ downstream. PreComp and the windIO files are read with
sections normal to `z` (the section-model consumer's BeamDyn exporter says so in
its docstring and calls the gap "second order in the slope"). BeamDyn takes its
sections normal to its curved axis. DNV's Bladed cuts "approximately normal to
the blade's local curvature" by default and lets the user give the plane normal
instead ([Bladed, default section plane orientation](https://bladednextgen.dnv.com/documentation/modelling/blades/BladeSectionDefinition/DefaultBladeSectionPlaneOrientation.html)).
The windIO documentation describes the grid "along the, possibly curved,
reference_axis" but, in the parts read, does not state the section plane. So
both planes are in use, and the `z` plane has to stay available for comparison
with PreComp.

## Evidence

Three blades: IEA 15 MW (4 m tip prebend, 117 m), IEA 22 MW (7 m prebend,
137.8 m), and a synthetic IEA 15 MW with a 4 m aft tip sweep added, growing as
the square of span from 25 % of the length (prebend and sweep together, so the
axis is not planar). Published blades read from a private blade data
checkout (hard rule 15); only summary numbers are given here.

### The axis

| | IEA 15 MW | IEA 22 MW | IEA 15 MW + sweep |
|---|---|---|---|
| Largest axis slope | 5.7° | 11.5° | 7.7° |
| Smallest radius of curvature (PCHIP axis) | 46.5 m | 31.2 m | 36.6 m |
| Smallest radius / local chord | 69 | 8.1 | 62 |
| Kinks if the offsets fell back to linear | 0.17° (17 over 0.1°) | 0.26° (51 over 0.1°) | 0.19° (34) |
| Cut-plane overlap at a kink, chord × kink | 14 mm | 9 mm | 15 mm |

The radius is far larger than the section on all three, so normal planes do not
cross inside a section. A linear offset law would make them cross at every knot,
hence point 5. PCHIP is C1, not C2: its curvature steps at the knots (on IEA
15 MW the largest step is 0.0108 against 0.0078 1/m either side), which a
normal cut does not care about but a beam's initial curvature will see as a step
per knot.

### The section

Normal cut against `z` cut at the same axis point, in per cent. *OML* is the
closed outer mould line as a solid polygon; *walls* is the full section (skins,
caps, webs from the windIO structure) built by today's 2-D builder on each
outline, measured as uniform-modulus thin-wall moments `∑ t ds y²`. The
round trip (`z` outline through the re-slice path against `section_at`) agrees
to 0.05 % or better, so the path itself adds no error.

| Blade, span | Slope | OML area | OML `I_flap` | OML `I_edge` | Walls area | Walls `I_flap` | Walls `I_edge` |
|---|---|---|---|---|---|---|---|
| IEA 15 MW, 70 % | 3.5° | −0.19 | −0.54 | −0.20 | −0.01 | −0.44 | −0.02 |
| IEA 15 MW, 85 % | 4.6° | −0.34 | −0.98 | −0.36 | −0.03 | −0.73 | −0.05 |
| IEA 15 MW, 95 % | 5.4° | −0.47 | −1.36 | −0.49 | −0.07 | −0.97 | −0.08 |
| IEA 22 MW, 85 % | 7.1° | −0.80 | −2.32 | −0.86 | −0.09 | −1.73 | −0.15 |
| IEA 22 MW, 95 % | 9.9° | −1.57 | −4.51 | −1.69 | −0.22 | −3.23 | −0.36 |
| IEA 15 MW + sweep, 85 % | 6.2° | −0.51 | −0.64 | −0.79 | −0.12 | −0.81 | −0.36 |
| IEA 15 MW + sweep, 95 % | 7.3° | −0.74 | −1.02 | −1.16 | −0.21 | −1.03 | −0.59 |

Inboard of 50 % span every change is under 0.05 %. The pattern is the
foreshortening the geometry predicts: the `z` cut stretches the section by
`1/cos θ` along the slope, so it overstates the solid's flap moment by about
`cos⁻³ θ` and the thin walls' by about `cos⁻² θ`; prebend moves the flap
moment, sweep the edge moment. Wall area barely moves because the builder lays
each wall's thickness in the cut plane either way. The in-plane chord angle
turns by at most 0.24° (swept blade) and the chord shortens by at most 0.17 %.
A normal cut of the outer mould line takes about 20 ms on top of the section
build.

### Frames

| | IEA 15 MW | IEA 22 MW | IEA 15 MW + sweep |
|---|---|---|---|
| Today's projected frame against RMF + twist | 0.008° | 0.11° | 0.27° |
| Per-bay SO(3) geodesic between station frames against RMF + twist | 0.075° | 0.090° | 0.082° |

On a planar axis the projected reference direction is already rotation-minimising;
the gap there comes from projecting the twisted chord, which turns the twist
`τ` to `atan(cos θ tan τ)`. It is largest where twist and slope are both large
(IEA 22 MW near the tip, 5.9° of twist on a 10° slope). With prebend and sweep
together the projection also picks up twist that is not in the twist law (the
0.27° is accumulated root to tip). The chord of a normal cut itself lies at
about `atan(tan τ / cos θ)`: neither frame is the cut's chord, so the frame is a
stated reference and a consumer turns section tensors by the stated angle. A log/exp geodesic between station
frames is a different interpolant from "RMF, then the twist law": it spreads
the twist and the bending turn evenly per bay. The 0.08° to 0.09° gap is small,
but it would put a second, unauthored twist law into the kernel, hence point 4.

## Options considered

- **Keep `z` cuts only.** No work, but the kernel stays wrong for any consumer
  whose beam takes sections normal to its axis (BeamDyn, a geometrically exact
  beam). On IEA 22 MW that is −3.2 % in flap moment at 95 % span, more than the
  "second order" note suggests.
- **Cut normal to the axis by default.** Matches beam theory, but every
  comparison with PreComp and the windIO conventions would change, and nothing
  would be left to validate against. Rejected for now.
- **Author stations in axis-normal planes** (Bladed's default). The loft would
  become a sweep along the axis in arc length `s`, and the shell mesh's `(t, z)`
  patches ([0015](0015-partition-mesher.md)) would become `(t, s)`. A much
  larger change, and no input in use needs it. Left for its own decision.
- **Second cut, opt in, by re-slicing (chosen).** Exact for the loft as
  authored, leaves the 2-D builder, the mesh and every default alone, and the
  prototype shows it reuses the builder unchanged.

## Impact

**Golden numbers.** None move. The default cut is unchanged, the golden blade
(`scripts/snapshots.py`) is straight, and on it the normal cut equals the `z`
cut to 0.0 m. The API snapshot gains the new names only.

**`reference_axis_frames`.** Its `e1` turns by 0.008° at most on IEA 15 MW,
0.11° on IEA 22 MW and 0.27° on the swept variant; on a straight axis it is
unchanged. As a public function's result changes, it would take
`frame="projected" | "rmf"` with a `DeprecationWarning` when left out and flip
to `"rmf"` a release later, as the cosine sampling did (#167).

**Consumers** (all opt in; the `consumers` CI job sees no change until one
does):
- *anisotropic-section-model.* Its BeamDyn exporter cuts at `z` and states the
  gap. It can take normal cuts at the BeamDyn key points instead, and keep `z`
  cuts for PreComp comparisons.
- *1d-fem.* `blade_beam_job` builds a prebent blade as a chain of straight
  elements with `k_y0 = k_z0 = 0`, taking `section_at(z_mid)`. With normal cuts
  and the analytic Darboux vector it can give curved elements their initial
  curvature and sections in the elements' own planes; element frames should
  then be the RMF + twist frames, so section and element agree.
- *shell-fem.* None. The shell surface is the same surface whichever way it is
  sliced; only rib planes would change, and they stay at constant `z` (below).
- *laminate-constitutive-model.* None; it does not import the kernel.
- *Reference comparisons.* Anything compared with PreComp or windIO
  `elastic_properties` keeps using `z` cuts.

**Ribs and the shell mesh.** Unchanged: ribs and the tip closure stay in
constant-`z` planes, and the mesh stays on `(t, z)` patches. Ribs normal to the
axis would be a later, separate choice.

## Interaction with the trailing-edge pinch

The deferred pinch (the skin mid-surface stops short of the trailing edge, 0.5
to 2.6 % of the chord, and IEA 15 MW edgewise stiffness lands 4 to 8 % below
PreComp) and this proposal are independent and do not block each other:

- **Different places.** The pinch is inside the 2-D builder; a normal cut only
  changes the outline the builder receives. The pinch carries into normal cuts
  unchanged, and fixing either leaves the other's numbers alone, to second
  order.
- **Different sizes.** On IEA 15 MW the normal cut moves wall edgewise
  stiffness by 0.08 % at most, 50 to 100 times less than the pinch; even with
  4 m of sweep it is 0.6 %. Prebend acts on flap, where the pinch does little.
- **Different baselines.** The pinch is validated against PreComp, which cuts
  at `z`, so that work stays on `z` cuts whatever is decided here. The normal
  cut is validated against the `z` cut through the same builder, so the pinch
  cancels in that difference.

The one ordering that matters: consumers should not quote normal-cut stiffness
as an absolute, validated number (against a BeamDyn deck, say) while the pinch
is open, because its 4 to 8 % edgewise error is larger than what the normal cut
corrects. So the pinch should be reopened before consumers adopt normal cuts
(step 3 below), not before the kernel work.

## The work

1. **Axis.** A reference-axis object on the blade: C1 check of the offset law,
   arc length `s(z)` and its inverse, tangent and curvature from the law's own
   derivatives, RMF + twist frames, analytic Darboux vector;
   `reference_axis_frames(frame=...)` as above. Geometry and frames only.
2. **Normal cut.** `BladeGeometry.section_normal_at(...)` (name to settle)
   returning a `SectionCut` in the tilted plane with its frame, built by
   re-slicing the outer mould line and the unchanged builder; web feet and cap
   windows placed on the normal outline by the same arc rules as the `z` cut;
   refusals of point 5; a V-document check that it equals `section_at` on a
   straight blade and matches the `cos θ` foreshortening on a uniformly inclined
   prism. R1 Limit 3 and U6 then say "the authored and default cut planes are
   normal to `z`".
3. **Consumers**, in their own repositories, after the trailing-edge pinch:
   normal cuts for the BeamDyn export and the beam's initial curvature.

Wave 2 of the direction review places this in 0.9.10 to 0.9.11.

## Questions settled

1. The normal cut is a second, opt-in cut; `z` stays the authored and default
   plane.
2. `reference_axis_frames` moves to RMF + twist through a deprecation cycle.
3. SO(3) log/exp is kept to frame-valued inputs; the twist stays a scalar law.
