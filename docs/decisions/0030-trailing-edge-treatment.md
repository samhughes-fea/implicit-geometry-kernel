# 0030. Trailing edge: one rule from root cylinder to sharp tip

**Status.** Accepted, 2026-12-05 (maintainer: one centre-line bond shell, as it
matched the exact solid within 0.13 % in every case tried, and every aft face,
flatbacks and the root cylinder included, gets its own closure partition; this takes
the proposed answer to each question at the end). The
measurements below come from
[`scripts/prototypes/trailing_edge_treatment.py`](../../scripts/prototypes/trailing_edge_treatment.py).
No code in `src/` changes with this record.

**Amended, 2026-12-08** (amendment 1, maintainer): three trailing-edge shapes, and no
structure thinner than two plies. See [Amendment 1](#amendment-1-three-shapes-and-a-two-ply-floor).

**Amended, 2026-12-09** (amendment 2, maintainer): a face is a closure until the
skins' mid ring pinches, not until the stacks meet. See
[Amendment 2](#amendment-2-closure-until-the-mid-ring-pinches).

**Decision.**

1. **The shell follows the medial axis behind the point where the stacks meet.**
   The skin mid-surfaces stay where they are (decision
   [0004](0004-cap-on-skin-mid-surface.md), [0016](0016-property-only-sub-partitions.md)).
   Behind the point where the suction and pressure stacks meet, the trailing edge
   is one wall, the **trailing-edge bond**, on the section's medial axis, from the
   ring's trailing-edge vertex to the outer mould line (OML): to the point of a sharp
   trailing edge, to the middle of the face of a thin blunt one. Its node thickness
   is the local section thickness `h(s)`. The suction skin, the pressure skin and
   the bond meet at one node row, a Y junction like a web foot.
2. **No material is counted twice.** Each skin node also carries its available
   depth (the distance to the medial axis), so a consumer clips a stack laid from
   the mould line where the two sides' stacks would overlap. The kernel places the
   layers (decision [0028](0028-layer-extents.md)); the clipping rule and the filler
   material stay with the caller.
3. **An aft-facing face is a named closure, at every station that has one.** The
   arc of the OML whose outward normal is within 45° of the chord direction is a
   skin partition `trailing_edge_closure` on the same mid ring: the flatback face,
   the aft arc of a root cylinder or a round trailing edge. It is always there when
   the face is taller than the stacks beside it, not switched by a gap threshold.
   Its own thickness and layers step on it as properties (0016, 0028). A web at an
   interior chord position (a trailing-edge web) stays an ordinary web.
4. **The section is classified by continuous measures, not one flag.** Each
   station reports the face height, the stacks' meeting point, the bond length and
   the closure arc, all from the OML and the stack thickness. The heuristic
   `te_blunt_eps = 2 t + 0.005 c` and its blunt/sharp flag go through a deprecation.
5. **Span transitions.** Closure and bond exclude each other by geometry: a closure
   exists where the stacks do not meet before the face, a bond where they do (amended:
   [where the mid ring pinches](#amendment-2-closure-until-the-mid-ring-pinches)), and
   both shrink to zero at the span where the face height equals the stacks
   beside it. The partition mesher keeps the rows of both through the blade
   (decision [0018](0018-terminations-on-persistent-mesh-lines.md)) and changes
   over in one bay per crossing: the closure, one element tall by then, ends in a
   row of triangles, and the bond starts as an all-quad strip, as a web does. A
   closure shorter than a minimum height folds into the bond; a bond shorter than
   a minimum length is lengthened by moving its root forward (both minima are set
   by amendment 1: two plies). Hysteresis stays, so
   a section that grazes the crossing does not flicker.
6. **The reference at the trailing edge is the exact solid, not PreComp.** The
   kernel already has it: the OML minus its inner offset, overlap counted once,
   through either property backend ([0023](0023-green-theorem-property-backend.md)).
7. **Opt in first.** `trailing_edge="medial"` on the blade; today's behaviour stays
   the default for one release, with a deprecation notice that names the release in
   which `"medial"` becomes the default. Golden numbers stay unchanged until that
   release.

## Context

### What the kernel does today

* The skin mid-surface is `buffer(-t/2)` of the OML, with `t` the station's thinnest
  skin gauge (`OuterSkin.midline_polyline`). Behind the point where the local
  thickness falls to `t` the ring has nothing left, so it ends in a single vertex,
  0.05 % to 0.5 % of the chord ahead of the OML trailing edge on the generic sections
  below, and up to 2.6 % on IEA 15 MW sections built from PreComp sector stacks.
* A section is called blunt when the gap between the ring's two trailing-edge
  corners is more than `2 t + 0.005 c` (`te_blunt_eps`), held along the span with
  hysteresis (`te_blunt_flags_for_cuts`). Blunt sections keep the ring's aft segment
  as a skin `wrap` region; the others map both corners to one vertex, which pinches
  a finite face shut.
* Consumers lay each element's stack from the OML inward (eccentricity downstream,
  0004). Forward of the pinch the two sides' stacks overlap and both are counted;
  behind it nothing is meshed.
* The solid side of the section is already right: the skin solid is the OML band
  `-t <= phi <= 0` and a TE insert fills the cavity, so section properties from
  the solid count the trailing edge once.

### What the prototype measures

Generic cambered NACA sections, one isotropic material, each side's stack laid
from the OML inward: a skin gauge forward and a thicker trailing-edge stack aft of
80 % to 85 % of the chord, as a TE reinforcement. Percent against the exact solid:

| Case | Open (% c) | Pinch (% c) | EI edge: PreComp-like | today | proposal | EA: PreComp-like | today | proposal |
|---|---|---|---|---|---|---|---|---|
| A sharp 18 %, skin 4 mm only | 0 | 0.24 | +0.67 | 0.00 | +0.01 | +0.22 | 0.00 | 0.00 |
| B sharp 18 %, TE stack 20 mm | 0 | 0.24 | +4.48 | +3.75 | +0.04 | +3.72 | +3.13 | +0.07 |
| C sharp 18 %, TE stack 40 mm | 0 | 0.24 | +8.41 | +7.92 | +0.09 | +11.09 | +10.48 | +0.33 |
| D sharp 24 %, skin 10, TE 40 mm | 0 | 0.36 | +5.46 | +4.45 | +0.13 | +4.00 | +3.29 | +0.20 |
| E sharp 30 %, skin 20, TE 60 mm | 0 | 0.53 | +5.07 | +3.83 | +0.12 | +3.34 | +2.57 | +0.21 |
| F thin blunt 0.3 % c, TE 20 mm | 0.30 | 0.05 | +1.77 | +1.73 | +0.05 | +1.52 | +1.48 | +0.09 |
| G blunt 1 % c, TE 20 mm | 1.00 | 0.05 | -0.36 | -0.40 | -0.36 | -0.25 | -0.28 | -0.25 |
| H flatback 5 % c, skin 20 mm | 5.00 | 0.18 | -0.28 | -0.59 | -0.28 | -0.10 | -0.21 | -0.10 |
| I flatback 10 % c, skin 40 mm | 10.0 | 0.36 | -0.55 | -1.08 | -0.55 | -0.21 | -0.42 | -0.21 |

Three findings:

1. **PreComp is not a trailing-edge reference.** Counting overlapping stacks twice
   puts its edgewise EI 0.7 % to 8.4 % above the solid on sharp sections with a TE
   stack. This is the effect 1d-fem found on IEA 15 MW (PreComp 6 % high outboard,
   within 0.5 % once the TE skins are clipped).
2. **Today's pinch is two errors that partly cancel.** The lost tip is small; the
   double-counted overlap forward of it is not: +3.8 % to +7.9 % edgewise on sharp
   sections with a TE stack. That it lands near PreComp is coincidence, not
   validation. shell-fem's example 24 reads 4 % to 8 % *below* PreComp on IEA 15 MW
   because two more things act there: its mid ring uses the median sector gauge,
   so the pinch is 0.5 % to 2.6 % of the chord, and both its adapter and the blunt
   flag close finite faces (the flatback TE web is not modelled).
3. **The medial bond matches the solid** within 0.13 % edgewise and 0.33 % axially
   on every case, and the closure keeps flatbacks within the thin-wall error of the
   rest of the section.

### Where real blades sit

The open windIO blades sweep through every regime, and the current flag cuts
across one of them (opening over chord, opening over the thinnest skin gauge):

| Span | IEA 15 MW | kernel flag | IEA 22 MW | kernel flag |
|---|---|---|---|---|
| root to 0.15 | cylinder to flatback, 2 to 7 % c, 4 to 5 t | blunt | flatback 10 to 33 % c | blunt |
| 0.20 to 0.60 | flatback 1 to 2.3 % c, 9 to 29 t | blunt | 1.1 to 2.9 % c, 7 to 35 t | blunt |
| 0.65 to 0.70 | 0.5 to 0.7 % c, 4 to 6 t | **sharp** | 0.9 % c, 5 t | **sharp** |
| 0.75 to 0.95 | 0.16 to 0.26 % c, 1 to 2 t | **sharp** | 0.35 to 0.76 % c, 1 to 4 t | **sharp** |

Neither blade has a sharp trailing edge anywhere: the tip of IEA 15 MW is still open
by 0.16 % of the chord. Outboard of about 65 % span the kernel pinches faces of 3 to
25 mm shut, and with the TE reinforcement's thickness on top of the skin those
sections are thin-blunt: the stacks meet before the face, which is the bond's case.

## Options

### Mid-surface behind the meeting point

| | Option | For | Against |
|---|---|---|---|
| **M1** | Keep the pinch (today) | No change | Double count forward, lost tip behind; sliver folds that CalculiX turns inside out (`straighten_slivers` in consumers) |
| **M2** | **Medial bond** (chosen) | Matches the solid; one shell with one laminate, as the maintainer prefers for cap and skin; Y junction already exists at web feet | New branch kind (outward from the loop); consumers must build the bond's laminate |
| M3 | Both skins continue on the medial axis as two coincident sheets with eccentricity ±h/4 | Continuous across the span crossing; each side keeps its own laminate | Duplicate elements on shared nodes: health checks, exports and solvers that expand shells into bricks all stumble |
| M4 | Skin nodes on the OML near the trailing edge, laminate offset inward | Reaches the TE | Brings back the offset-facet torsion error that made the kernel move to mid-surfaces (shell-fem U7: GJ 7 % to 35 % low), and still counts the overlap twice |

### Blunt and flatback faces

| | Option | For | Against |
|---|---|---|---|
| B1 | Today: unnamed `wrap` segment carrying the skin gauge, switched by the gap flag | No change | Real faces pinched shut outboard; a flatback cannot carry its own laminate; thick skins move the threshold |
| **B2** | **Named `trailing_edge_closure` partition by the aft-facing arc** (chosen) | Same rule for cylinder, round TE and flatback; continuous along the span; layers bind to it by name or arc (0028) | One more partition name for consumers (0020) |
| B3 | Close a flatback with a web, as the old station mesher did | Matches PreComp's TE web | A face is part of the outer loop and the aero surface, not a branch inside it; webs cannot take layers by OML arc |

### Transitions along the span

| | Option | For | Against |
|---|---|---|---|
| T1 | Per-station flag with hysteresis (today) | No change | A label decides topology; the switch station is set by a heuristic, not geometry |
| **T2** | **Continuous measures; one changeover bay per crossing on persistent rows** (chosen) | The crossing is where the geometry says; the rest of 0018 is unchanged | One row of triangles in the changeover bay, a second exception to all-quad skins beside 0007 |
| T3 | Two meshes tied at the changeover station | All-quad | Multi-point constraints in every consumer, against the reasons for 0004 and 0016 |

## What the kernel and the consumers own

The kernel (decision [0001](0001-geometry-only.md)): the medial axis and `h(s)`, the
meeting point, the bond and closure as partitions of the shell graph and the mesh,
node fields `h` and available depth, layer extents placed on them (0028), the
changeover bay, health checks that know the Y junction. Consumers: the laminate of
the bond (both sides' layers clipped, plus filler), the closure's laminate, and the
eccentricity of every stack (0004).

## The work

| Id | What |
|---|---|
| TE1 | Geometry and measures: medial axis of the aft section, `h(s)`, meeting point, aft-facing arc, bond length, closure height, per station; V document against analytic wedges and flatbacks; deprecate `te_blunt_eps` and the blunt flag |
| TE2 | Section: bond branch and closure partition on `shell_graph()` and `mid_surface()`, node fields, region names under 0020; opt-in `trailing_edge="medial"` |
| TE3 | Partition mesher: bond strip, closure partition, changeover bay, health-check rules for the Y junction and the closure; fuzzer over the regimes above |
| TE4 | windIO reader: TE layers onto the bond and closure hosts (0028) |
| TE5 | V check of thin-wall and shell section properties against the exact solid, all regimes; examples; default flips to `"medial"` one release later with golden numbers updated |

Decision [0024](0024-sections-normal-to-a-curved-axis.md) step C3 (consumers adopt
normal cuts) can go ahead once TE3 is merged and consumers have rerun their
blade comparisons on it.

## Questions settled

1. **Bond or coincident sheets?** Chosen: one bond shell (M2), as caps and
   skins are one shell.
2. **Closure always named where an aft-facing arc exists**, cylinders and round
   trailing edges included? Chosen: yes (B2).
3. **One row of triangles in each changeover bay** (T2), as a documented exception
   to all-quad skins? Chosen: yes.
4. **The exact solid replaces PreComp as the trailing-edge reference** in the V
   documents and consumer comparisons? Chosen: yes; PreComp stays as a
   comparison with its double count stated.

## Amendment 1: three shapes and a two-ply floor

**Accepted, 2026-12-08** (maintainer). It records the maintainer's revision of the
trailing-edge taxonomy.

1. **Three shapes, no sharp structure.** A blade's trailing edge is
   **cylindrical** (a root circle, no trailing edge), **blunt** (round, no
   vertex) or **truncated** (a flat face between two vertices). A single-vertex
   trailing edge is not built: no blade is made that way. The outer mould line
   may still be given sharp (an aerofoil's coordinates, the aero geometry), and
   the kernel keeps it as given. The structure resolved on it is truncated.
2. **The floor is two plies.** Where the section is thinner than
   `t_min = 2 t_ply` there is no room for one ply from each side, so no
   structure is resolved there. The bond stops at the **truncation point**: where
   the section, measured across the camber line (along its normal), is `t_min`
   thick. It ends on that cut, normal to the camber line and `t_min` long, and the
   sliver behind it carries no structure. A face lower than
   `t_min` is no closure: the structure ends on it as it would on a point.
   The trigger is the thickness, not whether the OML has a vertex, so a face open by less than
   two plies (the IEA 15 MW tip is open by under 1 mm) is treated as a point
   would be, and the change along the span stays continuous.
3. **`t_ply` is the caller's, with a default.** The kernel holds no ply data
   (decision [0001](0001-geometry-only.md)): `BladeGeometry(trailing_edge_ply_thickness=)`,
   in metres, default 1 mm (`t_min = 2 mm`). 0 resolves the bond to the point.
4. **Minima of point 5.** The minimum closure height is `t_min`. The minimum bond
   length is not separate: a bond ends at the truncation point, and a bond of zero
   length is no bond.
5. **Names.** The kernel's older "blunt" (the flatback of `classify_trailing_edge`
   and of `te_blunt_eps`, BG-005) is the "truncated" shape here; "blunt" now means
   round. `classify_trailing_edge` moves to these three shapes when it is unified
   with the measures in TE5.

On the earlier record: the cases in the prototype and the R6 and V1 checks with a sharp
point stay as checks of the measures at `t_ply = 0`. The loss of the sliver
behind the truncation point against the exact solid (about `t_min^2 / (4 tan a)`
per section for a wedge of half-angle `a`) is measured in the TE5 V check.

## Amendment 2: closure until the mid ring pinches

**Accepted, 2026-12-09** (maintainer). Point 5 put the changeover where the face
height equals the two stacks beside it. The TE5 V check against the exact solid
showed that rule counts a blunt face twice when the face is taller than half the
stacks but lower than both: the skins' mid ring still has an aft segment there, the
skin runs keep it, and the bond is added from the ring's vertex as well. On a
NACA 2424 with a 40 mm face at 2 m chord and 20 mm to 30 mm skins that gave
+1.8 % to +2.5 % edgewise EI and up to +0.9 % EA (BG-081).

1. **The changeover is where the mid ring pinches.** A face is a closure while the
   mid ring keeps an aft segment: the margin is `H_F - D_F / 2` (R6.20), the face
   height less half the depth the two stacks need. Where the stacks overlap ahead of
   such a face, the skin runs are clipped to their available depth, as on any
   section. A bond starts only where the mid ring pinches to a vertex.
2. **Measured.** On the case above the closure is within 0.1 % of the exact solid
   for every gauge up to 25 mm; at the changeover itself (skin about equal to the
   face) both sides of it are within 0.8 %, against 1.5 % for the pinch. The check
   is `tests/blade/test_trailing_edge_v_check.py`.
3. Moving the Y junction to the middle of the face was tried and only halved the
   error; clipping the skin on the aft segment was not taken, as it keeps two
   structures on one face.

The changeover moves outboard on a blade whose face shrinks along the span: a face
between `D_F / 2` and `D_F` was a bond and is now a closure. Default `"pinch"`
blades and golden numbers are unchanged.
