# V10 · Published blades against their own definitions

## 1. Purpose

[V5](V5_published_blades.md) checks that a published blade's loft passes through the
planform knots of its file. A windIO 2 file says more than its planform: where each
spar cap starts and ends on the outer mould line, and the section's thickness ratio
along the span (`rthick`), which windIO uses to blend the aerofoils between their
positions. This document checks those two against the file itself. Both checks
were written to prove a fix: [SG-050](../d/D7_bug_log/section.md#sg-050) for the cap
arcs, [BG-182](../d/D7_bug_log/blade.md#bg-182) for caps where the file has none,
[BG-181](../d/D7_bug_log/blade.md#bg-181) for the wall gauges, and
[BG-180](../d/D7_bug_log/blade.md#bg-180) for the blend. Before each fix the
check fails on every blade that gives the quantity.

The blade files are read from a data checkout outside version control. Nothing
computed from them is committed here: this page states the checks and the bounds
they assert, never the errors they measure
([decision 0010](../decisions/0010-no-private-data.md)).

## 2. Checks

Every windIO 2 blade of the checkout is built by `BladeGeometry.from_windio`. Each
check runs on the blades that give its quantity.

| Check | What is compared | Bound | Constant |
|---|---|---|---|
| Spar-cap arcs | At those of the 49 span fractions from 0.02 to 0.98 where the file has a cap of width, the two ends of each cap's mid-surface, put on the outer mould line by their nearest point and measured in the file's own arc measure (from the trailing edge, or from the base's mid-point where the file's arcs include the base), against the file's `start_nd_arc` and `end_nd_arc` | $10^{-2}$ of the local chord | `CAP_ARC_TOL` |
| Wall gauges | At 48 span fractions between those above, each section's skin, each side's cap and each web against the file's layers for that wall added (skin layers named shell, skin or triax; each side's `spar_cap` layers; each web's layers; cores left out), where the file has a layer | $10^{-9}$ relative | `GAUGE_RTOL` |
| No cap where the file has none | At 49 span fractions from root to tip, a section outside the span of the file's cap layers has no cap wall | none | |
| Thickness between aerofoils | At a quarter, half and three quarters of every bay between aerofoil positions, the section's peak $t/c$ against `rthick` carried onto the two aerofoils of the bay, (R3.21) | $10^{-3}$ | `RTHICK_TOL` |

The cap bound is not round-off. The kernel reads a cap window on the cap's
mid-surface while the file gives it on the outer mould line, so the ends differ by
the skin and half the cap times the turn of the surface across the cap. Where a
file's cap has no width at a span fraction (start and end equal), it is not checked
there. The thickness bound covers the difference between the loft's chord samples
and the finer samples the blend sets its weight on.

`rthick` is followed relative to the two aerofoils, not absolutely: a file's
`rthick` at an aerofoil position can differ from the thickness of the aerofoil it
puts there, and the kernel keeps the aerofoil as given.

## 3. How it runs

`tests/validation/test_published_blade_definitions.py`, marker `slow`, reads the
checkout at `PRIVATE_DATA_DIR` (or a git-ignored `private_data/` folder) and skips
without one, so CI skips it and it runs on a maintainer's machine.

## 4. What is not checked

- **One side without the other.** Where a file gives a cap on one side only, the
  section still takes the base layout's caps, so the side with none gets a floor-thick cap
  ([BG-183](../d/D7_bug_log/blade.md#bg-183), open).
- **Webs and the outer mould line** at the definition stations, and the planform
  laws between knots: these are checked locally but not yet recorded here.
