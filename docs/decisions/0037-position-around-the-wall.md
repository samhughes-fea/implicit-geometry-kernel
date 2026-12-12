# 0037. Position around the wall: one arc length in metres; t and insets are derived

*Accepted by the maintainer on 2026-12-12 (issue #282, PR #283).*

**Decision.** At a station, the canonical coordinate around a section is the arc length
`a` in metres along the skin loop's mid-line (and along each web's mid-line for a web).
Loop partitions are intervals of `a` that tile the loop with no gap or overlap. A
partition's normalised `t` is `(a - a0) / (a1 - a0)` on its interval; a metric band edge
(`Inset`, [0031](0031-metric-layer-edges-and-partial-layers.md)) is a distance in `a`;
a windIO arc fraction is converted to `a` once on import, under the convention the import
report names ([0033](0033-one-blade-two-doors.md) rule 2).

**Why.** Three coordinates describe the same position today: `t` per partition, `Inset`
metres, and the windIO arc conventions. Each is right on its own, but a consumer that
mixes them has to know which partition's `t`, measured on which line. One coordinate in
metres removes the choice, and decision 0033 already makes metres canonical on the surface.

**Follows.**
- Closure checks in `tests/canonical/test_wall_coordinate.py`: loop runs join end to
  start round the loop and their lengths add to the mid-line's skin length; `host_width`
  is the partition's interval; a metric edge round-trips through `t` to round-off at
  every station it is resolved at (it is linear between stations, as the mesh is). All
  pass on 0.9.11.
- Code (after acceptance): `a` and the partition intervals reported on the shell graph
  and on the station hand-off, so a consumer never rebuilds an arc length.
