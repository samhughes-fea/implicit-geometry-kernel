# 0043. Members are records in (s, a); both doors compile to them

*Accepted 2026-12-12 (plan gap G2).*

**Decision.** Each structural member (a web, a spar cap, a core, a band, a stringer)
is one record: its host, a span window `[s0, s1]` whose ends are crossings
([0039](0039-topology-signature-along-the-span.md)), its edges as arc positions in
metres or as `Inset`s ([0031](0031-metric-layer-edges-and-partial-layers.md),
[0037](0037-position-around-the-wall.md)), and its gauge from its stack
([0036](0036-position-through-the-wall.md)). Catalogue layout codes, authored laws and
windIO files all compile to records at the door ([0033](0033-one-blade-two-doors.md)
rule 1). The section builder and every feasibility gate read the same record. A
layout family letter names a preset; it does not switch the builder's behaviour.

**Why.** `BladeGeometry` takes 35 arguments, with several ways to say each thing: a
web by layout chord fraction, `web_positions` (fractions, two-foot pairs or a
callable), `web_offsets`, `web_x_from_pitch`, `web_tilt_deg` or the windIO region
graph; a cap by the layout's rule, `cap_windows`, `cap_x_from_pitch`,
`cap_edge_reference`, the region graph or layer extents. `blade_from_windio` gives a
file a catalogue family from its web count (no web B or A, one web C, two or more D)
and the first span row's cap window, then overrides it. Family letters then steer
the builders (`section/layout/cap_placement.py`, `layout_resolution.py`,
`spar_cap_runout.py`). A gate and a builder that read the same member two ways
disagree: SG-039, SG-040 and SG-041 were that, and BG-031, BG-044, BG-096 and SG-022
were a reader and a partition measuring one member differently.

**Follows.**
- Closure check in `tests/canonical/test_member_records.py`: a catalogue blade
  compiles to member records that rebuild its cuts (strict `xfail`: no records yet).
- With the code: each of the 40 catalogue presets compiled to records reproduces
  today's golden numbers; a windIO blade's records round-trip to the file's arcs; the
  old arguments stay as door formats that compile to records.
