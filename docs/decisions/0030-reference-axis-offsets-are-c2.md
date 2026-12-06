# 0030. Reference-axis offsets are a C2 cubic spline; PCHIP stays for the other span laws

*Proposed for the maintainer's review on 2026-12-06 (issue #219, BG-072).*

**Decision.** Where the loft would build the two offset laws (sweep and prebend,
`offset[0]` and `offset[1]`) as PCHIP ([0014](0014-smooth-authored-span-laws.md)),
it builds them as `structure.CubicSplineLaw`: the C2 cubic spline with not-a-knot
ends through the same knots. They pass the same leave-one-out density check, and
offsets that fail it stay linear, as before. `span_law_interp` records `"cubic"`
for them. Chord, twist, pitch axis and thickness keep PCHIP.

**Why.** The offsets are the reference axis ([0024](0024-sections-normal-to-a-curved-axis.md)),
and its curvature and the Darboux vector of its frames are their second
derivative. PCHIP is only C1: its second derivative jumps at every knot. On the
IEA 15 MW windIO prebend the jumps reach 3.3e-3 1/m against a peak of
4.0e-3 1/m, a sawtooth that a consumer cannot use for curvature corrections.
PCHIP is chosen for the other laws because it never passes a neighbouring knot,
which keeps a chord or thickness from bulging; an axis offset has no such bound,
so the C2 spline costs nothing there.

**Follows.** Through the IEA 15 MW knots the axis moves by at most 0.28 mm and
its slope by 0.04 degrees, so section placement barely changes; the golden numbers,
which are not built from offsets that pass the check, are unchanged. A
`PchipLaw` passed for the offsets by hand is still read as given, and its
curvature still jumps.
