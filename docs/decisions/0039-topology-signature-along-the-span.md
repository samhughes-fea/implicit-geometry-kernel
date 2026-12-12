# 0039. Topology along the span is a step function; events are its jumps

*Accepted by the maintainer on 2026-12-12 (issue #282, PR #283).*

**Decision.** A blade's topology signature is the set of runs, faces and branches its
shell graph has at each span position: a step function of `s`. A topology event
(`TopologyEvent`: a web, cap, bay, rib, stringer or tip closure appearing or going) is a
jump of that function, reported with its span position. Applying the events from the root
reproduces the signature at every station.

**Why.** `topology_diff` compares two stations and returns events without a position, so
a consumer that needs to know where a web ends or a cap runs out brackets it with more
cuts. Plan row F6 (a topology signature) and the ASM hand-off's topology events (KG5)
both need the same object.

**Follows.**
- Closure checks in `tests/canonical/test_topology_signature.py`: on a blade whose
  topology changes, events applied from the root rebuild every station's signature,
  no event is reported between equal signatures, and the shared runs are the
  intersection. All pass on 0.9.11.
- Code (after acceptance): the span position of each event (the crossing, not a
  station), built on `blade/shell_graph.py`, not on the deprecated `StationNetwork`.
- Ply drops (maintainer's boundary supplement, 2026-12-12): topology events stay runs
  (webs, caps, bays, ribs, stringers, the tip closure) and carry no ply keys. The
  drops a ply book defines are reported by `drop_stations`, with the layer keys that
  start and stop at each station.
