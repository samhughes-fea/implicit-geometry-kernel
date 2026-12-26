# 31 · Topology along the span

Figure R11.3 of the R manual: a blade's topology is a step function of the span
([decision 0039](../../../docs/decisions/0039-topology-signature-along-the-span.md)).
`topology_signature` names the runs, faces and branches of one cut; `topology_events`
places each change (a web running out, a stringer starting or ending, the tip
closure) at its span position. `blade_skeleton` follows the junctions and free edges
through the stations and `joint_angles` measures each web foot. The field side is
[R11 · Blade field and section probe](../../../docs/r/R11_blade_field.md), Section 3.4.

![The signature along the span, the skeleton curves, the web-foot dihedrals and a section's skeleton nodes](figures/topology_along_the_span.png)

```bash
python examples/blade/31_topology_along_the_span/topology_along_the_span.py
```

## Checks

| # | Result | Equation | Value |
|---|---|---|---|
| 1 | Events applied from the root rebuild the signature at every station, and each sits at the change | decision 0039 | 6 events; all 41 stations |
| 2 | The stringer's ends are forced stations | (R8.8) | `forced_stations` (2.5, 6.0) |
| 3 | The field brackets the web's end and the probe reports the next event | (R11.6) | bracket 0.076 mm against 1 mm; the stringer's two ends are field events and the jet at s = 5 m has its run (BG-118 fixed) |
| 4 | Skeleton curves start and end at the stringer's terminations | decision 0039 | z = 2.5 and 6.0 m; the shell graph's core runs lie inside the skin (BG-119 fixed) |
| 5 | Web-foot dihedrals stay inside 30-150 deg | `joint_issues` | 77 to 103 deg |

↑ [blade examples](../README.md)
