# 0027. The windIO 2.x blade reader is part of the library

**Decision.** The kernel reads a whole blade from a windIO 2.x file in its library:
`read_windio_outer_shape(source)` gives the stations and the chord, twist, pitch-axis
and offset span tables over $z$, and `BladeGeometry.from_windio(source, concept=None,
**kwargs)` builds the blade. By default the structure is the file's (layout, web feet and
cap windows placed on the blade's own sections, wall regions, transverse members and the
skin, cap and web gauges). Given a `BladeConcept`, that concept's layout and spanwise
scheme go inside the file's outer mould line instead. `write_windio(geo, version="2.0")`
writes a windIO 2.0 document that the reader takes back.

The reader takes windIO's twist as the kernel's $\theta$ (R1.3), with
`twist_sense="nose_down"`. It reads windIO 2.x only and refuses a 1.x file
(`outer_shape_bem`). It refuses an aerofoil named without coordinates, and a file with
fewer than two aerofoil positions, naming what is missing: it never invents a section.

**Why.** Reference blades and parametric concepts reach the kernel the same way, as
stations plus a layout; only who makes the stations differs. The library could read a
windIO file's structure but not its outer shape: the full reader lived in example 08,
which example 22, five test modules and a prototype script loaded from that file. So a
consumer that wanted a published blade wrote its own outer-shape reader and handed the
kernel stations, geometry the kernel should own (decision 0009). Every file in the
private blade catalogue is windIO 2.0 or 2.1.1, and its other formats (sector
layups, NuMAD, PreComp tables) are converted to windIO there, so windIO 2.x is the one
adapter the kernel needs. The example's reader also placed the twist nose up, which
mirrors windIO's twist (BG-071).

**Follows.**
- Examples 08 and 22 call the library. `load_windio` in example 08 is a thin wrapper.
- `write_windio(geo)` without `version` still writes the old `outer_shape_bem` block,
  with a `DeprecationWarning`; the default becomes `"2.0"` in 0.9.10 and `"1"` goes then.
  (2026-12-15: done in 0.9.15, five releases late; `version="1"` now raises.)
- Wall thickness read from the file's layers is geometry (it places the mid-lines);
  materials and fibre angles stay downstream (decision 0001).
- A blade the catalogue gives without aerofoil coordinates is completed in the
  catalogue, not in the kernel.
- Recorded as maintainer decision of 2026-12-04.
