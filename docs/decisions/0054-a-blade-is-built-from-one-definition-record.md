# 0054. A blade is built from one definition record

*Asked for by the maintainer on 2026-12-22: "the best long term solution ... to produce
blades from windIO files". Proposed in this record; accepted when its pull request
merges. Applies [0033](0033-one-blade-two-doors.md) rule 1 and
[0043](0043-members-are-records.md); removes the one upward import that
[0053](0053-a-door-at-every-directory-level.md) found between the loft and a file
reader. Plan rows BD1 to BD6, issue #458.*

**Decision.** Between every input and the loft stands one frozen record,
`BladeDefinition`. Five rules:

1. **One record.** A `BladeDefinition` holds everything that defines a blade and
   nothing that is computed from it: the stations of the outer shape (aerofoil, chord,
   twist, pitch axis), the reference-axis offsets, the span laws and their kinds, the
   member records of 0043, the layer extents of
   [0028](0028-layer-extents.md), the transverse members and the tip closure, the
   trailing-edge treatment of [0030](0030-trailing-edge-treatment.md), the wall
   reference, and the import report when it came from a file (0033 rule 2). Positions
   are metres and the span position is `s` ([0044](0044-span-position-is-s.md)). It
   holds no word of any file format and no layout family switch: a family letter names
   a preset that compiles into records.
2. **Every door produces it.** The windIO reader, the planform CSV reader, a
   `BladeConcept` and plain keyword authoring each return a `BladeDefinition`. A reader
   is a function from a file to a record; it builds nothing.
3. **One way in to the loft.** `BladeGeometry(definition)` builds the blade. The
   keyword form `BladeGeometry(stations, layout, ...)` stays as authoring: it compiles
   its arguments to a definition and takes the same path, so there is one constructor
   body. The loft imports no reader. `blade.from_windio(source)` at the package door is
   `BladeGeometry(read_windio(source))`.
4. **A writer is the inverse of its reader.** `write_windio(definition)` takes the
   record, not a built blade. Reading what was written gives the record back, to a
   stated tolerance, for everything the format can hold; what it cannot hold is listed
   in the report, not dropped.
5. **The record is data.** It is frozen, comparable and serialisable. A span law in it
   is a table with its interpolation kind or a named law. A function given at the
   authoring door is kept as a callable law that the record marks as not serialisable,
   and the archive refuses it by name, as it does today.

**Why.** Today a blade's inputs have no name. The constructor takes 35 arguments and
keeps them as `self._inputs = locals()`; the windIO reader turns a file into those
arguments, calls the constructor itself and stores the whole source document on the
blade as `_door` so the archive can rebuild it; a concept returns a dictionary of
keyword arguments; and `BladeGeometry.from_windio` makes the loft import the reader
that imports the loft. The archive, the recipe digest, the provenance record and
`with_parameter` ([0045](0045-design-derivatives-of-the-field.md)) each reach for the
inputs their own way. One record gives all of them the same object, makes "the same
blade" a comparison of two values, and lets each door be tested without building a
loft. It is also the level below `loft/` that 0053 asks for: definition, then loft,
with the readers at the edge.

**Follows.**

- `blade.windio` and the other readers sit above `blade.definition` and beside, not
  below, `blade.loft`; neither imports the other. The package door composes them.
- The recipe digest is the digest of the definition. The archive stores the definition
  and no longer stores a source document; an archive written before this record still
  loads through its `_door` entry.
- A design parameter is a path into the definition; `with_parameter` returns a
  definition with one value replaced, then builds.
- `BladeGeometry.from_windio` and `BladeGeometry.from_concept` stay as aliases for one
  released `0.9.x` with a `DeprecationWarning` that names `blade.from_windio` and
  `BladeGeometry(concept.definition(...))`, then go. The keyword form of the
  constructor is stable and is not deprecated by this record.
- `BladeDefinition` starts provisional (U5) and is promoted to stable once the windIO
  round trip of rule 4 passes on the reference blades.
- Golden numbers do not move in any step: the same arguments reach the same loft.

**Not decided here.** Whether the keyword form of the constructor is ever retired in
favour of building the definition first; that is a public break and would need its own
record.
