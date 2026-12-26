# 0053. Every directory of the library has a door, and code enters it there

*Asked for by the maintainer on 2026-12-22: "I like to structure my code base in
directory levels with stabilised API at each layer", and on the purpose: to
"categorise/group, and correctly stack code through the directory levels, to then have
internal/private API freezing at each level", so that nested operations read as a
"crystal clear logical flow" for teaching and documentation. Proposed in this record; accepted
when its pull request merges. Extends [0002](0002-sdf-self-contained.md) and the public
tiers of [API stability](../u/U5_stability.md). Plan rows DL1 to DL9, issue #455.*

**Decision.** The public freeze stops at the first level of packages; this record
carries the same idea down every level of `src/implicit_geometry_kernel/`. Four rules:

1. **Every directory has a door.** A directory that holds modules is a package whose
   `__init__.py` declares `__all__`. That list is the directory's door: the names the
   rest of the kernel may use from it.
2. **Enter through the door.** Code outside a directory imports from the directory,
   never from a module behind it. From `blade/loft/`, `section` is a door and
   `section.layout.section_layout` is two levels past it. Inside one directory,
   modules import each other directly, and a module may import from the modules of the
   directories above it (`tolerance`, `_numeric`).
3. **Underscore names stay home.** A name that starts with `_`, or a module that does,
   is private to the directory that holds it and to the directories below that one. It
   does not cross into a sibling.
4. **Siblings have one order.** The subdirectories of a directory, and its own modules
   taken together, are ordered, and imports point one way along that order. Two
   siblings never import each other, at module level or inside a function.

**Why.** The first purpose is clarity. Code is grouped by what it is about and
stacked by what it stands on, over the whole library, and each directory level is one
step of that stack with one list of names. The tree then reads as the flow, and the
manuals can teach it one door at a time. One example of such a flow: the blade field
is probed to a section jet, the jet's walls in one plane are a cut, and a cut is made
of mid-lines with thicknesses. A reader, and a change, can then stop at a door. What a directory offers is
one list; how it does it can be rewritten without touching its callers. Today the
five downstream packages already work this way (every one of their kernel imports is
a package door), and the kernel's own code does not: of the imports in `src/` that
cross a directory boundary, about one in six names the door. Rule 4 is what makes
rule 2 workable. A package's `__init__.py` imports its modules, so two siblings that
import each other through their doors meet a half-built package; an order removes
the cycle, where an import moved inside a function only hides it.

**How it is checked.** `scripts/check_doors.py` reads the source with `ast` and lists
every breach of the four rules. `tests/test_doors.py` fails on a breach that is not in
`docs/door-baseline.txt`, and on a baseline line that no longer happens, so the
baseline only shrinks. On the day of this record it holds 5 directories without a
door, 396 file-to-module imports past a door, 28 underscore names across a boundary and
15 two-way sibling pairs.

**What a second-level door promises.** A door below the first level is stable inside
the kernel, not to downstream packages: nothing new is public, and the tiers of the
public names do not change. A name leaves an inner door in the same pull request that
changes every caller. Once a package's baseline lines are gone, the signatures behind
its doors join a snapshot beside `tests/golden/api.json` (plan row DL9), so a changed
inner signature is seen in review the way a public one is.

**Follows.**

- Grouping and stacking come first, freezing second. Every module has a group and a
  level in one map of the whole library (plan row DL2), drawn from the import graph
  and from how the objects nest, not from the history of the files; a module in the
  wrong place moves before its door is frozen. No single chain of objects sets the
  shape of the tree.
- Going down a level means going inside a step: a door names what it is built from
  and what it gives back, and its package docstring says so in a few lines (what
  comes in, what goes out, which door is below). The module map
  ([D11](../d/D11_module_map.md)) is generated from the same doors.
- Where the code's construction runs against the nesting it teaches, the mismatch is
  a plan row, not something a door hides. Today a jet is built on a cut from the
  section builder, where decision
  [0041](0041-a-section-is-a-probe-of-one-blade-field.md) makes the cut a view of the
  jet; the directories for field, jet, cut and mid-line with thickness are laid out
  for 0041's direction (plan row DL7).
- A new directory comes with its door, and a new import across a boundary uses the
  door. If the name is not on the door yet, add it there.
- A baseline line is removed by fixing the import or the order. Moving an import
  inside a function, or renaming an underscore name, without settling which side owns
  the code, is not a fix.
- When a name is wanted on both sides of a two-way pair, it moves down to the sibling
  both may import, or to a new one below both.
- Tests may import a module directly to test it. A test of behaviour that a door
  offers imports the door (plan row DL9 counts these).
- The order of the packages in [ARCHITECTURE.md](../../ARCHITECTURE.md), and of
  `section/`'s pipeline, is the order rule 4 checks once their rows are done.
- The work is taken one package at a time, the settled packages first; `blade` and
  `mesh` follow when the shell and solid meshers stop moving, so the rule does not
  compete with them for the same files.

**Amendment 1 (2026-12-22, plan row DL2).** The map this record asked for is
[docs/internal/STACKING_MAP.md](../internal/STACKING_MAP.md). It adds six stacking
rules that decide where a module goes before its door is frozen: group by subject,
with a mathematical name where one exists; one band of levels per directory; records
below builders; file formats at the edge; a door holds no logic; and no file longer
than 1,000 lines, not counting lines that are only a comment. The line limit is
checked by `scripts/check_doors.py` (`long-file`) against the same baseline. A fourth
directory level is allowed under `mesh/solid` only. Reading blades from files without
an upward import is [decision 0054](0054-a-blade-is-built-from-one-definition-record.md).
