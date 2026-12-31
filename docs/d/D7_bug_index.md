# D7 · Bug and fix log

Every geometry defect found in the kernel is logged with its symptom, the evidence,
the root cause, the fix and the test that keeps it fixed. Entries stay after they
close. GitHub Issues is the live tracker ([D10](D10_tracker.md)); these logs are the
technical record that outlives an issue thread. Changelog lines cite the ids.

## Logs

| Prefix | Covers | Log | Entries | Open |
|---|---|---|---|---|
| SG | One station: layouts, walls, mid-lines, cells, feasibility (`section/`, `catalogue/`) | [section](D7_bug_log/section.md) | SG-001 to SG-046, SG-048 to SG-051 | 1 |
| BG | The loft, spanwise members, the shell graph and the shell mesh (`blade/`, `mesh/`) | [blade](D7_bug_log/blade.md) | BG-001 to BG-072, BG-080 to BG-108, BG-110 to BG-125, BG-127 to BG-152, BG-154 to BG-157, BG-160 to BG-173, BG-178, BG-180 to BG-185, BG-190 to BG-214, BG-216 to BG-236, BG-238 to BG-258, BG-261, BG-268, BG-269, BG-273, BG-274, BG-276 to BG-284, BG-286, BG-289, BG-291, BG-293 to BG-297, BG-299, BG-302 to BG-305, BG-308 to BG-310, BG-312, BG-313, BG-316 to BG-319, BG-321, BG-322, BG-325, BG-328, BG-330 to BG-334, BG-336, BG-338, BG-340 to BG-345 | 68 |
| CF | Coordinate frames and transforms (`frames/`) | [frames](D7_bug_log/frames.md) | CF-001 to CF-006 | 0 |
| SD | Signed distance fields and CSG (`sdf/`) | [sdf](D7_bug_log/sdf.md) | SD-001 to SD-004 | 0 |
| IN | Integration: shoelace and quadtree (`integration/`) | [integration](D7_bug_log/integration.md) | IN-001, IN-002 | 0 |

Counts as of 2026-12-29. Some older BG entries carry `BL-nnn` ids from a retired
log at the repository root; the blade log says which.

## Open defects

A shell mesh that looks wrong: start at
[Find out why a shell mesh looks wrong](../u/U3_how_to/bad_shell_mesh.md), which goes from the sign to the entry.

- [BG-340](D7_bug_log/blade.md#bg-340): a shell element takes its wall from the inboard end of its bay, so a wall that tapers is one-sidedly off (#778).
- [BG-341](D7_bug_log/blade.md#bg-341): a layer that passes between an element's nodes is lost or doubled, and is not flagged (#779).
- [BG-342](D7_bug_log/blade.md#bg-342): a layer's thickness is read at one point of the element, so a change of it inside the element is missed (#780).
- [BG-343](D7_bug_log/blade.md#bg-343): a layout that lives between a row and the middle of a bay is not seen by the shell mesh (#781).
- [BG-344](D7_bug_log/blade.md#bg-344): on a curved shell mesh a layer that covers part of an element has the wrong share (#782).
- [BG-345](D7_bug_log/blade.md#bg-345): a layer on a wall that is not there, or on the trailing-edge bond of a cut, is left out with no word (#783).
- [BG-310](D7_bug_log/blade.md#bg-310): near a round root, an element of the trailing-edge closure that also covers the start of a spar cap carries the closure's wall for all of its area, so the bay has too little cap (#726).
- [BG-312](D7_bug_log/blade.md#bg-312): a spar cap's end within 1 % of the skin side's length of a web's foot gets no cut, so a short panel is all cap or all skin, and on some sections the runs are listed out of order (#727).
- [BG-277](D7_bug_log/blade.md#bg-277): the default shell mesh has quads 30 to 50 degrees off square where a column count changes along the span; `counts="span"` has none (#615).
- [BG-278](D7_bug_log/blade.md#bg-278): a skin that thins at one span position puts a step in the shell mesh's trailing edge, on the outer edge with a pinch and inside with a bond (#679).
- [BG-274](D7_bug_log/blade.md#bg-274): `thickness_velocities` of the section solid mesh does not follow skins pressed into the trailing edge, so a reader's ply-thickness derivatives are wrong there (#675).
- [BG-205](D7_bug_log/blade.md#bg-205): a section's cavity cores are cut along plumb lines where its webs lean, at the root of a published blade.
- [BG-183](D7_bug_log/blade.md#bg-183): a windIO blade with a spar cap on one side only gets a floor-thick cap on the other side; no published blade has one-sided caps (#582).
- [BG-155](D7_bug_log/blade.md#bg-155): the section solid mesh has a slit between a web and the end face of a cap thicker than the element size; the filled section's torsion constant is 0.9 % low on a 20 mm cap with every default (#557).
- [BG-156](D7_bug_log/blade.md#bg-156): the section solid mesh folds two quadratic triangles at a pinched trailing edge at element sizes of 6 mm and less (#558).
- [BG-203](D7_bug_log/blade.md#bg-203): a few thin cells, scaled Jacobian below 0.2, stay in the shell mesh of long blades at coarse sizes (#595).
- [BG-202](D7_bug_log/blade.md#bg-202): the shell mesher stops when every layer edge of a windIO blade is a mesh line (`mesh_lines="all"`); `"span"` builds (#594).
- [BG-200](D7_bug_log/blade.md#bg-200): a web quad between two rows close together is three times as wide on one row as on the other, on a long blade at coarse sizes (#593).
- [BG-193](D7_bug_log/blade.md#bg-193): a blade outline that folds back at a blunt trailing edge folds a strip of the shell mesh beside the closure (#587).
- [BG-157](D7_bug_log/blade.md#bg-157): the section solid mesh gives the end of a web that passes through a spar cap to the cap, on two four-web layouts (#559).
- [BG-178](D7_bug_log/blade.md#bg-178): a section cut of the quadratic shell mesh gives chords only, up to 29 % of the skin thickness off the curve at a leading edge (#580).
- [BG-198](D7_bug_log/blade.md#bg-198): the section solid mesh refuses a section whose nose radius is less than its wall's thickness.
- [BG-121](D7_bug_log/blade.md#bg-121): in the solid mesh a web's mid-line row line is up to 0.3 mm off the web's mid-line (NACA 2418 box spar, 4 mm skins).
- [BG-123](D7_bug_log/blade.md#bg-123): windIO layer extents stop at the last span sample with a positive thickness, so walls near the tip (the IEA 15 MW webs past 109.8 m) get no layup (#281).
- [BG-109](D7_bug_log/blade.md#bg-109): the section mesher cannot grade elements toward ply ends, web feet and free edges, where a section model resolves singular stresses (#394).
- [BG-097](D7_bug_log/blade.md#bg-097): partition-mesher lines born mid-span or held near the ring start change order, so four wind reference designs meshed with their windIO layers still fail (#277).
- [BG-096](D7_bug_log/blade.md#bg-096): the windIO pressure-side cap band lands about 1 % of the cap width off its partition (#268).
- [BG-127](D7_bug_log/blade.md#bg-127): skin columns bunch beside the trailing-edge closure through the root transition of four- and five-web layouts.
- [BG-206](D7_bug_log/blade.md#bg-206): the Gmsh wrapper stops on a region edge a fraction of a micrometre long.
- [BG-221](D7_bug_log/blade.md#bg-221): `layered_solid_mesh` refuses three root chunks of the catalogue where a web's foot and a cap's end swap order along the span.
- [BG-223](D7_bug_log/blade.md#bg-223): `layered_solid_mesh` can build hairline wall strips where a web passes a cap's edge; only in work that is not released (#611).
- [BG-233](D7_bug_log/blade.md#bg-233): a narrow gap between a cap's end and a web's foot becomes a column of long thin quads in the shell mesh (#658).
- [BG-238](D7_bug_log/blade.md#bg-238): `layered_solid_mesh` meshes a region with width at only one end of a chunk under its neighbour's name.
- [BG-249](D7_bug_log/blade.md#bg-249): the section solid mesh folds wall elements at a rounded trailing-edge corner tighter than the wall is thick, at elements finer than the wall; such a mesh is refused (#659).
- [BG-253](D7_bug_log/blade.md#bg-253): `wall_reference="oml"` moves the skin's nodes but not the reported offsets (#646).
- [BG-254](D7_bug_log/blade.md#bg-254): `wall_reference="oml"` gives skewed skin cells near the trailing edge, and no mesh where the skin steps (#647).
- [BG-255](D7_bug_log/blade.md#bg-255): a blade with unequal suction and pressure skins cannot be cut: the two skins do not meet at the nose (#648).
- [BG-256](D7_bug_log/blade.md#bg-256): `blade_from_windio` reads a skin given as sectors round the loop as one stack of all of them, so the skin is several times too thick (#657).
- [BG-257](D7_bug_log/blade.md#bg-257): the trailing-edge bond's normal changes side with the taper, so its layers can be placed upside down (#572).
- [BG-293](D7_bug_log/blade.md#bg-293): layers thicker than the section's skin leave a hole and an overlap beside a cap end of the section solid, with no error (#704).
- [BG-294](D7_bug_log/blade.md#bg-294): a cap that ends on a web's face folds an element of the section solid (#705).
- [BG-296](D7_bug_log/blade.md#bg-296): layers thicker than the section's whole wall move a cap's end near 1e302 (#706).
- [BG-297](D7_bug_log/blade.md#bg-297): an IndexError where every layer on a cap's run counts as the cap's (#707).
- [BG-299](D7_bug_log/blade.md#bg-299): a layered section solid cuts the inner skin at every step in core thickness, so it is too soft in torsion (#709).
- [BG-295](D7_bug_log/blade.md#bg-295): a leaning web that crosses the end of a spar cap folds the section solid (#715).
- [BG-302](D7_bug_log/blade.md#bg-302): one layer in place of another over a whole wall of a layered section solid, with no error (#716).
- [BG-303](D7_bug_log/blade.md#bg-303): a web that ends just inside a cap's end is up to 2 % too large (#717).
- [BG-305](D7_bug_log/blade.md#bg-305): a skin gauge deeper than a blunt base turns the trailing edge of a layered section solid into a point past the blade, with no error (#718).
- [BG-319](D7_bug_log/blade.md#bg-319): the section solid mesh cuts off the corners of a wide blunt base that two pinched skins share, with no error (#734).
- [BG-276](D7_bug_log/blade.md#bg-276): a web inside a cap's width cuts or overlaps the cap's layers in the layered section solid, with no error (#682).
- [BG-279](D7_bug_log/blade.md#bg-279): a windIO web whose layers taper to nothing starts and ends at their first and last rows with thickness, with no error (#680).
- [BG-289](D7_bug_log/blade.md#bg-289): a windIO layer whose edge crosses a partition's end between two span samples is too narrow there, with no error (#698).
- [BG-286](D7_bug_log/blade.md#bg-286): a windIO layer whose width is given in metres is read only at the other tables' rows, so a bend of the chord between them is lost (#694).
- [BG-328](D7_bug_log/blade.md#bg-328): the bond of a sharp medial trailing edge ends where the skins' outer lines would meet, behind the outline's tip, in the section solid mesh (#751).
- [BG-330](D7_bug_log/blade.md#bg-330): the section solid mesh refuses some sections with a blunt trailing edge between one and two skins high as thin in two places (#755).
- [BG-332](D7_bug_log/blade.md#bg-332): the layered solid mesh leaves out one corner of a pinched blunt trailing edge, with no error (#757).
- [BG-333](D7_bug_log/blade.md#bg-333): the section solid mesh gives more than half of the bond of some blunt trailing edges to the skins, with no error (#759).
- [BG-334](D7_bug_log/blade.md#bg-334): the layered solid mesh runs the bond of a blunt bonded trailing edge past the edge, with no error (#760).
- [SG-043](D7_bug_log/section.md#sg-043): a spar cap's bond spills 0.52 mm onto the skin panel past the aft web foot (#242).

[BG-082](D7_bug_log/blade.md#bg-082) to [BG-089](D7_bug_log/blade.md#bg-089) and
[BG-105](D7_bug_log/blade.md#bg-105) (span rates only on run mid-surface points, #355) and
[BG-106](D7_bug_log/blade.md#bg-106) (no native solid mesh of a section, #357) are
open modelling gaps rather than defects in what the kernel builds.

Before SG-043 there were none. The last four were found by a consumer moving to 0.9.7 and are fixed:
[BG-066](D7_bug_log/blade.md#bg-066) (a web meshed outside its span window, #173),
[BG-067](D7_bug_log/blade.md#bg-067) (fixed by #174) and
[BG-068](D7_bug_log/blade.md#bg-068) and [BG-069](D7_bug_log/blade.md#bg-069)
(mesh sizing, #175). The three before them, [BG-063](D7_bug_log/blade.md#bg-063) to
[BG-065](D7_bug_log/blade.md#bg-065), found by [V3](../v/V3_mesh_convergence.md), are
fixed.

## How to log a defect

1. **Pick the log** by the package where the root cause lies, not where the
   symptom showed. Take the next free id after checking every log and the changelog
   for it: entries are not always in id order.
2. **Add a row** to the log's index table and an entry with four parts:
   - **Symptom.** What a caller sees, with the smallest input that shows it and the
     numbers.
   - **Evidence.** How it was found (a V study, an R derivation, a consumer, the
     fuzzer) and the script or test that reproduces it.
   - **Root cause.** The line of reasoning or code that is wrong. "Not traced yet"
     is allowed while the entry is open.
   - **Fix.** What changed and the test, by name, that fails without the fix.
     While open: the intended fix and any workaround.
3. **Fix in a separate pull request** when the defect was found while writing a
   manual document: the docs pull request logs it, the fix pull request closes it
   and updates the status to `Fixed (#N)`.
4. **Cite the id** in the changelog line and in the test name.
5. **Update R and V.** If the fix changes a formula, the R document changes in the
   same pull request; if it changes a measured error, so does the V row.
