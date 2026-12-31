# bug_log — blade loft

**Audience: internal.** Maintainer notes; not part of the library manual.

↑ [`blade`](../../u/U7_packages/blade.md) · [docs hub](../../README.md)

Worker debug log for span loft (`BladeGeometry`, `shell_graph`, mapped strips).
Each entry records the **symptom**, **evidence**, **root cause**, and
**verification**. Entries stay after they close, per
[`DOCUMENTATION_STANDARDS`](../D2_contributing/documentation_standards.md).

**Identifiers.** `BG-nnn` here. Independent of `SG-nnn`
([D7 section log](section.md)) and `CF-nnn`
([D7 frames log](frames.md)). Historical `BL-nnn` ids in closed
entries are from a retired repo-root log.

**Reference cases.** Example 09 catalogue keys on the synthetic 12 m planform
(`4D-F-PA-10R` for PA freeze). windIO: IEA 15 / 3.4 / 10 / 22, NREL 5 MW from
`private_data/` (example 08). Tests: [`tests/test_shell_topology.py`](../../../tests/test_shell_topology.py),
[`tests/test_reference_transition.py`](../../../tests/test_reference_transition.py),
[`tests/test_debug_mesh.py`](../../../tests/test_debug_mesh.py).

## Index

| ID | Title | Status |
|---|---|---|
| [BG-001](#bg-001) | PA loft used catalogue LC fractions instead of the live intercept | **Fixed** |
| [BG-002](#bg-002) | Cylinder cluster radius 0.20 merged PA `web_2` | **Fixed** |
| [BG-003](#bg-003) | Pressure-skin holes at web onset/drop (loop name reuse) | **Fixed** |
| [BG-004](#bg-004) | VTK loft patches were grey in ParaView | **Fixed** |
| [BG-005](#bg-005) | IEA 15 TE wrap on/off wrinkled the loft | **Fixed** |
| [BG-006](#bg-006) | IEA 3.4 `fore_web` dropped at one station vs `cap_lo` | **Fixed** |
| [BG-007](#bg-007) | IEA 10 loft webs ≠ intercept; TE-oml ~0.41 | **Fixed** |
| [BG-008](#bg-008) | 5D CSG stations 05/06 lost suction TE (held wrap on a foil) | **Fixed** |
| [BG-009](#bg-009) | Family C conformal mesh had no per-web skin–sparcap patch | **Fixed** |
| [BG-010](#bg-010) | Cap loop branches partitioned rib mesh patches | **Fixed** |
| [BG-011](#bg-011) | Unconstrained rib fill sawtoothed skin/web edges | **Fixed** |
| [BG-012](#bg-012) | Example 09 at 12 m truncated the 20 m planform | **Fixed** |
| [BG-013](#bg-013) | Station CSG figures showed φ / OML disk, not wall CSG | **Fixed** |
| [BG-014](#bg-014) | Planform PNGs duplicated the legend in a grey caption | **Fixed** |
| [BG-015](#bg-015) | `LoftedPolygonSDF` BVH path disagreed with edge-loop φ | **Fixed** |
| [BG-016](#bg-016) | Cap loft identity flips `*_0` ↔ unindexed across web onset | **Fixed** |
| [BG-017](#bg-017) | Sparse PCHIP invented curvature; docs claimed it interpolated pitch | **Fixed** |
| [BG-018](#bg-018) | Bowtie loft quads on one span band | **Fixed** |
| [BG-019](#bg-019) | Live web anchors were not loop partition vertices | **Fixed** |
| [BG-020](#bg-020) | Jump-join of non-adjacent cap fragments opens the skin-mid loop | **Fixed** |
| [BG-021](#bg-021) | PA extra web sat two Δx past the last primary | **Fixed** |
| [BG-022](#bg-022) | `SectionCut.layout` became a sibling token after web drop | **Fixed** |
| [BG-023](#bg-023) | Example 09 mapped loft emitted collapsed or unmatched strip faces | **Fixed** |
| [BG-024](#bg-024) | Property CSG quadtree was rotated vs wall occupancy | **Fixed** |
| [BG-025](#bg-025) | Property CSG column 3 undersamples thin wall tubes | **Fixed** |
| [BG-026](#bg-026) | 5D occupancy QT hits `max_cells=150000` and truncates | **Fixed** |
| [BG-027](#bg-027) | Planform `axes.png` labelled cell-area locus as shear centre | **Fixed** |
| [BG-028](#bg-028) | Loft strips resampled the lower station: cracks on station lines | **Fixed** |
| [BG-029](#bg-029) | Rib/tip polygon fill left hanging nodes and 3–4-node cells | **Fixed** |
| [BG-030](#bg-030) | Web/cap start and end bands meshed with triangles and cracks | **Fixed** |
| [BG-031](#bg-031) | Mesh cap regions used one chord window for both sides | **Fixed** |
| [BG-032](#bg-032) | Cap edge passing a web foot between stations folded the strips | **Fixed** |
| [BG-033](#bg-033) | Side arcs walked through the other TE corner (IEA 15) | **Fixed** |
| [BG-034](#bg-034) | Sliver transition quads where node counts change | Resolved (K8) |
| [BG-035](#bg-035) | IEA 15 TE wrap folds at 15–22 % span | **Fixed** (SG-030) |
| [BG-036](#bg-036) | windIO webs kept root to tip without `start_nd_span` | **Fixed** (K9) |
| [BG-037](#bg-037) | Webs cross each other between stations (IEA 15, IEA 10) | **Fixed** (IEA 15 web anchors follow the placed arcs through the window end) |
| [BG-038](#bg-038) | windIO `nd_arc` read as chord position (IEA 15 webs 25–290 mm off) | **Fixed** (K9) |
| [BG-039](#bg-039) | Tip closure left out on a single-cell tip at a coarse `h` | **Fixed** (K9) |
| [BG-040](#bg-040) | `merge_cap_and_skin=True` drops the caps from the shell graph | **Fixed** |
| [BG-041](#bg-041) | windIO caps found by layer name only (IEA 10 gets none) | **Fixed** |
| [BG-042](#bg-042) | Station airfoil missed its own points at a blunt-TE corner (0.1 mm at 4.5 m chord) | **Fixed** (K9) |
| [BG-043](#bg-043) | Round trailing end bulged aft of its end point and was scrambled (0.1 mm at 5.4 m chord) | **Fixed** (K9) |
| [BG-044](#bg-044) | windIO web feet and cap edges interpolated in chord fraction between grid points (up to 10 mm) | **Fixed** (K9) |
| [BG-045](#bg-045) | A partial-span web started and ended at the nearest mesh station, not at its own ends | **Fixed** (K9) |
| [BG-046](#bg-046) | Columnar mesh tables broke edge CSV and trailing-face checks | **Fixed** |
| [BG-047](#bg-047) | Ruled strip index path emitted illegal 3-node TE skin faces | **Fixed** |
| [BG-048](#bg-048) | `ShellMesh.stations` as a list broke the chord-default-off test | **Fixed** |
| [BG-049](#bg-049) | NREL default-h mesh has open spanwise edges off the root on `te_su` / `le_pr` | **Fixed** |
| [BG-050](#bg-050) | Per-station edge counts remeshed the same curve twice (`step_patch` / fan) | **Fixed** |
| [BG-051](#bg-051) | Block-max count on collapsing skin made fans under 20° | **Fixed** |
| [BG-052](#bg-052) | Key-snapped seam folded a three-node collapse fan flat | **Fixed** |
| [BG-053](#bg-053) | Tip weld missed by 1 ulp; collinear TE left a T-junction | **Fixed** |
| [BG-054](#bg-054) | `_window_key` crashed on windIO side-window dicts | **Fixed** |
| [BG-055](#bg-055) | NACA 5-digit mean line is about ten times too flat and peaks in the wrong place | **Fixed** |
| [BG-056](#bg-056) | `Airfoil.naca6` scales the reference camber with the thickness | **Fixed** |
| [BG-057](#bg-057) | Smoothstep morph moves the trailing-edge point with the wrong weight | **Fixed** |
| [BG-058](#bg-058) | A thin-walled cut scales the chord and thicknesses but not metre-valued layout fields | Fixed (#124) |
| [BG-059](#bg-059) | Cap edges given on the outer surface move outward where the pressure side is above the chord line | Fixed (#124) |
| [BG-060](#bg-060) | `offset_rings` moves vertices outward on thin cambered sections | Fixed (#124) |
| [BG-061](#bg-061) | `_tilted_feet` comment states the opposite tilt sense | Fixed (#124) |
| [BG-062](#bg-062) | `shell_graph()` fails just before a web leaves the section on `3C-F-LE` | Fixed |
| [BG-063](#bg-063) | `sheet_intersection` reports crossings that are not there, and never runs on a partition mesh | **Fixed** |
| [BG-064](#bg-064) | `mid_surface_fold` flags the trailing-edge ridge as a fold | **Fixed** |
| [BG-065](#bg-065) | Ruled-strip mesh nodes leave the skin mid ring at the nose; its error does not fall with $h$ | **Fixed** |
| [BG-066](#bg-066) | Partition mesher meshes a web over the whole span when `region_graph` gives it a span window | **Fixed** (#168) |
| [BG-067](#bg-067) | A shell-mesh element's stack and eccentricity come from different stations across a thickness step | **Fixed** (#174) |
| [BG-068](#bg-068) | The ruled-strip mesh hardly coarsens with $h$: one sharp spot sets the edge of a whole skin region | **Fixed** |
| [BG-069](#bg-069) | Every defining station is a mesh anchor, so a densely sampled loft fixes the span spacing whatever $h$ is | **Fixed** |
| [BG-070](#bg-070) | A per-web `shear_web_thickness` raises where a web is outside its span window | **Fixed** |
| [BG-071](#bg-071) | windIO twist placed nose up, mirrored | **Fixed** |
| [BG-072](#bg-072) | Reference-axis curvature jagged: PCHIP offsets are only C1 | **Fixed** |
| [BG-080](#bg-080) | windIO webs and caps on a blunt trailing edge land up to 1 m off when the file's arcs include the base | **Fixed** |
| [BG-081](#bg-081) | A medial blunt face lower than the two skins but taller than one is counted twice (closure skin plus bond) | **Fixed** |
| [BG-082](#bg-082) | Trailing-edge figures smeared between the root cylinder and the aerofoil | **Open** |
| [BG-083](#bg-083) | Spar cap thickness varies across the cap but is held per span only | **Open** |
| [BG-084](#bg-084) | Transition bands meshed with triangles | **Open** |
| [BG-085](#bg-085) | Web-skin junctions have no bond flange, fillet or adhesive | **Open** |
| [BG-086](#bg-086) | Internal structure rotation: reference vs parametric blades | **Open** |
| [BG-087](#bg-087) | Cross-section frame misalignment | **Open** |
| [BG-088](#bg-088) | Web twisting without core | **Open** |
| [BG-089](#bg-089) | Close-up mesh delta-z bounds | **Open** |
| [BG-090](#bg-090) | windIO gauges raise a wall thinner than the floor to the floor | **Fixed** |
| [BG-091](#bg-091) | Layer extents double the cap offset on capped skin elements | **Fixed** |
| [BG-092](#bg-092) | A zero-width windIO layer window is read as a whole-loop wrap | **Fixed** |
| [BG-093](#bg-093) | A loop partition's points reverse direction partway along the span | **Fixed** |
| [BG-094](#bg-094) | Band edges drawn on one feature cross it by a hair along the span | **Fixed** |
| [BG-095](#bg-095) | A held web foot is crossed by a real cap edge | **Fixed** |
| [BG-096](#bg-096) | windIO pressure-side cap band lands about 1 % of the cap width off its partition | Open (#268) |
| [BG-097](#bg-097) | Mesh lines born mid-span or held near the ring start change order | Open (#277) |
| [BG-099](#bg-099) | Two layer edges that meet partway along the span stop the mesh | **Fixed** |
| [BG-098](#bg-098) | Downloaded wheel files committed at the repository root | **Fixed** |
| [BG-100](#bg-100) | On a bent axis the frame's twist and `k3` are the authored twist, not the twist the normal cut measures | **Fixed** |
| [BG-101](#bg-101) | The cut layer report raised on an `Inset` extent whose span window misses the section | **Fixed** |
| [BG-102](#bg-102) | Aerofoil surfaces and the Delaunay and Voronoi fills changed when SciPy was not installed | **Fixed** |
| [BG-103](#bg-103) | Mesh provenance named the removed `ruled` mesher for any mesh it could not classify | **Fixed** |
| [BG-104](#bg-104) | Solid regions carried zero-width spikes and repeated vertices that OpenCascade misreads | **Fixed** |
| [BG-105](#bg-105) | Span rates exist only for run mid-surface points, not for every material point a section model meshes | **Open** |
| [BG-106](#bg-106) | No native solid mesh of a section: consumers mesh the solid regions and layers themselves | **Open** |
| [BG-107](#bg-107) | `ShellGraph.arc_intervals` is not in chain order on the pressure-aligned B layouts | **Fixed** |
| [BG-108](#bg-108) | A solid region came out invalid on CPUs without AVX-512: a sliver hole outlived the spike cleaning | **Fixed** |
| [BG-110](#bg-110) | Skin nodes at a shell mesh's last station lose their host and arc position after a topology event | **Fixed** |
| [BG-111](#bg-111) | Medial trailing edge: the shell graph fails just before a web ends (`5D-F-LE-0R`) | **Fixed** |
| [BG-112](#bg-112) | `trailing_edge_bond` elements had two layer names and no layer thicknesses | **Fixed** |
| [BG-113](#bg-113) | Medial trailing edge: mesh tables, joint angles and foot bands read the bond's free edge and root as faults | **Fixed** |
| [BG-114](#bg-114) | `probe_mesh` left out the bond and members starting at a station | **Fixed** |
| [BG-115](#bg-115) | The bond root sits up to 0.9 mm off the mid-line just past the closure-to-bond changeover | **Fixed** |
| [BG-116](#bg-116) | A jet's thin-wall integrals miss the exact regions by O(t), not O((t/c)^2), when the section has spar caps and webs | **Fixed** |
| [BG-117](#bg-117) | `with_parameter` re-chooses each span law, so a derivative step can flip twist from PCHIP to linear | **Fixed** |
| [BG-118](#bg-118) | The blade field and its jets leave out stringers that topology events report | **Fixed** |
| [BG-119](#bg-119) | Shell-graph core runs are in the host frame, not the section's | **Fixed** |
| [BG-120](#bg-120) | A jet loaded from an archive fails with `AttributeError` in `integrals()` and `rates()` | **Fixed** |
| [BG-121](#bg-121) | A web's row line on its mid-line is up to 0.3 mm off the mid-line in the solid mesh | **Open** |
| [BG-122](#bg-122) | A skin sub-layer that stops in the layered solid was refused by round-off in the depth matching | **Fixed** |
| [BG-123](#bg-123) | windIO layer extents stop at the last positive thickness sample, leaving tip webs without a layup | **Open** (#281) |
| [BG-124](#bg-124) | A windIO round-trip test failed when its two `write_windio` calls straddled a second | **Fixed** |
| [BG-125](#bg-125) | A cut copied with `dataclasses.replace` lost its trailing-edge treatment and wall reference | **Fixed** |
| [BG-128](#bg-128) | The shell mesh has no bound on element size against `h`: thin columns on every gallery layout, two layouts do not build | **Fixed** |
| [BG-129](#bg-129) | A key crossing found again nanometres from a row gave the shell mesh tens of thousands of rows | **Fixed** |
| [BG-130](#bg-130) | A windIO layer whose start passes its end along the span was placed round the rest of the loop | **Fixed** |
| [BG-131](#bg-131) | A windIO layer wrapped from arc 1 left a sliver extent on the pressure side of the trailing edge | **Fixed** |
| [BG-132](#bg-132) | windIO layer extents are sampled at the blade's stations, so a web that starts between two of them moves a layer edge to another partition unseen | **Fixed** |
| [BG-134](#bg-134) | A share-mode layer gives no share to a triangle with no two nodes on one row, so the element gets no layer | **Fixed** |
| [BG-135](#bg-135) | Near a small tip a run's trailing-edge end lands on the other surface, so windIO layer windows cover the wrong part of a loop partition | **Fixed** |
| [BG-136](#bg-136) | An element in one station's plane has no centroid `t` on its partition, so it gets no layer | **Fixed** |
| [BG-137](#bg-137) | A partition that lives for less than one mesh row has no row at its death, so its elements get no layer | **Open** |
| [BG-138](#bg-138) | The windIO layer reader imported the span events from the shell mesher, so the blade package depended on the mesh package | **Fixed** |
| [BG-139](#bg-139) | A windIO anchor arc given as a width in metres was read as the file's placeholder arc, so a trailing-edge band covered the whole loop | **Fixed** |
| [BG-140](#bg-140) | A held mesh line between two neighbours at one place stopped the partition mesher with a `TypeError` | **Fixed** |
| [BG-141](#bg-141) | A partition that goes and comes back between two layer samples got its layers only on its first stretch | **Fixed** |
| [BG-142](#bg-142) | A windIO web ran past the end of its layers, so its elements there had no layer | **Fixed** |
| [BG-149](#bg-149) | A web that leaves the section and returns along the span is refused by the partition shell mesher | **Fixed** |
| [BG-150](#bg-150) | The section cut raises over a few millimetres of span beside a web's first station | **Fixed** |
| [BG-194](#bg-194) | An aerofoil from points scrambled its leading edge, so its outline crossed itself at the nose | **Fixed** |
| [BG-203](#bg-203) | A few thin cells stay in the shell mesh of long blades at coarse sizes | **Open** (#595) |
| [BG-202](#bg-202) | The shell mesher stops when every layer edge of a windIO blade is a mesh line | **Open** (#594) |
| [BG-201](#bg-201) | A skin element past the end of its partition got no layers | **Fixed** |
| [BG-200](#bg-200) | A web quad between two rows close together is three times as wide on one row as on the other | **Open** (#593) |
| [BG-193](#bg-193) | A blade outline that folds back at a blunt trailing edge folds a strip of the shell mesh beside the closure | **Open** (#587) |
| [BG-192](#bg-192) | The shell mesh joined a cap edge to a line over a web foot, and put count changes too far from a narrow row | **Fixed** |
| [BG-191](#bg-191) | The shell mesh stopped where a cap edge reaches or leaves a web foot part-way along the span | **Fixed** |
| [BG-172](#bg-172) | Two rows between events close together differed by more than two to one | **Fixed** |
| [BG-169](#bg-169) | A mesh line 140 mm from the trailing edge met it, because the strip there was measured before its neighbour moved | **Fixed** |
| [BG-168](#bg-168) | A cap edge that moved far over a long bay, or stood on a web foot, was meshed one element from its place | **Fixed** |
| [BG-167](#bg-167) | The columns beside a web's end leaned across the next short bay | **Fixed** |
| [BG-166](#bg-166) | The shell mesh was refused where the trailing-edge closure passes from one web's cap to the next | **Fixed** |
| [BG-165](#bg-165) | A two-foot web shorter than four skin thicknesses was refused by the section cut | **Fixed** |
| [BG-164](#bg-164) | A mid-side node of the curved shell mesh slid along the skin where a partition's end jumps, and folded elements | **Fixed** |
| [BG-163](#bg-163) | A layer edge that crosses a web foot along the span stopped the partition shell mesh | **Fixed** |
| [BG-162](#bg-162) | Layer edges a few millimetres apart were merged in a chain, so a narrow layer vanished | **Fixed** |
| [BG-151](#bg-151) | windIO layer extents put a piece of every layer of the loop on the trailing-edge closure | **Fixed** |
| [BG-154](#bg-154) | The section solid mesh put a web's foot on the other skin where a cap edge was half the loop away | **Fixed** |
| [BG-152](#bg-152) | A geodesic on a ruled patch turned at a station where the partition's edges kink | **Fixed** |
| [BG-155](#bg-155) | The section solid mesh leaves a slit between a thick cap's end face and a web | **Fixed** |
| [BG-156](#bg-156) | The section solid mesh folds its quadratic triangles at a pinched trailing edge below 6 mm | **Fixed** |
| [BG-173](#bg-173) | The section solid mesh folds a web of several layers beside a slanted cap end face | **Fixed** |
| [BG-185](#bg-185) | The section solid mesh puts the tip of a drawn-out pinched trailing edge outside the section | **Fixed** |
| [BG-190](#bg-190) | The section mesher took a square trailing-edge corner for a thin wedge | **Fixed** |
| [BG-204](#bg-204) | The wall of the section solid mesh bowed off a long straight base | **Fixed** |
| [BG-195](#bg-195) | A medial trailing edge with a base of one to two walls has two folded elements in the section solid mesh | Fixed (#643) |
| [BG-196](#bg-196) | A thick cap that ends beside a web on a sloping skin has a folded element in the section solid mesh | **Fixed** |
| [BG-197](#bg-197) | The section solid mesh was returned without some of its cores | **Fixed** |
| [BG-198](#bg-198) | A section whose nose radius is less than its wall's thickness is refused by the section solid mesh | **Open** |
| [BG-199](#bg-199) | Wall columns square to the skin ran into a leaning web's face under a thick cap | **Fixed** |
| [BG-157](#bg-157) | The section solid mesh gives a web's end to the spar cap it passes through | **Open** (#559) |
| [BG-178](#bg-178) | A section cut of the quadratic shell mesh gives chords, not the curved mid-side points | **Open** (#580) |
| [BG-160](#bg-160) | An `Airfoil` from points bulges past a corner that is not at the trailing edge | **Fixed** |
| [BG-161](#bg-161) | The fields of a shell mesh had no surface for the trailing-edge bond | **Fixed** |
| [BG-170](#bg-170) | A skin ply's thickness velocity moved the outer mould line at a medial trailing edge | **Fixed** |
| [BG-171](#bg-171) | Section mesh nodes at the start of the loop were recorded at the far end of their run | **Fixed** |
| [BG-148](#bg-148) | A flat trailing face left a sliver strip of pressure skin beside the ring start, with triangles outside the closure | **Fixed** |
| [BG-146](#bg-146) | The partition mesher took up a mesh line that had ended before a later one began, and stopped because the lines crossed | **Fixed** |
| [BG-145](#bg-145) | A cap that ends beside a concave skin vertex lost its partition over a millimetre of span, which put folded quads in the shell mesh | **Fixed** |
| [BG-147](#bg-147) | A row where a span window ends was meshed from the section just past it, so its nodes were off its mid-lines and a stringer lost its free edge | **Fixed** |
| [BG-143](#bg-143) | Two mesh rows under a micrometre apart, with folded quads, where a web's span ends | **Fixed** |
| [BG-144](#bg-144) | The skin split jumped between the two corners of a flat trailing edge along the span, which sheared a whole ring of shell elements | **Fixed** |
| [BG-133](#bg-133) | A held cap boundary is placed on the wrong side of the web foot its key names, so a cap edge that leaves a web foot stops the mesh | **Fixed** |
| [BG-180](#bg-180) | windIO's `rthick` does not govern the aerofoil blend between stations | **Fixed** |
| [BG-181](#bg-181) | A windIO blade's cap gauge adds the suction and pressure caps | **Fixed** |
| [BG-182](#bg-182) | A windIO blade gets spar caps where its file has none | **Fixed** |
| [BG-183](#bg-183) | A windIO blade with a spar cap on one side only gets a floor-thick cap on the other | **Open** (#582) |
| [BG-184](#bg-184) | A thick aerofoil from points folds back at a blunt leading edge | Fixed (#584, #608) |
| [BG-205](#bg-205) | A section's cavity cores are cut along plumb lines where its webs lean | **Open** |
| [BG-207](#bg-207) | The shell graph gives the skin a piece of spar cap that runs on past a web's foot | **Fixed** |
| [BG-208](#bg-208) | `cap_id="between_webs"` takes aft panels and plies over the cap as spar cap, and can miss a cap | **Fixed** |
| [BG-212](#bg-212) | A layer's window on a panel that grows where a web ends was interpolated from the inboard side | **Fixed** |
| [BG-217](#bg-217) | The shell mesher snaps a cap edge a few millimetres past a web's face onto its foot, or leans the strip beside it | **Fixed** |
| [BG-210](#bg-210) | A web lost a wedge of its area where its face runs along a cap's slanted end face | **Fixed** |
| [BG-209](#bg-209) | A strip too narrow for elements of its own lost its wall and layers in the shell mesh | **Fixed** |
| [BG-211](#bg-211) | A partition edge on the start of the skin loop is no mesh line, and elements across it lost the other partition's layers | **Fixed** |
| [BG-214](#bg-214) | A layer's side edges were measured at one row only in the bay before its partition ends | **Fixed** |
| [BG-216](#bg-216) | Two band window ends a hair apart along the span make a mesh bay of no length | Fixed (#625) |
| [BG-218](#bg-218) | A slanted edge beside the trailing-edge closure passes the longest edge of the sizing contract by 1 % | Fixed (#625) |
| [BG-219](#bg-219) | `cap_id="between_webs"` built placeholder spar caps without a word when it found no cap | **Fixed** (#608) |
| [BG-213](#bg-213) | A section's regions give part of one trailing-edge skin to the other where the skin curves across the tip's column | **Fixed** |
| [BG-226](#bg-226) | A windIO width beside a blunt trailing edge was measured from the middle of the base | **Fixed** |
| [BG-227](#bg-227) | A windIO layer was carried past the ends of its thickness table to the root and the tip | **Fixed** |
| [BG-220](#bg-220) | The section solid mesh returned core triangles that are inside out, with no error | **Fixed** |
| [BG-222](#bg-222) | The section solid mesh leaves a thin slit between a core and the skin beside the trailing-edge closure | **Open** (#613) |
| [BG-229](#bg-229) | The section solid mesh gives a web rows of no width where the line of its junction stands beside one of its row lines | **Fixed** |
| [BG-232](#bg-232) | The section solid mesh reports no fibre angle for a layer with a fibre rule | **Open** |
| [BG-224](#bg-224) | Span window ends are added after the regular rows, so the bays beside them are not graded | Fixed (#625) |
| [BG-234](#bg-234) | An outline step at a layer's end is resolved inside one short bay of the shell mesh | Fixed (#625) |
| [BG-236](#bg-236) | The shell mesh's chordwise edge size is not graded along the span | Fixed (#625) |
| [BG-228](#bg-228) | A tip-closure triangle at a sharp trailing edge is thin and is judged as if the mesher could do better | Fixed (#637) |
| [BG-239](#bg-239) | A layer hosted on a spar cap does not reach the cap's elements where a web's foot splits the cap | Fixed (#627) |
| [BG-225](#bg-225) | A section's regions lose a wall on GEOS 3.12.1, where an overlay of two touching polygons comes back empty | **Fixed** (#610, #617) |
| [BG-230](#bg-230) | `shell_mesh` fails on a blade from sampled sections, whose loft returned a plain tuple without the side curves | **Fixed** (#617) |
| [BG-240](#bg-240) | Shell elements keep the root row's partition in a bay where the layout changes, so a cap's area is wrong there | Fixed (#662) |
| [BG-241](#bg-241) | A spar-cap pad whose band reaches past the end of the cavity comes and goes along the span | **Fixed** (#629, #703) |
| [BG-242](#bg-242) | Where a ply end shares a mesh row, the wall thickness does not follow the plies' covered share | Fixed (#637) |
| [BG-243](#bg-243) | A layer whose span window ends a few millimetres from a mesh row is flagged as straddling a whole ring of elements | Fixed (#637) |
| [BG-245](#bg-245) | Elements outboard of a ply end take the thicker wall when the end rounds down in the ninth decimal | Fixed (#637) |
| [BG-246](#bg-246) | The section solid mesh refuses a blunt trailing edge whose base is about as high as a skin is thick, and the section's regions give part of one trailing skin to the other | Fixed (#643) |
| [BG-248](#bg-248) | The section solid mesh builds the rear web short where the skin loop starts at its foot beside a cap's end | Fixed (#643) |
| [BG-250](#bg-250) | The section solid mesh builds the bond of a cusped trailing edge short of its area | Fixed (#656) |
| [BG-251](#bg-251) | The section solid mesh refuses or misbuilds a section 30 to 50 % thick whose blunt base is about one skin high | Fixed (#656) |
| [BG-274](#bg-274) | Thickness rates of the section solid mesh do not follow skins pressed into the trailing edge | Fixed (#754) |
| [BG-277](#bg-277) | Sheared quads where a shell mesh's column count changes along the span | Open (#615) |
| [BG-278](#bg-278) | A skin that thins at one span position puts a step in the shell mesh's trailing edge | Open (#679) |
| [BG-280](#bg-280) | A live web is not built where a web nearer the leading edge is outside its span window | Fixed (#685) |


| [BG-261](#bg-261) | GEOS returns a difference and an intersection that miss the same piece, and the section's solid regions overlap | Fixed (#700) |
| [BG-252](#bg-252) | A spar cap of the section solid ends short of its face under a leaning web, with no error | Fixed (#700) |
| [BG-268](#bg-268) | A layer given to a whole cap or skin is in no element of the section solid where its host is in pieces, with no error | Fixed (#700) |
| [BG-269](#bg-269) | The tail of a sharp pinched trailing edge goes to one skin's region | Fixed (#700) |
| [BG-316](#bg-316) | A section's solid regions have edges a few nanometres long at a closing trailing edge | Fixed (#747) |
| [BG-249](#bg-249) | The section solid mesh folds wall elements at a rounded trailing-edge corner tighter than the wall is thick | Open: such a mesh is refused since #700 (#659) |
| [BG-247](#bg-247) | Shell columns slide across a cap's edge in one bay where the web beside the cap is absent | Fixed (#713) |
| [BG-127](#bg-127) | Skin columns bunch beside the trailing-edge closure through the root transition of four- and five-web layouts | **Open** (#441) |
| [BG-206](#bg-206) | The Gmsh wrapper stops on a region edge a fraction of a micrometre long | **Open** |
| [BG-221](#bg-221) | The layered solid mesh refuses three root chunks where a web's foot and a cap's end swap order | **Open** |
| [BG-223](#bg-223) | The layered solid mesh builds hairline wall strips where a web passes a cap's edge | **Open** (#611) |
| [BG-231](#bg-231) | A cut of the skin beside one of its vertices leaves a wall segment of a few nanometres in the section cut | **Fixed** (#719) |
| [BG-233](#bg-233) | The shell mesh gives a narrow gap between a cap's end and a web's foot a column of its own | **Open** (#658) |
| [BG-235](#bg-235) | A section's regions lose a trailing-edge skin where a second pair of touching polygons has an empty overlay | **Fixed** (#617) |
| [BG-238](#bg-238) | The layered solid mesh gives a region with width at only one end of a chunk its neighbour's name | **Open** |
| [BG-244](#bg-244) | Every per-web pad took the height of the pad with the least room | **Fixed** (#630, #703) |
| [BG-253](#bg-253) | `wall_reference="oml"` moves the skin's nodes but not the reported offsets | **Open** (#646) |
| [BG-254](#bg-254) | `wall_reference="oml"` gives skewed skin cells at the trailing edge, and no mesh where the skin steps | **Open** (#647) |
| [BG-255](#bg-255) | A blade with unequal suction and pressure skins cannot be cut | **Open** (#648) |
| [BG-256](#bg-256) | `blade_from_windio` reads a skin given as sectors round the loop as one stack of all of them | **Open** (#657) |
| [BG-257](#bg-257) | The trailing-edge bond's normal changes side, so its layers can be listed upside down | **Open** (#572) |
| [BG-281](#bg-281) | Shell elements carry the wrong cap area where the layout changes just beside a mesh row, or the column count changes | Fixed (#735) |
| [BG-282](#bg-282) | An element that covers a panel, a cap and the trailing-edge closure at once takes one wall whole | Fixed (#735) |
| [BG-283](#bg-283) | A section cut close to the place where a cap starts from zero thickness takes gigabytes of memory | Fixed (#735) |
| [BG-291](#bg-291) | Elements past the end of a layer that shares a mesh row keep the wall from before it | Fixed (#735) |
| [BG-304](#bg-304) | An element's share is read on the skin across a thin section, in a bay whose layout changes | Fixed (#735) |
| [BG-310](#bg-310) | An element of the trailing-edge closure keeps its wall whole where a cap starts inside it | **Open** (#726) |
| [BG-258](#bg-258) | Two Gmsh partition tests fail where Gmsh can be imported | **Fixed** (#761) |
| [BG-312](#bg-312) | A cap's end close to a web's foot gets no cut, so a short panel is all cap or all skin | **Open** (#727) |
| [BG-313](#bg-313) | A section cut stops where a cap ends a hair short of a web's foot | **Fixed** (#729, #733) |
| [BG-293](#bg-293) | Layers thicker than the section's skin leave a hole and an overlap beside a cap end of the section solid, with no error | **Open** (#704) |
| [BG-294](#bg-294) | A cap that ends on a web's face folds an element of the section solid | **Open** (#705) |
| [BG-296](#bg-296) | A layered section solid moves a cap's end to a coordinate near 1e302 and is refused | **Open** (#706) |
| [BG-297](#bg-297) | A layered section solid stops with an IndexError where every layer on a cap's run counts as the cap's | **Open** (#707) |
| [BG-299](#bg-299) | A layered section solid cuts the inner skin at every step in core thickness, too soft in torsion, with no error | **Open** (#709) |
| [BG-295](#bg-295) | A leaning web that crosses the end of a spar cap folds the section solid | **Open** (#715) |
| [BG-302](#bg-302) | A layered section solid puts one layer in place of another over a whole wall, with no error | **Open** (#716) |
| [BG-303](#bg-303) | A web that ends just inside a spar cap's end is up to 2 % too large in the section solid, and in the layered solid, with no error | **Open** in both (#717) |
| [BG-305](#bg-305) | A layered section solid turns a blunt trailing edge into a point past the blade where the skin gauge is deeper than the base, with no error | **Open** (#718) |
| [BG-308](#bg-308) | A curved shell mesh folds beside a pinched blunt trailing edge: mid-side nodes stand off the cut | Fixed (#763) |
| [BG-309](#bg-309) | A layer window end a hair past a regular row made a sliver bay in the shell mesh | Fixed (#625) |
| [BG-276](#bg-276) | A web inside a spar cap's width cuts or overlaps the cap's layers in the layered section solid, with no error | **Open** (#682) |
| [BG-318](#bg-318) | The skins' mesh lines kink where the trailing-edge closing wall stops | Fixed (#768) |
| [BG-319](#bg-319) | The section solid mesh cuts off the corners of a wide blunt base that two pinched skins share, with no error | **Open** (#734) |
| [BG-321](#bg-321) | `IGK_REDISTANCE=1` was skipped under NumPy 1.x by a NumPy 2 only call | Fixed |
| [BG-322](#bg-322) | The grid re-distancing that `IGK_REDISTANCE=1` turned on diverged | Fixed |
| [BG-325](#bg-325) | A section cut stops where a cap ends a hair past a vertex of the skin | Fixed (#750) |
| [BG-331](#bg-331) | The section solid mesh refuses a section whose blunt base is just as deep as a skin | Fixed (#758) |
| [BG-273](#bg-273) | The windIO reader loses the part of a layer that tapers to nothing | Fixed (#752) |
| [BG-279](#bg-279) | A web whose layers taper to nothing starts and ends at their first and last rows with thickness | Open (#680) |
| [BG-289](#bg-289) | A windIO layer whose edge crosses into the next partition between two span samples is too narrow there | **Open** (#698) |
| [BG-328](#bg-328) | The bond of a sharp trailing edge ends behind the blade in the section solid mesh | Open (#751) |
| [BG-330](#bg-330) | The section solid mesh refuses some sections with a blunt edge as thin in two places | Open (#755) |
| [BG-332](#bg-332) | The layered solid mesh leaves out one corner of a pinched blunt edge, with no error | **Open** (#757) |
| [BG-333](#bg-333) | The section solid mesh gives part of a blunt edge's bond to the skins, with no error | **Open** (#759) |
| [BG-334](#bg-334) | The layered solid mesh runs the bond past a blunt trailing edge, with no error | **Open** (#760) |
| [BG-284](#bg-284) | A windIO layer whose width narrows to nothing stops where it is still open | Fixed (#765) |
| [BG-286](#bg-286) | A windIO table is read only at another table's rows, so a bend between them is lost | **Open** in part (#694): fixed for arcs and web ends in #765, not for widths in metres |
| [BG-317](#bg-317) | A cap that stops in a web is cap past the web's foot where the skin slants across the web | Fixed (#764) |
| [BG-336](#bg-336) | A section cut exactly where one layer ends and another begins has both | Fixed (#771) |
| [BG-338](#bg-338) | `section_at` raises a `TypeError` at a span position of round-off size near the root | **Open** (#772) |
| [BG-340](#bg-340) | A shell element takes its wall from the inboard end of its bay, so a wall that tapers is one-sidedly off | Fixed (#786) |
| [BG-341](#bg-341) | A layer that passes between an element's nodes is lost or doubled, and is not flagged | **Open** (#779) |
| [BG-342](#bg-342) | A layer's thickness is read at one point of the element, so a change of it inside the element is missed | **Open** (#780) |
| [BG-343](#bg-343) | A layout that lives between a row and the middle of a bay is not seen by the shell mesh | **Open** (#781) |
| [BG-344](#bg-344) | On a curved shell mesh a layer that covers part of an element has the wrong share | **Open** (#782) |
| [BG-345](#bg-345) | A layer on a wall that is not there, or on the trailing-edge bond of a cut, is left out with no word | **Open** (#783) |

Keep-set / TE / VTK pass (2026-11-08): **BG-001**–**BG-007** (PA identity,
cylinder cluster, pressure-skin holes, ParaView RGB, IEA 15 wrap, IEA 3.4
web-vs-cap, IEA 10 keep-set and TE-oml). Freeze rules in the next section.

## Mapped loft freeze (2026-11-08)

Do not add per-blade branches (`if iea10`) in loft code.

| Rule | When |
|---|---|
| Loft webs = intercept `DroppedWeb.index` | `dropped_web_indices` is passed (`_template_from_cut`, examples 08/09) |
| No 0.08 cluster, no extra TE-plug omit | same keep-set path |
| `_cluster_web_members` (0.08, cylinder TE-plug) | only when `dropped_web_indices is None` |
| `_regularise_anchors`: `web_*` wins over nearby `cap_*` | always; do not merge two distinct webs |
| Placement graph law = section law | PA/LE freeze in metres (PA: uniform root-band Δx lattice, extras continue that lattice); LC is local chord fraction |
| Skin `t0` mould walk | PA onset/drop; not a cavity chord or collapsed TE |
| TE wrap includes the OML ridge | `_te_wrap_arc`; metrics use ridge / max chord-frac, not max blade-x |
| Wrap presence from skin-mid opening | Blunt vs sharp held on a loft `z` list; a single `section_at` / CSG frame uses the raw test (BG-005, BG-008) |
| Active web anchors are loop joints | Template rebuilds regions from `evaluate_anchors`; web mid ends share skin nodes (BG-019) |
| Bowtie loft quads | `_quad_bowtie` splits an opposing-normal quad into two triangles (BG-018); K7 removes their causes (BG-031–BG-033); the IEA 15 TE wrap fold was the corner choice (BG-035) |
| Rib rings = `n_live_webs + 1` | `rib_cell_polygons_from_samples` splits only at live web feet; `cap_lo` / `cap_hi` stay on the skin (BG-010) |
| Cut `layout` is the authored concept | Web drop lists `dropped_web_indices`; realised W/X are `station_webs` / `station_family` (BG-022) |

## BG-001

**Symptom.** On `4D-F-PA-10R`, `web_0` / `web_3` vanished mid-chord (ribs 5–6)
instead of walking to the LE/TE with the live intercept.

**Evidence.** Authored `WebMember.at(z)` followed catalogue LC fractions, not
the PA blade-x freeze. `test_09_pa_4d_loft_tracks_pitch_offset_not_catalogue`.

**Root cause.** Loft anchors used the layout token as a chord-fraction table
rather than the metre freeze (PA blade-x / LE offset).

**Fix.** PA is hard-coded blade-x about the pitch axis (uniform interiors of
the root band; extra webs continue that lattice). Labels keep authored
indices.

**Verification.** `test_09_pa_4d_loft_tracks_pitch_offset_not_catalogue`,
`test_09_pa_4d_loft_keeps_live_webs_on_cylinder`. **Fixed.**

## BG-002

**Symptom.** `web_2` missing through the cylinder root on the four-web PA lattice
(0.2 / 0.4 / 0.6 / 0.8).

**Evidence.** `_cluster_web_members` `min_sep` 0.20 merged neighbours;
`0.6 - 0.4` is slightly under 0.20 in float.

**Root cause.** Cylinder cluster radius was 0.20 chord, not `min_gap`.

**Fix.** Cluster radius stays `min_sep` (0.08 on the legacy path). TE-named plugs
still omit on a cylinder when `dropped_web_indices is None`.

**Verification.** `test_cluster_keeps_pa_lattice_on_cylinder`. **Fixed.**

## BG-003

**Symptom.** Two holes in the pressure skin at web-3 onset and just after drop
(VTK `bay_pr_*` missing).

**Evidence.** Loop names (`te_pr`, `bay_*`) reused across add/drop;
`loft_mapped_strips` parented the new panel to a collapsed TE or cavity chord.

**Root cause.** Skin loft at a topology event did not rule each t1 panel from
the t0 mould walk between mapped ends.

**Fix.** `_skin_parent` mould walk; dropped web anchors leave the loop.

**Verification.** `test_09_pa_4d_pressure_skin_covers_web_events`,
`test_09_pa_4d_web3_onset_and_drop_are_skin_ruled`. **Fixed.**

## BG-004

**Symptom.** Example PNG panel colours did not appear in ParaView (grey loft).

**Evidence.** VTK had `role` strings only; ParaView maps RGB from
`COLOR_SCALARS` (and “Map Scalars” off for PNG-true colour).

**Root cause.** `write_loft_vtk` omitted cell RGB.

**Fix.** Write `COLOR_SCALARS rgb 3` from the same `panel_colour` table; keep
`role` as the region name.

**Verification.** `test_write_loft_vtk_polydata_roles`. **Fixed.**

## BG-005

**Symptom.** IEA 15 TE gap at root/transition, then spanwise wrinkles
(wrap on/off, y-span ~0.04c). Example 08 dumps also lofted a zero-area `te`
wrap strip on every sharp station (~7520 degenerate faces = 160 bands × 47
chord steps; 09: 920 = 40 × 23).

**Evidence.** Sampling omitted wrap when suction/pressure keys snapped to the
ridge; a t/c-scaled inboard drop invented wrap on every sharp OML. Dump review
of skin-mid + web-mid OBJ/NPZ: almost all “deg” faces were role `te` with
coincident SS/PS TE keys.

**Root cause.** Wrap presence was a sampling threshold, not a loft-zone event
from the skin-mid opening. On a sharp TE the wrap chord SS→PS collapsed to a
line and was still lofted.

**Fix.** Classifier: blunt if TE opening `> 2 t_skin + 0.005 c` (skin-mid
offset of a point TE is ~2t; 0.005c is a finite OML edge). Else sharp. Hold
the boolean along a loft `z` list: leave blunt when opening `≤ ε`, enter when
`> ε`. A single `section_at` (including CSG frames) uses the raw test. Blunt
stations keep wrap on the real TE edge; sharp stations drop the wrap branch
and share one ridge key. Sampling also skips wrap when
`‖TE_ss − TE_ps‖ < 1e-6 c`. Wrap-off is only the collapsing patch at the zone
face (`loft_mapped_strips`). `_te_frac_drop` is superseded. `TE_ARC` remains
the web-exclusion band.

**Verification.** `test_ellipse_root_lofts_te_wrap`, `test_sharp_te_has_no_wrap_branch`,
`test_flatback_te_wrap_samples_skin_arc`, IEA 15
`test_windio_span_metrics` (`n_coverage_holes == 0`); regenerated 08/09
`samples.npz` show wrap-role `te` degenerates gone on sharp stations. **Fixed.**

Hold applied to independent CSG frames is [BG-008](#bg-008).

## BG-006

**Symptom.** IEA 3.4 `fore_web` missing from loft samples at z = 59.85 m
(neighbours present).

**Evidence.** `web_0` at 0.2488 vs `cap_lo` at 0.2469; `min_gap=0.002` dropped
the web so `place_station_keys` had no feet.

**Root cause.** Close-pair regularise kept `cap_*` (sorted first) and discarded
`web_*`.

**Fix.** Never discard a `web_*` for a cap; skip a cap that lands on an existing
web.

**Verification.** `test_regularise_keeps_web_over_nearby_cap`,
`test_iea34_fore_web_at_5985`. **Fixed.**

## BG-007

**Symptom.** IEA 10 midspan loft omitted `web_te` / `rear_web` while intercept
`n_int==3`. TE-oml ~0.41 (IEA 22 ~0.10).

**Evidence.** 0.08 cluster + TE-plug omit after `dropped_web_indices` filter.
TE sample used `argmax` blade-x; wrap could miss the OML ridge. Tip OML
`argmax x` ≠ chord-fraction TE.

**Root cause.** Extra keep-set gates; TE metric not locked to the ridge.

**Fix.** When `dropped_web_indices` is set, filter by index only. Wrap must
include `i_te`. `_te_xyz` nearest ridge / max chord-frac;
`span_metrics` uses `_oml_te_xyz`.

**Verification.** `test_iea10_loft_keepset_matches_intercept`,
`test_windio_span_metrics` IEA 10 `max_te_oml` / `max_te_chatter`,
`test_te_wrap_arc_includes_oml_ridge`. **Fixed.**

## BG-008

**Symptom.** `5D-F-PA-10R` CSG `05.png` / `06.png` (z = 3.2 m, 4.0 m): occupancy
and CSG solid were a foil; conformal nodes dropped the suction skin and grew a
TE spur past the OML. `07.png` (z = 4.8 m) was already a closed ridge.

**Evidence.** `te_06.png` wrap stub near x = 0.90 m; suction loop names missing
from `sample_region_polylines`. `figure_csg_mesh` passed `te_blunt_flags_for_cuts`
(loft hysteresis) into each independent frame. Leave-at-`0.5 ε` never fired
while opening sat near `2t`.

**Root cause.** Hold used on a single `section_at`. Farthest-pair TE corners in
the `0.005c` band could lie on one skin, so `_side_arcs` collapsed suction.

**Fix.** CSG uses the raw `te_is_blunt` / `te_blunt_of_cut`. Same-side corner
pair collapses to the ridge. Loft hold leaves blunt when opening `≤ ε`.

**Verification.** `test_09_5d_foil_stations_have_no_te_spur`; regenerated
`5D-F-PA-10R` `csg_mesh/05.png`–`07.png` and `te_05`–`te_07`. **Fixed.**

## BG-009

**Symptom.** Family C (`2C-F-LC-10R`) CSG solids showed a discrete pad on each
web, but the conformal-node panel (skin-shell midsurface mesh) had no
skin–sparcap patch at those pads. The strip between the webs was labelled as
the cap; the real pad halves were bays.

**Evidence.** Example 09 `2C-F-LC-10R` `csg_mesh/10.png` (z = 7.2 m): occupancy
and CSG solid had two short red pads; conformal nodes (`n_chord=8`) did not.
`WallRegionGraph.from_section_layout("2C-F-LC-0R")` authored `cap_su` as
`web_0 → web_1` and `bay_su_0` / `bay_su_1` as the outer pad halves.

**Root cause.** `_layout_parts` collapsed `per_web_pads` to one outer
`cap_lo`/`cap_hi` box. `_regions_from_ordered` then marked every web-to-web
span as a cap (the family D predicate).
`ShellTopologyTemplate.from_region_graph` rebuilt regions from that same
helper, so `sample_region_polylines` never saw per-web pad edges.

**Fix.** One chord window per web (`web_i ±` pad half-width, overlapping pads
merged). A loop branch is a cap only when its interval lies inside a window.
Family B (fixed band) and D (box between outer webs) unchanged. Template uses
`live_cap_windows`.

**Verification.** `test_family_c_regions_are_per_web_pads_not_a_box`,
`test_family_c_one_web_marks_both_pad_halves`,
`test_overlapping_family_c_pads_merge_into_one_window`,
`test_family_c_template_has_pad_patches_and_inter_pad_bay`,
`test_family_d_cap_still_spans_outer_webs`,
`test_family_b_cap_is_the_fixed_band`. **Fixed.**

## BG-010

**Symptom.** Rib faces in example 09 were extra-cut where caps painted the
skin. `2C-F-LC-10R` (two webs) showed five independently meshed rib patches
per station instead of three; `1B-F-LC-10R` (one web) showed three instead of
two. `0B-LC-0R` has no ribs — the brown root is `cap_pr` loft — but the same
seeder would have emitted three rings with zero webs.

**Evidence.** Cutaways
`examples/blade/09_blade_concepts/figures/2C-F-LC-10R/full_blade/cutaway.png`
and `0B-LC-0R/full_blade/cutaway.png`. Template suction branches for 2C were
`le, cap_lo, web_0, web_1, cap_hi, te` (five `LoopBranch` pairs). CSG
`build_cell_wall_loops` already ignores caps (`n_webs + 1`).

**Root cause.** `rib_cell_polygons_from_samples` treated every suction/pressure
`LoopBranch` pair as a rib patch. Those branches exist so the skin midsurface
can name constitutive OFFSET regions (`LaminateOffsetRegion`; xy stays the
skin). Cap anchors are not cell walls.

**Fix.** Group consecutive skin branches between `le` / live `web_*` / `te`
and concatenate cap-split arcs into one ring per void cell. Patch count is
`n_live_webs + 1`. Voronoi n-gon fill inside each patch is unchanged.

**Verification.** `test_rib_patches_split_only_at_live_webs` (2A/2C/2D → 3,
1B → 2), `test_rib_patches_follow_dropped_pa_webs`,
`test_rib_patches_zero_webs_one_ring`. Regenerated 09
`1B-F-LC-10R` and `2C-F-LC-10R` galleries. **Fixed.**

## BG-011

**Symptom.** Rib interiors meshed with unconstrained Delaunay or a vertex-0
fan did not keep the parent skin/web edges: loft-node rings became sawtooth
triangles, the LE C-cell could clip empty, and cutaways looked like solid fans
with no interior edges matching loft quads.

**Evidence.** 09 cutaways vs loft quads on the same walls. `fill_rib_cells`
lived in `mesh/delaunay.py` / ear-clip; matplotlib/STL fanned each n-gon from
vertex 0. C-cell tests needed a synthetic ring because LE ear-clip produced no
triangles. Cutaway captions: both LE/TE views use `skip_suction=True`.

**Root cause.** Steiner triangulation of a closed loft ring does not treat the
ring edges as hard constraints. A vertex-0 fan leaves a non-convex LE cell.

**Fix.** `mesh/polygon.py`: Qhull Voronoi of hex seeds, numba clip to the
parent ring, merge 3/4-gons so faces have more than four nodes. Examples
08/09 call `polygon.fill_rib_cells`. OBJ/VTK still dump the authored cell
n-gon. Rib stroke weights match loft quads (`MESH_EDGE`).

**Verification.** `tests/test_polygon_mesh.py` (len > 4, boundary coverage,
C-cell); `test_rib_triangles_use_only_ngon_vertices`,
`test_ear_clip_le_cell_stays_inside_ngon`; 5D and later 18-key 09 galleries.
**Fixed.**

## BG-012

**Symptom.** Capping example 09 at 12 m by dropping 20 m stations beyond that
span made the tip look truncated and killed PA web-drop events (those knots
sat past 12 m on the original planform). Root chord and wall gauges stayed at
the old 20 m scale.

**Evidence.** 5D cutaway chord envelope 1.08 → 1.44 → 0.45 m after the scale
fix, vs a chopped 20 m tip. Station tables printed `z` up to 12 m with
webs still dropping on PA keys.

**Root cause.** Span, chord, and gauges were not scaled; the blade was a
prefix of the 20 m knot list.

**Fix.** Scale the original 20 m stations by `12/20` (z, chord, wall
thicknesses `SKIN`/`CAP`/`WEB_T`). Catalogue keys and loft `N_SPAN` unchanged.
Shell-topology fixtures use the same scale.

**Verification.** `test_09_extra_keys_build` (`stations[-1].z == 12`);
`test_09_te_chatter_and_tip_span`; full 09 gallery on the scaled planform.
**Fixed.**

## BG-013

**Symptom.** Example 08/09 `csg_mesh` was a 1×2 of `wall_meta` **φ**
(`contourf` RdBu) and conformal nodes. That is a distance field, not the CSG
product: on IEA 15 at the root, |φ| spans ~1.3 m while the walls are
millimetres, so the panel is a rainbow with a thin φ=0 ring. A later
“CSG solid” panel filled the OML cavity (`oml_polyline`) with un-unioned
thickness bands, so the station still read as a foil silhouette rather than
wall solids.

**Evidence.** IEA 15 `figures/iea15/csg_mesh/01.png` (circular root, φ colourbar
to 1.28 m). `5D-F-PA-10R` `csg_mesh/10.png` (φ + nodes only); later
`csg_mesh/04.png` (uniform disk) vs `2D-F_labelled.png`
(`plot_section_hybrid` / `emit_constructive_polygons`). Occupancy used a coarse
regular grid; `wall_meta` leaf occupancy was unused.

**Root cause.** `figure_csg_mesh` (`src/implicit_geometry_kernel/plotting/blade.py`) sampled a
scalar field and plotted mesh nodes. `_paint_kind_solid` then painted the foil
interior, not `emit_constructive_polygons(cut.host)`.

**Fix.** 2×3: constructive polygons in blade \(xy\) (`place_host_xy`, including
cores) | `wall_meta` occupancy (quadtree depth 10 / 150k cells) | property
union; cell bays | mid-surface nodes | property occupancy by label. Per-bay
dashed loops use the bay hue. Property tree `max_depth` later set to 10 (same
as occupancy); filled-solid `thin_band=False` remains (BG-025).
Feature-ownership and constructive-band panels were tried on 5D and dropped.

**Verification.** `test_csg_constructive_polygons_are_wall_solids_not_oml_disk`,
`test_csg_property_quadtree_is_filled_solid_not_thin_band`; regenerated
`5D-F-PA-10R` `csg_mesh/01.png`–`16.png`; example 08/09 READMEs document the
2×3. **Fixed.**

## BG-014

**Symptom.** Planform `structure.png` / `axes.png` carried a grey sentence under
the axes repeating what the legend already named (web loci, ribs, LE/TE).

**Evidence.** `_finish_planform` (`plotting/blade.py`) called `note()` / fig text
below the legend. Taxonomy Z pages showed the same caption under every
LC/LE/PA pair.

**Root cause.** Caption and legend both described the same artists.

**Fix.** Remove the bottom note. Keep the legend. Regenerated example 08 and 09
`planform/` PNGs and rebuilt `taxonomy.pdf`.

**Verification.** Planform PNGs have title + legend only; Z figures in
`docs/u/U10_blade_concepts/taxonomy.pdf` match. **Fixed.**

## BG-015

**Symptom.** With `LoftedPolygonSDF(..., accelerate=True)` (WP6 optional AABB /
grid cache), batched OML queries disagreed with the unaccelerated edge-loop SDF
on the same polygon.

**Evidence.** `test_lofted_polygon_bvh_matches_unaccelerated_phi` on a 2D-F loft
at `z = 4` m: 34 / 40 query points mismatched; max absolute difference about
0.23 m (relative up to ~1.8). Unaccelerated path matched `sdf_polygon`.

**Root cause.** The first accelerator reimplemented nearest-edge distance with a
uniform-grid neighbourhood walk that could miss the true closest edge while the
winding-number sign still came from the full edge set, so φ magnitude was wrong.

**Fix.** Keep the acceleration structure as cached closed-ring edges (and an
AABB / grid inventory for later), but evaluate φ with the same Numba edge loop as
`sdf_polygon` (`_sdf_polygon_numba_core` via `sdf.kernels.polygon_bvh`).
`accelerate=False` still calls `sdf_polygon` directly. Files:
`sdf/kernels/polygon_bvh.py`, `sdf/nodes/lofted.py`.

**Verification.** `test_lofted_polygon_bvh_matches_unaccelerated_phi` (atol /
rtol `1e-12`). **Fixed.**

## BG-016

**Symptom.** Cap loft strips vanished or renamed across stations where a web
was added or dropped: `spar_cap_suction_surface_0` at the root became
`spar_cap_suction_surface` once a second web survived (~`z=2.4` m on IEA 10).
`shared_loft_names` then omitted the cap between those stations.

**Evidence.** Span scan of IEA 10 loop names; close-up windows that cross web
onset showed broken cap colour. Catalogue step-down rewrote
`continuous_box` → `per_web_pads`, and pad 0 was labelled `*_0`.

**Root cause.** Unstable loft keys: `per_web_pads` indexed every pad from
`_0`, and layout resolution / catalogue re-attach replaced a published
`chord_window` `fixed_band` with pads on web drop.

**Fix.** First pad uses the unindexed `spar_cap_{side}` label. Keep
`chord_window` through `_step_down_section_layout` and
`_reattach_catalogue_preset` (do not rewrite to `per_web_pads` when a
published window exists).

**Verification.** `test_iea10_cap_loft_key_stable_along_span`;
`test_one_web_chord_window_keeps_unindexed_cap_name`;
`test_step_down_keeps_published_chord_window`. **Fixed.**

## BG-017

**Symptom.** Sparse PCHIP on station chord / twist / offset invented curvature
between knots (offset “tent” became a round hump; mid-bay chord sagged). Docs
(`CHANGELOG`, `docs/REFACTOR_PLAN.md`, `BladeGeometry.span_kind`) said optional
monotone PCHIP interpolated **chord, twist, pitch axis and offset**. Setting
`span_kind="pchip"` still left pitch linear. Default loft and goldens were
already linear, so the mismatch looked like a smoothness defect rather than an
unwired interpolator.

**Evidence.** Example `05_pchip_span` / `loft_scalars.png`: three stations at
z = 0, 5, 10 m. Mid-bay chord z = 2.5 m: linear 1.600 m vs PCHIP 1.503 m;
pitch matched. `LoftCutMixin.interpolate`: chord / twist / station offset went
through `_span_scalar` (the only `TableLaw(..., kind="pchip")` site). Pitch was
always `self._pitch(z)` from `_as_pivot_fraction` / `_as_span_table`
(`np.interp`). Override `SpanTable`s ignored `span_kind`. Airfoil morph stayed
linear / smoothstep. `tests/golden/blade.json` did not use PCHIP.
`TableLaw` defaulted to `"pchip"` while `span_kind` defaulted to `"linear"`.

**Root cause.** PCHIP is C¹ Hermite: on a sparse knot set the slopes invent
geometry between stations. Ply-drop gauges are constant, then piecewise linear,
then constant — they do not need a cubic. Pitch was never passed through
`_span_scalar`. Docs copied the loft-scalar list onto `span_kind`.

**Fix.** Span interpolation is linear only (`TableLaw` / `np.interp`;
`span_kind` and `kind=` removed). Ply-drop gauges are plateaus with linear
ramps. Example `05_span_laws` shows table plateaus, `PlyDrop`, and station
chord / twist / offset. Example 09 regenerated on the linear loft. Historical
PCHIP wording stays in `CHANGELOG` and `docs/REFACTOR_PLAN.md` as shipped
history.

**Verification.** `loft_cut._span_scalar` is `np.interp`; package `__init__`
states scalars interpolate linearly; example 05 no longer claims a cubic pitch
law; `test_span_scalars_are_linear_between_stations`; 09 gallery on the linear
11-station planform. **Fixed.**

## BG-018

**Symptom.** One full station band of bay quads folded (opposing triangle
normals): IEA 22 ≈ 226 bowties (`bay_su/pr_0/1` 47 each + `te_pr`), IEA 3.4 ≈
199 (same four bays), IEA 10 ≈ 12 (`te_pr` only). 09 / NREL had none.

**Evidence.** 47 = `n_chord − 1` for one span interval of one region. Dump
`faces` / `roles` on example 08 `samples.npz`. Typical `map_vertex` /
signature flicker (one end maps to TE and the strip twists).

**Root cause.** `loft_mapped_strips` emitted every quad between matched samples
even when the two loft triangles had opposing normals.

**Fix.** `_quad_bowtie` skips (or collapses) strips whose triangle normals
oppose (`dot < −0.2 ‖n1‖ ‖n2‖`).

**Verification.** `test_bowtie_quad_is_not_lofted`; regenerated IEA 3.4 / 10 /
22 dumps with bowtie count 0. **Fixed.**

## BG-019

**Symptom.** IEA 10 dump alone had a web–skin gap (`max_web_skin ≈ 0.042 m` at
z ≈ 17.5 m; 294 misses on `rear_web` / `web_te` from z ≈ 1.2–89 m). Catalogue
09 and NREL / IEA 15 stayed at gap 0. All dumps had `max_loop_seam = 0`.

**Evidence.** Station names were only `le_*` / `te_*` while extra webs still
lofted. Web keys were projected onto the geometric loop, but `le_su` was
resampled LE→TE without holding those keys, so the nearest skin sample sat up
to ~one chord step away. Not a T-joint / web-foot issue: contract is SHARED
nodes (a shared-junction policy).

**Root cause.** Authored windIO regions stayed LE–TE; live web anchors were
not loop partition vertices. Distinct from [BG-007](#bg-007) (keep-set /
TE-oml).

**Fix.** `ShellTopologyTemplate.from_region_graph` rebuilds loop regions from
`evaluate_anchors` at `z`, so active `web_*` keys split the skin walk. Web mid
ends reuse those loop vertex ids; samples share nodes (gap 0).

**Verification.** `test_le_te_loop_still_holds_web_keys_on_skin`; regenerated
IEA 10 `samples.npz` (`max_web_skin = 0`, loop names include `bay_*` at web
keys). **Fixed.**

## BG-020

**Symptom.** Example 08 IEA 10 root (and 1C-F / one-web stations) lofted as an
open skin C: cap did not share a vertex with TE, web read as a filled plate,
`partition_edges` under-counted the ring.

**Evidence.** At IEA 10 `z=0`, skin walls included `bay_0`/`bay_1` bonded to
the cap, but `shell_graph().loop` was only `TE / cap / LE` per side. Cap SS
met LE and sat **0.18 m** from TE (`NEAR`). `closed_loop_chain()` returned
`None`. Regenerated `iea10/root.png` before the fix.

**Root cause.** `_runs_of` in `shell_graph.py` joined same-name cap fragments
even when endpoints did not meet (footprint across two web-bounded panels).
That concatenated a jump, dropped the unpainted host remnant from the loop,
and opened the cap–skin joint.

**Fix.** Join same-name arcs only when endpoints meet (correct orientation).
Non-adjacent arcs stay separate runs with unique names (`:bay_k` suffix).
Leftover skin stays on the loop. `ShellGraph.closed_loop_chain` exposes the
contract.

**Verification.** `assert_closed_conformal_loop` / `test_shell_graph.py` (2D-F,
1C-F, `cap_windows`); `test_published_blades_closed_conformal_loop_at_landmarks`
(all five 08 blades); IEA 10 root `partition_edges` count 6 and chain ok;
regenerated `iea10/root.png` / `closeups.png`. **Fixed.**

## BG-021

**Symptom.** On `4D-F-PA-10R` planform structure, shear web 3 sat roughly
**two** root Δx past the last primary, not one — so the secondary did not match
the primary lattice spacing.

**Evidence.** Regenerated
`examples/blade/09_blade_concepts/figures/4D-F-PA-10R/planform/structure.png`
after the uniform-lattice rewrite. Root band interiors use
`x_i = x_LE + i·Δx` with `Δx = (x_TE − x_LE) / (n_primary + 1)`; the first
extra was coded as `x_TE + Δx`, which is already one Δx outside the last
primary, so the plotted gap was 2Δx.

**Root cause.** Secondary placement restarted from root TE instead of
continuing the same arithmetic lattice (`x_LE + (n_primary + k)·Δx`).

**Fix.** `pa_web_x_from_pitch` returns
`x_LE + i·Δx` for `i = 1 … n_primary + n_secondary` (first extra lands on
root TE). Example 09 adds `5D-F-PA-10R` for the second extra at two Δx.

**Verification.** `test_four_web_pa_last_slot_is_secondary`,
`test_five_web_pa_second_secondary_is_two_dx`,
`test_pa_five_web_freeze_matches_helper`; regenerated 4D/5D PA planforms.
**Fixed.**

## BG-022

**Symptom.** After LE/PA web drop, `SectionCut.layout` was rewritten to a
sibling catalogue token for the remaining webs (e.g. `5D-F-LE-0R` at the tip
became `1C-…`). Callers that keyed on the authored concept saw a different
layout than the blade they built.

**Evidence.** `5D-F-LE-0R` `section_at(10.0)`: remaining intercept is one web
(family C) and `dropped_web_indices` is non-empty, but the cut still named
the parent as `5D-F-LE-0R` after the fix. Before, cascade helpers minted a
new token. `tests/test_loft.py::test_cut_keeps_parent_concept_when_webs_drop`.

**Root cause.** Station assemble treated the live web count as a new concept.
`layout` was the realised W/X string, not the blade’s authored key.

**Fix.** `SectionCut.layout` stays the parent concept. Realised W and X are
`station_webs` / `station_family`. Cascade helpers remain assemble recipes
for that slice (`layout_resolution`, `system_layout`); loft copies the
authored token through (`cut.py`, `loft.py`, `loft_cut.py`).

**Verification.** `test_cut_keeps_parent_concept_when_webs_drop`; assemble
contract tests no longer expect a sibling token. PR #50 (`822e833`). **Fixed.**

## BG-023

**Symptom.** Example 09 3-D mapped-strip figures (`csg_mesh/`) produced
non-finite or collapsed faces: unmatched open polylines lofted vertex-to-vertex
without resampling, and birth fans from a point onto a strip collapsed to a
line. Matplotlib autoscale then failed or showed a degenerate axis.

**Evidence.** `5D-F-PA-10R` loft bands with web onset/drop; faces with NaN or
fewer than three distinct vertices. Tests:
`tests/test_shell_topology.py` (`_finite_loft_face`).

**Root cause.** `loft_mapped_strips` required equal vertex counts on both
station polylines and kept every emitted quad, including collapsed birth fans.

**Fix.** Arc-resample unmatched open strips to a common count; drop faces that
are non-finite or have fewer than three distinct vertices
(`map_loft._finite_loft_face` / `_append_face`). Example 09 runner timeout
raised so the gallery can finish after the extra resample.

**Verification.** Finite-face unit tests; regenerated 09 loft figures; PR #47
(`895dc64`). **Fixed.**

## BG-024

**Symptom.** Example 09 `csg_mesh` column 3 (property quadtree) showed a
diamond/rotated lattice; wall occupancy in the same blade \(xy\) window was
axis-aligned.

**Evidence.** `5D-F-PA-10R` `csg_mesh/04.png`: occupancy squares vs property
cells skewed by station twist.

**Root cause.** The property tree was grown in host NACA, then
`_map_naca_chord_xy` / `cut.to_blade` rotated every leaf into the plot.
Occupancy already refines on the twisted OML in blade \(xy\).

**Fix.** Grow the property tree on the occupancy OML box (`thin_band=False`).
Map sample points back to NACA for host \(\varphi\). Paint leaves in blade
\(xy\) with no twist of the lattice.

**Verification.** `test_csg_property_quadtree_is_filled_solid_not_thin_band`
(axis-aligned leaves on a twisted cut); regenerated `5D-F-PA-10R` `csg_mesh`.
**Fixed.**

## BG-025

**Symptom.** After the lattice was axis-aligned (BG-024) and `max_depth` was
raised to 10, column 3 still shows blocky OML and staircased webs; occupancy
on the same station hugs the wall tubes.

**Evidence.** `5D-F-PA-10R` `csg_mesh/04.png` and `08.png`: occupancy
`thin_band` tubes vs property union/by-label with coarse wall bands.

**Root cause.** Property spec keeps filled-solid refine (`thin_band=False`,
`refine_band ≈ 0.012c`). That ceiling stops a coarse cell whose probes sit in
the cavity from seeing a millimetre-scale web. Occupancy uses
`thin_band=True`, `refine_band = t/2`, `min_cell ≤ t/4`. Depth 10 does not
change the band law.

**Fix.** `_property_quadtree_spec` reuses `_csg_quadtree_spec` (`thin_band=True`,
`refine_band = t/2`, `min_cell ≤ t/4`) so wall-solid φ splits millimetre webs.
Cores share that tree. [`src/implicit_geometry_kernel/plotting/blade.py`](../../../src/implicit_geometry_kernel/plotting/blade.py).

**Verification.** `test_csg_property_quadtree_uses_thin_band_wall_tubes`.
Regenerated example 09 `csg_mesh` (including `5D-F-PA-10R` `04.png`: occupancy
tubes and property union share thin-band refine).
**Fixed.**

## BG-026

**Symptom.** Example 09 `5D-F-PA-10R` occupancy (and possibly property) refine
stops with `_refine_soa: max_cells=150000 reached`; the mesh is truncated.

**Evidence.** Regen of `csg_mesh/04.png`–`06.png` and `09.png`–`10.png`:
212k / 295k / 330k / 156k / 176k leaves vs cap 150k. Foil stations 07–08 and
11–16 did not warn.

**Root cause.** Occupancy uses depth 10, `thin_band`, and 150k `max_cells` on
a five-web root/transition station. Truncation drops further splits.

**Fix.** CSG occupancy (and the property tree that reuses it) uses
`_CSG_QT_MAX_CELLS = 400000`, above the observed 330k five-web root. No
per-token branch. [`src/implicit_geometry_kernel/plotting/blade.py`](../../../src/implicit_geometry_kernel/plotting/blade.py).

**Verification.** `test_csg_quadtree_max_cells_covers_five_web_root`.
Regenerated example 09 `5D-F-PA-10R` `csg_mesh/01.png`–`16.png` after
`max_cells=400000` (no truncation in the gallery pass).
**Fixed.**

## BG-027

**Symptom.** Example 08/09 `planform/axes.png` drew a purple dotted “shear centre”
next to the geometric centroid. The kernel has no materials or loads.

**Evidence.** [`5D-F-PA-10R/planform/axes.png`](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/planform/axes.png)
legend: pitch axis, centroid, shear centre. Code: `_cell_centroid_x` in
[`src/implicit_geometry_kernel/plotting/blade.py`](../../../src/implicit_geometry_kernel/plotting/blade.py) area-weighted
cell-polygon \(x\), plotted as `label="shear centre"`.

**Root cause.** A cell-bay geometric proxy was misnamed. Enclosed-cell centroids
are not a thin-wall shear centre.

**Fix.** Drop `_cell_centroid_x` and the shear series. `axes.png` keeps LE/TE,
pitch, and the thin-wall (midline × thickness) geometric centroid. The three
geometric-centroid routes (boundary integral, thin-wall strip, area integration)
are compared in [`examples/blade/14_geometric_centroid`](../../../examples/blade/14_geometric_centroid/).

**Verification.** `test_sample_planform_includes_rib_lines` asserts `"shear" not
in data`. Regenerated example 09 `planform/axes.png`.
**Fixed.**

## BG-028

**Symptom.** Mapped loft strips cracked along interior station lines: the strip
below and the strip above a station met at different nodes.

**Evidence.** Edge-use count on the assembled faces: edges used once on interior
station lines (`tests/test_loft_conformity.py`).

**Root cause.** `_skin_parent` resampled the lower station's arc between the
mapped keys instead of reusing that station's own nodes.

**Fix.** `_chain_nodes_between` takes the t0 station's own nodes; where the two
stations' counts differ the band takes an all-quad transition (BG-030).

**Verification.** `test_strips_share_the_station_nodes` (commit 45af12a).
**Fixed.**

## BG-029

**Symptom.** Rib and tip-closure polygon fills left hanging nodes on the skin and
web edges of their ring, and some cells had 3 or 4 nodes.

**Evidence.** `tests/test_polygon_conforming.py`: interior nodes on ring edges;
area sums short of the ring area with the angle-sort clipper.

**Root cause.** Voronoi cells were clipped with a convex angle-sort clipper that
lost area and inserted new points on the ring.

**Fix.** Exact GEOS clip, cells snapped onto ring nodes (ring nodes returned bit
for bit), a tiling check, seed spacing grown until the cells tile, 3- and 4-node
cells merged into an edge neighbour. The numba clipper is deleted.

**Verification.** `tests/test_polygon_conforming.py` (commit dbb73d5).
**Fixed.**

## BG-030

**Symptom.** Where a web or cap starts or ends, loft strips fell back to
triangles and left cracks: at the TE ridge versus TE corner key, an upper-only TE
wrap that was never lofted, and a panel born from a point whose one-node side
was dropped.

**Evidence.** Edge-use and face-size counts on the five published blades.

**Root cause.** Unequal node counts across an event band were zipped into
triangles; the TE ridge and corner were different keys; one-node sides were
skipped.

**Fix.** Odd node counts per region (an even number of edges), a mid-span row in
event bands, `_transition_quads` (coarse sides zipped, each triangle split into
three quads through real station nodes), the TE ridge and corner aliased, an
upper-only wrap lofted as a fan, a point-born panel meshed as an apex fan.

**Verification.** `test_09_pa_4d_web3_onset_and_drop_are_skin_ruled`,
`test_transition_quads_keep_both_stations_and_drop_nonfinite` (commit b0ab78c).
**Fixed.**

## BG-031

**Symptom.** Folded loft quads (split into triangles) near the root of IEA 22,
IEA 3.4 and NREL 5MW, mostly in pressure-side cap regions.

**Evidence.** IEA 22 at z = 13.8 m: the mesh put both cap edges at chord fraction
0.29 / 0.50 on both sides; the cut's suction cap was 0.23–0.44 and pressure cap
0.34–0.53. On the pressure side the `web_1` foot crossed the window edge and
`cap_pr_2` shrank to 2 mm and flipped.

**Root cause.** Cap keys came from the region graph's single chord window for
both sides. The section builds each side's cap where the layup puts it; on a
twisted section with upright webs the two sides differ.

**Fix.** Cap keys sit on the cut's own cap partition edges per side, matched by
lo/hi role (`_cap_keys_on_side`); templates order each side's regions by that
side's keys (`side_fracs`); per-web pads use the side's web foot.

**Verification.** `test_iea22_cap_keys_are_the_cut_cap_edges` (commit a4096d1).
Folded quads NREL 5MW / IEA 22 / IEA 3.4: 32 / 84 / 84 → 0.
**Fixed.**

## BG-032

**Symptom.** A crack and overlapping strips where a cap edge passes a web foot
between two stations (IEA 22 near the tip, IEA 3.4 at 7.5 % and 95 % span).

**Evidence.** IEA 22 z = 130.9 → 134.4 m: `cap_lo` moves from the LE side of the
`web_0` foot to its TE side; the t0 arc between them was covered by `le_su`,
`bay_su_0` (reversed) and `cap_su`.

**Root cause.** The region between two keys that swap order shrinks to nothing
inside the band and grows back reversed; a ruled strip cannot represent that.

**Fix.** `key_crossing_stations` bisects each band for the span where two keys
meet and the mesh adds a station there; met keys are merged into one point; a
t0 region whose keys meet on t1 dies to that point, and its neighbours take the
outer keys.

**Verification.** `test_iea34_cap_edge_passing_a_web_gets_a_station_and_stays_conforming`
(commit 82c4fc8).
**Fixed.**

## BG-033

**Symptom.** IEA 15 near 52 % span: pressure regions ten times their length and
folded quads; the pressure web feet sat on the suction skin.

**Evidence.** The pressure side arc's mean y was +0.26 (same as suction).

**Root cause.** `_side_arcs` walked each TE corner to the LE the shorter way
round, which passed the other TE corner when the LE was nearly opposite.

**Fix.** Each corner walks the way that reaches the LE before the other corner.

**Verification.** `tests/test_side_arcs.py` (fails on the old rule; commit
56fe1b6). IEA 15 folded quads 22 → 8.
**Fixed.**

## BG-034

**Symptom.** Sliver quads (a corner under 20° or over 160°) in bands where a
region's node count changes.

**Evidence.** NREL 5MW at `h = 0.25` m, 247 stations: 15 bad quads of 17 687,
all in the one band at 17.5–17.75 m where the TE wrap closes. There the webs
drop from 17 to 7 nodes over 0.25 m for the same 1.42 m length. The parametric
2D-F blade's 7 → 5 and 5 → 3 transitions had corners of 164–173°.

**Root cause.** Three parts.
1. One count per zone, from the zone's longest length: a zone that starts at
   the root keeps the root's fine count to its far end, then drops to the next
   zone's count in one band (17 → 7).
2. TE regions bunched their nodes at the ends even when sized from `h`, so the
   coarse nodes a transition zips were unevenly spaced.
3. The transition zip compared the next coarse node's arc fraction, so ties
   went to the first station: a 5 → 3 strip got a skewed middle triangle that
   the 3 → 5 strip did not (165° against 143° for the same shape).

**Fix.** `region_counts` sets each region's count from its own length at every
station, holding it while the element size stays in `[h/2, h]`. Regions
sized from `h` are evenly spaced. The zip advances the side whose next coarse
edge is centred earlier, so it is symmetric.

Quads with a corner under 20° or over 160°, `shell_mesh(geo, h=0.25)`:

| Blade | Before (zone counts) | After |
|---|---|---|
| Parametric 2D-F-LC-4R | 0 / 1 120 | 0 / 1 062 |
| NREL 5MW | 15 / 17 687 | 3 / 16 034 |
| IEA 15 MW | 100 / 41 413 | 3 / 35 964 |
| IEA 22 MW | 222 / 75 494 | 27 / 53 738 |
| IEA 3.4 MW | 92 / 15 817 | 33 / 15 340 |
| IEA 10 MW | 221 / 35 216 | 39 / 31 425 |

On IEA 22 every quad left is where a region ends at a point: the TE wrap
closing (100 m) and the caps and bays running out at the tip, 3 cm wide over
a 0.25 m band. The region itself is a wedge of a few degrees there, so its
fan is too. A transition needs a band about one to two fine
edges long; with `region_h` much finer than the span spacing, add `refine`
windows (test `test_region_counts.py`).
**Resolved** (K8).

## BG-035

**Symptom.** IEA 15 TE wrap quads fold between 15 % and 22 % span (8 split quads
at 41 stations, 2 bands at 161).

**Evidence.** Wrap length jumps 0.12 → 0.15 → 0.12 m between stations; at 16.3 %
span the raw wrap polyline runs down, back up and down again.

**Root cause.** The loft walk is faithful to the corners it is given. Those
corners were the farthest pair inside the trailing band, which on the IEA 15 MW
sits past the flatback on the pressure skin
([SG-030](section.md#sg-030)). The skin mid-ring itself does not fold.

**Fix.** `_te_corner_indices` stops at the ends of the thickness-aligned run
that contains the trailing ridge. **Fixed** (SG-030).

## BG-036

**Symptom.** windIO webs run root to tip unless `start_nd_span` is given.

**Evidence.** Found reading `web_span_windows_from_windio_structure` and the web
reader during K7: a web with no span keys gets the full span.

**Root cause.** The reader takes a web's span extent only from explicit span
keys, not from its `nd_arc` grid narrowed to the plane-intersection offset grid.

**Fix.** `windio_nd.web_span_extent`: the span window is the web's `nd_arc`
grid, narrowed to the offset grid of a plane-intersection anchor. Where no web
is live (the IEA 10 root) the layout steps down to a section without webs and
without web-bound caps (`loft_layout._layout_at`). **Fixed** (K9).

## BG-037

**Symptom.** Two webs swap chordwise order between stations: IEA 15 at 10 % span
(pressure side) and at the tip, IEA 10 at 2.5 %, 5 % and 50 % span.

**Evidence.** Per-side key order of `web_*` feet differs between consecutive
stations (station key scan, 41 stations).

**Root cause.** Not established. Webs cannot cross; this comes from the windIO
data or how the reader places webs. The mesh adds a station at the crossing
(BG-032), so the skin stays conforming, but the webs meet there.

**Update (K9).** Most of these came from the reader's arc mapping (BG-038) and
from webs kept outside their span window (BG-036). With arcs placed on the real
sections, the same 41-station scan finds no crossing on IEA 10, IEA 3.4, IEA 22
or NREL 5 MW, and one on IEA 15 near the web ends (z about 113.3 m of 117 m).

**Fix.** The section's webs keep placing the file's arc on the section at that
z through the end of the span window. The wall-region anchors were a chord
fraction table of the arc grid, which stops at the last sample (112.2 m here)
and holds that fraction. The cap edge, still placed on the live section, then
passes the frozen web anchor. The anchors now use the same arc placement as the
webs, so at 113.3 m the cap stays forward of the forward web and aft of the aft
web. **Fixed.**

## BG-038

**Symptom.** Webs and cap edges read from windIO sit at the wrong chord
position: IEA 15 webs 25 to 290 mm from the points the file gives.

**Evidence.** The OML point at a web's `nd_arc`, measured along the section's
own outline, against the kernel web's foot at the same span.

**Root cause.** `windio_nd` maps arc to chord with `x/c = 1 - 2 min(s, 1 - s)`:
arc length taken as chord position, leading edge at `s = 0.5`. The same value
was used for both feet of a web (one chord position) and for both sides' caps
(one window).

**Fix.** `blade/windio_arc.py` measures each arc on the section the blade has
at that span. Webs take two feet (`web_positions` pairs; the web mid-line is the
line through the two OML points) and each side keeps its own cap window
(`CapPlacementRule.from_side_windows`). `WallRegionGraph.from_windio_structure`
takes `geo=` to place its anchors the same way. **Fixed** (K9).

## BG-039

**Symptom.** IEA 10 at `h = 1` m meshes without a tip closure once its webs
stop before the tip (BG-036).

**Evidence.** The tip is one cell; `region_counts` gave its two loop regions
three nodes each, a 4-node ring, and `polygon_mesh_ring` fills only rings of
five nodes or more (it returned no faces, without an error).

**Root cause.** The count rule had a minimum per region but none per closure
cell. A cell bounded by a web always has six nodes or more; a cell with no web
is the bare loop.

**Fix.** `region_counts` closes a web-less loop on at least `MIN_CELL_NODES`
(5) nodes; the longest region takes the extra edges. **Fixed** (K9).

## BG-040

**Symptom.** With `merge_cap_and_skin=True` the shell graph has no cap
partitions, and one cap run meshes a degenerate triangle at `h = 0.25`.

**Evidence.** Seen building a parametric blade with stacked caps; with the
option off the caps are there and the mesh is clean. The merged cut's walls
still listed the cap runs, and a second `shell_graph()` did not.

**Root cause.** Merged runs carry no skin bonds. The mid-surface paints a cap
only where a bond says so, so the rebuilt loop was bare skin and the cap
region was lofted onto a neighbouring skin. The graph built before that
replacement is kept on the cut. **Fixed** (G10).

## BG-041

**Symptom.** The windIO reader finds no spar caps on IEA 10.

**Evidence.** Caps are taken from layers whose name contains `spar` or `cap`;
IEA 10 names its layers by keypoint pair and material.

**Root cause.** Identification by name. `cap_id="between_webs"` keeps a
non-web layer whose band sits between the outermost web feet, and `cap_id`
may be an explicit list of layer names. The default name rule is unchanged.
**Fixed** (G16).

## BG-042

**Symptom.** A blade lofted through stations taken from another surface model
sits 0.1 mm off that surface at the trailing edge of a 4.5 m chord section,
however close the stations are.

**Evidence.** At a station, `Airfoil.surface` returned y/c = 0.003659 at the
last point before the trailing edge where the given point is 0.003701. The
section flares into a blunt trailing edge over the last 0.005 % of chord.

**Root cause.** `Airfoil._monotone` samples its arc-length spline at 4001
cosine-spaced points, fine at the leading edge and 0.04 % of chord apart at the
trailing edge, then interpolates linearly: a corner sharper than that spacing
is cut.

**Fix.** The given points are kept among the samples, so each surface passes
through them. The gap above falls to 0.001 mm. The golden numbers move by at
most 4e-8 (sections, unit chord) and 4e-7 (blade, sums of coordinates), with no
change of structure; re-baselined. **Fixed** (K9).

## BG-043

**Symptom.** A root transition section (80 % thick, round at both ends) lofted
from its own points sits 0.1 mm off them at the trailing end, at any station
spacing.

**Evidence.** The section's surfaces meet at (1, 0) with a vertical tangent.
The kernel's upper surface ended at x = 1.0000129 with y = 0.0028 instead of 0,
and its last samples alternated in y.

**Root cause.** Each surface is splined on its own with a free end. At a round
end the spline bulges 1e-5 of chord aft of the end point, y(x) is no longer
single-valued there, and `_monotone` sorts the samples by x, which interleaves
the two branches of the bulge.

**Fix.** A closed trailing end that a surface reaches steeper than 45 degrees is
round: its spline gets a vertical end tangent and the surface is cut at the end
point's x (under 1e-6 of chord is left aft of it). The gap falls to under
0.001 mm. A blunt base listed as points (the surface runs on down the
base to its mid-point: 11.5 mm off on a 5.4 m flatback section) is the same
defect at a corner: the corner is found by the jump in turning angle at the
last point (over 20 degrees and three times the turn before it), the spline
stops there and the base segment is straight. Golden numbers do not move (no golden section has a round trailing
end). **Fixed** (K9).

## BG-044

**Symptom.** Web feet placed from windIO arcs are exact at the file's grid
points and up to 10 mm off between them (61.5 m blade, 30 grid points).

**Evidence.** Distance from the outer-surface points at a web's arcs to the
kernel's web line: 0.007 mm at grid points, 3 to 10 mm half-way between.

**Root cause.** The first version of `windio_arc` placed the arcs at the grid
points and interpolated the resulting chord fractions in z. windIO interpolates
the arc; the chord fraction of a fixed arc is not linear in z where the section
changes.

**Fix.** `web_feet_fn_from_windio_structure` and
`cap_side_windows_fn_from_windio_structure` interpolate the arc to z and place
it on the section at z. The same check gives 0.09 mm at most. **Fixed** (K9).

## BG-045

**Symptom.** IEA 15 at `h = 1` m: the webs start at z = 12.0 m and end at
110.0 m in the mesh; the file starts them at 11.939 m and ends them at
109.837 m.

**Evidence.** `forced_stations()` was empty for the blade; the web nodes'
z-range was the first and last mesh station inside the web's window.

**Root cause.** Two things. The ends of a partial-span web were not forced
stations. And a span window compared z to 1e-12 while stations are keyed at
`round(z, 9)`, so a window end added as a station fell outside its own window
after rounding (by 2e-10 here).

**Fix.** `forced_stations()` includes the wall-region graph's web window ends,
and span windows include their ends to the station key resolution (1e-9).
**Fixed** (K9).

## BG-050

**Symptom.** The NREL tip `h/c = 5%` mesh was not a structured conformal sheet:
73 `step_patch` strips (440 quads) and 18 `fan` quads that left open loops and
T-junctions, even when `transition_band_failures` was empty.

**Evidence.** `strips.csv` / element constructors on
`examples/blade/15_shell_mesh/figures/nrel_5mw` after the equal-taper work;
`te_pr` alone ran from 13 to 39 edges between stations.

**Root cause.** `region_counts` gave every station its own even-edge count, then
`loft_mapped_strips` invented a `step_patch` or a `fan` to join the two
polylines. The shared curve was meshed twice.

**Fix.** One edge count per region between topology events: the largest even
count any station in that contiguous run asks for; every station in the block
takes that count and is resampled. The product loft fills equal counts with
`_ruled_quads` and no longer calls `_step_quads`. A bay whose regions all match
is not an event, so it does not grow a mid-span row.

**Verification.** `test_a_long_step_shares_the_taper`,
`test_a_mild_shell_bay_is_ruled`, `test_a_block_takes_the_finer_station_count`,
`test_an_oversized_edge_takes_the_block_count`. NREL and DOE RM1 meshes:
constructors are `ruled`, `midspan_split`, and a collapsed `fan` only where a
region appears or ends; no `step_patch`. **Fixed.**

## BG-051

**Symptom.** After BG-050, the NREL mesh still failed the transition-band check:
collapse fans at `bay_su_0`, `bay_pr_0` and `cap_pr` had corners of a few
degrees when the long side kept the block's fine count.

**Evidence.** Local loft of the four NREL collapse bays; a 0.05 m arc over a
0.07 m bay at 15 nodes had fan min angles about 4°.

**Root cause.** The block took the max ask for the whole life of a skin region.
A terminal pinch of a few centimetres cannot carry that many edges through the
3-quad fan split and still keep every corner ≥ 20° and areas within 2× of the
median.

**Fix.** `_fan_edges(length, bay)` caps a skin run that opens or closes to the
most even edges the collapsed arc can carry. Regions that never open or close
(for example `te_pr`) keep the true max, including edges below `h/2`.

**Verification.** `test_a_closing_run_keeps_the_fan_budget`. NREL collapse
probe: `te` 5→1, `bay_su_0` / `bay_pr_0` / `cap_pr` 3↔1, all min angles ≥ 20°
and area/median in [0.5, 2]. Full NREL and RM1: 0 quads under 20°. **Fixed.**

## BG-052

**Symptom.** With the fan budget in place, NREL still reported nine bad collapse
quads: two corners at 0° and one healthy-angle quad per fan for `bay_su_0`,
`bay_pr_0` and `cap_pr`.

**Evidence.** Constructors `{'ruled': 10060, 'midspan_split': 54, 'fan': 5}`;
the healthy angles (55.12, 53.81, 46.46) matched an unprojected 3-node fan, so
the node count was already legal.

**Root cause.** `_band_seams` projected every spanwise mid with `at_end=True`
(nearest station key). On a 4–5 cm / 3-node pinch the two mids snapped onto
corners and two of the three fan quads folded flat; the area median went to ~0
and the remaining healthy quad failed the 2× area test.

**Fix.** A three-node skin collapse (not the trailing edge) keeps its seam on
the midline (`at_end=False`). The trailing edge still snaps to the key so the
tip ring does not gain a duplicate node in the middle of the flatback. The fan
centroid stays unprojected (`section=None`).

**Verification.** Local projected-seam probe of the four NREL collapses; full
NREL and RM1 remesh with empty `transition_band_failures`. **Fixed.**

## BG-053

**Symptom.** `test_a_closing_flatback_leaves_a_legal_trailing_face` failed with
one T-junction: station node 189 on tip edge 158–180 by 2.22e-16, and open tip
loops at the tip station.

**Evidence.** Tip triangle `(180, 158, 189)` after weld; corners had been
written as new `interior` nodes 2.22e-16 from the station nodes until a coarse
key was added.

**Root cause.** Exact `_point_key` missed tip corners by 1 ulp, so the tip ring
was not welded to the sheet. After a 1e-8 coarse weld fixed the corners, the
straight three-node TE still put the middle station node on the chord of a tip
triangle; splitting that triangle left a zero-area sibling that kept the full
chord as an edge.

**Fix.** `_weld_triangles` falls back to `round(coord, 8)` against nodes already
in the mesh. `_split_crossed_triangles` then drops any tip or rib triangle
whose area is ≤ 1e-12 after the split.

**Verification.** `test_a_closing_flatback_leaves_a_legal_trailing_face`;
`mesh.junctions == ()` and every loop `is_root` on that fixture; NREL and RM1
meshes have no T-junction. Off-root open loops on those blades were a separate
defect (BG-049), now fixed. **Fixed.**

## BG-054

**Symptom.** Example 15 remesh of NREL crashed before any figure was written:
`TypeError: float() argument must be a string or a real number, not 'dict'` in
`_window_key`.

**Evidence.** Traceback in `_shape_keys` → `_window_key` while placing the first
stations of the NREL blade loaded through `cap_side_windows_fn_from_windio_structure`.

**Root cause.** That reader returns `{"suction": (lo, hi), "pressure": (lo, hi)}`.
`_window_key` passed the dict straight to `np.asarray(..., float)`.

**Fix.** When the raw window is a `Mapping`, flatten the sorted sides' `(lo, hi)`
pairs into the hashable tuple; numeric tables stay on the array path.

**Verification.** NREL and DOE RM1 remesh through example 15 complete; tables,
span/tip PNGs and VTK written under `figures/nrel_5mw` and `figures/rm1`.
**Fixed.**

## BG-046

**Symptom.** After edges and corners became structured arrays, writing mesh
tables and the trailing-face failure query crashed.

**Evidence.** `tests/test_shell_layers.py::test_mesh_tables_and_vtk_carry_the_record`
raised `TypeError: sequence item 0: expected str instance, int found` in the
edge CSV. `test_a_closing_flatback_leaves_a_legal_trailing_face` raised
`ValueError: The truth value of an array with more than one element is ambiguous`
on `diagonal_min`.

**Root cause.** Edge element ids were joined with `" ".join(_edge_users(edge))`
without `str`. `diagonal_mins` returned an ndarray, and
`getattr(..., ()) or ()` / `if mesh.diagonal_min` treated that array as a
boolean.

**Fix.** Join with `str(i)`. Read diagonal and name columns with an explicit
`len(...)` check. `tests/test_shell_layers.py` passes. **Fixed**.

## BG-047

**Symptom.** NREL `shell_mesh(geo, 21)` raised
`element of 'te' has 3 nodes; skin and webs are quads` while building strips.

**Evidence.** The failure was inside `add()` on a skin/web face from the ruled
strip path. Event bays and a loft-only forced path still hit illegal faces when
a bay mixed kept quads with bowties or collapsed corners.

**Root cause.** The ruled index emitter welded polylines and emitted every
kept cell, including bowties split into triangles that then failed the skin/web
quad rule. A bay that is not a clean run of four-corner quads must stay on
`loft_mapped_strips`.

**Fix.** `_plain_ruled` accepts a bay only when every strip has equal length at
least 2 and every quad is kept with no bowtie; otherwise the bay uses the face
loft. Default-h NREL mesh rebuilds (83 198 nodes, 83 051 quads). **Fixed**.

## BG-048

**Symptom.** `test_an_explicit_size_or_count_leaves_the_chord_default_off`
asserted `counted.stations == mesh_stations(...)` and failed because the mesh
held a list.

**Evidence.** `ShellMesh.stations` was built as a list so assemble would not
copy tuples twice; `mesh_stations` returns a tuple.

**Root cause.** List/tuple inequality under `==`.

**Fix.** Store `stations=tuple(...)`. The explicit-size test passes. **Fixed**.

## BG-049

**Symptom.** NREL 5 MW default-h shell mesh (`examples/blade/15_shell_mesh`)
shows a trailing-edge defect in the span figure: open edges off the root along
the suction TE and pressure LE.

**Evidence.** Published dump and a fresh `shell_mesh(geo)`: 94 open edges off
the root — 46 spanwise on `te_su` for z ≈ 29.1–36.7 m, 46 on `le_pr`, plus one
each on `cap_su_2` / `cap_pr`. `summary.txt` reported non-root open loops without
region or z. Tip `te_su` / `te_pr` quads were fine. Probe stations z ≈ 28–38
reproduced the spanwise opens. Align / loft-only / walls-on bisects on the probe
left the open count unchanged. Sample endpoints: site-pack lerp from z ≈ 29.04
(zero-length `cap_su_2`) to z ≈ 36.93 (finite `cap_su_2`) omitted the mid panel,
so `cap_su_1` ended at `web_1` while `te_su` started at `cap_hi` (gap grew to
~50 mm). The first open edge's rootward node sat on `cap_su_1`, `te_su`, and
`Web_aft`.

**Root cause.** Bay lerp kept only left-site region names. A skin panel collapsed
at the rootward site never reappeared mid-bay even after the keys separated, so
adjacent TE/LE strips did not share a station node (use 1 on the forward
spanwise edge). Health dumps counted open loops without region or z-range.

**Fix.** After sampling (and again after place/lerp/count), pin each skin
region's start to the previous live region's end on that side when they share a
station key or when an omitted zero-length panel sits between them; snap web
feet back onto the updated skin wall
(`_share_adjacent_skin_ends` in `map.py`). `summary.txt` / `off_root_open_edges`
report off-root opens by region, kind, and z-range.

**Verification.** NREL probe: shared skin endpoints exact, no spanwise opens off
the free ends. Full NREL default-h and RM1: `off_root_open_edges == ()`, no
non-root loops, empty junctions, node/quad counts ~84k. Example 15 NREL span
figure regenerated. `test_nrel_te_cap_seam_shares_endpoints_on_probe_stations`.
**Fixed.**

## BG-055

**Symptom.** `Airfoil.naca5("23012")` has a maximum camber of 0.0017 at
$x = 0.11$. Abbott and von Doenhoff's NACA 23012 has 0.0184 at $x = 0.15$.

**Evidence.** Found while deriving [R2](../../r/R2_aerofoils.md), Section 3.3.
`examples/blade/17_aerofoil_construction` check 5 prints both mean lines and
Figure R2.1 overlays them. Codes 21012 to 25012 peak at 0.0002 to 0.0053, at
$x = 0.02$ to 0.17. The thickness is correct (`max_thickness` 0.12).

**Root cause.** `naca_five_digit_vertices` takes the middle digits $PQ$ together as
the join, $r = PQ/200$ (0.15 for 23012), where the standard reads $p = P/20$ as the
position of maximum camber and finds the join $r$ from (R2.12) (0.2025). It then
reads $k_1$ and an extra multiplier from `_NACA5_RMK1`, whose rows do not match the
published $(p, r, k_1)$ table (only the first $k_1$, 361.4, agrees). The existing
test checks only that the upper surface exceeds 0.02, which the thickness alone
satisfies.

**Fix.** `naca_five_digit_vertices` reads $P$ and $Q$ from the middle digits,
takes $(r, k_1)$ for $p = P/20$ from the published table (`_NACA5_NORMAL`; between
rows $r$ from (R2.12) and $k_1$ interpolated in log space), scales $k_1$ by
$C_{l,i}/0.3$ with no other multiplier, sends $Q = 1$ to the reflex branch, and
refuses $P$ outside 1 to 5 or $Q$ other than 0 or 1.

**Verification.** `tests/test_naca_mean_lines.py`: the vertex mid-points equal
(R2.11) to $10^{-15}$ for $P = 1$ to 5 and $L = 1, 2, 4$; NACA 23012 peaks at 0.0184
at $x = 0.15$; 23112 equals the reflex branch and returns to the chord at the TE.
Example 17 check 5 now asserts the 23012 camber. Golden numbers unchanged (no golden
blade uses a 5-digit code). **Fixed.**

## BG-056

**Symptom.** `Airfoil.naca6(64, 18)` has a maximum camber of 0.0166, 1.5 times
that of the NACA 64₁-212 it is scaled from; `naca6(63, 21)` has 0.031.

**Evidence.** [R2](../../r/R2_aerofoils.md), Section 3.4 and (R2.13).

**Root cause.** `naca_six_series_vertices` multiplies every ordinate of the
reference section by $t/t_{\mathrm{ref}}$, so the camber scales with the thickness,
and $t_{\mathrm{ref}}$ is $\max y - \min y$ rather than the largest thickness, which
leaves the result about $3.5\times10^{-4}$ thinner than asked. The name
`NACA 64-18` does not say which camber it carries.

**Fix.** `naca_six_series_vertices` splits the reference into its vertical mid-line
and thickness on a cosine grid (`six_series_camber_thickness`), scales only the
thickness to $t$ with $t_{\mathrm{ref}} = \max\delta_{\mathrm{ref}}$, and keeps the
reference camber; the spanwise path's design-lift digit now scales the mid-line.
`Airfoil.naca6` names the section after the camber it carries (`naca6(64, 18)` is
`NACA 64-218`).

**Verification.** `tests/test_naca_mean_lines.py`: for both families and $t$ = 12,
18 and 24 % the mid-line equals the reference's to $2\times10^{-4}$ and the thickness
is $t$ to $10^{-3}$ relative. **Fixed.**

## BG-057

**Symptom.** In a smoothstep morph between a closed section and a flatback of gap
$\Delta$, the last point of the blended section has gap $w\Delta$ while the blend
puts its neighbours at about $S(w)\Delta$, $S(w) = w^2(3-2w)$: a step of
$(w - S(w))\Delta$, $0.09\Delta$ at $w = 0.25$.

**Evidence.** [R3](../../r/R3_span_laws.md), Section 3.9 and Limit 3. Circle to NACA
2418 with $\Delta = 0.03$ at $w = 0.25$: gaps 0.0378, 0.0213 and 0.0075 at the
last three samples, against $S(0.25)\Delta = 0.0047$ for the blend at $x = 1$.

**Root cause.** `_morph_surfaces` and `_morph_surfaces_many` reset the TE gap with
the span weight $w$ (R3.18) after every rule, including the smoothstep rule, which
blends the rest of the section with $S(w)$.

**Fix.** `_morph_surfaces` and `_morph_surfaces_many` reset the gap with the weight
the rule used, $S(w)$ for smoothstep and $w$ otherwise (R3.18). Station sections are
unchanged ($S = w$ at 0 and 1).

**Verification.** `tests/test_naca_mean_lines.py`: circle to a flatback of gap 0.03
gives a TE gap of $S(w)\,0.03$ at $w$ = 0.25, 0.5 and 0.75, and the vectorised morph
equals the scalar one to $10^{-14}$. Golden numbers unchanged. **Fixed.**

## BG-058

**Symptom.** A `SectionLayout` with `web_stations_m=(0.3, 0.6)` on a 1 m chord puts
the webs at 0.3 and 0.6 m with a 4 mm skin, and at 0.12 and 0.24 m with a 1 mm skin.
A `fixed_band` cap of half-width 0.1 m is 0.2 m wide with a 4 mm skin and 0.08 m
wide with a 1 mm skin.

**Evidence.** Found while deriving [R8](../../r/R8_loft_members.md), (R8.3).
`examples/blade/19_loft_checks` check 2 prints the web case.

**Root cause.** `BladeGeometry.section_at` builds a section whose skin, web or cap
is thinner than the manufacturing minimum (2.5, 4 and 5 mm) $k$ times larger and
divides the result by $k$ (R8.3). It multiplies the chord, the thicknesses, the web
offsets and the two-foot web axes by $k$, but passes the layout's own metre-valued
fields (`web_stations_m`, `CapPlacementRule.half_width`) unscaled, so after the
division they are $1/k$ of their value. Catalogue layouts and chord-fraction fields
are not affected.

**Fix (#124).** `section_at` passes the layout through `_scale_layout_metres`, which
multiplies `web_stations_m`, `web_axes_m` and a cap half-width by $k$. Example 19
check 2 now finds the webs at 0.300 and 0.600 m at $k = 2.5$;
`tests/blade/test_r8_fixes.py` covers the stations and every scaled field.

## BG-059

**Symptom.** With `cap_edge_reference="outer"`, a cap edge given at chord fraction
$f$ on the pressure surface of a NACA 4406 ($c$ = 2 m, inset 30 mm) lands at 0.20106
for $f = 0.2$; moving the outer point 30 mm along the inward normal gives 0.19894.
The suction side agrees to $3\times10^{-5}$.

**Evidence.** Found while deriving [R8](../../r/R8_loft_members.md), (R8.7).
`examples/blade/19_loft_checks` check 5.

**Root cause.** `_outer_fraction_to_midplane` orients the normal so that it points
towards the mid-chord point $(c/2, 0)$. Where the pressure surface lies above the
chord line, as on thin cambered sections, that point is outside the section and
the normal points outward.

**Fix (#124).** The normal is the left normal of the surface traversed from the leading
edge, negated on the suction side. Both sides now agree with the inward normal to
$3\times10^{-5}$ (example 19 check 5; `tests/blade/test_r8_fixes.py`).

## BG-060

**Symptom.** `offset_rings(rings, 0.002)` on a unit NACA 4406 moves 58 of 298
vertices outward, on the pressure side between $x = 0.1$ and 0.25 and aft of 0.83;
NACA 6409 moves 57. NACA 0012 and 4412 move none.

**Evidence.** Found while deriving [R8](../../r/R8_loft_members.md), (R8.17).
`examples/blade/19_loft_checks` check 9 and Figure R8.1.

**Root cause.** The function orients each vertex normal by the sign of its dot
product with the vector from the vertex to the mean of the vertices. On a thin
cambered section the mean lies above parts of the pressure surface, where that
vector points out of the section.

**Scope.** `offset_rings` is called only by `mesh.shell._stacked_shell`, which the
shell mesher does not yet use in place of the section midline (see
`tests/test_span_arrays.py`). No current output is affected.

**Fix (#124).** One sign per ring from its signed area. No vertex moves outward on
NACA 0012, 4412, 4406 or 6409 in either winding (example 19 check 9;
`tests/blade/test_r8_fixes.py`).

## BG-061

**Symptom.** The comment in `_tilted_feet` says a positive tilt walks the suction
foot toward the trailing edge. For a web at $f = 0.3$ tilted $+10^\circ$ on NACA
0018 the feet are 0.2841 (suction) and 0.3159 (pressure): the suction foot moves
toward the leading edge and the pressure foot toward the trailing edge.

**Evidence.** Found while deriving [R8](../../r/R8_loft_members.md), (R8.4).
`examples/blade/19_loft_checks` check 3; `tests/test_web_tilt.py` measures the
angle from the suction end down, which agrees with the code.

**Root cause.** Documentation only: the code and its test agree; the comment, and
the `web_tilt_deg` docstring's "toward the trailing edge", do not say which end.

**Fix (#124).** The comment and the `web_tilt_deg` docstring now say a positive tilt walks the suction foot toward the
leading edge and the pressure foot toward the trailing edge.

## BG-062

**Symptom.** `section_at(z).shell_graph()` raises `ValueError: zero-size array to
reduction operation maximum` for z in about [3.050, 3.0507) on a two-station
NACA 0018 blade, `3C-F-LE-4R`, root chord 1 m, taper 0.7, length 4 m, caps 8 mm:
the last 0.7 mm before its aft web leaves the section.

**Evidence.** The cut there has two `cap` walls with no points. `section_at(3.05)`
itself succeeds; `_mid_surface` in `blade/shell_graph_build.py` takes the max over
every wall. Found by the partition mesher, which samples the section just inside a
web's end to reach its end station (decision 0018).

**Root cause.** In that window the cap window of the dying web has closed and the
cap strip has an empty midline, but `loft_cut` still made a `SectionWall` of it.

**Fix.** `loft_cut` skips a strip with fewer than two midline points: a closed cap
is not a wall. `tests/test_shell_graph.py::test_a_closed_cap_window_is_not_a_wall_bg062`.
The partition mesher keeps skipping any failing sample near a web end. **Fixed.**

## BG-063

**Symptom.** `run_mesh_health` on a clean ruled mesh of a 2D-F NACA 2418 blade
(`examples/blade/21_mesh_refinement`, $h = 0.08$ m) reports 347
`sheet_intersection` hits between `te_su` and `te_pr`, a `fail`-severity code. An
exact segment–triangle test on every reported pair finds no crossing. On the
partition mesh of the same blade the detector reports nothing, because it never
runs.

**Evidence.** Found while writing [V3](../../v/V3_mesh_convergence.md), Section 3.3;
`examples/blade/21_mesh_refinement` check 5 tests every hit exactly.

**Root cause.** `detect_sheet_intersection` calls two triangles crossing when each
straddles the other's plane. That is necessary for a crossing, not sufficient:
two nearly parallel sheets meeting at a ridge pass it everywhere near the ridge.
Pairs of quads that share one node are not skipped (only those sharing an edge
are). Its default `region_pairs` names the ruled mesher's regions (`te_su`,
`te_pr`); partition meshes name regions after the cut's partitions
(`skin_suction_surface:trailing_edge`), so no pair is found.

**Fix.** Two quads now cross only when an edge of one of their triangles pierces
the interior of a triangle of the other (Möller–Trumbore with strict bounds), so a
touch at a shared node or edge is not a crossing. With no `region_pairs` the
detector pairs every suction trailing-edge sheet with every pressure one, read
from the element's partition (`skin_suction_surface:trailing_edge`, any partition
with `trailing_edge` and a side in its name) or, on a mesh without partitions, from
the region names `te_su` and `te_pr`; so it runs on both meshers. A bounding box
screen in all three axes replaces the span bins. On the blade of
`examples/blade/21_mesh_refinement` at $h = 0.08$ m it reports no hit on either
mesher, and a pressure node pushed through the suction sheet is found.
`tests/test_mesh_fidelity_bg063_065.py::test_clean_meshes_have_no_sheet_crossing_or_te_fold_bg063_bg064`,
`::test_sheet_intersection_runs_on_partition_names_and_finds_a_real_crossing_bg063`. **Fixed.**

## BG-064

**Symptom.** `run_mesh_health` reports a `mid_surface_fold` on every span bay of
the trailing-edge ridge of a sharp-trailing-edge blade: 76 hits at $h = 0.08$ m on
both meshers of `examples/blade/21_mesh_refinement`, dihedral 156.4° to 156.7°.

**Evidence.** Found while writing [V3](../../v/V3_mesh_convergence.md), Section 3.3;
`examples/blade/21_mesh_refinement` check 5 asserts that every hit is on a
trailing-edge partition.

**Root cause.** `detect_mid_surface_fold` flags every skin–skin edge whose dihedral
exceeds 45°. The ridge where the suction and pressure skins meet at a sharp
trailing edge is such an edge by construction, at about $180° - \beta$ for a wedge
angle $\beta$. It is a corner of the geometry, not a seam that should be smooth.

**Fix.** An edge between a suction-side and a pressure-side trailing-edge element
(by partition or region name, as for BG-063) is the trailing-edge ridge and is
skipped: it is a corner of the geometry. That the two sheets meet there is
`ridge_mismatch`'s check and that they do not cross is `sheet_intersection`'s. A
fold anywhere else, including where a trailing-edge partition meets a cap, is still
flagged. `tests/test_mesh_fidelity_bg063_065.py::test_a_fold_off_the_trailing_edge_ridge_is_still_flagged_bg064`.
**Fixed.**

## BG-065

**Symptom.** On the ruled-strip mesh (`shell_mesh(geo)` with no size, or any mesh
sized by `n_span`, `h_over_c`, `region_h` or `refine`), skin nodes at a station lie
off the skin mid ring of the cut. On the 2D-F NACA 2418 blade of
`examples/blade/21_mesh_refinement` (root chord 1.5 m) the root nose nodes are up to
1.74 mm inside the ring, and nodes aft of mid-chord 0.1 to 0.2 mm. The largest
chord-to-arc height is $1.31\varepsilon$ against the $\varepsilon$ of (R9.4), and it
is the same at $h$ = 0.12, 0.08, 0.05 and 0.03 m; the skin flux stalls at
$-3.5\times10^{-3}$ of twice the enclosed volume. The partition mesher on the same
blade has its nodes on the ring to $3\times10^{-17}$ m, a height of at most
$\varepsilon$ that falls with $h$, and a flux error that falls to
$-8.3\times10^{-4}$.

**Evidence.** Found while writing [V3](../../v/V3_mesh_convergence.md), Section 3.2;
Figure V3.1; `examples/blade/21_mesh_refinement` check 3 prints both meshers'
numbers.

**Root cause.** The ruled mesher samples each skin region at `n_chord` nodes
(`sample_region_polylines`), carries those polylines to the other stations, and
then sizes and re-arcs that coarse polyline (`region_counts`, `_resample_counts`
in `mesh/shell/section_blend.py`). A sized node therefore sits on a chord of the
nine-node polyline, inside the ring by up to that chord's sagitta, whatever $h$ is;
and the sagitta edge of `region_counts` measured the curvature of those chords, not
of the ring, so the nose was sized too coarsely.

**Fix.** Before sizing, each skin region is replaced by the station's own mid ring
between its end keys (`_ring_walks`), so `region_counts` sees the ring's length and
curvature; the curvature is now the tangent turn over $0.02c$ of arc
(`sizing.window_kappa`, moved from the partition mesher, which uses the same rule).
After re-arcing, each interior node is moved to the ring point at the same arc
fraction between the region's ends (`_snap_skin_to_ring`); the ends, shared with the
neighbours, are kept. On the blade above the station nodes are on the ring to
$6\times10^{-14}$ mm and the chord-to-arc height is $0.84\varepsilon$ at every $h$
(the nose is sized by the sagitta edge down to $h = 0.03$ m).
`tests/test_mesh_fidelity_bg063_065.py::test_ruled_station_nodes_are_on_the_mid_ring_bg065`. **Fixed.**

## BG-066

**Symptom.** A web given a span window through `geo.region_graph` (a `WebMember`
with `z0`, `z1`) is meshed root to tip by the partition mesher, which since #113 is
what `shell_mesh(geo, h=...)` returns. On a 6 m two-web blade (NACA 0024 to 0018,
`2D-F-LC-0R`, chord 1.0 to 0.6 m, pitch axis 0.3) with `web_1` windowed to
1.0–4.0 m, `shell_mesh(geo, h=0.25, method="partition")` meshes `shear_web_1` from
0.0 to 6.0 m. Nothing warns, and the mesh passes `check_shell_mesh`, so a caller
gets a different structure from the one it described. The ruled mesher starts the
web at 1.0 m on the same blade but ends it at 5.75 m, not 4.0 m, with two elements
per bay from 4.0 m on. A blade whose window ends fall on forced stations (the
consumer case below: 1.0–8.0 m on a 12 m blade) ends correctly on the ruled mesh.

**Evidence.** Found by a parametric shell-model consumer when moving to 0.9.7: its
partial-span web came back full-span from `method="auto"` (filed as #168, consumer
gap G22 in the plan). `geo.section_at(z).shell_graph().webs` lists `shear_web_1` at
z = 0.5, 3.9, 4.1, 5.0 and 5.9 m, so the section itself never drops the web.
Reproduce: the blade above,
`geo.region_graph = replace(g, webs=(g.webs[0], replace(g.webs[1], z0=1.0, z1=4.0)))`,
then compare the z range of `shear_web_1` nodes from both methods.

**Root cause.** Partition mesher: it follows the section (decision 0015), and
`section_at` does not read `region_graph` web windows. Only the ruled mesher's
strip templates read them. A caller who gives web positions through
`web_x_from_pitch` has no other way to say where a web is absent: that law must
return one value per layout web at every z (`BladeGeometry.__init__` raises
`layout has 2 webs; got 1 pitch-axis positions`). Only `web_positions` (chord
fractions, the windIO path) may change its count along the span. Ruled mesher's end
at 5.75 m: not traced yet.

**Fix.** The section honours the window. `section_at(z)` passes the indices of the
webs whose `WebMember` window does not cover `z` to `SectionGeometry(absent_webs=)`,
and layout resolution drops them first, with the reason `"outside_span_window"`,
before anchoring the rest; the other webs keep their indices and names
(`shear_web_1` stays `shear_web_1` where `shear_web_0` is absent). A station
where every web is absent builds no web and no spar cap (family A), as a windIO
station before its first web does, instead of raising. Both meshers follow the
section, so on the blade above the partition mesher meshes `shear_web_1` from 1.0
to 4.0 m; the window ends are forced stations, so the web ends on a mesh line. A
web dropped by its window changes the cap rule as any dropped web does (a
two-web box becomes per-web pads). Setting `geo.region_graph` now clears the
cached sections. Tests: `tests/test_web_span_window.py`. The ruled mesher's end at
5.75 m is not fixed; that mesher is being retired.

## BG-067

**Symptom.** A shell-mesh element's `layers` and `layer_thicknesses` can come from one
station while its `eccentricity` (half the cap stack) comes from another. A consumer
that writes the element's laminate from the stack and its offset from the
eccentricity then gets an offset that does not belong to that stack. Blade: as in
BG-066 with both webs full-span and `spar_cap_thickness = 0.030 - 0.004 floor(z / 1.1)`
(a cap step every 1.1 m, between mesh stations), `h = 0.25`.

- Partition mesher: in the bays where the cap steps, the 40 cap elements carry a
  0.030 m cap layer and an eccentricity of 0.014 m. That is the average of the two
  stations' 0.015 and 0.013, not half of 0.030.
- Ruled mesher: each element is consistent with itself, but all 60 cap quads in step
  bays take the tip station's stack and eccentricity, although the docstring of
  `_ruled_station_queries` says a tie stays on the root station. Which station an
  element belongs to is not exported, so a consumer has to guess it from the
  geometry.

**Evidence.** Found by the same consumer as BG-066 (filed as #169, consumer gap G23).
Its tests check that the laminate offset times the thickness equals half the cap
plies, and on 0.9.7 they failed by 0.25 mm (partition) and 0.5 mm (ruled).
Reproduce with the blade above: compare `eccentricity[i]` with
`0.5 * layer_thicknesses[i][0]` on `spar_cap_*` elements (partition), and the cap
layer with `spar_cap_thickness(z0)` and `(z1)` in step bays (ruled).

**Root cause.** Partition mesher (`mesh/shell/partition_mesh.py`, skin and web rows):
`layers` and `layer_thicknesses` are the root run `r0`'s, but `thickness` and
`eccentricity` are the mean of `r0` and `r1` whenever the partition is the same at
both stations. Ruled mesher (`_ruled_station_queries`, `mesh/shell/orient.py`): a
ruled quad has two corners on each station, so its centroid is exactly mid-bay, and
`tip = |zc - z0| > |z1 - zc|` is decided by floating-point rounding, not by the
documented tie rule.

**Fix.** Every shell field of an element now comes from one station: the bay root
for a skin or web quad, and the station itself for a rib or tip triangle. The new
`ShellMesh.owner_z` records that station, and `check_shell_mesh` flags an owning
station outside the element's bay. The ruled mesher's tie rule keeps a mid-bay quad
on the root station, as its docstring says (#174). **Fixed.**

## BG-068

**Symptom.** The ruled-strip mesh hardly coarsens as $h$ grows. On the tapered,
twisted 2D-F NACA 2418 blade of `examples/blade/21_mesh_refinement` (6 m, root chord
1.5 m), the skin has 40 elements round each bay at $h$ = 0.5 and 0.25 m, against 23
and 25 on the partition mesher. On a consumer blade (chord 1.0 to 0.5 m) at
$h$ = 1 m, each trailing-edge panel had 60 to 66 edges and the mesh had 44,120
elements.

**Evidence.** Kernel issue #175; `CountDecision` records of the consumer mesh: every
skin region is `edge_from="sagitta"`, and the trailing-edge regions take an edge of
14 to 16 mm over 0.9 m of arc.

**Root cause.** Since BG-065, `region_counts` sizes each skin region on the station's
own mid ring. `_sagitta_edge` took the **largest** windowed curvature on the region
and used its sagitta edge (R9.4) for the whole region. So one sharp spot (the nose,
or the turn of the mid ring near the trailing edge) set the edge for the whole
panel, and `_resample_counts` then spaced the nodes evenly. The partition mesher
grades the same edge along the run (R9.6) and places nodes by the edge measure
(R9.7), so it never had this problem.

**Fix.** The graded edge and the edge measure move to `blade.topology.sizing`
(`graded_edge`, `edge_measure`, `GRADING`), and both meshers use them. A ruled skin
region's count is now its edge measure $W$ rounded up to an even number, and its
nodes sit at equal steps of $W$ (`section_blend._resample_graded`). Webs and
`region_h` regions keep the even spacing. Each node is still within the
$\varepsilon$ budget (the graded edge never exceeds the sagitta edge), and the
BG-065 test still passes.

On the example blade at $h$ = 0.5 m the skin ring falls from 40 to 26 elements, and
the mesh from 718 to 450 elements. On the consumer blade at $h$ = 1 m it falls from
44,120 to 13,988.

The rest of that consumer count is its 210 defining loft stations, which (R9.2)
made anchors: see BG-069.
`tests/test_mesh_sizing_bg068.py`. **Fixed.**

## BG-069

**Symptom.** A loft given by many defining stations is meshed with a station at
every one of them, whatever $h$ is. On the 3 m NACA 2418 linear taper of
`tests/test_mesh_sizing_bg068.py`, sampled at 31 stations instead of 2 (the same
loft), the mesh at $h$ = 0.5 m has 31 stations instead of 7. A consumer blade with
210 defining stations (12 m) kept 210 mesh stations at $h$ = 1 m.

**Evidence.** Kernel issue #175. In that mesh's `station_log`, only four stations
were root, tip or rib; the other 206 were defining stations with no topology event.

**Root cause.** `_anchor_stations` served two purposes: the section sample, which
needs every defining station so cuts are placed on the loft as given, and the mesh
anchors of (R9.2). For the mesh, a defining station where nothing starts or stops
is only a sample of a smooth loft, but as an anchor it fixed the span spacing at
the loft's own spacing.

**Fix.** `_anchor_stations(geo, defining=False)` gives the mesh anchors: the root,
the tip and the topology events (forced stations, ribs, region ends, web drops, key
crossings). `mesh_stations` and the span grade use it, so both meshers are affected;
the section sample keeps every defining station. The span sagitta (R9.15) still
adds a station wherever the leading or trailing edge bows past the budget between
two mesh stations.

On PCHIP lofts the bow between knots stays under the budget: on a 12 m blade with
exponential chord and twist laws sampled at 25 and 61 knots, it is 0.52 and 0.087
of the budget, and the mesh at $h$ = 1 m has the same 16 stations as the linear loft.
Knots sparse enough to bow past the budget are refused (`UnderSampledSpanLaw`).
The consumer blade at $h$ = 1 m now has 22 mesh stations and 1,956 elements (from
44,120 with BG-068 open, and 13,988 with BG-068 fixed).
`tests/test_mesh_sizing_bg068.py::test_plain_defining_stations_are_not_mesh_anchors_bg069`.
**Fixed.**

## BG-070

**Symptom.** A blade with a per-web `shear_web_thickness` (one value per layout
web) and a web span window on `geo.region_graph` raises at every station outside
the window: `section_at(z)` fails with `web_thickness must be scalar or length 1
(got 2)`, and so does `shell_mesh`, whose station search cuts the root and the
tip. On the 6 m two-web test blade with `shear_web_thickness=(0.004, 0.006)` and
`shear_web_1` windowed to 1.0–4.0 m, `section_at(0.5)` raises.

**Evidence.** Found by the same parametric shell-model consumer as BG-066 when it
moved to the partition mesher: its partial-span web test (a 12 m blade, the aft
web windowed to 1.0–8.0 m, per-web thicknesses from the layups) raised on main
after #173 and passed before it, since before #173 the section never left a web out.

**Root cause.** BG-066 drops an absent web from the layout resolution, but
`SectionGeometry._assemble` still passed the thickness list for every requested
web, so the plan saw one live web and two thicknesses. A web dropped by the
resolution for another reason met the same list.

**Fix.** The per-web thickness follows `resolution.web_indices`: each live web
takes its own value, so `shear_web_1` keeps 6 mm where `shear_web_0` is absent. A
scalar thickness is unchanged. Test:
`tests/test_web_span_window.py::test_a_per_web_thickness_follows_its_web_when_another_is_absent`.
**Fixed.**

## BG-071

**Symptom.** A blade read from a windIO file by example 08's `load_windio` had its
twist mirrored: windIO's positive twist turns the leading edge towards the pressure
side, and the loft turned it towards the suction side. At the IEA 15 MW root
(15.6 degrees) the section sat 31 degrees from where the file puts it.

**Evidence.** windIO's twist is the kernel's $\theta$ of (R1.3), the number BeamDyn
and the suite frame contract use. The reader built `BladeGeometry` with the default
`twist_sense="nose_up"`, which takes a station twist as the nose-up $\tau=-\theta$.
Example 22's twist check compared the cut's `twist` (the placement $\tau$) with the
file's value, so the mirror passed it.

**Root cause.** The reader lived in an example (decision 0027) and was never checked
against the twist convention of R1.

**Fix.** `BladeGeometry.from_windio` builds with `twist_sense="nose_down"`. Example 22
compares the file's twist with $-\tau$ of the cut. Golden numbers are unchanged (they
are not built from windIO files). Test:
`tests/blade/test_windio_blade.py::test_windio_twist_turns_the_leading_edge_to_the_pressure_side`.
**Fixed.**

## BG-072

**Symptom.** `reference_axis(geo).curvature(z)` on the IEA 15 MW blade read from
its windIO 2.0 file was a sawtooth: from one windIO grid point to the next it swung
between about zero and twice the prebend's own curvature (peak 4.0e-3 1/m, where
the data's second differences peak at 2.5e-3 1/m). The Darboux vector of
`reference_axis_frames(..., frame="rmf")` had the same teeth.

**Evidence.** Found by a section-analysis consumer (issue #219) that wanted the
axis curvature for curvature corrections. The prebend law's second derivative
jumped by up to 3.3e-3 1/m across its knots; the data's own second differences
change sign once in 48 grid points, and a C2 spline through the same knots is
smooth (peak 2.7e-3 1/m).

**Root cause.** With `span_interp="auto"` the offsets pass the leave-one-out
check and were built as `PchipLaw`s. PCHIP is C1 only: its second derivative is
linear in each bay and jumps at every knot, and the Fritsch–Carlson harmonic-mean
slopes make the jumps alternate. `ReferenceAxis` takes the curvature from that
second derivative, so the curve inherited the jumps. The docstring of
`ReferenceAxis.derivative` said the second derivative may jump; nothing read it.

**Fix.** The offsets are built as `CubicSplineLaw`, the not-a-knot C2 cubic spline
through the same knots (decision 0034); the other span laws keep PCHIP. On the
IEA 15 MW the axis moves by at most 0.28 mm and the curvature jumps fall to
round-off. Tests: `tests/blade/test_axis_spline.py`
(`test_windio_style_offsets_build_spline_laws_and_the_curvature_is_continuous`
fails without the fix; the spline is checked against SciPy's not-a-knot spline).

## BG-080

**Symptom.** On a windIO 2 blade whose arcs include the trailing-edge base, webs and
caps read by `BladeGeometry.from_windio` land off their planes wherever the trailing
edge is open. The error is the base length times $(s-0.5)$, so it is largest near the
trailing edge: on the IEA 22 MW blade at 80 % flatback the suction foot of the first
web sits at arc 0.316 where the web plane crosses the skin at 0.404, 0.3 m to 1.0 m
along the surface.

**Evidence.** windIO 2 measures `nd_arc` from the mid-point of the trailing edge on
an open section, so the base halves count. The IEA 22 MW file follows it: its anchor
widths divided by the arc length agree with the length with the base to 0.1 % to
0.6 %, and with the surface-only length 12 % to 14 % off. The IEA 15 MW and 10 MW files
measure the surface only (their widths fit that length). Placing the IEA 22 MW webs
with the base counted puts the feet on the web planes to 0.002.

**Root cause.** `windio_arc.section_arc_loop` had one convention: surface only, with
a listed base segment given zero length. Decision 0027 did not name the windIO 2 rule
for an open trailing edge.

**Fix.** Two conventions, `arc_convention="surface"` or `"with_base"`, on every
windIO arc helper, `windio_layer_extents`, the region graph and
`BladeGeometry.from_windio`. The reader's default `"auto"` takes the convention the
file's anchor widths fit (`detect_arc_convention`), and falls back to `"surface"`,
saying so, where the file gives no evidence (no widths, or no open trailing edge).
`windio_import_report` records the convention and how it was chosen, with each
aerofoil's point order, x range and trailing edge (decision 0033, rule 2). Files that
measure the surface only build as before. Test:
`tests/blade/test_windio_arc_convention.py::test_web_feet_land_where_a_with_base_file_means_them_bg080`.
**Fixed** (issue #232, #235).

## BG-081

**Symptom.** On a `trailing_edge="medial"` section whose blunt face is taller than
one skin but lower than the two together, the shell is stiffer than the exact solid:
on a NACA 2424 with a 40 mm face at 2 m chord, 20 mm to 30 mm skins gave +1.8 % to
+2.5 % edgewise EI and up to +0.9 % EA, where the pinch was within 0.1 %.

**Evidence.** The TE5 V check (thin-wall moments of the shell graph against the
outer mould line minus its inward offset). Below 16 mm (a closure) and in sharp
sections the medial shell is within 0.1 %.

**Root cause.** Decision 0030 point 5 made the face a bond as soon as the two stacks
meet before it (`H_F <= D_F`). The skins' mid ring still had an aft segment there:
the suction skin run kept it, ending at the pressure-side ring corner, and the bond
was added from that corner as well, so the face was counted twice.

**Fix.** Decision 0030, amendment 2: the margin (R6.20) is `H_F - D_F / 2`, so a
face stays a closure until the mid ring pinches to a vertex. Now within 0.1 % up to
25 mm and within 0.8 % at the changeover. Test:
`tests/blade/test_trailing_edge_v_check.py::test_a_blunt_face_taller_than_one_skin_is_a_closure_and_matches_the_solid_bg081`.
**Fixed.**

## BG-082

**Symptom.** The trailing-edge area in CSG mesh figures shows smeared / noisy quadtree rendering on stations between the cylindrical root and the sharp/truncated TE. On IEA 3.4 MW, stations 02-04 (z = 4.2 m, 8.4 m, 12.6 m) show jagged TE walls and property occupancy artifacts in `csg_mesh/*.png`, while station 01 (cylinder) and stations 06+ (clean two-vertex truncation) render cleanly. The mid-surface nodes (`mid-surface nodes (h)` panel) show irregular spacing near the TE on affected stations.

**Evidence.** Regenerated figures for v0.9.8 (implicit-geometry-kernel#213, parent repo PR). Affected blades: IEA 3.4 MW, IEA 10 MW, IEA 15 MW, IEA 22 MW in the transition from cylindrical root (0-2% span) to airfoil sections with truncated or sharp TE. Symptom visible in `examples/blade/08_published_blades/figures/<blade>/csg_mesh/02.png` through `04.png`.

**Root cause.** The `te_blunt` hysteresis logic in `blade.topology.map_walk.te_blunt_flags_for_cuts()` fails to converge cleanly in the transition zone. Four TE types exist in the kernel:
1. **Cylindrical** - root cylinder, circular cross-section, no TE (z/L < 0.02 typically)
2. **Blunt** - open TE with no vertex (skin walls separated by finite gap)
3. **Truncated** - two-vertex TE (upper and lower TE corners distinct)
4. **Sharp** - single-vertex TE (upper and lower corners coincide)

The threshold `te_blunt_eps()` uses `2 t + 0.005 c` to decide blunt vs. sharp, but in the transition zone the opening crosses this threshold over several stations. The hysteresis (`hold_te_blunt`) keeps stations blunt once entered, but the underlying geometry oscillates between representations as the airfoil shape evolves from cylinder to foil. This causes:
- Inconsistent loop partition topology between adjacent stations
- Quadtree sampling artifacts where the SDF changes representation
- Noisy wall occupancy and property CSG rendering

**Fix.** Not yet traced. Likely requires:
1. Smoother transition in `te_blunt_eps()` threshold function
2. Earlier lock-in to blunt representation in the root transition zone
3. Or: explicit handling of the cylindrical -> airfoil transition as a special case

Workaround: None. Figures show the artifact but underlying geometry is usable for analysis.

**Status.** Open. Logged 2026-12-07 during v0.9.8 figure regeneration.

**Design requirement.** The TE taxonomy must be robust for both:
1. **Parametric blade concepts** - user-defined planforms in optimization schemes, where chord, thickness, TE width and pitch axis may take arbitrary values (including unphysical combinations). The kernel must not crash, fold or produce artifacts for any parameter combination.
2. **Reference geometries** - windIO blades whose airfoil families have native TE types (NACA 4-digit = sharp, NACA 6-digit = rounded, thick-root cylinders = blunt, truncated TE foils = two-vertex). The kernel must faithfully represent the source TE without imposing artificial truncation or vertex count.

The current `te_blunt_eps` threshold and hysteresis logic was tuned for reference blades and fails in the cylindrical -> airfoil transition zone. A robust solution must handle both cases.

## BG-083

**Symptom.** Spar caps in reference blades (windIO files) often have thickness that varies both along the span $z$ (tapered caps) and along the contour $s$ (thicker in the middle, thinner at edges). The current `windio_layer_extents()` reader only supports thickness that varies with $z$ via `SpanLaw`, not the full $(t, z)$ variation that `ThicknessField` supports. On IEA 15 MW, IEA 22 MW and NREL 5 MW, the spar cap thickness is given as a table over both nondimensional arc position and span, but the reader collapses this to $z$-only variation.

**Evidence.** windIO `structure.layers[]` entries for spar caps have `thickness` as a 2D table: `grid` and `values` where values may be a 2D array over `[nd_arc, span]`. Example: IEA 15 MW spar cap layers have thickness defined at multiple arc positions within the cap window, not a single value per span station. Current reader in `blade/windio_layers.py` line ~85:
```python
def _law(z: list[float], v: list[float]):
    return float(v[0]) if np.allclose(v, v[0], rtol=0.0, atol=1e-12) else TableLaw(z, v)
```
This collapses the 2D table to 1D by taking the first arc position's values.

**Root cause.** `windio_layer_extents()` was built for the simple case where each layer has uniform thickness across its $t$-window at each $z$ station. The `LayerExtent` class supports `ThicknessField` (full $(t, z)$ variation) but the windIO reader never creates them. Decision 0028 (layer extents) documented this as "geometry only" but did not address the full windIO thickness ontology.

**Fix.** Not yet traced. Requires:
1. Parse windIO 2D thickness tables into a `ThicknessField` subclass (e.g., `BilinearTableField(t_grid, z_grid, values_2d)`)
2. Pass `ThicknessField` to `LayerExtent.thickness` instead of collapsing to `SpanLaw`
3. Ensure `assign_layer_extents()` and `apply_layer_extents()` sample the field correctly at element centroids

Workaround: None. Current figures and analysis use $z$-only thickness, which underestimates cap mass and stiffness gradients.

**Status.** Open. Logged 2026-12-07 during v0.9.8 figure regeneration and reference blade review.

**Design requirement.** Layer thickness representation must support:
1. **Uniform** - constant thickness (simplest, fastest)
2. **Span-tapered** - $h(z)$ only, via `SpanLaw` (common for skin panels)
3. **Contour-tapered** - $h(t)$ only at fixed $z$ (rare, but occurs in some root transitions)
4. **Bi-directional** - $h(t, z)$ via `ThicknessField` (spar caps, some core inserts)

The kernel's `ThicknessField` ABC supports all four; the windIO reader currently only implements 1 and 2.

## BG-084

**Symptom.** Transition bands - the spanwise zones where properties change (spar cap runout, web start/end, root-to-airfoil blend, core inserts, ply drops) - are currently meshed with triangles by the polygon mesher rather than being represented as explicit geometric features with their own parameterization. On IEA 15 MW, the spar cap runout zone (approximately 2-4 m spanwise length where cap thickness tapers to zero) is meshed as a triangular fan zone rather than a structured transition band. Similarly, web feet transitions and root cylinder-to-airfoil blends use unstructured triangles.

**Evidence.** Current mesh output shows:
- Skin/web partitions: structured quad mesh (4-node elements)
- Rib/tip zones: structured triangle fan mesh (polygon mesher)
- **Transition bands**: unstructured triangles where thickness changes, property boundaries shift, or one region blends into another

Visual inspection of `csg_mesh/*.png` figures shows triangle fans at:
1. Spar cap ends (where cap thickness -> 0)
2. Web feet (where web meets skin)
3. Root transition (cylinder -> airfoil, typically 0-5% span)
4. Core insert boundaries (where core thickness changes)

Current implementation in `mesh/fill/rib_fill.py` and `mesh/fill/tip_fill.py` uses polygon mesher for these zones. Sub-partitions (`structure/subpartition.py`) define the bands but the mesher treats them as region boundaries requiring triangular fill.

**Root cause.** The partition mesher was designed for:
- Skin panels: quad mesh along span and chord
- Webs: quad mesh along span and height
- Ribs/tip: triangle fan mesh (transverse, closed polygons)

Transition bands don't fit this taxonomy:
- They're **spanwise** like skin/webs (not transverse like ribs)
- They have **tapering properties** (thickness, eccentricity) like sub-partitions
- But they require **mesh refinement** and **node alignment** across property boundaries

The current workaround is to use the polygon mesher (designed for ribs/tip) to fill these zones with triangles, which:
1. Loses the structured quad topology that shell elements prefer
2. Introduces unnecessary nodes (triangle fans vs. graded quads)
3. Makes property assignment ambiguous (which station's thickness applies?)

**Fix.** Not yet traced. Requires:
1. **TransitionBand** class: explicit representation of spanwise transition zones
   - Host partition (which skin/web panel)
   - Span window `(z0, z1)` where transition occurs
   - Property laws: `thickness(t, z)`, `eccentricity(t, z)` across the band
   - Node alignment rules: match adjacent quad mesh on all four edges
2. **Graded quad mesh** for transitions: stretch quads along span to capture property gradients
3. **Sub-partition integration**: transition bands are a special case of sub-partitions where properties vary in both `t` and `z`

Related to:
- BG-083 (spar cap thickness variation `h(t, z)`)
- L5 (sub-partitions, decision 0016)
- L6 (mesh lines at band edges)

Workaround: None. Current triangular mesh is valid but suboptimal for shell element accuracy and property assignment.

**Status.** Open. Logged 2026-12-07 during geometry resolution review.

**Design requirement.** Transition bands must support:
1. **Structured quad mesh** - preferred for shell elements, maintains element alignment with property gradients
2. **Property gradients** - thickness, eccentricity, layer count varying across the band
3. **Node matching** - mesh edges must align with adjacent quad panels (no hanging nodes)
4. **Spanwise grading** - finer mesh where properties change rapidly, coarser where constant
5. **Multiple transition types**:
   - Cap runout (thickness -> 0)
   - Web start/end (web appears/disappears)
   - Root blend (cylinder -> airfoil)
   - Core insert (core thickness step)
   - Ply drop (layer count reduction)
   - Bond flange (adhesive joint taper)

Current sub-partition representation (`SubPartition`) captures the geometry but the mesher lacks a transition-band-specific strategy.

## BG-085

**Symptom.** Web-skin junctions are modelled as sharp kinks with no bond flange, fillet or adhesive representation. The `foot_sub_partitions()` function (decision 0016, L5 complete) can build sub-partitions for bond flanges, wedges and web feet, but these are **not integrated into the default section build** - callers must manually invoke `foot_sub_partitions()` and pass the result to the mesher. On IEA 15 MW and IEA 22 MW, the web foot appears as a sharp junction between web and skin panels with no distinct constitutive region for the bonded joint.

**Evidence.** Kernel has `blade.foot_bands.foot_sub_partitions()` exported and tested (`tests/test_foot_sub_partitions.py`), but:
- Not called by `SectionGeometry.execute()` or `shell_graph()`
- Not part of the standard `section_at(z)` workflow
- Bond flanges, wedges and web feet require manual setup:
  ```python
  bands = foot_sub_partitions(geo, "bond_flange", width=0.03, thickness=0.006)
  # Must then pass bands to mesher explicitly
  ```

Visual inspection of `csg_mesh/*.png` figures shows sharp web-skin corners with no distinct bond flange region.

**Root cause.** Decision 0016 (layer extents and sub-partitions) was implemented as **opt-in geometry** rather than **default topology**. The machinery exists but is not wired into the standard section build pipeline. This reflects a design choice: the kernel provides the tools but doesn't assume a particular joint geometry.

However, this creates a gap for reference blades where:
- Bond flanges are specified in windIO `structure.layers` (as distinct plies at web feet)
- Adhesive joints have different material properties than skin or web laminates
- Wedge fillers (foam, balsa) have distinct core properties

**Fix.** Integrate into default build with parameterised control:

1. **Default behaviour** - `BladeGeometry.from_windio()` and `shell_graph()` automatically call `foot_sub_partitions()` when the structure defines web foot layers (bond flanges, wedges, web feet). Sensible defaults:
   - Bond flange width: 30 mm per side (or windIO layer width if specified)
   - Wedge: acute side only, width = web thickness / tan(phi)
   - Web foot: 20 mm along web from junction

2. **Parameterised override** - callers can customise via:
   - `BladeGeometry(foot_bands={...})` constructor argument
   - `foot_bands=` parameter on `from_windio()`
   - Per-web overrides in windIO structure (if windIO schema supports it)

3. **Constitution deferred** - geometry is built by the kernel; material/ply assignment stays with caller (decision 0001). The mesh carries sub-partition labels (`bond_flange`, `wedge`, `web_foot`) for downstream constitutive assignment.

4. **Backwards compatibility** - existing code without foot bands continues to work; opt-out via `foot_bands=None` if a caller explicitly wants sharp junctions.

Related to:
- L5 (sub-partitions, decision 0016) - marked done but integration incomplete
- BG-084 (transition bands) - web feet are a type of transition

Workaround: Callers must manually invoke `foot_sub_partitions()` and pass bands to the mesher.

**Status.** Open. Logged 2026-12-07 during geometry resolution review.

**Design note.** The sub-partition machinery correctly separates **geometry** (where the band lies) from **constitution** (what material it is). The gap is that geometry is built but constitution is deferred to downstream tools. This is correct per decision 0001 (geometry only) but should be documented as a consumer adapter gap.

---

## Known geometry gaps (not logged as bugs)

The following are **known limitations** of the current geometry representation. They are not logged as bugs because they reflect design trade-offs or downstream concerns. They should be addressed when a consumer requires them.

| Gap | Description | Priority | Notes |
|-----|-------------|----------|-------|
| **Root blend parameterization** | Cylinder->airfoil transition uses linear blend in chord, twist and thickness; some blades use CST morph, elliptical blend or user-defined laws | Low | Current linear blend is sufficient for most reference blades. CST/elliptical would require span law extensions. |
| **Spar cap edge taper** | Cap edges are thickness steps in the current representation; real layups have tapered plies (1:30 to 1:50 slope) | Medium | Affects stress concentrations at cap edges. `ThicknessField(t, z)` (BG-083) would enable this. |
| **Core insert boundaries** | Core thickness changes are vertical steps; real cores have chamfered edges or foam ramps | Low | Primarily affects local stress analysis. Current step representation conservative for global analysis. |
| **Ply drop stacking** | Multiple ply drops at same span location treated as one thickness step; real layups stagger drops (min 20t spacing) | Medium | Affects thickness distribution and mass. windIO reader would need to parse individual ply tables. |
| **TE adhesive / insert** | Sharp TE is a single vertex; real blades have TE adhesive joint, foam insert or truncated TE panel | Medium | See BG-082. **Mesher enforcement:** all TEs must be truncated to manufacturable thickness. Taxonomy: cylindrical, blunt, truncated. "Sharp" is idealization only. |
| **Web foot constitutive regions** | Bond flanges, wedges and web feet exist as sub-partitions (decision 0016) but are not integrated into default section build | Medium | BG-085. Fix: default + parameterised (see bug entry). |

### TE Taxonomy Revision

The four-type TE taxonomy in BG-082 should be reduced to three:

1. **Cylindrical** - root cylinder, circular cross-section, no TE (z/L < 0.02 typically)
2. **Blunt** - open TE with no vertex, skin walls separated by finite gap filled with adhesive or foam (common on thick-root transitions)
3. **Truncated** - two-vertex TE, upper and lower TE corners distinct, connected by short straight segment (all real manufactured blades)

**"Sharp" (single-vertex TE) is an idealization** that does not occur in real manufactured blades. All real blades have:
- TE adhesive (bonding the two shell halves)
- TE foam insert (structural core)
- TE panel (separate trailing edge component)

The kernel's "sharp" TE should be treated as a **limiting case** of truncated TE where the TE panel width -> 0, not as a distinct type. This simplifies the `te_blunt` logic and aligns with manufacturing reality.

**Mesher enforcement rule.** Even when an airfoil definition specifies a sharp TE (NACA 4-digit, CST with zero TE thickness), the **mesher must apply a truncation rule** to produce manufacturable geometry:
- Minimum TE thickness: `max(0.002 * chord, 0.005 m)` (0.2% chord or 5 mm, whichever is larger)
- Alternative formulation: `max(2 * skin_thickness, 0.005 m)` (2x skin or 5 mm)
- Truncation is applied as OML post-process before mesh generation
- Airfoil definition is preserved; only the meshed geometry is modified

This moves TE handling from **classification** (what type is this?) to **enforcement** (all TEs must be manufacturable). The `te_blunt` logic then only distinguishes blunt vs. truncated.

## BG-086

**Title.** Internal structure rotation: reference vs parametric blades.
**Status:** Open  
**Severity:** High  
**Found:** 2026-12-07  
**Area:** blade/topology, blade/internal_structure

**Symptom.** Internal structure (spar caps, webs, core) rotation behavior differs between parametric blades and reference blades. For parametric blades, structure rotates with section twist based on blade concept key. For reference blades (windIO), structure positions should be explicitly defined in space from the YAML file but may be incorrectly rotated by section twist.

**Evidence.** windIO YAML explicitly defines web and layer positions via start_nd_arc and end_nd_arc anchors:
```yaml
structure:
    webs:
       - name: web0
         anchors:
            - name: web0_shell_attachment
              start_nd_arc:
                  grid: [0.0, 1.0]
                  values: [0.0, 0.0]  # Explicit arc positions
```
These are explicit arc positions, not parametric rules. Cross-section figures show webs at angles suggesting twist rotation is being applied incorrectly to reference blades.

**Root cause.** Geometry kernel may be applying section twist rotation to internal structure positions that are already defined in the global/section frame. For parametric blades, structure position is derived from rules (e.g., "web at 30% chord") and should rotate with twist. For reference blades, structure position is explicit and should not be additionally rotated.

**Fix path.**
1. Distinguish reference vs parametric blade modes in geometry kernel
2. For reference blades: use explicit anchor positions from windIO without twist rotation
3. For parametric blades: apply twist-based rotation to structure positions
4. Verify with cross-section figures that webs are correctly aligned

## BG-087

**Title.** Cross-section frame misalignment.
**Status:** Open  
**Severity:** High  
**Found:** 2026-12-07  
**Area:** blade/frames, blade/cross_section

**Symptom.** Cross sections are rendering in the wrong frame. Internal components (webs, spar caps) appear rotated or misaligned relative to OML.

**Evidence.** Visual inspection of cross-section figures shows:
- Webs not perpendicular to chord line as expected
- Spar caps not aligned with airfoil thickness maxima
- Core boundary not matching expected position

**Root cause.** Likely related to BG-086 (internal structure rotation). Frame confusion between:
- Airfoil coordinate frame (from windIO)
- Section frame (rotated by twist)
- Global blade frame

**Fix path.**
1. Audit frame transformations in cross-section generation
2. Ensure all components use consistent frame
3. Add frame annotation to cross-section figures for debugging

## BG-088

**Title.** Web twisting without core.
**Status:** Open  
**Severity:** Medium  
**Found:** 2026-12-07  
**Area:** blade/core, blade/webs

**Symptom.** Some sections show webs twisting but core does not twist correspondingly. The core and webs should have consistent twist behavior.

**Evidence.** Cross-section figures at mid-span show webs rotated relative to chord line while core boundary is not rotated, or rotated differently.

**Root cause.** Core and webs may be generated by separate code paths with different twist handling.

**Fix path.**
1. Audit core and web generation code paths
2. Ensure both use same twist transformation
3. Verify with cross-section figures

## BG-089

**Title.** Close-up mesh delta-z bounds.
**Status:** Open  
**Severity:** Low  
**Found:** 2026-12-07  
**Area:** blade/mesh/closeups

**Symptom.** Close-up rendered geometry mesh delta-z span should bound the z-axis rather than keeping z = [0, L]. Current closeups (e.g., iea10/full_blade/closeups.png, iea10/full_blade/closeups_te.png) show z-axis starting at 0, but should show the actual z-bounds of the closeup region.

**Fix path.**
1. Update closeup generation to use actual z-bounds
2. Regenerate closeup figures

## BG-090

**Symptom.** A windIO blade whose skin is thinner than 2.5 mm (or whose caps are thinner
than 5 mm, or whose webs are thinner than 4 mm) gets its walls placed for the floor
thickness, not for the file's own. On a 2 mm skin the mid-line sits 0.25 mm too far in.

**Evidence.** `windio_gauges` on a file with one whole-loop 1 mm skin layer returned
2.5 mm. The docstring says the floors are for missing walls.

**Root cause.** `_gauge_law` returned `max(floor, value)` wherever the file had a
layer, so the floor bounded every gauge from below (since #196).

**Fix.** The floor applies only where the summed gauge is zero (no layer covers the
wall at that span). A layer thinner than the floor keeps its thickness (#262, #263). Test:
`tests/blade/test_windio_cap_id.py::test_a_wall_thinner_than_the_floor_keeps_its_own_gauge`.
**Fixed.**

## BG-091

**Symptom.** After `apply_layer_extents`, a skin element on a spar-cap partition had
its stack offset a cap thickness too far inward: with a 2.8 mm skin and a 12 mm cap
band the eccentricity was 12 mm, not 6 mm, and an element of the cap partition outside
the band kept the cap's 6 mm instead of 0. A shell model offsetting each element's
laminate by the eccentricity put the cap stack off the outer mould line.

**Evidence.** A windIO box blade with whole-loop skin layers and two 12 mm cap bands,
its layers placed with `windio_layer_extents` and applied to a partition mesh with
the same extents as sub-partitions: cap-band elements 0.012, the rest of the cap
partition 0.006.

**Root cause.** #255 (the fix of issue #254, which kept a stale eccentricity on covered
skin elements) took the outer face as `thickness/2 - eccentricity` outside the
nodes. A mesh's skin `thickness` is the skin's own gauge with the cap left out
(`blade/cut.py`), so the nodes are `thickness/2` inside the mould line whatever the
eccentricity. It also overwrote that gauge with the stack total, so a second apply
moved the offset again.

**Fix.** A covered skin element takes `eccentricity = (t - thickness)/2` for a stack
of total `t` and keeps its gauge; webs take `t` and stay centred (#266, #267). Test:
`tests/test_layer_extents.py::test_apply_keeps_each_covered_skin_elements_outer_face_and_webs_centred`.
**Fixed.**

## BG-092

**Symptom.** `windio_layer_extents` raised `ValueError: TableLaw knot positions must be
distinct` on a windIO blade whose spar-cap and leading-edge reinforcement layers have
`start_nd_arc == end_nd_arc` at the root stations.

**Evidence.** A public reference design read from the blade database: three layers close
to zero width at the first two stations. Reproduced on the test blade with a cap whose
window is zero wide at z = 0.

**Root cause.** A window with `s0 < s1` false was always taken as one that wraps through
the trailing edge, `(s0, 1)` and `(0, s1)`. With `s0 == s1` that is the whole loop, and
both halves put a row on the same host at the same z.

**Fix.** A window narrower than 1e-9 in nd arc places nothing at that sample, so the
layer starts where its window opens (#273). Test:
`tests/blade/test_windio_layers.py::test_a_zero_width_window_places_nothing_there`.
**Fixed.**

## BG-093

**Symptom.** The partition mesher raised `PartitionMeshError: the skin loop's mesh lines
change order or number` on a windIO blade meshed with its layers as layer extents; the
two edges of a cap band traded places along the span.

**Evidence.** A tidal reference design from the blade database: its pressure-side spar
cap partition ran from the trailing-edge side to the leading-edge side up to about two
thirds of the span and the other way beyond. A layer extent's window, measured in the
host's own `t`, then sat at the wrong end across the reversal.

**Root cause.** `shell_graph` builds each loop partition from whichever end its
mid-surface segments start at, which can change between two stations. Nothing kept a
run's direction, and so the sense of its `t`, the same along the span.

**Fix.** Every loop partition's points run clockwise round the section
(`blade.shell_graph._clockwise_loop`), with per-point data reversed alongside (#277). Test:
`tests/test_shell_graph.py::test_a_reversed_loop_partition_is_turned_back`,
`::test_every_loop_partition_runs_clockwise_at_every_station`.
**Fixed.**

## BG-094

**Symptom.** The same error on blades whose cap layers are drawn between the webs: a
cap band edge and the web foot it was drawn on changed order from one station to the
next.

**Evidence.** The tidal reference design above: the edge sat about 1e-4 of the loop
either side of the foot (a fraction of a millimetre). Two layers sharing an edge did
the same with each other.

**Root cause.** A file places each layer by its own arc measure, so edges drawn on one
feature land a hair either side of it. The mesher made every band edge a line of its
own, and lines cannot cross.

**Fix.** A band edge that stays within 1 % of the local chord of a web foot, a
partition boundary or another band edge, wherever both are there, is merged into that
line (`_merge_close_lines`); it keeps its own node record on the merged line. A group
never holds two feet or boundaries. The error now names the two lines that swap (#277).
Tests: `tests/test_partition_mesh.py::test_band_edges_a_hair_apart_that_cross_along_the_span_are_one_line`,
`::test_close_lines_merge_only_when_close_wherever_both_are_there`.
**Fixed.**

## BG-095

**Symptom.** On a wind reference design whose webs start partway along the span, a cap
boundary crossed the place a web foot was held inboard of the web, and the mesh failed.

**Root cause.** Held web feet were placed among the other feet only, then treated as
fixed while every other line was held around them, so a real line could pass a held
foot.

**Fix.** Feet where their web is absent are held among all the loop's lines, like any
other absent feature. A band edge that sits on its host's end (in its span window but
not yet inside the host) is held just inside that end, where it will appear, not
carried from a station far away (#277). Test:
`tests/test_partition_mesh.py::test_a_hint_places_a_held_line`.
**Fixed.**

## BG-096

**Symptom.** On the synthetic box blade, the pressure-side cap band `box_ud_pressure` is
placed at `t` (0.0044, 1.0) on its cap partition plus a sliver (0, 0.0104) on the next
skin partition; the suction side is (0.0025, 0.9994).

**Root cause.** Not yet found: the band's arc window and the cap partition's ends are
measured differently on the pressure side.

**Status.** Open (#268). BG-094 merges the sliver's edges into the partition boundary in
the mesh; the layer assignment still sees the offset.

## BG-097

**Symptom.** After BG-092 to BG-095, six of the eight wind reference files that
failed still fail with `the skin loop's mesh lines change order or number`, each
now further out along the span than before; the tidal design and one wind design mesh.

**Evidence.** One example: a trailing-edge filler that starts partway along the span is
held, inboard of its start, far from where it appears; a held cap boundary from the
other surface lands between it and a web foot after the ring start moves.

**Root cause.** Under investigation: lines born mid-span, or held near the ring start,
are placed relative to neighbours that themselves move round the ring start, so the
held position can be on the wrong side of a real line.

**Status.** Open (#277). BG-099 fixes one of its forms; the four other wind designs still fail.

## BG-098

**Symptom.** Six downloaded wheels (mypy, librt, ast_serialize, mypy_extensions,
pathspec, typing_extensions) sat at the repository root.

**Root cause.** Committed with #261; nothing ignored `*.whl`.

**Fix.** Removed, and `*.whl` is ignored (#275, #276).
**Fixed.**

## BG-099

**Symptom.** `PartitionMeshError: two of the skin loop's mesh lines meet at some
stations but not at z=...`, or the two lines swapping, on a wind reference design
whose trailing-edge foam panel ends where a gelcoat strip begins: the two edges are
apart inboard and the same line from mid-span outwards.

**Root cause.** The mesher needed every pair of lines to meet at every station or at
none, and it broke ties between lines at the same `u` by key, so where the two met
their order could flip.

**Fix.** Lines at the same `u` keep the order they have where they part (a forward
then a backward pass over the stations, `_stable_ring_breaks`). A segment whose lines
meet at some stations only takes its own count at each station, none where they meet,
and its bays become rows of triangles, as for the trailing-edge closure (#277). Both
files of that design now mesh. Test:
`tests/test_partition_mesh.py::test_a_band_edge_that_runs_onto_another_zips_with_triangles`.
**Fixed.**

## BG-100

**Symptom.** On a blade with prebend or presweep, `ReferenceAxis.frames(z)` turns the
rotation-minimising frame by the authored twist about `z` (`placed_twist`), and its
`kappa[:, 2]` is that twist's rate. `section_normal_at(z)` measures the twist as the
chord angle in the plane normal to the axis. The two disagree.

**Evidence.** A 4 m NACA 0018 blade with twist 20 - 3z deg and quadratic prebend or
presweep reaching 17 deg slope at z = 3 m: the twists differ by 0.5 deg (prebend),
0.8 deg (presweep) and 1.1 deg (both), and `k3` (0.0524 rad/m) differs from the
measured twist's rate along the arc (0.0477 to 0.0551 rad/m). On a straight axis they
agree to round-off. Tests:
`tests/canonical/test_twist_and_frames.py::test_on_a_bent_axis_the_measured_twist_is_the_frame_twist`
and `::test_on_a_bent_axis_k3_is_the_rate_of_the_measured_twist` (strict `xfail` until the fix).

**Root cause.** Two definitions of twist: the authored angle about `z`, and the angle in
the normal plane. Decision 0035 (accepted 2026-12-12) keeps the second.

**Fix.** `ReferenceAxis.frames` turns the rotation-minimising frame by the section
twist, the angle of the chord line where its leading- and trailing-edge rulings meet the
normal plane, and `k3` is minus its rate along the arc, differentiated through the
meeting points analytically (R8.29). New `ReferenceAxis.section_twist` and
`section_twist_rate`; `placed_twist` stays the authored input. The frame's `e1` is now
the normal cut's chord line to 1e-9 and `k3` matches a central difference of the
measured twist to 1e-5. Tests:
`tests/canonical/test_twist_and_frames.py::test_the_frame_twist_is_the_measured_twist`
and `::test_k3_is_minus_the_rate_of_the_measured_twist` (CR1).
**Fixed.**

## BG-101

**Symptom.** `blade.cut_layer_assignment(cut, geo, extents)` (and `point_layers`)
raised `ValueError: 'a': host '...' is absent where its inset is resolved` when an
extent with an `Inset` end had a span window that missed the cut (#288). Staggered
ply drops hit it at every cut outboard of an inner ply's drop.

**Root cause.** The insets were resolved at the cut's `z` before the extents whose
`z_range` misses the cut were dropped, so an extent about to be left out asked for
its host's length where it does not reach.

**Fix.** The span filter runs first (`cut_layers._at`), then only the remaining
extents' insets are resolved, in the layer report the jet reads
(`SectionJet.layer_assignment`) and in `point_layers` (plan CR17, with the removal of
the public `cut_layer_assignment`). Test:
`tests/blade/test_cut_layers.py::test_an_inset_extent_whose_span_window_misses_the_section_is_left_out`.
**Fixed.**

## BG-102

**Symptom.** The same blade gave different sections, meshes and properties depending
on whether SciPy was installed. Without SciPy, 121 golden snapshot tests failed; with
it they all passed (#329).

**Root cause.** SciPy was an optional extra (`[splines]`), and three code paths changed
what they built without it. `Airfoil._monotone` fits an arc-length cubic spline through
the given points with `scipy.interpolate.CubicSpline`; an `except ImportError` kept the
raw points instead, so the aerofoil became the straight-line polygon through them. The
Delaunay fill switched from Qhull to its Numba Bowyer-Watson engine, and the Voronoi
polygon fill from Qhull cells to the dual construction.

**Fix.** SciPy is a runtime dependency (`scipy>=1.8`, the maintainer's choice over a
NumPy spline). The spline always runs and the fallback is gone; the Delaunay default
engine is Qhull (`engine="numba"` stays selectable) and the Voronoi fill always tries
Qhull first, keeping the dual construction only for seed sets Qhull refuses. The
`[splines]` extra name stays so older install lines work. Golden numbers unchanged
(they were made with SciPy). Tests: `tests/blade/test_scipy_required.py`.
**Fixed.**

## BG-103

**Symptom.** `ShellMesh.provenance()["mesher"]` was `"ruled"` for any mesh whose skin
and web elements were not all built by one of `partition` or `gmsh`: a hand-made mesh
with no `constructor`, or one mixing both. The ruled-strip mesher was removed in 0.9.9,
so the record named a mesher that cannot have built the mesh (#340).

**Evidence.** `replace(mesh, constructor=()).provenance()["mesher"] == "ruled"` on
0.9.14.

**Root cause.** The label was a dict lookup with `"ruled"` as its default, left from
when that mesher was the fallback.

**Fix.** `ShellMesh.mesher` says `partition`, `gmsh`, `mixed` or `unknown`, and the
provenance record reads it (decision 0047). Test:
`tests/test_provenance.py::test_mesh_with_no_recorded_mesher_is_unknown_not_ruled`.
**Fixed.**

## BG-104

**Symptom.** `SectionCut.solid_regions()` returns rings that run out to a vertex and
straight back (`p, q, p`, a zero-width spike) and repeated vertices. GEOS calls them
valid and their area is right, but OpenCascade, given the same rings, integrates the
`skin_suction_surface:trailing_edge` region of a pinched 2D-F-LC-0R blade 8 % too
small (0.0020355 against 0.0022172 m², #344). Any CAD kernel or mesher reading the
regions (the Gmsh solid benchmark of decision 0032) can misread them the same way.

**Evidence.** Found by the OpenCascade cross-check of the section regions (#332, plan
RR7). On untwisted pinched blades (NACA 0024 root, 2412 tip; 2D-F-LC-0R, 3D-F-LE-10R,
5D-F-LE-0R, 2D-CN-LC-0R) there are 11 to 17 such vertices at z = 0.5, 1, 2 and 3 m,
the first at index 1 of `skin_suction_surface:trailing_edge`. Dropping the spike
vertex makes OpenCascade agree to 1e-15.

**Root cause.** The skin and cap pieces are GEOS overlays (a band about each loop
partition intersected with the shell material, minus what earlier bands took). Where a
band's flat end meets the pinched trailing edge, the overlay returns the boundary going
out to the edge's vertex and back; GEOS keeps it, as it adds no area.

**Fix.** `solid_regions` passes every region through `_despike`: a vertex equal to the
one before it, or whose two neighbours coincide (to `Tolerances.coincident`), is
dropped until none is left. Areas and the tiling are unchanged. Test:
`tests/canonical/test_trailing_edge_regions.py::test_regions_have_no_zero_width_spikes`.
**Fixed.**

## BG-105

A modelling gap, not a defect in what the kernel builds (like BG-082 to BG-089).

**Symptom.** A tapered section model needs the span rate, and for second order the
span acceleration, of every node of its own 2D mesh in the section frame. The section
jet gives them only for points on the runs' mid-surface (`SectionJet.rates()`:
`RunRates.shape`, and `shape_second` once #350 lands) and one gauge rate per run
(`thickness`, `thickness_second`). Nodes through a wall's thickness, ply interfaces,
web feet, cap edges and the trailing-edge fill have no kernel rate, so the consumer
makes them up: by hand, or by cutting twice and differencing, which is what G33
(#244) was closed to end.

**Evidence.** Found while building the second-order solved taper in the
anisotropic-section-model (its issue 288, PR 289; this repository's #350 for the
second rates). Its `SolidSection(node_rates=, node_accelerations=)` takes one rate per
mesh node, and nothing maps `RunRates` onto those nodes; the tests there build the
rates from closed-form shapes instead.

**Root cause.** `RunRates` is sampled at the run points only. `PointRecord` gives each
point's frame, curvature and layer intervals of `n`, and `BladeField.locate` maps a
point back to `(run, t, n)`, but neither carries a span rate, and the layer intervals
(`point_layers`, `layer_assignment`) and the solid regions (`regions()`) have none.

**Fix.** Open (#355). Geometry only, first and second order, in the section frame with
the rigid screw taken out:

1. the rate of a point at `(run, t, n)`: the mid-surface rate plus the normal's own
   rate times `n`, with a stated rule for how `n` moves (a fixed fraction of the
   gauge, or a fixed ply interface);
2. the span rates of each layer interval in `n`, so ply drops, tapering plies and core
   give their interfaces their own rates;
3. rates on solid region boundaries that are not offsets of one run (web-to-skin
   junctions, cap edges, the trailing-edge fill);
4. optionally, rates at arbitrary section points through `BladeField.locate`, so a
   consumer hands in its mesh nodes.

Workaround: the consumer interpolates the run rates through the wall and differences
cuts for the rest.

## BG-106

A modelling gap, not a defect in what the kernel builds (like BG-082 to BG-089).

**Symptom.** The kernel meshes the blade's mid-surfaces for every consumer (decisions
[0005](../../decisions/0005-kernel-shell-mesh.md), [0015](../../decisions/0015-partition-mesher.md)
and [0021](../../decisions/0021-curved-second-order-shell-mesh.md)), but it has no
production mesh of the section's solid material. A section model that solves on a 2D
mesh of the section (layered quadratic quads, one or more rows per layer, conforming at
web feet, cap edges and the trailing-edge fill) builds that mesh itself on top of the
kernel's cut. To do so it:

- offsets each skin to the outer mould line and stacks the layers inward from it;
- stacks each cap inside its skin over the arc the cap covers, and ends it with a free
  face normal to the skin;
- lands each web's layer interfaces on nodes of the face it meets, moving a cap edge
  that ends under or near a web to the web's far face;
- shortens the skin columns where the section is thinner than two skins, so the
  trailing-edge wedge is filled;
- gives each element its wall direction and the axes its fibre angles are measured
  from, and on a twisted or curved axis the tilt of the fibre out of the section plane;
- differentiates every node position by each layer's thickness, and needs span rates
  at every node for taper (BG-105).

All of this is shape, position and topology, in metres and radians, and the regions
and layer intervals it starts from are already the kernel's (decisions
[0036](../../decisions/0036-position-through-the-wall.md),
[0040](../../decisions/0040-trailing-edge-regions-tile.md),
[0042](../../decisions/0042-section-regions-tile-the-section.md)). A second consumer
that meshes the same section solid would compute it again, a different way.

**Evidence.** The maintainer's request of 2026-12-15: the kernel should take over solid
conformal meshing as it took over the shell model's meshing (shell-fem decision 0002,
which removed that tool's own blade mesher in its 0.3.0), so the kernel holds a
partition mid-surface conformal shell mesher and a partition-conformal solid mesher.
The consumer code it would replace is anisotropic-section-model's
`solid/from_geometry.py` (`section_mesh_from_cut`, about 860 lines: layered `Q8` on a
kernel cut, ply tags and layer-thickness node velocities) and the junction handling of
its `SectionMesh.from_thin_walled` (mitred corners, or tied wall ends where a corner
cannot be mitred). The suite's boundary list already records the ply placement in
`section_mesh_from_cut` as an overlap with the kernel (gap G30); the meshing that
remains after it is this gap.

**Root cause.** A scope choice, not code. [Decision 0032](../../decisions/0032-solid-geometry-for-benchmarks.md)
keeps solid meshes in the Gmsh benchmark wrapper only ("no native solid mesher"), and
its 2026-12-12 amendment hands the section regions to section models as regions,
"the kernel does not mesh them for a section solver". `SCOPE.md` lists solid-element
meshes under "What it never owns".

**Fix.** Open (#357). Needs a decision record first (proposed 0049, amending 0032 and
`SCOPE.md`), then, geometry only:

1. a native section-plane solid mesh of a section jet or cut, on either plane, built on
   the regions that tile the section and the layer intervals in `n`: each partition's
   region a structured `(a, n)` patch from a shared skeleton, as in 0015, every layer
   interface and region boundary a mesh line, so the mesh conforms with no ties; quads
   (linear, and quadratic with mid-side nodes on the true curves as in 0021),
   triangles only where a region degenerates (the trailing-edge wedge, a pinched edge);
   controls for element size along the wall, element rows per layer and order;
2. keys, not stacks, on every element: region, partition, sub-partition, layer key and
   stack position, plus the wall frame and the fibre reference frame of decision 0046
   at the element, tilt included; no material, ply angle or stiffness;
3. node parameters through the wall (decision 0038 extended): run, arc position `a`
   and `n`, or region parameters off a run;
4. the mesh's design derivatives: node velocities per layer thickness (decision 0045)
   and span rates of first and second order (closes BG-105 for these nodes);
5. closure checks: element areas add to each region's area, each layer interval is a
   union of element rows, Jacobians positive, stored parameters recover the positions,
   and geometric section properties converge to the Green's theorem values (V3). These
   need the regions to tile first (SG-044, SG-045, BG-104);
6. later, only if a 3D check needs it: the section meshes swept between stations into
   layered solid elements that conform with the shell mesh's partitions.

Gmsh stays the benchmark mesher for both. Workaround until then: the consumer keeps
its own mesher, listed as an overlap.

**Status.** Open. Logged 2026-12-15. Item 1 (the section-plane mesh,
`mesh.section_solid_mesh`, provisional) and the keys and node parameters of items 2
and 3, without the fibre frame, landed in the pull request that answers #357 (FD-009).
The fibre frame, the derivatives of item 4 and the layered solid of item 6 are still to do.

## BG-107

**Symptom.** `ShellGraph.arc_intervals()` gives the loop runs one arc coordinate `a`
(decision [0037](../../decisions/0037-position-around-the-wall.md)). The intervals are meant to tile
`[0, loop length]` in chain order, so each run starts where the one before it ends. On
the pressure-aligned B layouts (`3B-F-PA-0R`, `4B-F-PA-0R`, `5B-CN-PA-0R` and their
siblings), two runs next to each other in `a`, `skin_suction_surface:bay_2` and
`skin_suction_surface:bay_1`, are about 0.10 m apart on the section. `a`, and the `t`
derived from it, jumps there, and a consumer that walks the loop by `a` lands in the
wrong partition.

**Evidence.** Found while building the section-plane solid mesh (BG-106): its loop
columns came out 0.11 m off on these layouts. The script in #362 prints the gap.

**Root cause.** `arc_intervals` orders the runs as `[loop[0], *reversed(loop[1:])]`,
which assumes `ShellGraph.loop` lists the runs in reverse chain order. The graph
builder lists these layouts' runs in another order. `ShellGraph.closed_loop_chain()`
walks the shared endpoints and gives the right order.

**Fix.** `arc_intervals` takes the run order from `closed_loop_chain()`, starting at the
first loop run and following each run's point order; where the runs do not close into one
consistently oriented ring it keeps the list order (#362). Every loop run now starts in `a`
exactly where the one before it ends, on every catalogue layout. Golden numbers
unchanged. Test: `tests/blade/test_bg107_arc_intervals_chain.py` (fails on three layouts
before the fix).

**Status.** Fixed 2026-12-16.

## BG-108

**Symptom.** `tests/canonical/test_trailing_edge_regions.py::test_the_solid_regions_tile_the_section_and_hold_the_treatment[6.0]`
failed on some CI runners and passed on others, on every Python version (#373): the
region `skin_pressure_surface:leading_edge` at z = 6 m was an invalid polygon
(self-intersection at the leading-edge partition's end).

**Evidence.** At that station the GEOS overlay returns the region with a repeated
outer vertex (two points 3e-17 m apart) and a zero-area hole `q, p, q'` that reaches
it. Both are valid to GEOS. Whether the overlay returns them depends on last-bit
differences upstream in NumPy's SIMD kernels: the failure reproduces with
`NPY_DISABLE_CPU_FEATURES="AVX512_ICL AVX512_SPR X86_V4"` (a CPU without AVX-512, as
on some GitHub runners) and not with AVX-512.

**Root cause.** `_despike` (BG-104) cleans every ring but never touched a ring of three
vertices, so it dropped the repeated outer vertex and kept the sliver hole. Without
that vertex the outer ring passes through the hole's apex, and the hole touches it.

**Fix.** `_despike_ring` now cleans rings down to three vertices too, and a ring that
collapses below three (no area) is dropped. Areas and golden numbers unchanged. Test:
`tests/canonical/test_trailing_edge_regions.py::test_a_sliver_hole_is_dropped_with_the_spikes`
(the station's own coordinates; fails before the fix on any CPU).

**Status.** Fixed 2026-12-16.

## BG-109

A modelling gap, not a defect in what the kernel builds (like BG-106).

**Symptom.** `mesh.section_solid_mesh` places its columns at a uniform `element_size`
along each run and its rows at a uniform `rows_per_layer` through each layer. A section
model that resolves the singular stress at a corner of the section's material (the end of
a ply or cap band, a web foot, a layer meeting a free edge such as a flat-back trailing
edge) needs the elements to shrink geometrically toward that point: the field
`sigma ~ K r^(lambda - 1)` is fitted from the nodes within a fraction of a ply thickness.
`split=` grades rows through a layer only, as sub-layers, and nothing grades along a run.

**Evidence.** anisotropic-section-model's parity-plan package B2 (its issue 333, PR 336):
stress intensities and averaged stresses at free edges and ply corners converge to 0.3 %
only on meshes graded toward the corner (ratio 16 to 64 over a band two plies wide), which
it builds with its own structured patch builder (`solid.structured.graded`) for coupons.
It cannot grade a blade cut, and its next step (ply drops and web ends as jumps between
two section meshes) needs the same refinement at a drop's ply end.

**Root cause.** Not covered by the first section-plane mesher (FD-009, decision 0049):
uniform spacing was enough for the section's stiffness.

**Fix.** Open (#394). Optional grading toward named points (band ends, web feet, cap
ends, free edges): a ratio and a count of graded elements along the run and through the
layers there, keeping conformity and the persistent column names. Which points to grade,
and how much, stays the caller's choice.

**Status.** Open (consumer gap, gap G36 in the refactor plan).

## BG-110

**Symptom.** `mesh.node_parameters` (decision
[0038](../../decisions/0038-mesh-nodes-carry-their-parameters.md)) gave skin nodes at a
shell mesh's last station no host (`""`, NaN) or a wrong arc position when a topology
event lay in the last bay (#414).

**Evidence.** A tapered `3A-CN-LE-0R` blade meshed on `zs = [2.8, 3.0, 3.2]`, where
`shear_web_2` ends between 3.0 and 3.2: at 3.2 the four nodes on the ended web's held
foot lines had no host, and three nodes by the trailing edge had `a = 1.553` (the end
of another run) instead of 0, 0.08 and 0.16. With a fourth station at 3.4 every node
at 3.2 was right. Found while building the layered solid on the shell's columns
(BG-106), which reads those positions.

**Root cause.** A node is looked up on the runs its elements' partitions name. The
skin elements of a bay are named from the bay's lower station (decision 0018). At the
last station no bay above gives the nodes that station's own names, so they were
looked up only under names that are gone from its shell graph, or that name another
run there (the bay names shift when a web ends), and the projection clamped onto that
run's end.

**Fix.** A skin node that lies on none of its named runs (farther than
`Tolerances.gap`) takes the loop run it does lie on. Golden numbers unchanged. Test:
`tests/mesh/test_node_host_after_topology_event.py` (fails before the fix).

**Status.** Fixed 2026-12-17.

## BG-111

**Symptom.** With the medial trailing edge (decision
[0030](../../decisions/0030-trailing-edge-treatment.md)) the shell graph of a tapered
`5D-F-LE-0R` blade cannot be built just before its aft web ends: `apply_trailing_edge`
raises `ValueError: z = 1.9375: the loop does not start and end at the trailing edge`
(#415).

**Evidence.** NACA 0018, chord 1.0 to 0.7 m over 4 m, twist 5 to 0 degrees, skin 4 mm,
cap 8 mm, web 4 mm, `trailing_edge="medial"`: `geo.section_at(1.9375).shell_graph()`
raises. `shear_web_4` ends at z = 1.9457 m. `BladeField(geo)` meets the station while
it locates the topology events, so the field fails for the whole blade. The pinched
trailing edge builds the same blade. Found while building the layered solid across a
web end (BG-106).

The same error came at 60 degrees of twist (2D-F-LC-0R, NACA 2418, z = 4.0) and on a
4D-F-PA root cylinder at z = 0.3 m, found when the default flipped to medial (plan TE5).

**Root cause.** `apply_trailing_edge` took the suction and pressure trailing-edge runs
as the loop's first and last. The loop builder can list another run first (at that
twist `spar_cap_suction_surface:trailing_edge`, a 10 mm sliver), so the two runs were
not at the loop's ends.

**Fix.** `apply_trailing_edge` takes the run whose end is the junction furthest aft
in the section frame and the run that starts there, and moves them to the loop's ends.
Tests: `tests/test_trailing_edge_measures.py::test_a_medial_section_at_a_high_twist_finds_its_trailing_edge_runs_bg111`,
`::test_a_medial_blade_builds_its_field_just_before_an_aft_web_ends_bg111`.

**Status.** Fixed 2026-12-17 (#415, #418).

## BG-112

**Symptom.** Shell-mesh elements on `trailing_edge_bond` had two layer names and no
layer thicknesses (`len(layers) != len(layer_thicknesses)`), so a consumer reading
the stack per element found none.

**Root cause.** `_bond_run` copied the two skins' layer names and set
`layer_thicknesses_m=()`.

**Fix.** The bond carries both sides' `(layer, thickness)` pairs, suction then
pressure, scaled so that they sum to the bond's thickness. Test:
`tests/test_trailing_edge_measures.py::test_the_bond_carries_both_stacks_with_their_thicknesses_bg112`.

**Status.** Fixed 2026-12-17.

## BG-113

**Symptom.** With the medial trailing edge, `write_mesh_tables` reported open edges
off the root on `trailing_edge_bond`, and `blade.joint_angles` gave NaN dihedrals and
90 degree rolls for a `junction` with member `trailing_edge_bond`; `foot_bands` made a
`web_foot` band on it.

**Root cause.** The bond's aft edge is free by design (the strip ends at the
trailing-edge point or the truncation cut), like a stringer's far edge, and its root
is the ring's vertex between two skin runs, not a foot on one host. The health check
and the foot tools assumed every branch strip was closed and every junction a web foot.

**Fix.** `run_mesh_health` leaves out open edges of `stringer` and
`trailing_edge_bond` elements, and the open-loop check in `write_mesh_tables` drops
them before it chains open edges (they had joined the root ring into a loop off the
root, which failed example blade/21); `joint_angles` and `foot_bands` leave out the bond's
root. Tests: `tests/test_shell_layers.py::test_mesh_tables_and_vtk_carry_the_record`,
`tests/test_joint_angles.py::test_one_record_per_web_foot` (both on the medial default).

**Status.** Fixed 2026-12-17.

## BG-114

**Symptom.** `probe_mesh` of a medial mesh returned no `trailing_edge_bond` segments,
so the mesh's own section was a ring without its bond. At the first station past the
closure-to-bond changeover the section also had neither closure nor bond.

**Root cause.** The probe cut only `skin` and `web` elements. And at a station it cuts
the bay below, so a member that starts at that station (the bond where the closure has
just pinched, or a web at its first station) has no element there to cut.

**Fix.** The probe cuts `trailing_edge_bond` elements too, and at a station it adds the
station edges that only the bay above owns. Tests:
`tests/mesh/test_mesh_probe.py::test_the_bond_is_in_the_section_bg114`,
`::test_a_member_that_starts_at_a_station_is_in_its_section_bg114`. Example blade/26
checks it on every trailing edge.

**Status.** Fixed 2026-12-17.

## BG-115

**Symptom.** At the first stations past the closure-to-bond changeover the bond leaves
the mid ring up to 0.9 mm off the mid-line (2 m chord, 10 mm skins, a 9.6 mm face), so
the bond has a kink at its root. Elsewhere the root is within 0.1 mm of the mid-line.

**Root cause.** The bond's root is the ring's trailing-edge vertex, the junction of the
suction and pressure runs. Just past the changeover the mid ring still has a short aft
face, and that junction is one corner of it, not its middle.

**Fix.** `apply_trailing_edge` re-splits the ring's two trailing-edge runs where the ring
crosses the mid-line (`_split_on_mid_line`): on a ring segment lying across the mid-line
(more than 45 degrees off it) the crossing becomes the last point of the suction run, the
first of the pressure run and the bond's root. A ring that ends on an apex is left as it
is. On the closing blade of example blade/26 the root was 0.90 mm and 0.50 mm off the
mid-line at the first two stations past the changeover and is now on it; the largest
offset left on that blade is 0.09 mm, the distance from the ring's apex to the sampled
mid-line. Test `test_the_bond_leaves_a_ring_with_a_face_on_the_mid_line`.

**Status.** Fixed 2026-12-18.

## BG-116

**A jet's thin-wall integrals miss the exact regions by O(t), not O((t/c)^2), when the
section has spar caps and webs**

**Symptom.** R11 Section 3.10 says `SectionJet.integrals` (R11.12) differs from the exact
solid integrals of `SectionJet.regions` (R11.13) by a relative $O((t/c)^2)$. On a
three-station blade (1.2 to 0.7 m chord), probed at $s = 1.37$ m, that holds for a
skin-only section (`0A-LC-0R`: area $1.2\times10^{-5}$, $I_{xx}$ $1.9\times10^{-4}$ at
4 mm, growing about fourfold per doubling). With spar caps of $3t$ and webs of $1.5t$
(`2D-F-LC-0R`) the error is linear in $t$: area $+0.49$, $+0.98$, $+2.0$ % and $I_{xx}$
$+5.2$, $+11$, $+23$ % at $t$ = 2, 4 and 8 mm.

**Evidence.** `examples/blade/28_blade_field_probe` (check 3, panel c); the exact side
sums the wall regions (cores left out) with the parallel-axis theorem.

**Root cause.** `integrals()` summed every layer of a segment on the mid-surface, which
is the skin's mid-line: a cap of gauge $t_c$ inside a skin of gauge $t_s$ was integrated
$\tfrac12(t_s + t_c)$ too far out (the $I_{xx}$ error), and the webs ran foot to foot
through the skin and the cap (the area error). Decision 0004 leaves the cap's
eccentricity to a consumer's laminate, but an integral the kernel reports has to carry
it. The constructive solids say which wall wins a corner: a web runs to the skin's
inner face and a cap that ends at a web's foot stops at the web's face; a cap that runs
through under a foot stops the web.

**Fix.** `integrals()` integrates each layer as a strip at its own depth (R11.12): the
cap's strip is the mid-line's offset, a web is trimmed to the inner face of the wall it
stands on, a layer that ends on a web is trimmed to the web's face, and each strip
carries its own second moment through the thickness. `integrals(eccentric=False)`
gives the old sums. The loaded-from-archive jet needs nothing new (the gauges of
BG-120).

**Verification.** `tests/blade/test_jet_integrals_order.py`: on `0A`, `1A-F`, `1B-F`,
`2D-F`, `3D-F` and `5D-F` (caps $3t$, webs $1.5t$) area and both second moments are
within $2\times10^{-4}$ of the exact regions at $t$ = 4 mm and the second moments'
error falls 3 to 6 times per halving of the gauge; `2D-F` $I_{xx}$ was 13 % off and is
$2.5\times10^{-5}$. Example blade/28 asserts it (check 3, panel c).

**Status.** Fixed (2026-12-18).

## BG-117

**`with_parameter` re-chooses each span law, so a derivative step can flip twist from
PCHIP to linear**

**Symptom.** A blade built with the default `span_interp="auto"` keeps a law PCHIP only
where `check_pchip_sampling` passes. `with_parameter(geo, name, value)` rebuilds the
blade from its inputs, so the check runs again on the changed knots and can pick the
other law. On the three-station blade of example blade/30 (twist 8, 4, 0 deg at
z = 0, 2, 4 m) twist is PCHIP at `twist[1]` = 4 and 4.01 deg and linear (`TableLaw`)
from 4.05 deg. The span-law rate of twist at z = 0.96 m in `twist[1]` is 0.7296 for
steps up to 0.01 deg and 0.48 from 0.1 deg. `node_position_jacobian` (step 4e-6 deg)
then disagrees with `morph_mesh` at 1 to 4 deg by a residual linear in the step
(13 mm at 4 deg), and `field.derivative("twist[1]")` depends on the step. Where the
knots are not collinear the two laws differ in value too, so the blade jumps in the
parameter.

**Evidence.** Example blade/30 (check 4) before it switched to `span_interp="linear"`;
`with_parameter(geo, "twist[1]", v)._twist.span_laws` for v = 4, 4.01, 4.05.

**Root cause.** The law choice is a function of the knot values, not an input recorded
on the blade, and `with_parameter` does not carry the nominal blade's
`span_law_interp`. Decision 0045 freezes the topology over a derivative step but not
the span laws.

**Fix.** `BladeGeometry` takes a new optional `span_law_kinds`, a mapping of law name to
`"linear"`, `"pchip"` or `"cubic"`, the form `span_law_interp` records, which fixes each named law's kind
without running the sampling check as a choice. `with_parameter` passes the nominal
blade's `span_law_interp` this way, so every blade it makes (a derivative step of
the field, `blade_family`, `node_position_jacobian`) has the nominal laws. A
smooth law whose moved knots fail the check is built and its report is kept in
`span_sampling_reports` (`validate` lists it). The choice is in the new blade's
recorded inputs, so it carries through a second step, an archive and a rebuild.
R13 Limit 6 now states this.

**Verification.** `tests/test_blade_parameters.py::test_with_parameter_keeps_each_span_law_kind`:
on the three-station blade the laws stay `{"chord": "linear", "twist": "pchip"}` for
steps of 0.001 to 1 deg in `twist[1]` (a blade built afresh at 5 deg takes linear),
and the rate of twist at z = 0.96 m is one number at every step size.

**Status.** Fixed (2026-12-18).

## BG-118

**The blade field and its jets leave out stringers that topology events report**

**Symptom.** A stringer on the pressure skin from z = 2.5 to 6 m (example blade/31) is a
branch of every cut's shell graph inside that extent, `topology_events` reports its
two ends (decision 0039) and `forced_stations` lists them (R8.8). `BladeField` refines
to stations 0, 5 and 10 m without them, `field.events()` has no event for it, and the
jet at s = 5 m (a defining station, inside the extent) has no `stringer_te` run or
region. The cut's own `solid_regions` leave it out too.

**Evidence.** `examples/blade/31_topology_along_the_span` (check 3).

**Root cause.** The field's signature is the loftable runs of R8 Definition 6, which
excludes ribs and stringers, while decision 0039's signature includes them. The two
definitions disagree, and a jet's integrals omit a member the shell mesh carries.

**Fix.** The field's runs are the loop, the webs and the stringer branches
(`blade.field.field_runs`, R11 Definition 1). A stringer's two ends are bisected like
a web's end and reported by `field.events()`; a jet inside the extent has the
stringer's run, with its points, arc length and rates, and `topology.after` names its
end. The mid-surface graph and the solid regions stay the closed section's walls, so
`integrals()` and `regions()` leave the stringer out; R11 Limit 9 says so and gives
its area as gauge times run length. The trailing-edge bond is still not a run of the
field.

**Verification.** `tests/blade/test_field_probe.py::test_the_field_carries_a_stringer_as_a_run_with_events_at_its_ends`;
example blade/31 (check 3) asserts the two events and the run.

**Status.** Fixed (2026-12-18). Stringers in the mid-surface graph and the solid
regions are a modelling gap, not this defect.

## BG-119

**Shell-graph core runs are in the host frame, not the section's**

**Symptom.** On a `2D-F-LC-0R` blade (2.0 to 1.0 m chord, z = 4 m) the runs of kind
`core` of `section_at(z).shell_graph()` lie at x in [-0.17, 0.17] m and y from 0 to
1.58 m: the chord runs along y and the thickness along x, outside the skin. The cut's
`solid_regions` of the same names are in the section frame (x from -0.48 to 1.10 m).

**Evidence.** `examples/blade/31_topology_along_the_span` (check 4 prints both boxes).

**Root cause.** `_solid_runs` in `blade/shell_graph_build.py` passes the constructive
polygons of `emit_constructive_polygons` to `cut.place_host_xy`, which expects the
section's B coordinates; the polygons come in the other axis order.

**Fix.** `_solid_runs` takes the cores from `constructive_polygons(cut)`, the
chord-frame polygons placed in blade `(x, y)` by the cut, which is what
`solid_regions` splits. An insert with a constructive polygon goes the same way.

**Verification.** `tests/blade/test_shell_graph_core_runs.py`: at 0 and 12 degrees of
twist every vertex of the three core runs is inside the skin's mid-line loop and each
run encloses its constructive polygon's area. Example blade/31 (check 4) asserts the
runs are inside the skin's box.

**Status.** Fixed (2026-12-18).

## BG-120

**A jet loaded from an archive fails with `AttributeError` in `integrals()` and `rates()`**

**Symptom.** `archive.save(..., jets=[jet])` stores a `SectionJet` without its builder
cut, field and blade (U8, "Archive"). After `archive.load`, the jet's runs and
`mid_surface()` equal the original's, but `integrals()` raises
`AttributeError: 'NoneType' object has no attribute 'walls'` and `rates()` raises
`AttributeError: 'NoneType' object has no attribute 'tolerances'`. `regions()` raises a
clear `ValueError`. U8 says a loaded jet "answers from its arrays".

**Evidence.** `examples/blade/33_provenance_and_archive` (check 5).

**Root cause.** `integrals()` reads wall gauges from `self.cut.walls` and `rates()`
reads the field, both left out of the archive (`_JET_SKIP`), and neither checks.

**Fix.** A jet keeps its wall gauges by label (`SectionJet._gauges`, filled by
`probe`), and the archive saves them with it, so `integrals()` answers from the
archive and equals the original's. `rates()` and `regions()` read the field and the
builder cut; on a jet without them they raise `ValueError` naming
`Archive.reprobe(i)`. U8's table says which methods a saved jet keeps.

**Verification.** `tests/test_archive.py::test_a_loaded_jet_answers_integrals_and_refuses_rates_by_name`
on a `z` and a normal-plane jet; example blade/33 (check 5) asserts the integrals and
the refusal.

**Status.** Fixed (2026-12-18).

## BG-121

**Symptom.** A web's row line on its mid-line (the line through its junction with the
skin) is up to 0.3 mm off the mid-line on a NACA 2418 box-spar section with 4 mm skins.
With a 6 mm web split into two 3 mm sub-layers, `section_solid_mesh` gives them areas
of 502 and 412 mm2 (457 each expected); the web's total area and its faces are right.
The offset does not shrink with the element size.

**Root cause.** The line ends on the column of the skin at the junction (a run end of
the loop), so that the junction is one line of the mesh at every station. That column
runs along the skin's normal, and the web's mid-line meets the skin's inner face along
the web's own direction: the two differ by half the skin's gauge times the tangent of
the angle between them.

**Fix.** None yet. The junction's column would have to run along the web's direction
through the skin (as a run end's column runs along the mitre), or the web's row line
end on a foot of its own beside the junction. Found while joining web sub-layers that
stop along the span; example blade/36 shows the line and R14 lists it under Limits.

**Status.** Open.

## BG-122

**Symptom.** `layered_solid_mesh(..., layers=)` with a sub-layer of the skin that stops
raised `TopologyChangeError: the section at z = 2 does not have the topology of z = 1
(0 wall nodes missing, 1 new)` on some machines and in some test orders, and built the
mesh on others. `tests/mesh/test_layered_solid_drops.py` failed that way in the full
run on main (issue #432). Changing the skin's thickness by one unit in the last place
gives the failure anywhere.

**Root cause.** Where a sub-layer has no thickness its two row lines are one depth.
`mesh.solid.section._Mesher._zip` matched the depths of two neighbouring columns by
their fraction of the stack, read by interpolation over the row lines with the
repeated depth left in. A depth on the repeat then has two fractions, and round-off
chose. At the paired column beside the trailing edge the two columns chose
differently, so the strip between them got two triangles for one quadrilateral, and
that station's mesh had an edge the others did not.

**Fix.** The fractions are counted over the stack's distinct row lines, so a depth has
one fraction. Regression test
`tests/mesh/test_section_solid_mesh.py::test_a_sub_layer_of_no_thickness_gives_one_mesh_whatever_the_round_off`
moves the skin's thickness by up to two units in the last place either way. The
refusal now also names the new nodes when none is missing.

**Status.** Fixed.

## BG-123

**Symptom.** `windio_layer_extents` ends a layer's extent at the last span sample where its
thickness is positive, not where the file's linearly interpolated thickness reaches zero. A
layer whose thickness tapers to zero between two grid points stops up to one grid interval
early, and walls the section still has are left with no layup. On the public IEA 15 MW
windIO 2.0 file the web layers reach zero at s = 0.9592, but the last positive sample is
s = 0.9388 (z = 109.8 m), so every web extent ends there. At z = 111.15 m (r/L = 0.95) the
cut still has both webs, and 38 web segments come out with no layer keys or thickness.

**Evidence.** Found by a section benchmark, which had to bind those segments by hand to the
file's own web layers at that z (issue #281, seen first on 0.9.11, still on main at
0.9.15). The script in the issue reproduces it.

**Root cause.** `blade/windio_layers.py`: the per-sample loop skips `th <= 0.0`, and the
extent's span is `(z[0], z[-1])` of the positive rows. The docstring states this as
intended ("to the nearest sample where its thickness is positive"), but the result is a
wall with a web and no laminate, and the gap grows with the file's grid spacing.

**Fix.** None yet. Intended: end the extent at the zero crossing of the linear thickness,
so the layer tapers to zero there as the file describes; or, as a minimum, report a wall
the section keeps but no layer covers instead of leaving it empty.

**Status.** Open (#281).

## BG-124

**Symptom.** `tests/test_blade_completeness.py::test_planform_csv_roundtrip_windio` failed
now and then on CI: two `write_windio(geo)` documents of the same blade differed only in
the provenance record in `comments`, whose `created` read 14:40:24 in one and 14:40:25 in
the other.

**Evidence.** CI on #431 (pytest 3.11, 2026-12-18), a pull request that changes no code.
Any run where the two calls fall either side of a second boundary fails the same way.

**Root cause.** The test compared whole documents with `==`. Since the provenance record
(decision 0047) the document carries `created`, stamped to the second when it is written,
so two calls are equal only when they run in the same second. The writer is right; the
test was not.

**Fix.** The test compares the two documents with `created` blanked in `comments`, so the
rest of the provenance record (version, dependencies, tolerances, details) is still
compared (#431).

**Status.** Fixed 2026-12-18.

## BG-125

**Symptom.** A consumer's test failed on a windIO blade built with
`trailing_edge="medial"`: `shell_mesh(..., sub_partitions=extents)` raised
`ValueError: sub-partition hosts not in the shell graph: ['trailing_edge_closure']`.
With `trailing_edge="pinch"` it passed.

**Evidence.** The consumer places the file's layers with `layer_extents_from_windio`, then
wraps `blade.section_at` so that each cut reports its walls' real stacks:
`dataclasses.replace(cut, walls=...)`. Before the wrap the shell graph has a
`trailing_edge_closure`, and three layer extents are hosted on it; after it no station
has one, so the partition mesher does not know the host.

**Root cause.** `SectionCut` is a frozen dataclass, but the loft hung three things on
each cut as plain attributes after building it: `_trailing_edge`, `_te_measures` and
`_wall_reference`. `dataclasses.replace` builds a new object from the fields alone, so a
copy had none of them and its shell graph was that of a pinched blade on the wall
mid-line, with no error.

**Fix.** The three are fields of `SectionCut` (private names, left out of `repr` and
of equality, defaults as before), so a copy carries them and its shell graph has the
same closure or bond. Archives are unchanged: they already stored the three under
these names. Test `test_a_copied_cut_keeps_its_trailing_edge_treatment`. Not covered:
with `merge_cap_and_skin=True` a cut also keeps the graph of its stacked walls
(`_partition_graph`, BG-040), which a copy with new walls still drops, because that
graph belongs to the old walls.

**Status.** Fixed 2026-12-18.

## BG-128

**Symptom.** `shell_mesh(geo, h=h)` gives skin and web quads far thinner than `h` on
every gallery layout of `examples/blade/09_blade_concepts`, and does not build the
four- and five-web layouts. (BG-126 and BG-127 are used by a draft pull request, #442,
for the four- and five-web trailing-edge cases of the same defect.)

**Evidence.** The 12 m gallery blade at `h` = 120 mm with automatic stations, main at
4e14365 (`python tests/mesh/test_shell_sizing_contract.py`). "Thin" is a quad with an
edge under `0.1 h` = 12 mm.

| Layout | Thin quads | Shortest edge (mm) | Worst aspect | Longest edge / h | Row pitch ratio |
|---|---:|---:|---:|---:|---:|
| 2D-F-LC-0R | 1482 of 11638 | 5.02 | 12 | 1.01 | 2.0 |
| 2D-F-LC-4R | 1482 of 11638 | 5.02 | 12 | 1.01 | 2.0 |
| 2D-F-LC-10R | 815 of 6715 | 5.02 | 22 | 1.53 | 2.0 |
| 2D-F-LE-0R | 1298 of 6758 | 0.347 | 345 | 1.48 | 1.0 |
| 2D-F-LE-4R | 1984 of 12016 | 0.347 | 323 | 1.01 | 2.0 |
| 2D-F-LE-10R | 1488 of 7654 | 0.347 | 340 | 1.74 | 2.0 |
| 2D-F-PA-10R | 1703 of 8812 | 0.00691 | 15789 | 1.57 | 2.0 |
| 3D-F-LC-10R | 1371 of 8158 | 3.21 | 34 | 1.03 | 2.0 |
| 3D-F-LE-10R | 2033 of 8856 | 0.0196 | 5578 | 1.42 | 2.0 |
| 3D-F-PA-10R | 2430 of 9166 | 0.439 | 249 | 1.57 | 37.6 |
| 4D-F-PA-10R | does not build | | | | |
| 5D-F-PA-10R | does not build | | | | |
| 0A-LC-0R | 848 of 7606 | 4.1 | 15 | 1.38 | 2.0 |
| 0B-LC-0R | 683 of 9142 | 4.69 | 13 | 1.01 | 2.0 |
| 1B-F-LC-10R | 921 of 6715 | 1.73 | 63 | 1.51 | 2.0 |
| 2A-F-LC-10R | 815 of 6715 | 5.02 | 22 | 1.53 | 2.0 |
| 2C-F-LC-10R | 816 of 7048 | 5.02 | 22 | 1.45 | 2.0 |
| 2D-CN-LC-10R | 763 of 6826 | 5.02 | 22 | 1.51 | 2.0 |

The two that do not build raise `PartitionMeshError: the trailing-edge closure covers
other mesh lines at z=1.2 than at z=0`. At `h` = 80 mm the counts of quads with aspect
ratio above 100 are 734 to 1,268 on the LE and PA layouts and none on the others.

**Root cause.** The partition mesher keeps every mesh line at every station with at
least one column between neighbours (decision 0018) and has no rule relating the
distance between two lines to `h`. Three cases, found by tracing each thin quad to the
skeleton lines that bound it:

1. Lines that coincide stay separate. On 2D-F-PA-10R three partition boundaries at one
   web foot (skin to skin, skin to cap, cap to cap) are 4 to 7 µm apart from root to
   tip, and each gap is a column.
2. A bay's column count is the same at every station. The blade tapers, a web gets
   shorter and the bay between the aft web foot and the trailing edge narrows toward
   the tip, so columns sized for the inboard width shrink to 5 mm on the LC layouts,
   0.35 mm on the 2D-F-LE layouts and 20 µm on 3D-F-LE-10R. This is the largest group
   and it is on every layout, the one without webs included.
3. An event falls between two rows: a web that starts or ends, or a cap that meets the
   trailing-edge closure. The closure then covers other lines at the two rows (the
   two layouts that do not build), or the event's row lands 3 mm from a regular row
   (3D-F-PA-10R, pitch ratio 38).

**Fix.** In steps. Case 3, in part (SS2, #450): every span event is located and is a
row, and an observed event within a tenth of `h` of another row shares it (R9.26), so
3D-F-PA-10R has no 3 mm row. Case 1 (SS3, #452): a partition boundary within a tenth of `h` of
another line wherever it is real stands on that line (R9.27); 2D-F-PA-10R's worst
aspect falls from 15,789 to 242. Case 2 (SS4, #457): each segment's column count follows its width, with all-quad
transitions (R9.28, R9.29), and held lines keep clear of their neighbours; nine of the
eighteen layouts meet the whole contract and the rest hold between 1 and 22 thin quads.
The two layouts that do not build wait for plan row SS4b, converging lines for SS4c. Decision 0052 sets the sizing contract; plan rows SS3 to SS6 bring
the mesher to it, and `tests/mesh/test_shell_sizing_contract.py` records what each
layout fails until then (#448). The root of the four- and five-web layouts (SS5, first part, #472): the ring
starts at the trailing-edge vertex in place of the closure's first node, which jumps
where the aft web starts, and rows beside a short bay are graded two to one (R9.31);
all eighteen layouts build and none has a quad with scaled Jacobian under 0.36.
Narrow members (#488): the thin quads left were webs 3 to 13 mm tall near their ends and the strips beside
their feet, which are the geometry; the contract judges them against the member's own size (decision 0052),
and every layout meets it. The catalogue (BG-166 to BG-169): the contract runs over its
feasible layouts, at three sizes and with given stations too, and the four faults that showed are fixed.

**Status.** Fixed. The list of recorded failures is gone, and
`test_the_gallery_meets_the_sizing_contract` and `test_the_catalogue_meets_the_sizing_contract`
hold the bound.

## BG-129

**Symptom.** The shell mesh of a public wind reference blade (three webs, between-webs
caps, its windIO layers as layer extents, `h` = 0.5 m) ran for more than 25 minutes
without finishing. `mesh_stations` returned 35,986 stations for a 97 m span; 8,125 of
them lay within 20 mm of one point, the closest two 25 nm apart.

**Evidence.** Before the last step of `mesh_stations` the blade had 200 rows. The last
step, `key_crossing_stations` on those rows, found seven crossings; five of them lay
25 to 50 nm from a row that was already there (a crossing among the anchors, found
again from the other side, or one that falls on a regular row). Each became a row, so
each made a bay of that length, and the pitch grading of decision 0052 rule 4 filled
the span from it with rows that grow by two per bay.

**Root cause.** Bisection places a crossing only to the noise of the chord fractions it
compares (about 1e-7 m here), so a crossing at or beside a row can be found again a
hair from it. `mesh_stations` gave every crossing found between the rows a row of its
own, however close to a row it was. Rule 3 of decision 0052 says that two events
closer than `e h` share one row, and rule 1, now built, makes two lines that close one
mesh line, so such a crossing needs no row of its own.

**Fix.** A crossing found between the rows within `Tolerances.mesh_line` times the
local target edge of a row shares that row and is reported as a `clamp` event with
its distance, as an observed event is (R9.26). The blade above has 203 rows, the
closest 0.13 m apart. Test `test_a_key_crossing_beside_a_row_shares_it_and_says_so`.

**Status.** Fixed 2026-12-24.

## BG-130

**Symptom.** `windio_layer_extents` on a public wind reference blade, sampled at the mesh's
own rows, raised `ValueError: TableLaw knot positions must be distinct`. With the
default samples it placed two leading-edge fillers over nearly the whole loop for a few
metres of span.

**Evidence.** The two fillers narrow to nothing near 56 to 59 m: their start and end
arcs, interpolated on the file's grid, cross, and the start passes the end by up to
0.015 of the arc. At those samples `start > end`, which the reader took as a window
round the trailing edge, from the start round to the end: 99 % of the loop, with both of
its pieces on the suction cap partition at one sample.

**Root cause.** A window whose start is past its end was always read as a wrap. In
windIO that is how a layer round the trailing edge is written, but a layer whose start
and end cross along the span is a window that has closed.

**Fix.** A window wraps only for a layer whose start is past its end all along its span;
where the start of any other layer passes its end, the layer places nothing (as BG-092
does for a window of zero width). Test `test_a_window_whose_start_passes_its_end_has_closed`.

**Status.** Fixed 2026-12-24.

## BG-131

**Symptom.** A trailing-edge panel layer written from arc 1 round to arc 0.15 gave, besides
its suction-side extent, an extent 0.2 % wide at the trailing-edge end of the pressure
side's trailing-edge partition.

**Root cause.** The wrap is split into the pieces `[start, 1]` and `[0, end]`. With
`start = 1` the first piece has no width, but `_windows_on_loop` takes a window that
reaches arc 1 as taking in the run's points at the seam, so it placed a sliver there.

**Fix.** A piece of no width is skipped. Test
`test_a_wrap_that_starts_at_arc_one_places_nothing_on_the_far_side`.

**Status.** Fixed 2026-12-24.

## BG-132

**Symptom.** On a public wind reference blade with three webs, the layer extents of the
trailing-edge panel and of the cap disagree with the file between 4.8 m and 6.7 m: the
panel's extent stops short of its division point inside the trailing-edge partition,
and the cap partition has no extent for the panel until 6.7 m, though from 4.8 m the
division point lies on it.

**Root cause.** By default `windio_layer_extents` samples each layer at the blade's
stations and the layer's own thickness grid, and each extent is a table of `t` on one
host through those samples. The aft web starts at 4.84 m, between two samples; there the
cap partition grows to the new web, and the division point moves from the trailing-edge
partition onto the cap. Between the samples each host's table is interpolated as if
nothing had changed.

**Workaround.** Pass the mesh's rows as `zs` (`mesh_stations(geo, h=h)`): every event
row is then a sample. With them and one mesh line per layer edge across partitions, the
blade above meshes past 4.84 m.

**Second case.** On a public wind reference blade with two webs, about twenty skin
elements near 17 to 19 m had no layer at all, at h = 1 m. A cap edge crosses a web foot
there, so the cap and bay partitions split and merge between two stations. Each host's
table ended at its last station sample, short of the change.

**Fix.** By default the samples are the blade's stations, the mesh's topology events
(`mesh_stations`' anchors), and two samples at most 1 µm apart on either side of each
change of the section's partitions between them, found by halving
(`_partition_changes`). The inboard sample of a change is recorded at the outboard one,
so a host's table ends on the mesh row of the change, and that row, which has the
partitions outboard of the change, starts the new partitions' elements. A change that
comes and goes between two samples with the same partitions is still not seen. With
this and BG-134, every skin and web element of the blade above has its layers.

**Test.** `tests/blade/test_windio_web_layers.py::test_a_partition_born_between_two_stations_gets_its_layers_from_its_birth`.

**Status.** Fixed (closes #498).

## BG-133

**Symptom.** The partition shell mesh of a public wind reference blade (between-webs
caps, no layer extents, `h` = 0.5 m) raises `PartitionMeshError` at 42.3 m: the aft web's
pressure-side foot and the pressure cap's trailing-edge boundary swap.

**Evidence.** The boundary leaves the foot near 42.3 m and moves aft of it. From that
row on it is real, keyed with slot `None` (before the first foot round the ring).
Inboard it is held, but at u = 0.2988, forward of the foot (u = 0.2947), next to the
other held boundary of the same partition pair, whose slot is the aft web's foot. That
one is held at u = 0.2921 at 42.32 m, aft of the foot it is keyed after.

**Root cause.** A held web foot was placed twice. `_track_boundaries` keys a boundary
by the foot line before it round the ring (its slot), and reads the feet from
`foot_lines`, where a foot whose web is absent is held among the feet alone. The lines
of a station were then held again all together, and that pass placed the absent foot
anew, among boundaries and band edges as well. On the blade above the aft web starts at
11.7 m: inboard of it the pressure cap's edge at `u` = 0.2675 was keyed as before the
foot, which `foot_lines` held at 0.2758, but the second pass held the foot at 0.2545,
behind the edge. From there on the edge's held line stood on the wrong side of the
foot, and where the cap edge left the foot again at 42.3 m it took up its old key
across it.

**Fix.** The lines of a station are held with the held feet where `foot_lines` has
them (`_hold_among_feet`), so a boundary's key and its place agree at every station
and a held boundary stays on its slot's side of the foot. The blade above meshes. The
eighteen gallery layouts still meet the sizing contract; a layout with a web that
starts or stops inside the span has its held feet, and so some nodes, in other places
than before.

**Test.** `tests/test_partition_mesh.py::test_a_held_web_foot_stays_on_its_side_of_the_boundaries_keyed_to_it`.

**Status.** Fixed (#496, closes #494).

## BG-134

**Symptom.** With layer edges as covered shares (`mesh_lines="span"`), one skin element
of a public wind reference blade had no layer, though its centroid lies inside its
partition's layer windows.

**Root cause.** `_covered_share` groups an element's nodes by row and takes the overlap
of each row's `t` interval with the window. A triangle that zips two lines meeting
between stations (BG-099) has its three nodes on three rows, so no row had two nodes,
the share was 0, and every layer was left out.

**Fix.** An element with no row of two nodes takes its own `t` interval against the
window at its centroid.

**Test.** `tests/mesh/test_layer_share_rows.py::test_a_triangle_with_no_two_nodes_on_a_row_takes_its_own_width`.

**Status.** Fixed (closes #498).

## BG-135

**Symptom.** On a public wind reference blade, skin elements in the last 3 m before the
tip had no layer, or only some of their layers, though the file's whole-loop layers
cover them. The suction skin's window of the whole-loop layer shrank from `t` = 0 at
93 m to `t` = 0.98 at the tip.

**Root cause.** `_windows_on_loop` projects each loop run's points onto the outer
mould line's arc. Near the tip the section is small, and the run's end at the
trailing edge landed on the other surface (arc 0.85 for a suction run whose next
point is at 0.16). The seam fix only moves points more than half the loop away, so the
end stayed, and once the run was put in arc order every point took its arc. The
tip sample's window was then near empty, and the tables interpolated towards it.

**Fix.** A window of the whole loop covers every loop partition whole, with no
projection. A run's end more than 0.25 of arc from its neighbour takes its
neighbour's arc.

**Test.** `tests/blade/test_windio_layers.py::test_near_a_small_tip_a_suction_window_stays_off_the_pressure_skin`.

**Status.** Fixed (closes #498).

## BG-136

**Symptom.** On a public wind reference blade, elements at the row where both webs end
(all their nodes on one station) had no layer.

**Root cause.** `element_tz` projects an element's centroid onto its partition's run.
An element that lies in one station's plane, where partitions merge on a row, has its
centroid off the mid-surface, and the section at that `z` already has the merged
partitions, so the centroid had no `t` and `assign_layer_extents` skipped the
element.

**Fix.** An element whose centroid has no `t` takes the mean `t` of its nodes on its
partition.

**Test.** `tests/blade/test_windio_web_layers.py::test_an_element_whose_centroid_is_off_its_partition_takes_its_nodes`.

**Status.** Fixed (closes #498).

## BG-137

**Symptom.** On a public wind reference blade at h = 0.5 m, four skin elements near
87.4 m (0.08 m² of 1,086 m²) have no layer. Their partition, a pressure-side bay,
exists on the mesh row at 87.30 m and not at their centroids.

**Root cause.** The bay lives for less than one mesh row. The partition mesher has a
row where it exists but none where it ends, so the row's elements carry the
partition past its end. The layer samples do not see it either: it comes and goes
between two samples whose partitions are the same.

**Status.** Open: the partition's end should be a mesh row (a topology event), or its
elements should take the partition they lie on.

## BG-138

**Symptom.** After the fix of BG-132 the layering tests failed on the main branch
(`tests/test_doors.py`, two tests of `tests/test_import_boundary.py`), with the
bare-literal ceiling, the loose-test-tolerance ceiling and the module map.

**Root cause.** `blade/windio_layers.py` samples beside each topology event and took
the events from `mesh.shell.stations._anchor_stations`: a module of the blade package
importing the mesh package, and an underscore name across directories (decision
0053). The inventory of span events (a web's entry and exit, a cap meeting the
closure, the ends of authored windows, key crossings) is blade topology that the
mesher reads, not part of the mesher. The same change added a bare `1.0e-6` and a test
tolerance of `1e-3`.

**Fix.** The inventory moved, unchanged, to `blade/topology/crossings.py`
(`ShellEvent`, `shell_events`, `anchor_stations` on the `blade.topology` door);
`mesh.shell.stations` imports it under the names it had, and the layer reader takes
it from the door. `_EVENT_SIDE` is the solve tolerance (the same value), and the test
compares to `1e-5`. No result changes.

**Test.** `tests/test_doors.py`, `tests/test_import_boundary.py`,
`tests/test_tolerance_model.py`, `tests/test_no_masking.py`.

**Status.** Fixed (closes #502).

## BG-139

**Symptom.** On two public wind reference blades the trailing-edge reinforcement
layers covered the whole loop, and the shell's layer mass was about twice the
published blade mass on one of them.

**Root cause.** A windIO anchor can give one arc as `width` (metres along the outer
mould line) from its other arc; `width.defines` names the arc it defines, and the
file's own table for that arc is a placeholder (a band from arc 0 with an end of 1).
The reader took the placeholder table as the arc.

**Fix.** `resolve_arc_widths` (`blade/windio_arc.py`) turns each width that defines
one arc into that arc: the other arc plus the width (an end) or minus it (a start),
as a fraction of the arc length, at each sample of the two tables and at each of the
blade's stations. `blade_from_windio` and `layer_extents_from_windio` resolve the
widths before they read the anchors.

**Test.** `tests/blade/test_windio_layers.py::test_an_anchor_arc_given_as_a_width_is_that_width_along_the_surface`.

**Status.** Fixed (closes #499).

## BG-140

**Symptom.** With BG-139 fixed, the partition mesh of one public wind reference blade
stopped with `TypeError: '>' not supported between instances of 'NoneType' and 'tuple'`
in `_held_u`.

**Root cause.** `_held_u` found a held line's neighbours with `max` and `min` over
`(u, key)` pairs. Two neighbours at one `u` were then ordered by key, and the keys
were of kinds that do not compare.

**Fix.** The neighbours are ordered by `u` alone.

**Test.** `tests/mesh/test_layer_share_rows.py::test_a_held_line_between_two_neighbours_at_one_place_takes_its_fraction`.

**Status.** Fixed (closes #499).

## BG-141

**Symptom.** With BG-139 fixed, 47 skin elements of one public wind reference blade at
h = 1 m, on a pressure-side bay between 70 m and 89 m, had no layer.

**Root cause.** The bay is a sliver where a cap edge runs along a web foot, and it goes
and comes back several times along the span. `_partition_changes` only bisected
between consecutive samples whose partitions differ. The blade's stations either
side of the stretch both had the bay, so its deaths and rebirths were not seen, and
the layer tables on the bay stopped at its first death. Before BG-139 the
trailing-edge band's whole-loop placeholder covered the bay and hid this.

**Fix.** `_partition_changes` first probes each interval of the samples at most
`span / 400` apart, then bisects each change as before. A change that comes and goes
between two probes is still not seen (BG-137).

**Test.** `tests/blade/test_windio_layers.py::test_a_partition_that_goes_and_comes_back_between_two_samples_is_seen`.

**Status.** Fixed (closes #499).

## BG-142

**Symptom.** On a public wind reference blade, web elements past 0.939 of the span had
no layer: the file's web layers have zero thickness there, but the webs ran on to the
tip, so a solver deck could not be built for those elements.

**Root cause.** A windIO web's span came from its arc tables (or its explicit
`start_nd_span` / `end_nd_span`) alone. Its layers' thicknesses did not end it, so a
web with no layer left was still built.

**Fix.** `end_webs_with_their_layers` (`blade/windio_nd.py`) narrows the span of each
web that the file gives layers to the first and last grid points where one of them
has positive thickness, as the layer extents end. `blade_from_windio` applies it
before it reads the webs. A web the file gives no layer keeps its span.

**Test.** `tests/blade/test_windio_web_layers.py::test_a_web_ends_where_its_layers_end`,
`tests/blade/test_windio_web_layers.py::test_a_web_with_no_layers_keeps_its_span`.

**Status.** Fixed (closes #504).

## BG-152

**Symptom.** On a flat sheet ruled between three stations, whose edges sweep by 0.3 m per
metre from the middle station, `blade.geodesic_path` started at 10 degrees leaves the
middle station at -7 degrees. A geodesic of a flat sheet is a straight line. The layer
angles of a `GeodesicFrom` rule were wrong by the same turn outboard (or inboard) of any
station where a partition's lines of constant `t` kink on a blade with
`span_interp="linear"`.

**Root cause.** The integrator carried `(t', z')` through the station. `x_z` jumps there on
a ruled patch, and the second derivatives of the bays do not see the jump, so the tangent
`x_t t' + x_z z'` jumped with it.

**Fix.** A step ends on each station it crosses, and the tangent keeps its component along
the crease (`x_t`, shared by both bays) and the size of the one across it, as on the
unfolded surface. `PartitionPatch.derivatives_many` takes `bay`, the bay to read the span
laws from, so each step reads one bay. A patch with PCHIP span laws has no crease and is
unchanged, and so is a cone, whose lines of constant `t` do not kink.

**Test.** `tests/test_fibre_paths.py::test_a_geodesic_on_a_flat_sheet_is_straight_where_its_edges_kink`,
`tests/test_fibre_paths.py::test_a_geodesic_crosses_a_fold_along_a_station_as_on_the_unfolded_sheet`.

**Status.** Fixed (closes #541).

## BG-149

**Symptom.** A blade of circular sections whose chord narrows from 1.5 m to 1 m and
widens again over 2 m of span, with the `3D-F-LE-10R` layout, is refused by the partition
shell mesher: `web 'shear_web_2' stops and starts again inside the span; the partition
mesher needs one unbroken run`.

**Root cause.** The third web does not fit the narrow part of the blade: the shell graph
has three webs for z < 0.55 m and from 1.5 m, and two between. The mesher follows each
web as one run of stations with one strip, and refuses a web with two runs.

**Fix.** Each unbroken run of stations is a strip of its own
(`mesh.shell.partition_mesh._station_runs`): its ends are found, its counts follow its
height and its columns are faired run by run, and it is a member of the block graph of
its own (`shear_web_2`, `shear_web_2#2`). The web's feet stay one pair of mesh lines
along the whole span, held between the runs as before a web starts. Two runs with fewer
than three rows between them are still refused, since each run reaches one row past its
last station and a row without the web must part them.

The blade also has a web that starts beside the trailing point of its round section,
where for a few millimetres of span the caps meet round the trailing edge and the
section has no closure. A station without a closure shut the closure's segments of
the nearest station that has one, and the web's two feet stood among them: they were
moved onto the trailing-edge vertex, off the web, and the elements beside them
folded. A web foot that is there at such a station now stays where it is, and only
the segments between it and the vertex are shut (`_collapse_closure`).

**Test.** `tests/mesh/test_shell_web_runs.py`.

**Status.** Fixed (closes #526).

## BG-148

**Symptom.** `main` failed
`tests/test_trailing_edge_mesh.py::test_closure_and_bond_change_over_in_one_bay[cylinder]`:
a blade from a root cylinder through a flat trailing face to a sharp one had skin
triangles in the pressure skin, in three bays, where every skin triangle was the closure's.

**Root cause.** Since BG-144 the skin is split at the pressure-side corner of a flat
trailing face, so the face (the closure) is wholly on the suction side and ends on the
ring's start. `_StationLoop.boundaries` holds every partition boundary but the ring
start, so the closure's boundary with the pressure skin, a line of the mesh where the
closure reaches round the trailing-edge vertex, was absent there and was held where it
last stood, a few millimetres from the start. Where the local edge is short that is more
than the meeting tolerance: a strip of one column, pressure skin by its section, which
ended in a triangle where the line met the start.

**Fix.** Where the ring starts at the end of the closure, the closure's boundary is there,
on the start (`_StationLoop`), and `_track_boundaries` takes it as the line of its kind
pair whatever web foot that line followed before. The strip then ends where the closure's
own part ends, in the closure's triangle.

**Test.** The test named above.

**Status.** Fixed (closes #522).

## BG-146

**Symptom.** The partition mesher stopped with "the skin loop's mesh lines change order or
number" near the tip of a public wind reference blade, where the cap narrows in a step.

**Root cause.** `_track_boundaries` gave a partition boundary to the nearest line of its
kind pair and web foot, however long ago that line had ended. A cap edge that jumped
matched the line it had left near the root, by chance of position. That line had been
held on one side of the cap's newer lines all along the span, and the edge was on the
other.

**Fix.** A line that ended before another of its kind pair and foot began is not taken up
again; the boundary starts a new line. A line that is only absent for some stations is
still the same line after them.

**Test.** `tests/mesh/test_track_boundaries.py`.

**Status.** Fixed (closes #518).

## BG-145

**Symptom.** A public wind reference blade's shell graph had no pressure-side cap partition
over two stretches of span a millimetre or so long. The windIO layer extents changed
partitions at both ends of each stretch, so the partition shell mesh had rows that close
together, with folded quads between them.

**Root cause.** The skin is slightly concave at some vertices, and as the cap's end passes
one, its end vertex and the next share that vertex as their nearest skin point.
`_spread_shared_feet` refused a shared foot at an end of the cap, so
`bond_caps_to_skin` left the cap without bonds there, and the skin was not split at it.

**Fix.** The end vertex keeps the shared foot, and the rest of the run is spread from
there to the next foot (`section/junctions/cap_skin_bonds.py`). A cap whose vertices all
share one foot is still refused.

**Test.** `tests/test_cap_keys_follow_cut.py::test_shared_feet_at_a_cap_end_are_spread_from_the_end`,
`tests/test_cap_keys_follow_cut.py::test_a_cap_ending_beside_a_concave_skin_vertex_is_bonded`.

**Status.** Fixed (closes #516).

## BG-143

**Symptom.** A shell mesh with windIO layer extents had two span rows under a
micrometre apart wherever a web's span window ended inside the blade. The quads between
them were folded, and a shell solver stopped on their Jacobian. Three public wind
reference blades had such rows, more of them since webs end with their layers (BG-142).

**Root cause.** The section exactly at the end of a span window still has the web, so
`_partition_changes` found the change of partitions just outboard of the end, and
`_span_samples` recorded it at the outboard sample. The outboard layers then started a
solve tolerance past the end, and the mesher put a row there as well as at the end. The
extra row also hid a second fault: a bay takes its partitions from the row at its root,
so without it the bay past the end was given the partitions inboard of the end, which
have no layers there.

**Fix.** `_span_samples` (`blade/windio_layers.py`) records a change beside a topology
event on the event's own row, on whichever side it is. `_graphs_past_ends`
(`mesh/shell/partition_mesh.py`) reads a row where a span window ends just outboard of
that end, as `web_events` already does for a web that leaves the section by itself. The
ending web's strip still reaches the row, from the section just inside its span.
That reading of the whole row was wrong and is replaced in [BG-147](#bg-147).

**Test.** `tests/blade/test_windio_web_layers.py::test_a_web_end_is_one_mesh_row`.

**Status.** Fixed (closes #512).

## BG-144

**Symptom.** Where a round root blends into a thick flat-back section, one bay of the
partition shell mesh had every skin quad sheared round the section by up to the height
of the trailing face, which can be several times the bay's length. Some of the quads
were concave, and the shell model was far too soft there.

**Root cause.** `split_closed_ring_ss_ps` split the skin mid-line at `argmax` of the
chordwise position. The two corners of a flat trailing edge square to the chord are
equally far aft, so round-off chose one corner at one station and the other at the next.
The ring of mesh nodes starts at that vertex, so all its nodes moved round with it.

**Fix.** `_trailing_vertex` (`section/walls/outer_skin.py`) takes the pressure-side vertex
of those that tie within the coincidence tolerance. That is the corner most stations had.

**Test.** `tests/section/test_skin_ss_ps_taxonomy.py::test_flat_trailing_edge_splits_at_one_corner`.

**Status.** Fixed (closes #513).

## BG-147

**Symptom.** Six slow tests failed on `main` after the fix for BG-143: four in
`tests/test_web_span_window.py` with "junction nodes off a mid-line" (by about 1e-8 m),
and two stringer tests, one with duplicate elements and one with no free edge on the
stringer.

**Root cause.** `_graphs_past_ends` replaced the whole section of a row where a span
window ends by the section a solve tolerance outboard. The row's nodes then lay on that
section, not on the row's own, and the ending member was no longer on the row: a web was
fetched back from a third section just inside its span, and a stringer was not. Only one
thing needed the outboard section: the partition names of the bay that starts on the row.

**Fix.** The row keeps its own section. `_loops_past_ends` gives the skin loop just past
each such end, and a skin element whose bay starts on the row takes its partition from
that loop (`mesh/shell/partition_mesh.py`).

**Test.** The six tests above, and `tests/blade/test_windio_web_layers.py::test_a_web_end_is_one_mesh_row`,
which now builds its mesh with `strict=True`.

**Status.** Fixed (closes #520).

## BG-150

**Symptom.** On a blade of circular sections whose chord swells from 1 m to 1.5 m over
2 m of span, with the `5D-F-PA-10R` layout, `shell_graph_at(geo, z)` raised
`InfeasibleSectionGeometry: ShearWebComponent foot cannot reach the skin mid-surface
along its axis` for 0.0105 m <= z < 0.018 m, and again at the other end of the span. The
section has three webs before the window and four after it. The shell mesh built, since
no row of it fell in the window, but `element_curvature` of that mesh raised: one bay's
centroids were in it. Found while measuring shell quality by curvature class (#525).

**Root cause.** A web's foot on the skin mid-surface lies `(t/2) / sin(a)` along its axis
past the inner-skin anchor, where `a` is the angle between the axis and the skin.
`ShearWebComponent._extend_to_skin_mid_surface` searched only `max(4 t, 1 mm)` along the
axis. The webs of a `-PA` layout are anchored in metres from the pitch axis, so as the
chord grows the aft web enters the section beside the trailing point of the circle,
where the skin is nearly parallel to a flapwise web: at z = 0.0104 m the foot was 37 mm
past the anchor and the search stopped at 16 mm. The anchor resolver had already found
the web to fit (it has inner-skin intercepts), so the cut raised in place of building it.
Any layout puts a web there whose skin turns parallel to it; nothing in it is particular
to this blade.

**Fix.** The foot search reaches the whole section (the diagonal of the outline's bounding
box), which bounds every foot, and its sampled fallback steps by under half a skin gauge
however long the search is. The outward hit nearest the anchor is still the one taken.
The web is in the section from the first station at which it has inner-skin intercepts.

**Test.** `tests/section/test_web_foot_shallow_angle.py`: every cut beside the web's start
on a widening round `5D-F-PA-10R` blade builds, its web count steps from three to four once,
and the aft web's feet are on skin nodes of the mid-line, under 15 degrees from it. Two of
its three foot tests and the sweep fail before the fix. The blade of #525 now cuts at every
0.5 mm over both windows.

**Status.** Fixed (closes #527).

## BG-151

**Symptom.** On a blade with a flat trailing edge whose sections have a
`trailing_edge_closure`, `windio_layer_extents` put a piece of every loop layer on that
panel, on the layer's own arcs: a spar cap on arc 0.31 to 0.41 covered `t` 0.31 to 0.41 of
the trailing face. The cut's layer assignment then gave the face a share of every layer
of the section. On a wind blade that put spar-cap carbon at the trailing edge and made
its sections a few per cent too stiff edgewise. Found by comparing a beam with a shell.

**Root cause.** The panel crosses the seam where arc 0 and arc 1 meet, so its two ends
land near arc 0 and arc 1. `_windows_on_loop` moves a run's points to the side of the seam
its median is on. The median of two points, one on each side, is 0.5: nothing moved, and
the panel read as the whole loop.

**Fix.** The closure is read as one arc through the seam (`_window_on_closure`). Layers
round the whole section, and layers round the trailing edge, cover it whole; a layer that
reaches the trailing edge from one side covers the half next to that side, also where the
file measures the arc along the surfaces only and gives the base none; no other layer has
a piece on it.

**Test.** `tests/blade/test_windio_layers.py::test_the_trailing_edge_panel_takes_only_the_layers_that_reach_it`,
in both arc conventions.

**Status.** Fixed (closes #533).

## BG-155

**Symptom.** `section_solid_mesh` does not join a cap's end face to the web it stands
against when the cap is thicker than the element size. The web has nodes along the face
that the cap does not, so the mesh has a slit of no width there, closed only at the
face's two ends. With every default, on a NACA 2418 box spar of 1.07 m chord with a 20 mm
cap (element size 10.7 mm, one row per layer), all four cap ends are open and the
torsion constant of the filled section is 0.9 % low. With an 8 mm cap it starts at an
element size of 8 mm. Areas and second moments do not show it.

**Evidence.** The Gmsh solid benchmark ([V7, Section 3](../../v/V7_manufactured_and_independent.md)):
torsion constant $1.1185\times10^{-3}$ m⁴ against $1.1285\times10^{-3}$ m⁴. The mesh's
one-element sides meet four at a node at each cap end. The script is in #557.

**Root cause.** `_Mesher._mesh_webs` took the loop's nodes on the web's faces as web
columns, then filled every interval between them at the element size, the interval along
the cap's end face too. The shell's web nodes given to the layered solid did the same, so
`layered_solid_mesh` had the slit as well.

**Fix.** An interval of the web whose two ends are the ends of one side of a loop element
is one element long, whatever the element size, and takes no prescribed column. Rows of
the web there are as long as the cap's: `rows_per_layer` refines both. The torsion
constant of the case above is now $1.6\times10^{-4}$ from Gmsh's.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_cap_thicker_than_the_element_size_is_joined_to_its_web_bg155`
and the test of that name in `tests/mesh/test_layered_solid_mesh.py`.

**Status.** Fixed (closes #557).

## BG-156

**Symptom.** With `trailing_edge="pinch"` and an element size of 6 mm or less (chord
1.07 m, skin 3 mm), the two `T6` elements at the trailing-edge tip of
`section_solid_mesh` have a negative Jacobian ($-8\times10^{-6}$ m²). On `3D-F-LC-0R` at
4 mm and less a cap `Q8` beside a web has one too ($-2\times10^{-6}$ m²). Nothing raises.
At 8 mm and more, and with a medial trailing edge, there is none.

**Evidence.** Refining the kernel's mesh for the Gmsh solid benchmark (V7, Section 3);
`SectionSolidMesh.min_jacobians()`. The script is in #558.

**Root cause.** The mid-side nodes of an edge along the wall were put on the loop's half-way
column. That is near the edge's middle only while both ends stand on their own columns'
normals. The tip of a pinched edge lies past the loop's corner by half the gauge over the
sine of the half angle, a fixed length, so as the columns close up the half-way column nears
the edge's first end. A cap's slanted end face puts its inner corner off its column in the
same way. Nearer an end than a quarter of the edge, a quadratic element folds.

**Fix.** The half-way column is used where it cuts the edge in its middle third; elsewhere
the edge is straight.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_the_last_quadratic_elements_of_a_pinched_edge_are_not_folded`
and `test_a_short_element_beside_a_slanted_cap_face_is_not_folded`.

**Status.** Fixed (closes #558).

## BG-185

**Symptom.** On an aerofoil whose tail closes at 1 degree and shuts over its last few per
cent (1.0 m chord, 13 mm skin, `trailing_edge="pinch"`), the tip node of
`section_solid_mesh` was at $x = 1.62$ m, where the outline ends at 0.70 m. Nothing raised.
Found by a consumer moving a blade section onto this mesh.

**Root cause.** The tip was the mitre of the two skins' mid-lines at half the gauge. It is
the outline's own tip only where both skins run to it at their constant offset; where the
mid-lines meet at a small angle the mitre is half the gauge over the sine of half of it away.

**Fix.** The tip is the outline's own vertex farthest along the mitre, and it stays on the
outline when a skin thickens. A medial trailing edge keeps the mitre's point, where its bond
ends. On other pinched sections the tip moves by under 0.2 mm. The mid-lines' corner is then
the last loop station, up to several elements short of the tip, and one triangle over the
whole tail cut off the outline's shoulder. Where the tip is more than an element past the
corner the tail has columns of its own, straight across the line from the corner to the tip.

**Limit.** On a blunt base that is pinched the outline has two trailing vertices, and the tip
is one of them, so the mesh cuts the base's other corner off. With a 6 mm base, 3 mm skins and
$h$ = 5 mm the area is 0.13 % low, where the mitre's point gave 0.02 % too much; a finer mesh
does not reduce it (R14, Section 6).

**Test.** `tests/mesh/test_section_solid_mesh.py::test_the_tip_of_a_drawn_out_trailing_edge_is_the_outlines_own`.

**Status.** Fixed (closes #575).

## BG-173

**Symptom.** `section_solid_mesh` made folded web elements where a web of several layers (by
`split`) stands beside a spar cap's slanted end face: on `4C-CN-LC-0R` with three or more
layers and on `5D-CN-LC-0R` with two or more, with NACA 2418 sections and 3 / 8 / 2 mm gauges,
one to eight elements had a negative Jacobian and the mesh had open slits. A web of one layer was right.

**Root cause.** `_feet` finds where a web's row line meets the loop's inner face by stepping
along the mid-line and reading the inner face on each column. A cap's end face leans in, so
between the face's column and the column over its inner end the cap's inner face was read
where no cap is. A line inside the web crossed the skin, and then that stretch or the jump on
to it. The two crossings were often in one step of the search, which then took either.

**Fix.** A foot found on such a stretch, or on the jump, is looked for again with the
face's two sides told apart, and the nearest crossing that is on material is taken. A line on
the face itself still takes the face's column. Every other mesh is unchanged.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_web_of_several_layers_beside_a_slanted_cap_face_does_not_fold`.

**Status.** Fixed (closes #576).

## BG-157

**Symptom.** On `4C-F-LE-0R` and `4D-F-LE-0R` the regions run `shear_web_2` through the
suction-side cap to the skin, between two parts of the cap. `section_solid_mesh` ends the
web on the cap's inner face and meshes its last 8 mm as cap. The web loses 7 % of its
area and the cap gains it; the total is right. A consumer puts the cap's material there.

**Evidence.** The Gmsh solid benchmark over 80 layouts (V7, Section 3): every other region
agrees to $10^{-3}$, but for the trailing-edge bond. The script is in #559.

**Root cause.** Not traced yet. The cap's present range (`_Mesher._partials`) spans the web
there, where on the other layouts it stops at each of the web's faces.

**Fix.** Open. No workaround but to check `region_areas()` against `solid_regions()`.

**Status.** Open (#559).

## BG-178

**Symptom.** `probe_mesh` cuts a `QuadraticShellMesh` through its corner mesh, so every
segment of the section is a chord and says nothing of the curve between its ends. At a
station a caller can look the mid-side node up in `mid_edge`; between stations it would have
to evaluate the element itself. This is a modelling gap, not a wrong result: the
docstring says so.

**Evidence.** A blade with a NACA 0024 root of 1.2 m chord and a NACA 2412 tip of 0.7 m chord at
4 m (`2D-F-LC-0R`, 4 mm skins, `h = 0.2`), cut at its fourth station: at the leading edge the
mid-side node is 1.15 mm off the chord of a 22.9 mm segment, 29 % of the skin thickness.
Found by a consumer whose wall elements can be curved.

**Root cause.** `probe_mesh` replaces the mesh by `mesh.linear` before it cuts.

**Fix.** Open. Intended: `MeshSegment.middle`, the point of the curved element at the middle of
the cut in its natural coordinates, with its weights on the element's nodes. Workaround: at a
station, `mid_edge` with the segment's `edges`.

**Status.** Open (#580).

## BG-154

**Symptom.** `section_solid_mesh` raised "a web does not meet the skin's inner face" (at some
element sizes "internal: a web foot is not a loop station") on box spars with a symmetric
aerofoil: a NACA 0024 `2D-F-LC-0R` section with 3 / 8 / 2 mm gauges failed at every chord
tried from 0.6 to 0.9 m and built at 1.0 m and above. Found by a consumer moving its blade
sections onto this mesh.

**Root cause.** `_feet` puts a web line that lands on a slanted cap end face on the face's
column. It wrapped the arc distance from the foot to each end of the face separately. When the
face is half the loop away, its two ends wrap to opposite signs, so the face read as spanning
the whole loop. On a symmetric section the other skin's cap edge is half the loop away at
the same chordwise position, so it also passed the check that the line runs along the face,
and the foot moved to the other skin.

**Fix.** The distance to one end is wrapped, and the other end is placed from it by the
face's own span.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_cap_edge_half_the_loop_from_a_web_foot_does_not_take_the_foot`.

**Status.** Fixed (closes #551).

## BG-162

**Symptom.** Five cap plies stepped by 4 mm on the 12 m gallery blade all ended on the
cap's own edge in the shell mesh, the innermost 20 mm from its place on each side and
14 % too large in area. A layer a few millimetres wide had both edges on one line and
covered no element. Neither was recorded.

**Root cause.** The rule of BG-094 merged a band edge into any line within 1 % of the
chord, and merging was transitive: each ply's edge was close to the next, so all of
them became one line. Nothing kept the two edges of one band apart.

**Fix.** An edge stands on a line within `Tolerances.mesh_line` of the element size of
its own authored place (R9.36), so edges do not chain; the 1 % rule is left to edges
that cross a line. The two edges of a band never share a line. The distance is on the
mesh (`SkeletonLine.offset`) and in a `clamp` event, and `assign_layer_extents` gives an
element a moved edge crosses the layer at its covered share, so the area is kept.

**Test.** `tests/mesh/test_shell_line_identity.py::test_layer_edges_stand_within_the_tolerance_of_their_own_place`,
`::test_the_two_edges_of_a_layer_never_share_a_line`,
`tests/test_metric_insets.py::test_a_layer_edge_close_to_a_mesh_line_stands_on_it_and_the_layer_keeps_its_area`.

**Status.** Fixed (closes #535).

## BG-163

**Symptom.** A cap ply whose edge is a few millimetres in from the cap's edge stopped the
partition shell mesh of the three, four and five web gallery layouts: "the skin loop's
mesh lines change order or number".

**Root cause.** The cap's edge passes a web foot along the span, and the ply's edge with
it. A partition boundary that does so becomes a new line on the far side, but a band edge
was one line from root to tip.

**Fix.** A band edge that crosses another line is a new line from the first station on
the far side (`_split_crossing_edges`, R9.37), and each run is held on its own side. In
the bay between, the layer is carried at its covered share.

**Test.** `tests/mesh/test_shell_line_identity.py::test_a_layer_edge_that_crosses_a_foot_is_a_new_line_on_the_far_side`,
`::test_a_ply_whose_edge_passes_a_web_foot_meshes_and_keeps_its_area`.

**Status.** Fixed (closes #537).

## BG-164

**Symptom.** The curved shell mesh had folded skin elements on five gallery layouts at
$h$ = 0.12 m (scaled Jacobian down to -1) where the linear mesh of the same bay is good.

**Root cause.** A mid-side node of an edge across a bay was placed at the mean of its two
corners' parameters on the partition. Where the partition's end jumps between the two
stations one parameter names two places, and the node slid along the skin by up to
several edge lengths.

**Fix.** The node is the patch's closest point to the edge's own middle, and the
section's where the partition's end jumps (`_place_across`, R9.40).

**Test.** `tests/test_quadratic_shell_mesh.py::test_a_mid_side_node_keeps_its_place_where_a_cap_edge_jumps`,
`::test_an_edge_across_a_bay_takes_the_closest_point_of_the_patch`.

**Status.** Fixed (closes #538).

## BG-165

**Symptom.** `section_at` raised `InfeasibleSectionGeometry` ("web feet ... too close for a
skin of ...") near the tip of a blade whose webs are given by two feet, where a web was
between two and four skin thicknesses tall, and the shell mesh of the whole blade was
refused with it. Found on the two windIO forms of one published wind blade.

**Root cause.** `_with_web_axes` put each axis point of the web two skin thicknesses inside
its foot. In a web under four thicknesses the two points pass each other, and it was refused
for that, though there was clear height between the skins.

**Fix.** Where the web is too short for two thicknesses at each end, each axis point is a
quarter of the web's height inside its foot. The line, and so the web, is the same; sections
that were cut before are unchanged. Only a web no taller than its two skins is refused.

**Test.** `tests/blade/test_feasibility_margins.py::test_a_two_foot_web_shorter_than_four_skins_stands_between_the_skins`
and `::test_a_two_foot_web_no_taller_than_its_two_skins_is_refused`.

**Status.** Fixed (closes #542).

## BG-166

**Symptom.** `shell_mesh` of the catalogue layouts 4C-F-PA and 5C-F-PA stopped with "the skin
loop's mesh lines change order or number" 38 mm from the root. The gallery has neither layout;
found by running all 120.

**Root cause.** At the root the closure ends on the third web's cap, past the place where the
fourth web's foot will be. 26 mm outboard the fourth web's cap takes the closure to the ring
start, before that foot. The rule of BG-148, that the closure's boundary on the ring start is the
line of its kind pair whatever foot that line followed, took the two for one line, which then
crossed the foot.

**Fix.** The rule holds only where the foot is itself on the ring start.

**Test.** `tests/mesh/test_track_boundaries.py::test_the_closure_end_on_the_ring_start_does_not_cross_a_web_foot`
and `tests/mesh/test_shell_partition_lines.py::test_a_closure_that_changes_hands_at_the_root_is_meshed`.

**Status.** Fixed (closes #544).

## BG-167

**Symptom.** Skewed and thin quads beside the trailing edge on 3C, 4A, 4B, 4C and 4D layouts
with webs placed from the leading edge: scaled Jacobian down to 0.14 and edges down to 1.5 % of
the size asked for. Found by running all 120 catalogue layouts.

**Root cause.** Where a web ends close to another line, its held foot was moved half an edge clear
of it at the next station, however near that was. In a bay of 20 mm the columns crossed 50 to
150 mm. The held lines that the trailing-edge closure covers at the root were not spaced at
any station, so near the tip they stood a hair apart. On 5C layouts at $h$ = 0.2 m ten held lines
shared the strip beside the trailing edge near the tip, each just over $e$ of its station's own
edge from the next, and under $e$ of the edge the bay's elements are asked for, its root row's.
With stations 0.2 m apart, a strip that narrowed from 150 to 22 mm in one bay changed from three
columns to one there, and the pattern's inside edges were a third of 22 mm.

**Fix.** The move grows along the span at no more than `LEAN` (R9.41), and the closure's segments
are left alone only at the stations where the closure is. A held line meets its neighbour by
the longer of the two edges. A change from three columns to one is made a row before a sliver.

**Test.** `tests/mesh/test_shell_count_transitions.py::test_a_held_line_leaves_the_place_its_member_ended_at_gradually`,
and `tests/mesh/test_shell_meeting_lines.py::test_a_held_line_is_measured_in_the_edge_its_bay_is_asked_for`,
`tests/mesh/test_shell_count_transitions.py::test_a_strip_that_narrows_to_a_sliver_changes_count_a_row_earlier`.

**Status.** Fixed (closes #545).

## BG-168

**Symptom.** With stations 0.6 m apart, a strip of quads carried the cap where the section has
skin, or the reverse: the partitions changed 60 mm from the section's own run ends on
1B and 3B layouts. Without given stations it happened on one row of 1B-F-LC-0R. Found by the
layered solid mesher, which reads its columns from the shell. On 1B, 3B, 4B and 5B layouts with
stations 0.2 m apart, and on 5B-CN-PA-0R and 5D-F-PA-0R at $h$ = 0.2 m, the mesh was refused because
two lines of one cap edge, or of the closure's end, changed order.

**Root cause.** A boundary that moved more than 3 % of the loop between two stations was taken for
a new line, however long the bay, and the old one was held beside it. So was one that stood on a web
foot for a station or more and then left it on the side it came from. An edge that stands on a
web foot at a station is no line there, and the line it had been was held beside the foot.

**Fix.** Between neighbouring stations with as many boundaries of a kind, each is the same line if
it moves no more than `LEAN` metres across per metre of span. A line that reaches a web foot is
held on it and is the same line when it leaves on the side it came from, also where the
closure's end leaves beside another partition, or the closure itself is gone at the station where it
leaves (5C-CN-PA-0R, where the web's cap pad takes its place). The closure's end waits on a foot
however fast it reached it, and its way off the foot is measured from where the foot is by then.
Where a cap takes the skin's place at the end of the trailing-edge closure the line that ends is
held on the one that begins.
So is any boundary that stays where it is: at the leading edge, when the caps
reach it (2D-F-PA-10R at $h$ = 0.08 m).
A line stands on the foot only where it comes to it slowly enough at both of the stations beside
it: at the row where a web starts the section can change at once, and a line drawn onto the foot
there leaned 116 mm across a bay of 112 mm (5C-CN-PA-0R at $h$ = 0.12 m).

**Test.** `tests/mesh/test_shell_partition_lines.py::test_a_cap_edge_keeps_its_place_over_a_long_bay`,
and `tests/mesh/test_track_boundaries.py` for the two rules alone.

**Status.** Fixed (closes #546).

## BG-169

**Symptom.** 5D-CN-PA-0R at $h$ = 0.12 m had a quad with a 0.203 m edge beside the trailing-edge
closure 0.4 m from the root. A held line stood on the ring start at one station and 140 mm further
round at the next.

**Root cause.** `_meet_close_lines` measures the strip across the ring start as one, from the last
line before it to the first after. It measured it once per station. When the lines beside the
start had met it, the strip to the next line, 140 mm away, was still given their few
millimetres, and that line met the start too.

**Fix.** Once a line has met the start, the strips on its two sides are measured each on its own.
Four layouts with a cap pad per web had the same fault from another cause at $h$ = 0.08 m: in the
rows between two stretches with a closure, the strips of the nearest one were shut, so a strip that
only the root's closure covers opened by 150 mm in one bay half-way. Such a row now shuts only the
strips both closures have.

**Test.** `tests/mesh/test_shell_count_transitions.py::test_the_strip_across_the_ring_start_is_as_wide_as_the_lines_that_are_left`.

**Status.** Fixed (closes #547).

## BG-172

**Symptom.** 5C-F-PA-0R at $h$ = 0.12 m had rows 25.8 and 12.1 mm apart side by side at the root,
2.13 to 1 where decision 0052 allows 2. Found by running all 120 catalogue layouts.

**Root cause.** `_fill_gaps` grades the gaps beside a short bay (R9.31) and leaves short bays as
they are. Between the root and two webs that start 12 mm apart both bays are short.

**Fix.** Where two bays side by side still differ by more than the growth, the longer is halved,
until none do.

**Test.** `tests/mesh/test_shell_event_rows.py::test_rows_between_events_close_together_differ_by_no_more_than_the_growth`.

**Status.** Fixed (closes #568).

## BG-190

**Symptom.** `section_solid_mesh` of a 1 m NACA 0018 box section (`2D-F-LC-0R`, skin 3 mm,
`trailing_edge="pinch"`) with a 6 mm blunt base stopped with "the thin zone holds no corner of
the loop". Other pairs of skin and base stopped with "the section is thinner than two wall
stacks in more than one place".

**Evidence.** NACA 2418, 0018 and 0012 sections with bases of 1 to 40 mm and skins of 3, 6 and
12 mm: 30 of the 45 cases measured with a base of 10 mm or more were refused, with both
trailing-edge treatments. No chunk of the 40 gallery layouts was.

**Root cause.** `_Mesher._wedge` called the loop thin where the medial depth is less than the
stack, and read one such run as the trailing-edge wedge. The medial axis also runs into every
convex corner, so within one stack of a square corner the depth is small although nothing is
thin.

**Fix.** A thin stretch is the wedge only if two walls face each other on it (R14, Section 3.3).

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_square_trailing_edge_corner_is_not_a_thin_wedge_bg190`.

**Status.** Fixed (closes #583).

## BG-204

**Symptom.** On a section with a long straight base between rounded corners the wall of
`section_solid_mesh` stood up to 8 mm outside the outline (NACA 0018 with a 20 mm base,
`trailing_edge="pinch"`), and the mesher stopped with the messages of BG-190.

**Root cause.** `_Loop` puts one cubic spline through a run's points. Beside points that crowd
round a corner it overshoots the long edge.

**Fix.** An edge the spline would leave by more than 15 % of the gauge is kept straight, so the
wall's outer face is within 15 % of the gauge of the outline everywhere (R14, Definition 1). On the gallery layouts no edge comes to a fifth of that, so their meshes are
unchanged.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_curve_does_not_bow_off_a_long_straight_edge_beside_a_rounded_corner_bg204`.

**Status.** Fixed (Refs #583).

## BG-195

**Symptom.** With `trailing_edge="medial"` and a blunt base between one and two walls thick, two
elements of `section_solid_mesh` at the tip have a negative Jacobian: a 1 m NACA 0018 box
section with a 6 mm base and 6 mm skins, or 10 mm and 12 mm. Nothing raises;
`min_jacobians()` shows it. `trailing_edge="pinch"` has none.

**Root cause.** That of BG-246: the wedge's tip was put where the two outer lines would meet,
beyond the base, and the two end columns crossed.

**Fix.** With BG-246. Test:
`tests/mesh/test_solid_blunt_base.py::test_a_bonded_edge_with_a_base_as_high_as_a_skin_has_no_folded_element_bg195`.

**Status.** Fixed (#643).

## BG-196

**Symptom.** Where a spar cap many times thicker than its skin ended a short way from a web, on a
section of a published blade, one `Q8` of `section_solid_mesh` had a negative Jacobian.
Nothing raises; `min_jacobians()` shows it. No gallery layout shows it, nor the layouts with webs
on a NACA 0030 section with caps of 30 and 50 mm.

**Root cause.** The section draws the cap's end face parallel to the web. The mesher ends the cap
on the skin's normal at the end of its partition. On a skin that slopes to the web's normal by 25
degrees that column leans across the gap over the depth of the cap and crosses the web.

**Fix.** With BG-199: the mesher's own columns start clear of the face's lean, and a cap that is
cut by both its partition's end and the web's face ends on the web's face.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_thick_cap_beside_a_leaning_web_keeps_every_region_bg199`.

**Status.** Fixed (closes #590).

## BG-197

**Symptom.** `section_solid_mesh` returned a mesh without some of the section's cores, and
raised nothing. On the gallery blade at z = 1 m the layouts `2D-F`, `2D-CN`, `4D-CN`, `5D-F` and
`5D-CN` (`-LC-0R`, 2.4 mm skin, 4.8 mm caps) had no element of the cores beside a web since the
fix of BG-155 (#570); `region_areas()` showed it and nothing else did. With 20 mm caps under a
6 mm skin the same sections also had over a hundred folded elements (BG-199).

**Root cause.** Three faults, each of which loses a cell.

1. `_fill_cells` walked the walls' free edges into rings and took any free edge out of a node.
   Where two cells touch at a node (a web's face on a cap's corner) the walk made one ring of
   both, or none. A ring was then named by testing a few of its points against the cores, so
   two cores could get one name.
2. The search for a web line's foot sampled the loop at even steps. A thin web's foot between
   two cap end faces lies in one step with a jump of the wall's depth at each end, and the
   search stepped over it.
3. Where a cap's partition ends on a column square to the skin and the web's face leaves the
   same column at a lean, the cap between them is a triangle. It was read as a part of the cap
   with one end face and no width on the wall, and its elements closed the cell wrongly.

**Fix.** Rings are walked by turning to the first free edge counter-clockwise at each node, so
each cell has its own (`_boundary_rings`). A cell belongs to the core that holds most of the
area of its largest triangles. The faces are ends of the foot search's steps. The triangle
belongs to the part of the cap it touches, which ends on the web's face (R14, Section 3.1).
`section_solid_mesh` now refuses a mesh that has no element of a region with a `ValueError`
that names the region, and one whose region areas are off the section's by more than the
tolerance of R14, Limit 10; a region smaller than one element of the thinnest wall is a `clamp`
event instead.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_two_cells_that_touch_at_a_node_have_a_ring_each_bg197`,
`::test_a_mesh_without_one_of_the_sections_regions_is_refused_bg197`,
`::test_a_thick_cap_beside_a_leaning_web_keeps_every_region_bg199`.

**Status.** Fixed (Refs #583).

## BG-198

**Symptom.** A section whose leading-edge radius is less than the thickness of its wall is
refused by `section_solid_mesh` with "the section is thinner than two wall stacks in more
than one place".

**Root cause.** The wall's inner offsets cross at the nose as they do at the trailing edge. The
mesher builds one wedge, at the trailing edge (R14, Section 3.3).

**Fix.** Open. A second wedge at the nose.

**Status.** Open.

## BG-199

**Symptom.** Under a spar cap much thicker than the skin, the cap's elements beside a web that
leans to the skin's normal were folded: 112 elements of `2D-F-LC-0R` on the gallery blade at
z = 1 m with a 20 mm cap and a 6 mm skin. Nothing raised; `min_jacobians()` shows it.

**Root cause.** The cap ends on the web's face, and that end face leans to the skin's normal by
the skin's slope. The mesher's own columns between two faces are square to the skin and were
spaced from the faces' feet on the mid-line, so a column within the lean's reach crossed the
face inside the cap. A cut can also leave a stub of the outline, shorter than a tenth of a
millimetre, at a run's end; the run's end column turned with it.

**Fix.** The mesher's own columns are spaced over the span that is clear of both faces' leans.
A stub at a run's end shorter than 15 % of the gauge that turns by 30 degrees or more is moved
onto the edge after it (R14, Section 3.1).

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_thick_cap_beside_a_leaning_web_keeps_every_region_bg199`,
`::test_a_stub_at_a_run_end_does_not_turn_the_column_there_bg199`.

**Status.** Fixed (Refs #583).

## BG-180

**Symptom.** Between two aerofoil positions of a windIO blade, the section's peak `t/c`
was not the file's `rthick`. It was furthest off in the root transition, beside the
circle, and in long outboard bays where `rthick` is not linear between the positions.

**Evidence.** Found by checking the published blades in the data checkout against their
own definitions (V10; plan row LT2, #482).
Probing at mid-bay against the file's `rthick`, read through a PCHIP as windIO says,
showed a miss in every bay whose `rthick` is not linear in span between the positions.

**Root cause.** The loft blended each bay by span weight alone: the thickness rule
moves the peak `t/c` linearly in `z` (R3.15), and a smoothstep bay along `S(w)`. windIO
says `rthick` governs the blend, and the reader never read it.

**Fix.** `BladeGeometry(relative_thickness=...)`, a span law of `t/c` (a table read
through a PCHIP, or a callable). With it, each bay's weight makes the peak `t/c` go from
one parent to the other as the law does (R3.21): the thickness rule takes the law's
fraction as its weight, and smoothstep and linear bays invert their blend's peak by
bisection. Stations keep their own aerofoils, so where a file's `rthick` at a position
differs from the aerofoil's own thickness, the bay follows the law's shape between them.
`read_windio_outer_shape` returns the file's `rthick` as
`WindIOOuterShape.relative_thickness`, and `span_tables()` passes it on. Without a law
nothing changes. The golden numbers are unchanged.

**Test.** `tests/blade/test_relative_thickness_blend.py`: thickness bays and a circle bay
meet the law's peak `t/c` to 1e-4 at seven span positions, stations keep their aerofoils
bit for bit, the blend without a law is unchanged, `interpolate_many` agrees with
`interpolate`, and the PCHIP morph refuses a law. V10 checks the published blades'
mid-bay `t/c` against their `rthick`.

**Status.** Fixed (closes #573).

## BG-181

**Symptom.** A blade read from a windIO file without `cap_id` had one spar-cap gauge that
was the suction and pressure caps added, about twice either cap, and its cap edges, which
lean about the cap's mid-surface, moved with it. With `cap_id`, both caps took the
thicker side's gauge. A layer that starts outboard of the root or ends before the tip was
also counted beyond its own grid. Every published blade of the data checkout read by
default had its cap gauge doubled.

**Evidence.** Found while building one blade definition record: the default read of a
published blade gave a cap gauge thicker than the file's thickest cap. The V10 wall-gauge check
then failed on every published blade with caps.

**Root cause.** `windio_gauges` summed every layer named `spar_cap` into one table when no
cap sides were given, and `BladeGeometry.from_windio` gave cap sides only with `cap_id`.
With them, `_cap_table` took the larger side. `_sum_tables` read each layer with
`np.interp`, which carries a table's end value past its grid.

**Fix.** `BladeGeometry.from_windio` takes each cap layer's side from where its arcs lie
whenever it builds a blade itself. Each side's gauge is that side's cap layers added, and
the cap gauge is the pair `(suction, pressure)` at every station (the floor for a side
with no cap layer), which `BladeGeometry` already took. Without sides, a layer's side is read from its name. A layer counts only over its
own grid, stepping to nothing at its ends. One web gauge for all webs stays (V8). The golden
numbers are unchanged.

**Test.** `tests/blade/test_windio_cap_gauge_per_side.py`: two 12 mm caps give 12 mm, a
cap of two layers on one side is their sum, sides of 12 and 8 mm keep their own walls, and
a layer that starts or ends inside the span counts only there. V10 checks every wall gauge
of the published blades against their files' layers.

**Status.** Fixed (closes #579).

## BG-182

**Symptom.** A blade read from a windIO file had spar caps where its file gives none:
inboard of a cap layer's first station, outboard of its last, and where a cap's start and
end arcs are equal. The extra caps took the shape of the mid-span layout, so they added
stiffness the design does not have. Two published blades of the data checkout show it,
one at the root and one at the root and the tip.

**Evidence.** Found by the V10 check of cap arcs: on one published blade the cap ends
were far off the file's arcs over part of the inboard span, where the file's arcs
start and end at the same place.

**Root cause.** `cap_side_windows_fn_from_windio_structure` returned `None` where no cap
was live, and `None` from a cap window law means "use the base layout's caps", which
are those of a mid-span station. A cap layer was also taken as live over its arcs' grid,
which can run root to tip, rather than over its own thickness grid.

**Fix.** The law returns an empty mapping where neither side has a cap of width, and a
cap layer is live only over its thickness grid. `BladeGeometry` reads an empty mapping
as "no caps here", as it already did for a box or pad rule with no webs live. Caps now
start and end along the span where the file says; the shell mesher carries them on
persistent mesh lines (decision 0018). One side live without the other still falls back
as before. The golden numbers are unchanged.

**Test.** `tests/blade/test_caps_where_the_file_has_none.py`: a synthetic file whose caps
have no width near the root and whose layers start further out gives no caps there and
two outboard, and its shell mesh builds. V10 checks that the published blades have no
cap where their file has none.

**Status.** Fixed (closes #577).

## BG-183

**Symptom.** Where a windIO file gives a spar cap on one side only, the section has a cap
on both: the side with no cap layer gets one at the cap floor (5 mm) in the base layout's
window. No published blade of the data checkout has caps on one side only.

**Evidence.** Found while checking what the per-side cap gauge (BG-181) gives where one
side has no cap layer.

**Root cause.** The cap window law returns `None` where only one side has a cap live, and
`None` means the base layout's caps. A section's cap placement takes a window on each side
(`CapPlacementRule.from_side_windows`), so it has no way to say "a cap on this side only".

**Fix.** None yet. It needs a section that holds a cap on one side only, carried by the
region graph and both meshers.

**Test.** `tests/blade/test_windio_cap_gauge_per_side.py::test_no_cap_on_the_side_the_file_gives_none`,
`xfail(strict=True)`.

**Status.** Open (#582).

## BG-213

**Symptom.** `SectionCut.solid_regions` gave about a tenth of one trailing-edge skin's
material to the other trailing-edge skin, and the first skin's region came in two pieces. On
a NACA 9806 section of 1.3 m chord with 1 mm skins and 30 mm caps the pressure skin's region
was 9 % over the band about its mid-line and the suction skin's 9 % under. The section solid
mesh splits the two skins rightly, so its region check (R14, Limit 10) refused the section.
Seen first on two outboard stations of a published blade with a hooked trailing edge.

**Root cause.** A loop partition ends on the column through its run end, and
`_end_columns` cuts the partition's band with a box beyond that column. The box is as long as
twice the reach of the bands, and the reach is twice the thickest stack of the loop: the
caps'. At a sharp trailing edge with thin skins the column through the tip was therefore a
straight line some hundred skin thicknesses long. A skin that curves towards the tip crosses
that line, and what lay beyond it was cut from its own partition and left to the other.

**Fix.** Where the two runs leave their joint within 30 degrees of each other (measured
one reach along each), the box reaches twice the two runs' own stacks: it cuts the walls at
the tip only. The medial axis of the two outer mould lines splits the rest of the wedge, as
it already did behind the box.

**Test.** `tests/canonical/test_trailing_edge_regions.py::test_a_trailing_edge_skin_that_curves_across_the_tips_column_keeps_its_material_bg213`.

**Status.** Fixed.

## BG-210

**Symptom.** In a section solid mesh a web a few millimetres thick, under a cap several times
the skin's thickness, was 8 to 11 % short of its region's area and the mesh had a
wedge-shaped hole in the cap's depth beside the web. No Jacobian was negative and nothing was
raised; the region check of the time allowed it. Seen on a published blade whose caps end on
the webs' faces; no layout of the catalogue shows it.

**Root cause.** A web face that runs along a cap's slanted end face has its foot on the
face's outer corner. `_feet` finds where the web's line crosses the wall's inner face, which
is at the end face's inner corner, and moves it to the outer corner if it lies within the
face's span of the loop. The span was tested to `_ON_FACE * h` (0.16 um at h = 16 mm), and
the root search ends within the merge length: a root 1.2 um past the corner was not on the
face. That face's foot stayed on the inner corner, the other face's went to the skin, and
the web's first row was a triangle.

**Fix.** The span is tested to the merge length, as the root is found to; `_on_face` still
requires the web's line to run along the face.

**Test.** None of its own: no catalogue section puts a root on that side of the corner. The
region check refuses a mesh with this fault (R14, Limit 10;
`tests/mesh/test_section_solid_mesh.py::test_a_mesh_without_one_of_the_sections_regions_is_refused_bg197`).

**Status.** Fixed.

## BG-217

**Symptom.** Where a spar cap runs a few millimetres past a web's face, the shell graph has
that piece as cap (BG-207), but the shell mesher, which snaps a cap edge within a tenth of
an element of a web's foot onto it, puts the skin elements beside it over the strip: the
leading-edge skin of a cylinder with 2D-F caps meshed at 0.1 m covers 1.5 % more area
than its patch, and its column of elements beside the cap lies past the patch's end. Where
a web starts in a root bay and the cap runs past its face, the trailing-edge closure strip
leans (scaled Jacobian 0.34).

**Evidence.** Three tests that passed before BG-207: the area report and metric quality on
a cylinder, and the root-bay strip count of the four-web layout.

**Root cause.** The mesher's snapping of cap edges near web feet (the BG-209 kind) and its
root-strip count assume that a cap ends at a web's foot.

**Fix.** With the shell mesher's cure (BG-209): an element that covers the closed strip carries its
share of the cap (R9.42); `area_report` counts it on each partition at its share, and
`surface_tensors` at centroids samples it at its own centroid. The root-strip count (R9.28) applies
to every segment the closure covers at one row and that is open skin at the next, also where the
segment's lines stand on each other elsewhere along the span.

**Test.** `tests/test_surface_tensors.py::test_area_report_flat_facets_fall_short_of_the_patch`,
`tests/test_metric_sizing.py::test_metric_quality_covers_the_patch_elements_and_is_scale_free`
and `tests/mesh/test_shell_sizing_contract.py::test_the_strip_beside_the_closure_keeps_its_count_through_the_root_bay`.

**Status.** Fixed.

## BG-212

**Symptom.** Where a web begins or ends between two span samples of a windIO blade's layer
extents, the panel beside it is one partition on both sides of the change but takes the
web's bay where the web is absent. A layer with fixed arcs on that panel, such as a
trailing-edge ply beside a third web, then covers a different share of it. Its window
was the inboard share, recorded at the change, interpolated to the next sample: between
the change and that sample the ply spread over the panel, onto the plies laid there, and a
section there carried them twice.

**Evidence.** The orchestrator's beam sections of a published blade, read with
`cap_id="between_webs"`, at stations between a third web's end and the next grid point.

**Root cause.** `_recorded` kept only the first of the two samples either side of a
change of partitions for a host that is on both sides; that sample was recorded at the
change, so the host's table ran from the inboard window at the change to the outboard
window at the next sample.

**Fix.** A host on both sides of a change keeps both samples, each at its own place, a
solve tolerance apart, so the window jumps at the change. A host on one side only is
recorded at the change as before (BG-132, BG-143). The offset stays inside the layer's
laws: a run's span ends are recorded at the change (`_run_ends`), since they are mesh rows
with `mesh_lines="span"`. Ends at the two samples gave two mesh rows under a micrometre
apart and folded cells in the shell mesh of published blades, where webs begin and end.
A run whose two ends fall on one change has no span and is not placed.

**Test.** `tests/blade/test_windio_web_layers.py::test_a_layer_window_jumps_where_a_web_starts_or_ends_part_way`:
a trailing-edge ply beside a web that lives from 0.2 to 0.6 of the span keeps the window
it has at each place, just inside and outside each change and midway to the stations
(fails before the fix).
`test_a_layer_beside_a_part_way_web_gives_one_mesh_row_at_each_change`: with
`mesh_lines="span"` the mesh has one row at each change, and no two rows within 1 mm.

**Status.** Fixed (#598).

## BG-208

**Symptom.** A blade read with `blade_from_windio(..., cap_id="between_webs")` from a file
whose layers are named by keypoints (no `spar` or `cap` in a name), with a third web near
the trailing edge and caps wider than the box between its spar webs, took the aft sandwich
panels, and the triaxial plies laid over a cap, as spar cap over the whole span, and
added their thicknesses: one side's cap came out much thicker and wider than the file's,
and the other side's cap was an aft panel while the file's
cap was missed. The section's regions, the shell graph's runs and so the shell mesh and
the thin-walled section all carried it. The default reading of such a file had 5 mm
placeholder caps, silently.

**Evidence.** The solid mesher's per-region area check on a published blade of the data
checkout read with that option, then the layers the option chose, against the file's.

**Root cause.** `_cap_decision` kept, as a "band", any one-sided non-web layer, and the
band was kept if at any one grid station it lay between the outermost web feet. A third
web moved the outermost foot aft over the panels; a cap wider than its box never lay
between the feet; and every kept layer's thickness was added to the gauge.

**Fix.** Position alone no longer makes a cap, and only for a file that names no cap
(`_spar_box_caps`). At each grid station with two or more webs the candidates are the
one-sided layers of unidirectional material (orthotropic, `E1 >= 2 E2`, from the file's
`materials`) that have thickness there and overlap the box between two adjacent web feet
by at least half the narrower of the two. On each side the spar box is the box with the
most unidirectional thickness; both sides must name the same box, and its candidates
are the caps. A layer is a cap if it is one at every station where it is a candidate:
where it tapers to nothing or the webs have not begun it is not one. The reader raises
`ValueError`, listing what it found per side and how to name the caps with `cap_id`, if
the file has no materials, if the two sides choose different boxes, or if a cap layer is
a candidate in another box at some station. The default reading warns where a file with
webs names no cap.

**Test.** `tests/blade/test_windio_spar_box.py`: a synthetic three-web blade whose caps
are wider than the spar box and whose aft panels hold unidirectional plies and a core
keeps only the two unidirectional cap layers, at their own thickness (fails before the
fix); different boxes on the two sides, and a file without materials, raise.
`tests/blade/test_windio_cap_id.py` checks the default reading's warning.

**Status.** Fixed (#598).

## BG-207

**Symptom.** Where a spar cap runs on past a web's foot by a few centimetres, the shell
graph gave that piece of cap to the skin. The section's own regions hold it as cap, but
the shell mesh and the thin-walled section, both built on the graph's runs, carried it at
skin thickness, so their cap was narrower than the section's. On published blades of the
data checkout it was part of a cap's width over parts of the inboard span, wherever a
cap overhangs a web.

**Evidence.** The solid mesher's per-region area check on a published blade, then the
graph's cap runs compared with the section's cap regions at every 2 % of the span of the
published blades.

**Root cause.** `split_skin_at_cap_footprints` skipped any piece of a cap's bond shorter
than the sliver window it uses for its cuts, `max(tol, 0.01 L, 1 mm)` with `L` the side's
length. The window was there so that a cap meant to end on a web's foot, which ends a
rounding error past it, does not cut a sliver of skin; it was never meant for a real
overhang, which on a blade of a few metres' chord is shorter than 1 % of a side.

**Fix.** A piece of cap is dropped only if it lies in the corner of a junction: shorter
than the skin is thick, or than half the nearest web, so that it ends inside the web (and
than the gap tolerance). Any longer piece is cap. A first version kept a piece longer than
the skin's thickness that still ended inside the web, and left sub-millimetre segments in
the cap's run (`tests/section/test_cap_footprint_slivers.py`); on the four published blades
the half-web limit changes no cap run. The sliver window still governs where a cut is made, as before. No catalogue
section changes: their cap ends lie on web feet.

**Test.** `tests/section/test_cap_overhang_keeps_its_run.py`: a cap that runs 4 cm past
each of two webs on a 10 m chord keeps both pieces in its run, which is the cap wall's
length (fails before the fix).

**Status.** Fixed (#598).

## BG-205

**Symptom.** Where a blade's webs lean in the section (a windIO file whose web planes
are fixed in the blade frame, read at a twisted root station), the cavity cores between
the webs are cut along plumb lines, not along the webs. Each core then crosses a web and
leaves slivers on the far side of it; the solid mesher sees cores cut along lines that
are not the webs. The webs and caps themselves are where the file puts them.

**Evidence.** The solid mesher's measurements of the published blades, then the
section's solid regions at three root stations of one published blade, on `main` and
with the section-geometry fixes: both cut the cores along the same plumb lines.

**Root cause.** Not yet found; the cell partition appears to take each web as the plumb
line through its chord position rather than its own leaning mid-line.

## BG-191

**Symptom.** From #540 on, `shell_mesh` raised "the skin loop's mesh lines change order or number"
on published wind blades at $h$ = 1 and 2 m, sizes at which they were meshed before. A cap edge
closes in on a web's foot, stays on it and leaves it further out. No gallery layout does that. In
15,000 random paths of a cap's two edges over two feet, 551 stopped the mesher.

**Root cause.** Several mesh lines stand on the foot at once: the foot, the line that ended there
and the line that begins there. A line held through that station by (R9.9) takes its fraction of the gap
between its neighbours, and which of the lines on one point is the neighbour was the first one
found. The line was then on the wrong side of the real edge where that is off the foot. Lines on
one point were also listed by key where no neighbouring station had them apart.

**Fix.** `mesh.shell.line_order._ring_order` gives the order of lines on one point: the foot a
boundary is keyed to tells its side of that foot, then the nearest station where two lines are
apart, then the neighbouring station's order. `_held_u` takes its neighbours in that order, and
`_ring_breaks` lists the ring with it. A line held on its upper neighbour is put there exactly; one
rounding error away it was no longer on the foot. A cap thinner than its own jump, that passes a foot
and comes back within two short bays, still stops the mesher (50 of the 15,000 paths, all of which
stopped it before): its two edges are taken for lines of different ages.

**Test.** `tests/mesh/test_shell_lines_at_feet.py`: synthetic blades whose cap edge reaches a foot
part-way along the span, 1,000 random paths, and the published blades where the data is there.

**Status.** Fixed (closes #585).

## BG-192

**Symptom.** On a long blade at $h$ = 2 m the mesh stopped near the tip with lines out of order, and
with BG-191 fixed the last bay had a quad with a scaled Jacobian of 0.14.

**Root cause.** Two rules that hold on the gallery. `_snap_close_lines` joins two lines closer than
$e\,h$ wherever both are, and a cap narrower than that has its two edges joined, also with a web's foot
between them when the web has ended: the foot is held there and was not looked at. The line is keyed to
that foot, so it crossed the lines held beside it. And the two inside nodes of a three-to-one
pattern stood at most 0.98 of the bay from the wide row, which in a bay over fifty times as long as
the narrow row's edges is further from the narrow row than those edges are long.

**Fix.** No line is joined to another over a web foot, held feet included. The bound on the inside
nodes is 0.999 of the bay.

**Test.** `tests/mesh/test_shell_lines_at_feet.py::test_close_lines_are_not_joined_over_a_web_foot`
and `::test_a_count_change_beside_a_narrow_row_keeps_its_corners` (0.61, was 0.04).

**Status.** Fixed (closes #586).

## BG-193

**Symptom.** A published wind blade has a strip of folded quads beside the trailing-edge closure over
a stretch of its inner span, at $h$ = 1 and 2 m. It is older than #540, and gone with the reader
settings `skin_id="whole_loop"` and `span_interp="linear"`. A second strip, at the nose, is BG-184.

**Root cause.** The blade's outline folds back on itself at the trailing edge: over the last 0.2 % of
the chord one surface's points turn back before they reach the end. The skin's mid-line follows the
outline and turns back by several millimetres before the closure begins, and the mesh follows
the mid-line. It is the fault of BG-184 at the other end of the section.

**Fix.** None yet.

**Test.** None yet; a synthetic outline with the fault is still to be found.

**Status.** Open (#587).

## BG-200

**Symptom.** On a long published wind blade at $h$ = 1 m a web has one quad with a scaled Jacobian of
about 0.1. The next worst quad of that mesh is over 0.5. It is older than #540.

**Root cause.** The two rows are a few centimetres apart, and the web's columns are a third as wide on
one row as on the other, so the quad's sides lean over in the short bay. Why the column count
changes in a bay that short is not traced yet.

**Fix.** None yet.

**Test.** None yet.

**Status.** Open.

## BG-184

**Symptom.** On two published blades of the data checkout, the outline of thick root
aerofoils folds back on itself at the leading edge: sharp turns between closely spaced
points, over part of the root span of each. It is there at a station whose aerofoil is the file's
own, so it is not the blend between stations, and the section is locally thinner there
than the aerofoil.

**Evidence.** The solid mesher's measurements of the published blades (thinner than two wall
stacks), then a scan of the outline's turns at 101 span fractions of every published blade.
The outer-shape check of the published blades against their files measured the distance
from the file's points to the kernel's outline only, one way, so it missed a fold that
lies between two of the file's points.

**Root cause.** An `Airfoil` holds each surface as `y(x)`. These aerofoils draw a blunt
leading edge with few points, the neighbours of the leading-edge point lying almost
straight above and below it. A function of `x` cannot follow that: the two surfaces stop
apart at `x = 0`, and one bends back before turning away.

**Fix.** Each side of an `Airfoil` keeps its own ordered curve, and that curve is no
longer sorted by `x`. Where a side's `x` never decreases it is evaluated on `x` as
before. Where it turns back, `Airfoil.point(side, u)` follows the curve, with `u` the
distance travelled along `x` (the sum of `|dx|`) as a fraction of the whole, and
`Airfoil.surface` gives the outermost of the side's crossings at each `x`
(`_numeric.outer_graph`). The loft blends the sides at matching `u`
(`blade.loft.Surfaces.sides`, `side_curves`), so a section between two such
aerofoils follows both; the outline, the section cut's outer mould line, the
trailing-edge base and the arc measures of windIO layers take each side's own
samples. Two faults of the spline that sorting had hidden are fixed with it. Each side's
spline started at the point furthest from the trailing edge with a free end, so on a
cambered or blunt nose both sides could run forward of that point and one would turn
back at once (a notch on a sparse blunt nose). The sides are now split where a spline
through the nose points is furthest forward (`Airfoil._split_at_nose`), and on a smooth
nose each side leaves that point along the vertical, so a drawn nose no longer turns
back. And between sparse points into a corner or a base the cubic could run aft of a
point and come back, turning the side back where its points do not (past the trailing
edge on one published root aerofoil, where it folded trailing-edge closure elements of
the shell mesh): the point that starts that span is then a corner, as in BG-160. The
offset branch of a skin that turns back takes the outermost crossing too. An aerofoil
saved by 0.9.17 reads as its stored tables. The catalogue's golden numbers move by the
new nose: at most $10^{-5}$ relative in a section's area and second moments, and up to
0.2 % in one wall's own second moment.

**Test.** `tests/blade/test_airfoil_nose_turns_back.py` (an aerofoil whose side turns
back: the old table folds it by nearly 180 degrees, the new outline does not; the
outermost crossing; a side that does not turn back is its `y(x)`; an old archive; the
loft between two such sections), and the V10 outline check, which measures both ways
and the outline's turns, failed before the fix on the published blades with such an
aerofoil and passes on all after it.

**Status.** Fixed (#608).

## BG-160

**Symptom.** An `Airfoil` built from points bulges outside its own points next to a corner
that is not the last point of a surface. Two kinds of section show it:

- **A trailing-edge base drawn as several points.** The base turns from the surface at a
  corner a few points before the end, and the spline through that corner bows the base
  outward. Two published thick root aerofoils of the data checkout have such bases; their
  stations' second moments move with the fix, the edgewise most. The other published
  aerofoils move by far less or not at all.
- **A flat leading face.** On the thin-walled box of Werthen et al. (2024), 1000 by 500 mm
  on the mid-line with 4.416 mm walls, given as a rectangle through `BladeGeometry`, the
  skin mid-line rose about 0.35 mm above the top wall next to the leading face and the
  skin's solid reached about 0.42 mm (a tenth of the wall) outside the rectangle. In the
  script of #556, a unit box of half-height 0.25, `Airfoil.surface("upper", 1e-3)` was
  0.25031. The same rectangle given to `SectionSpec` through `AirfoilSDF` gives the closed
  form to 1e-14, so the fault is in the aerofoil's surfaces.

**Evidence.** Found by the published benchmark sections ([V9](../../v/V9_benchmark_sections.md),
Section 3.2; plan row LT2, #482), then a scan of every aerofoil in the published blade
files for corners away from the leading edge.

**Root cause.** `Airfoil._monotone` fits a cubic spline by arc length through each
surface. It recognised a corner, and stopped the spline there with a straight last
segment, only at the trailing end, and only when the turn there was more than three
times the turn at the point before. A corner anywhere else was passed through by the
spline, which overshoots on both sides of it; a base drawn as points has its corner
where the base leaves the surface, a few points before the end.

**Fix.** A corner is now any point from the third on where the surface turns more than
20 degrees and more than twice as much as at each neighbouring point
(`Airfoil._corners`), and the spline is fitted piecewise between corners; a piece of one
segment is straight. Smooth aerofoils have no corner, so their surfaces, and the golden
numbers, are unchanged. The box is still not built exactly through the loft: an
`Airfoil` holds each surface as `y(x)`, which has no room for a face along `y`; that is a
limitation of the input, listed in [V8](../../v/V8_limitations.md) and tracked as #565, and its V9 test stays
an expected failure for that reason.

**Test.** `tests/blade/test_airfoil_corners.py`: a 30 % foil whose base is drawn in three,
four and six straight steps keeps the straight base to 1e-9 (fails before the fix), and
a sparse smooth foil has no corner.

**Status.** Fixed (closes #556).

## BG-161

**Symptom.** On a blade with a medial trailing edge, `mesh.reference_frames` and
`mesh.surface_tensors` raised `no patch could be built for partition 'trailing_edge_bond'`,
so a consumer could not orient a laminate on the bond. `mesh.element_curvature` raised
nothing and gave the bond's elements the plane of a rib: `FLAT`, normal `(0, 0, 1)`.
Found by a consumer that binds a laminate to the bond.

**Root cause.** `PartitionPatch`, `_patch_for`, `_node_t_on` and `element_tz` looked a
partition up in the shell graph's `loop` and `webs`. The bond is in `branches`, with the
stringers. `element_curvature` took every surface but skin and web as lying in a plane of
constant `z`.

**Fix.** A partition is looked up in the loop, the webs and the branches, so the bond and a
stringer have a patch like any other run. Only ribs and the tip closure are taken as planes
of constant `z`.

**Test.** `tests/mesh/test_trailing_edge_bond_fields.py`: the bond's frames at nodes,
centroids and Gauss points are orthonormal with `e1` along the span, and its elements'
normals are the mesh's.

**Status.** Fixed (closes #561).

## BG-170

**Symptom.** On a section solid mesh with a medial trailing edge, `thickness_velocities` of a
skin moved nodes of the outer mould line beside the bond, by up to 0.075 per unit of the
skin's thickness and 0.22 per unit of one of six plies on a NACA 0024 with 3 mm skins. The
outline does not move with a skin's thickness. `node_velocities` had the same fault, and the
layered solid mesh, which reads the same records. Found by a consumer's test that the
outline stays.

**Root cause.** Past the corner where the two skins meet, the field has no run, so the nodes
there had no record and took the harmonic extension of their neighbours. That is right
inside the bond and wrong on its outline: the corner's inner nodes move, and drew the tip
with them.

**Fix.** A node on the boundary of the mesh past the corner is recorded by its place on the
blade's closed outline (`SectionSolidMesh.outline`). It stays for a thickness, and takes the
outline's own velocity for a blade parameter and along the span. The outer node of the
corner's own column is the end of its skin and is recorded as the skin is; a rounding error
had left it out on one side. The nodes inside the bond
still take the harmonic extension, now between the outline and the corner.

**Test.** `tests/mesh/test_trailing_edge_bond_fields.py`: no node of the outline moves for a
skin or one of its plies, and for a tip chord the recorded nodes move as `oml_polyline`.

**Status.** Fixed (closes #562).

## BG-171

**Symptom.** On a tapered two-web section two nodes at the aft end of the suction-side cap
were recorded at the end of their run, `t = 1`, where they stand at its start.
`node_positions` placed them 0.53 m away, at the trailing edge, and `node_velocities` and
`span_rates` gave them its rates. Found while fixing BG-170.

**Root cause.** The arc coordinate of a node at the start of the loop can come back a
rounding error below zero, which modulo the loop's length is its end. `_node_records` read
the run that starts there at that coordinate.

**Fix.** The distance along the run is taken modulo the loop's length, and one within the
merge distance of a whole turn is the run's start.

**Test.** `tests/mesh/test_trailing_edge_bond_fields.py::test_every_node_is_recorded_beside_itself`.

**Status.** Fixed (closes #563).
**Status.** Open (#593).

## BG-201

**Symptom.** One skin triangle of a published wind blade at $h$ = 1 m had no layers, and `t` of
`element_tz` was NaN, so a shell model built on the mesh stopped.

**Root cause.** Where two rows have different partitions, a triangle that closes the step
between them can lie in the plane of the row that has not got its partition. BG-136 took such an
element's place from its nodes; here none of them is on the partition either.

A layer read from a windIO file spans only the part of the span that has its partition, so a `t`
alone is not enough: looked up at the centroid's own `z`, the element is past the end of every layer.

**Fix.** With no node on the partition, `element_tz` takes the closest point on the partition at
the nearest mesh row that has it. Wherever `t` is read on another row than the centroid's, `z` is
that row's too, so a layer or a field is looked up where the partition is.

**Test.** `tests/mesh/test_shell_lines_at_feet.py::test_an_element_past_the_end_of_its_partition_has_a_place_on_it`,
and every skin and web element of the four synthetic blades there has a place and its layer.

**Status.** Fixed (closes #592).

## BG-202

**Symptom.** `shell_mesh` with the layers of a published wind blade's windIO file as sub-partitions,
`mesh_lines="all"` (the default) and $h$ = 1 m, stops with `the skin loop's mesh lines change order or
number`. 0.9.17 stops on the same blade, so it is older than #540.

**Evidence.** Two rows near the root, where the layers' edges run close to the caps' and the webs' own
lines: a layer's edge swaps with a cap's edge (in 0.9.17, with a web's foot).

**Root cause.** Not traced yet. BG-097 is the same message for other lines.

**Fix.** None yet. With `mesh_lines="span"` the mesh is built, and an element takes the layers over it
at their covered share.

**Test.** None yet.

**Status.** Open (#594).

## BG-203

**Symptom.** The shell meshes of the published wind blades at $h$ = 1 m keep a few thin cells each
with a scaled Jacobian below 0.2. The worst are triangles on a spar cap near the tip, thinner than
before #540. The meshes build, every element has its layers and shell models solve on them.

**Root cause.** Not traced yet.

**Fix.** None yet.

**Test.** None yet.

**Status.** Open (#595).

## BG-194

**Symptom.** An `Airfoil` built from the points of a cambered section, as tabulated or with
its depth scaled, had an outline that crossed itself at the leading edge. The vertical
mid-line read from its surfaces jittered there, so a consumer that scales the depth about
that mid-line got a contour with a rough nose.

**Evidence.** Found by comparing section stiffness with an independent finite element
section tool, which could not mesh the outline. On one blade with scaled depths the
outline crossed itself at most stations and left the given points by several per cent
of chord; section stiffness from the walls was off by up to several per cent, most of
it edgewise, and a shell mesh had folded elements at most element sizes. Now no station
crosses and the outline keeps to the given points.

**Affected versions.** v0.7.0 to v0.9.17.

**Root cause.** Two faults, and the outline still crosses with only the first cured.
`Airfoil.__init__` split the surfaces at the point farthest from the trailing edge. On a
thickened cambered section that is not the foremost point, and the points between the
two went to the wrong surface. Then, a cambered section tabulated from $x = 0$ has its
nose cut off: one segment of about 1 % of chord stands between points a few hundredths of
that apart. The cubic spline of `_monotone` rang beside it and turned back in $x$, and
sorting its samples by $x$ interleaved them.

**Fix.** The surfaces are split at the point of smallest $x$. Where the spline turns back
beside a jump in the points' spacing, the samples come from the monotone cubic (PCHIP)
through the same points (R2, Section 3.1). Evenly graded points keep the spline, and the
golden numbers are unchanged.

**Test.** `tests/blade/test_airfoil_nose_split.py`: NACA 4415 tabulated from $x = 0$, at
five depths. Every point is on its own surface to 1e-9, the surfaces do not cross and
stay within 1e-4 of chord of the points, and the mid-line rises steadily over the nose.
All of it fails on the old code and with the split alone.

**Status.** Fixed (closes #589). #584, a blunt leading edge drawn with few points, is a
different contour and is not claimed here.

## BG-209

**Symptom.** The shell mesh of a blade whose spar cap runs a few centimetres past a web's foot has
less cap at a coarse element size than at a fine one: 5.6 % less on a test blade with a 1.28 m cap
and a 72 mm overhang at $h$ = 1 m, the same as the section at $h$ = 0.3 m. Layer extents given on
the cap's partition lose the same share.

**Root cause.** Where a partition's edge is closer to the next mesh line than a tenth of the local
element edge, the mesher puts it on that line (decision 0052, rule 1). The strip between them has
no elements; the elements beside it cover it. An element's wall was its own partition's, whole, and
a layer extent reached only the elements named after its host.

**Fix.** Each skin element has its share of every partition it covers, from the arc positions of its
nodes against the section's partitions (R9.42, `mesh.shell.partition_shares`). It carries each
partition's wall at that share, and `assign_layer_extents` gives it the extents of each partition
at that share. `ShellMesh.partition_shares` records the shares. A mesh in which every element is on
its own partition is unchanged.

**Test.** `tests/mesh/test_shell_partition_shares.py`.

**Status.** Fixed (closes #597).

## BG-211

**Symptom.** In one bay beside a round root, with layers given by layer extents, the spar cap ply of
one side is a few columns round the section from its place: that bay has too little of it and the
bays beside it make it up, so the blade's total is right.

**Root cause.** The cap's edge is on the start of the skin loop at both rows of the bay, where the
section has no trailing-edge closure. `_StationLoop.boundaries` lists the edge between the loop's
last run and its first only where one of them is the closure, so the edge is no mesh line: the two
partitions share their columns, and where the rows' column counts differ the columns slant across
the edge. Two elements named after the skin lay over the cap at one row and took none of its layers.

**Fix.** The shares of BG-209 are measured round the loop's start too, so those elements carry the
cap's wall and layers at their share of it (R9.42). The edge is still no mesh line, and the columns
still slant there; making it one changes the column rules and is left for later.

**Test.** `tests/mesh/test_shell_partition_shares.py::test_an_edge_on_the_loop_start_is_measured_round_the_loop`.

**Status.** Fixed (closes #599).

## BG-214

**Symptom.** A layer extent with `mesh_lines="span"` on a partition that ends at a station (a skin
that webs divide from there on) has the wrong volume in the last bay before that station: the
elements at the layer's side edges carry too much or too little of it where the edges or the mesh
columns slant across the bay.

**Root cause.** The elements of that bay are named after the partition (decision 0018), but the
section on the bay's upper row no longer has it. `assign_layer_extents` read each node on the
partition in the section at the node's own station, so the upper nodes had no position and the
covered share (R9.38) was taken from the lower row alone.

**Fix.** A node whose own row has no such partition is read just inside the element's bay, where the
partition still is (`fields._node_t_in_bay`).

**Test.** `tests/mesh/test_shell_partition_shares.py::test_a_layer_is_measured_on_both_rows_of_the_bay_before_its_partition_ends`.

**Status.** Fixed (closes #600).

## BG-216

**Symptom.** With `sub_partitions` whose span windows end a micrometre apart, the shell mesh has a
bay a micrometre long between two rows: its elements have no area and some fold. Nothing reports it.

**Root cause.** `_partition_mesh` adds every window end to the station list and keeps those that
differ after rounding to 1e-9 m. `stations._share_rows` joins only observed events (web ends and
closure contacts found by bisection); an authored end is a row exactly (decision 0052, rule 3).

**Fix.** `stations._window_rows` places the window ends root to tip: an end closer than
`Tolerances.mesh_line` times the target edge to a row already there (a station, a rib, an end placed
before it) stands on that row, with a `clamp` event that gives the distance (decision 0052, rule 3;
R9.26). The mesher keeps the row of each end, so a band's lines begin and end on it.

**Regression test.** `tests/mesh/test_shell_event_rows.py::test_window_ends_a_hair_apart_stand_on_one_row_and_say_so`
and `::test_a_mesh_with_window_ends_a_hair_apart_has_one_row_there`.

**Status.** Fixed (#625, closes #601).

## BG-218

**Symptom.** On the layout 5C-CN-PA-0R at $h$ = 0.12 m two quads have an edge of 0.182 m, against
the sizing contract's longest edge of $1.5\,h$ = 0.18 m. They are in the skin beside the
trailing-edge closure on each side, in the bay where the fifth web ends.

**Root cause.** As first logged, the count's slack (`_COUNT_SLACK`) on a one-column panel: that was
wrong. No segment is wider than its count allows at any row. The edge is a slanted one: in that bay
the closure's edge on the skin moved 0.12 m round the section between two rows 0.11 m apart: at the
row where the web ends the line was put on the web's foot, which it is near on that row only, and the
quads beside the moving line leaned with it.

**Fix.** `_ends_on_feet` puts a line on a foot only where it is near it from both sides along the
span (with `_collapse_closure`, the changes that cured the 80 mm cases of the four- and five-web
layouts). The bay is plain quads, its longest edge 0.116 m. Over the catalogue of 360 cases no case
passes the longest edge; the largest is 1.49 times $h$.

**Regression test.** `tests/mesh/test_shell_sizing_contract.py::test_the_contract_holds_where_the_closure_narrows_as_the_aft_web_ends`.

**Status.** Fixed (#625, closes #602).

## BG-219

**Symptom.** `blade_from_windio(doc, cap_id="between_webs")` on a file that names no spar cap and
whose materials are all isotropic returned a blade with 5 mm placeholder caps and no cap windows,
and said nothing. The default reading warns in the same situation (BG-208).

**Root cause.** The spar box rule takes a cap to be a layer of a unidirectional material
(orthotropic, $E_1 \ge 2 E_2$) on a box between two webs. With none it returns no cap, which is
right; the reader then fell back to the placeholder gauge silently.

**Fix.** The reader warns (`UserWarning`) that no cap was found, why, and how to name the caps with
`cap_id=[...]`. A warning and not an error, as for the default reading: a blade with webs and no
spar cap is a blade a file may describe. Test:
`tests/blade/test_windio_spar_box.py::test_no_cap_found_between_the_webs_warns`.

**Status.** Fixed (#608; issue #603).

## BG-226

**Symptom.** A trailing-edge band given as a width in metres from arc 0 (an anchor whose
`width.defines` is `end_nd_arc` and whose start is the trailing edge), read with
`arc_convention="with_base"`, ended half the base too early: on a synthetic blade with a 2 m
chord, a base 0.15 chord high and a 0.2 m band, the band ended at arc 0.0431 where the
file's own table, and the corner reading, give 0.0754. The pressure band likewise. Files that
give both a table and a width agree with the corner reading, not the old one.

**Root cause.** Under `"with_base"` arc 0 and arc 1 are the middle of a blunt base
(decision 0033), and `resolve_arc_widths` added `width / L` to arc 0. A width is metres of
surface from the trailing-edge corner: WISDEM's trailing-edge bands (`build_layer` 4 and 5)
measure it from the first and last aerofoil point, which are the corners, on an arc that has
no base. The windIO schema does not say where a width starts. A second fault followed: the
convention detection took a width that defines one arc as a measure of the arc length, so a
trailing-edge band, whose other table may be a placeholder (BG-139), could swing the
decision.

**Fix.** Where the other arc lies on the base, the width starts at that side's corner (the
end of the base's half, read from the section's own loop, so a listed base whose halves
differ is right too). A zero width still places nothing. `detect_arc_convention` counts only
anchors whose width defines both arcs. `"surface"` and sharp trailing edges are unchanged.
Tests: `tests/blade/test_windio_layers.py::test_a_width_beside_a_blunt_trailing_edge_starts_at_its_corner`,
`::test_a_width_that_defines_one_arc_is_not_evidence_of_the_arc_convention`.

**Status.** Fixed.

## BG-227

**Symptom.** A windIO layer whose thickness table runs from 20 to 80 % span was placed from
the root to the tip at its end values (`LayerExtent.z_range` (0, 10) on a 10 m blade where
(2, 8) is right). The tip rib's default gauge counted a skin layer that ends before the tip.

**Root cause.** `windio_layer_extents` and `_layer_thickness_at_z` read a layer's thickness
with `np.interp`, which holds the end values outside the table. windIO gives a layer only over
its own grid; WISDEM reads it with `PchipInterpolator(..., extrapolate=False)` and zeros past
the ends, and the kernel's own gauges (`_sum_tables`, BG-181) and `_layer_thickness_at` already
do.

**Fix.** Both read zero past the ends of the layer's own table. A table of one value has no
ends and holds along the whole span. Tests:
`tests/blade/test_windio_layers.py::test_a_layer_is_not_there_past_the_ends_of_its_thickness_table`,
`::test_a_rib_without_a_thickness_takes_only_the_skin_layers_at_the_tip`.

**Status.** Fixed.

## BG-220

**Symptom.** `section_solid_mesh(cut, order=2)` with cores returned a mesh in which a few
triangles of one core had a zero or negative Jacobian at a Gauss point, and raised
nothing. The walls were sound. Seen on a handful of stations of published blades; no layout
of the catalogue shows it (#605).

**Root cause.** Two kinds of triangle in a core's fill lie flat against the cell's boundary,
and nothing checked the elements of a section solid mesh.

1. Boundary vertices in one line, along a straight web face, give Delaunay triangles of no
   area on that line, on top of the real triangles. `triangulate_ring` left out a triangle
   whose doubled area was under `1e-16` m2, an absolute size: a large triangle with an area
   of round-off is above it and was kept.
2. Where two walls meet at a core's corner a little more than the merge length apart, the triangle on the wall edge beside the gap is a needle no higher than
   the bow of the edge's mid-side node. The curved side folds it.

**Fix.** `triangulate_ring` also leaves out a triangle whose doubled area is under 64
round-offs of its longest side squared. `_Mesher._straighten_under` makes straight a curved
wall edge that turns the core triangle on it inside out, the edge that bows most first, as a
`clamp` event with the distance the mid-side node moved (R14, Section 3.1). And
`section_solid_mesh` refuses a mesh with an element inside out at a Gauss point (R14, Limit 11).

**Test.** `tests/test_delaunay.py::test_a_triangle_with_no_area_for_its_size_is_left_out_bg220`,
`tests/mesh/test_section_solid_mesh.py::test_a_curved_wall_edge_that_folds_the_needle_on_it_is_made_straight_bg220`,
`::test_a_mesh_with_an_element_inside_out_is_refused_bg220`.

**Status.** Fixed (closes #605).

## BG-222

**Symptom.** `section_solid_mesh(cut, order=2)` with cores returned a mesh with a thin slit
beside the trailing-edge closure: over a short length a core's boundary and the skin's inner
face do not share their edges, and a gap a small fraction of the element size high stands
between them. The closure element beside it has one corner slightly folded, with positive
Jacobians at its Gauss points, so the check of BG-220 passes it. Nothing is raised. Seen on
one section of a published blade; no layout of the catalogue shows it (#613).

**Root cause.** Not traced. The mesher checks region areas (R14, Limit 10) and each element's
Gauss points (Limit 11); it does not check that every edge inside the section is used by two
elements, or an element's corners.

**Status.** Open (#613).

## BG-229

**Symptom.** `section_solid_mesh` with `rows_per_layer=2` or `3` refused many box spars whose
caps end at the webs' mid-lines: "75 elements of the section solid mesh are inside out", all
in a web, with Jacobians of the order of -1e-19. On a NACA 0024 box spar with 3 mm skins,
8 mm caps and a 2 mm web of four plies, the first ply varied by up to 0.1 mm, none of 41
sections was refused with one row a ply, 18 with two and 23 with three. Before the check of
BG-220 the same meshes were returned, with web elements of no width and no error. Found by a
consumer moving its section tests onto this mesh (#620).

**Root cause.** Under a thick wall the column of a web's junction with the loop passes
beside the web's mid-line (BG-121), here 0.2 mm from it. In `_Mesher._webs` the junction is
a row line of the web: the mid-line where the web has a row line there, else a line of its
own through the junction's column. Two cases were not seen. (1) The junction's own line
stood within the merge distance of one of the web's row lines (16 um, with two rows a ply and
a first ply 20 um thin): the two lines' feet are then one column of the loop, and the row
between them has no width at the foot. (2) The web has a row line on its mid-line and another
between the mid-line and the junction's column (three rows a ply): the mid-line's foot was
put on the junction's column, past the foot of the line beside it, and the two crossed.
Row lines equal to rounding were not the cause: they are dropped where they are equal.

**Fix.** A junction's line within the merge distance of one of the web's own, or with its
foot on the loop within that distance of the other's foot, is that line: the two are meshed
once and the web keeps its count of lines. (The feet can be nearer than the lines: with a
first ply 10 um thin the lines stand 21 um apart and their feet within 20 um.) The mid-line's foot goes onto
the junction's column only while no other row line stands between the two or within the
merge distance past it, by its place or by its foot; else the junction has its own line. Sections that built before are
unchanged.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_webs_junction_line_beside_one_of_its_row_lines_leaves_no_row_without_width_bg229`.

**Status.** Fixed (#621).

## BG-232

**Symptom.** `mesh.section_solid_mesh(extents=)` takes layers with a fibre rule
(`LayerExtent.fibre`) and reports no angle for them, with no warning. `ShellMesh.layer_angles`
and `CutLayerAssignment.layer_angles` do report it (decision 0051), so a solid section and a
shell model of one blade can have different fibres: a reader of the solid mesh has only the
laminate's own angle. Found by a consumer whose section analysis reads this mesh. On a
NACA 0024 box spar (`2D-F-LC-0R`, 1 m chord) with 8 mm caps on a rule 30 degrees off the
span and a laminate at 0 degrees, it reported an axial stiffness 2.7 times and a flapwise
bending stiffness 3.3 times those with the rule applied.

**Root cause.** Not a fault of a formula: the section solid mesh was built before fibre rules
and was never given the field. `mesh/solid/` has no call of `blade.fibre_rules.fibre_rule_angles`;
`SectionSolidMesh.fibre_directions` turns an angle the caller already has.

**Fix.** Intended: a fibre angle per wall element, in radians in the element's own wall
frame, NaN where the layer has no rule, from `fibre_rule_angles` at the element's place on its
layer's host; a stated owner for the angle in the trailing-edge bond and in a column where
the stack changes; the angle agreeing with the section cut's at the same places. Until then a
reader takes the angle from `CutLayerAssignment.layer_angles` of the same cut.

**Status.** Open.

## BG-224

**Symptom.** With `sub_partitions` that have span windows, a window end between two regular rows
cuts a bay in two after the rows are placed. The shorter piece can be between 0.1 and 0.5 times the
target edge while the bays beside it keep their length, so neighbouring bays differ by several times,
against the 2 to 1 of decision 0052, rule 4. On blades with many layer extents there are a handful to
a few tens of such bays; none of their elements is folded and none has a scaled Jacobian under 0.2.
No such bay stands beside a rib, which is placed before the regular rows.

**Root cause.** `_partition_mesh` calls `mesh_stations` without the bands and adds the window ends
afterwards (`stations._window_rows`), so `stations._fill_gaps` never grades the rows beside them.

**Fix.** The window ends are rows before the regular rows are filled in
(`stations._rows_with_windows`, `_graded_stations`): they are anchors of `_fill_gaps` beside the
loft's stations, the ribs and the observed events, so the bays beside them are graded 2 to 1 as
beside any other event. A window end within reach of a row still stands on it (BG-216).

**Test.** `tests/mesh/test_shell_event_rows.py::test_a_window_end_between_two_rows_has_graded_bays_beside_it`.

**Status.** Fixed (#625, closes #612).

## BG-234

**Symptom.** Where a layer's span window ended between two regular rows, the row at the end stood a
fraction of the target edge from its neighbour (BG-224). On a blade whose outline steps sideways at
such an end (a skin thickness step moves the trailing edge's meeting line), the whole step was
resolved inside that short bay: every skin quad of the bay was sheared, with corners tens of degrees
off square, and neighbouring elements differed in area by an order of magnitude. A mesh near a tip
with several ply ends was not smooth.

**Root cause.** That of BG-224: the window ends were added after the regular rows, so a bay that
carries a change of outline could be far shorter than the change is wide.

**Fix.** With BG-224: the window ends are rows before the regular rows are filled in.

**Test.** The test of BG-224.

**Status.** Fixed (#625, closes #622).

## BG-236

**Symptom.** The chordwise edge size followed each row's own section (the sagitta rule and the
grading round the ring), with nothing tying one row's size to the next. Where the curvature of a
part of the outline falls below the rule's floor between two rows (a trailing-edge panel that
flattens along the span), the refinement was on one row and gone on the next: the panel's column
count dropped by several in one bay, and that bay's quads were skewed by up to about 45 degrees off
square across the whole panel.

**Root cause.** The size field was graded round the ring (R9.6) but not along the span.

**Fix.** The edge a row asks for is capped by its neighbours' edge plus the grading times the span
between them (`partition_mesh._grade_edges_along_span`, `_StationLoop.cap_along_span`), so a
refinement fades over several bays. A change of count that then falls in a bay shorter than three
quarters of the segment's edge, where the transition pattern is flat, is made in the first longer
bay on the side of the smaller count (`_change_in_long_bays`).

**Test.** `tests/mesh/test_shell_event_rows.py::test_the_edge_size_grows_along_the_span_no_faster_than_the_grading`
and `::test_a_change_of_count_is_moved_out_of_a_bay_too_short_for_its_pattern`.

**Status.** Fixed (#625, closes #623).

## BG-239

**Symptom.** A layer extent hosted on a spar cap did not reach the cap's shell elements at the
stations where a web's foot falls inside the cap. The mesher's section graph splits the cap's
partition there into pieces named `<cap>:<piece>`, and the elements of the pieces kept the default
wall layers and none of the extents: a consumer that binds plies to the extents found cap elements
without plies. On a blade whose cap end crosses a web's foot near the root it is one bay of
elements.

**Root cause.** `assign_layer_extents` matched an extent's host to the element's partition by its
exact name, and so did the section's layer report (`blade/cut_layers.py`).

**Fix.** A layer hosted on a region covers the region's pieces (`blade.hosts.piece_map`,
`extents_on`, R9.43): the piece's `t` is mapped onto the region's by the pieces' arc lengths at the
station, so a partial range, and one that crosses from one piece to the next, covers the right
part, at the covered share of the elements an edge crosses. A layer given on a piece itself stands
for that layer there, so it is not counted twice. No mesh changes.

**Test.** `tests/blade/test_host_pieces.py`.

**Status.** Fixed (#627, closes #626).

## BG-225

**Symptom.** With GEOS 3.12.1, the system library of Ubuntu 24.04, `SectionCut.solid_regions`
returned one leading-edge skin region of twice its area and none for the other, on one cut of a
two-station NACA 0024 blade (`z` = 1.5 m exactly; a tenth of a millimetre either side was right).
`section_solid_mesh` raised on its region area check; before that check the mesh and the regions
disagreed without a word. With GEOS 3.11, 3.13 and 3.14.1 (the Shapely 2.2.0 wheel, which the
repository's tests loaded) the cut was right. A consumer's test found it.

**Root cause.** The regions take a spar cap out of each wall piece that does not hold it with a
polygon difference. For this cut the skin piece and the cap touch along an edge, and GEOS 3.12.1
returns an empty polygon for the difference, and an intersection of $1.9\times10^{-5}$ m$^2$
where the two share none. Both inputs are valid and GEOS reports no error; inputs one unit in
the last place away give the right result, and so does the same call on a precision grid. The
emptied piece went to the nearest wall as left-over material, so the tiling still added up.
Nothing checked an overlay's result, nothing checked that every wall of the graph has a region,
and the tests ran on one GEOS version.

**Second form.** On the same GEOS a sandwich core of a published blade kept a strip of the spar
cap beside it, so both regions counted the strip. No overlay was wrong there. The core's ring
runs two whiskers of no width round the cap's pocket (along the skin and down a web face), and
on GEOS 3.12.1 its vertices fell so that the ring crossed itself at round-off once moved to the
blade frame. `ensure_polygon` repaired it with GEOS's default `MakeValid`, which rebuilds the
polygons from the noded linework and so filled the pocket: the repair added the cap's strip to
the core, on any GEOS given those vertices. The repair recorded the area before and after, and
nothing compared them; nothing checked that the regions do not overlap.

**Third form.** The check on the regions then found a catalogue section where GEOS 3.12.1 and
3.14.1 alike return the whole web as the intersection of a web and the core beside it, and
nothing as the difference. The two share one edge, with one end a unit in the last place apart.
Wrong together, the two results add up to the web, so the area identity holds; one union of all
the regions came back short of the web as well. The regions themselves were right there.

**Fourth form, in the golden numbers.** With the checks in, nine catalogue sections (the aft
core of three layouts with a central box) moved by $1.7\times10^{-6}$ m$^2$, $2.8\times10^{-4}$
of that core. GEOS 3.14.1 drops a sliver from the core's intersection with its chord band, a box
$10^9$ m long: the intersection and the difference miss that much of the operand. A clip of the
same polygon by the band's edge, written out by hand, agrees with the redone result to
$10^{-11}$, so the stored golden numbers were the wrong ones and are updated.

**Fix.** Every difference and intersection through the GEOS binding is checked by its area
identity, $A(a \setminus b) + A(a \cap b) = A(a)$, to the coincidence tolerance
(`geos.lib.OVERLAY_AREA_RTOL`). One that fails is redone with snap rounding on a grid of
$10^{-12}$ of the first operand's boundary length (`OVERLAY_REDO_GRID`) and recorded as a `clamp`
event; one that still fails raises. Beside the identity, an inner point of every part of the
intersection must lie in both operands and of every part of the difference in the first alone
(GEOS's point on surface and point location, not the overlay's code), which catches the two
being wrong together. `solid_regions` raises when a wall of the shell graph longer
than the bands' reach has no region. `geos.lib.make_valid` compares the repaired area with the
input's, and where they differ repairs ring by ring instead (GEOS's structure method), which
keeps each ring's own inside, with a `clamp` event; a ring that truly crosses itself keeps the
default repair. `solid_regions` then checks the whole section: the regions' areas must sum to
the area of their union (the sum less what each pair shares, by the checked intersection, since
a union has no identity to check it by), and to the area of the chord-frame constructive polygons they are cut
from (the ring formula, with no overlay of the regions in between), both to
`REGION_TILING_RTOL`, and it raises otherwise. The library search order is now the same on
every platform (`GEOS_LIBRARY_PATH`, conda, the Shapely wheel, the system loader last), and a
`GEOS_LIBRARY_PATH` that cannot be loaded is an error. A CI job runs the geometry tests of the fast tier on the
distribution's GEOS. Tests: `tests/geos/test_checked_overlay.py` (the pair of polygons, the redo
and its event, the cut and its mesh, the missing wall, a synthetic core with whiskers round a
cap's pocket, overlapping and short regions, the load order).

**Status.** Fixed (#610, #617).

## BG-230

**Symptom.** `shell_mesh` raised `AttributeError: 'tuple' object has no attribute 'sides'` on any
blade made with `BladeGeometry.from_section`. Release 0.9.18 meshed the same blade. A consumer
found it on main, before any release held the fault.

**Root cause.** The fix of BG-184 gave the loft's interpolation each side's own samples, as an
attribute `sides` on the tuple `interpolate_many` returns, and the shell mesher's leading- and
trailing-edge points read that attribute. Two branches of `interpolate_many` still returned a
plain tuple: the loft of a blade from sampled sections, and an empty list of heights. No test
shell-meshed a blade from sampled sections.

**Fix.** Both branches return the same record as a station loft (`ManySurfaces`), with both
sides on the shared `x`, so a reader of `sides` has one case. Test:
`tests/test_section_callable.py::test_a_blade_from_sampled_sections_meshes_and_cuts` (a shell mesh
and a section's regions, with and without webs).

**Status.** Fixed (#617).

## BG-240

**Symptom.** In a bay of the shell mesh where the layout changes along the span (a web ends and
the spar caps are laid anew), the skin elements keep the partition they have at the bay's root row
over the whole bay. Where a cap narrows quickly or ends inside that bay, the area of cap the
elements carry is not the cap's area there. On gallery layout `3C-F-LE-0R` at `h=0.12` the cap
narrows from 0.34 m to 0.27 m of the loop across the bay from 7.05 m to 7.17 m, and the mesh
carries 21 % more cap area in that bay than the section has (eight cuts per bay); the bays away
from the layout's changes are within 2 %. Nothing is raised or reported. Layouts whose webs drop
out along the span have such bays; a blade with one layout from root to tip has none. Present in
0.9.18.

**Root cause.** An element of a bay where the partitions change is not measured by
`mesh.shell.partition_shares` (R9.42): it is wholly its own partition's, and its partition is the
root row's.

**Fix.** `partition_shares` measures every skin element of a bay whose two rows do not have the same
partitions at eight levels of the bay, on the layout it stands on (R9 Section 3.23). The gallery bay carries its caps within 2 %.
Layers are measured the same way in such a bay, on every host. Where a web starts or ends between two
mesh rows, the skin panels beside the caps could lose part of their layers in that one bay of the shell
mesh, or take too much of one: a panel can keep its name there and not its edges. So could a cap that
splits into pieces or joins again there. Section cuts are right.

**Affected versions.** 0.9.18 and 0.9.19. Up to 0.9.17 no element's shares were measured: every
element took the wall of one partition.

**Tests.** `tests/mesh/test_shell_share_levels.py`: caps and every layer on every host against sections
through the bay (numerics). `tests/blade/test_host_pieces.py`:
`test_a_layer_on_part_of_the_cap_covers_that_part_of_the_section` (numerics) and
`test_a_layer_on_the_whole_cap_is_on_every_element_at_its_share_of_the_cap` (equations). The first of
those two counted only the elements named after the cap's pieces before, which do not hold the whole cap
in such a bay; it now counts every element against cuts of the bay, with the same tolerance.

**Why the tests missed it.** They checked shares and layers on blades with one layout from root to tip,
or on the pieces' own elements. None compared a bay's caps or layers with the section's where the layout
changes.

**Status.** Fixed (#662, closes #628).

## BG-241

**Symptom.** On a gallery blade with a cap pad at each web (`3C-F-LE-0R`, 12 m), the section's
cap runs changed between two caps and four within millimetres of span between 9.6 m and
9.85 m: the pad at the aft web came back for a millimetre or two at a time, a few micrometres
thick. A shell mesh took whichever state its row met (#629).

**Root cause.** In `section/assembly/cap_feasibility.py`. Where less than half a pad's band has
room for the caps, the heights are scaled to fit the whole band, (R10.11), which holds only when
every sample of the band has room. The code took the smallest allowance over the samples that
found a cavity and left out those that found none. Once the band reaches past the end of the
cavity, the smallest allowance left is that of the last sample inside it, near zero and above or
below it as the samples move along the blade: above, the pad was scaled to it; below, the pad ran
out. With the fault of BG-244 the same sample set the height of every cap of the section, so on
the catalogue's gallery blades the caps' material changed by up to two hundredfold between cuts
0.1 m apart.

**Fix.** A sample with no cavity has no room, as R10 Section 3.8 states: (R10.11) is not applied,
the pad keeps its heights on the part of the band with room (R10.9), and it runs out where its
centre has none (R10.12). One test of the run-out gate rested on the old scaling (a pad 0.3 chord
wide at 0.85 chord was expected to run out) and is restated with a pad that is thinned inside the
cavity. No golden number moves. Tests:
`tests/section/test_spar_cap_runout.py::test_a_band_past_the_end_of_the_cavity_is_trimmed_not_thinned_bg241`,
`tests/blade/test_per_web_pads_along_span.py::test_a_pad_that_has_run_out_stays_out_along_the_span_bg241`.

A pad whose band lies wholly inside the cavity is still thinned towards nothing as its end nears
the place where the allowance is zero, and returns at its full height, trimmed, once the band
passes it, if its centre has room. That step is the rule's own, (R10.11) against (R10.9), and it
stays.

**Affected versions.** 0.9.0 and 0.9.19 both have the faulty lines, so probably all between. Earlier
versions not checked.

**Why the tests missed it.** The golden sections hold one station of each layout, with the webs at
fractions of the local chord, where no pad's band passes the end of the cavity. No test followed a
pad along the span. The second test above does, at closely spaced cuts (a numerics check). The
other scaling in the same file, to the central half of a band, counts a sample with no cavity as
no room and does not have the fault.

**Status.** Fixed (#629, #703).

## BG-242

**Symptom.** A layer's span window that ends within a tenth of an element edge of a mesh row that
must be there stands on that row (BG-216), and the elements of the bay it lies in take the layer at
the share of their span the window covers (BG-243). Where the blade's own wall steps at the same
end, `ShellMesh.thickness` of those elements was still the wall at the element's owning row, whole,
so the wall and the sum of the layers differed by up to the step on that ring of elements. On gallery
layout `2D-F-PA-3R` (a rib at 6 m) with a skin one ply thicker inboard of an end 10 mm past the rib
or 10 mm before it, and that ply on every skin host, the two disagree on the ring of skin elements
beside the rib at `h=0.4`; with the end on the rib they agree.

**Root cause.** An element takes its wall from the section at its owning row. Nothing told the wall
that a window's end lies inside the element.

**Fix.** The wall follows the same covered share as the layers (R9.46,
`mesh.shell.span_walls.with_span_shared_walls`): the element's thickness, eccentricity and layer
thicknesses move by the step of its partition's wall across the end, times the share of its span on
the far side of the end from its owning row, with the 1 % floor of the layers. A wall with no step
at the end is not changed. An end past a row by less than a section cut's step is covered too.

**Test.** `tests/mesh/test_shell_span_window_shares.py`.

**Status.** Fixed (#637, closes #633).

## BG-245

**Symptom.** Where a wall's thickness steps at the end of a layer's span window, the mesher puts a
row on the end and the elements outboard of it should have the thinner wall. When the end's span
position rounds down in the ninth decimal, the skin elements of the bay outboard of the row took
`ShellMesh.thickness` from just inboard of the step, while their layers from
`assign_layer_extents` were right. On a made-up blade (NACA 2424, chord 0.3 m, layout `0A-LC-0R`,
skin 2 mm inboard of the end and 1 mm outboard, two 1 mm plies of which one ends there, `h=0.05`)
24 skin elements disagree for an end at 0.5000000003 m and none for one at 0.5000000007 m.

**Root cause.** A section is cut at `z` rounded to nine decimals (`LoftGeometry._cut_key`). The row
stood at the end's own position and its cut was the one at the rounded position, up to half a
nanometre inboard, where the wall is still the thicker one. An element takes its wall from the cut
of the row at its bay's root.

**Fix.** The row of a window's end stands on the section cut at or just outboard of the end
(`mesh.shell.stations._cut_row`), less than a nanometre from it, so the row's cut is the wall of the
bay that starts there. The end is then within round-off of the row.

**Test.** `tests/mesh/test_shell_cut_rows.py`.

**Status.** Fixed (#637, closes #632).

## BG-243

**Symptom.** A layer extent whose span window ends or starts a few millimetres from a mesh row
that must be there (a rib, another window's end) gets no row of its own at a coarse element size:
the mesher puts the end on that row and reports it (BG-216). `assign_layer_extents` then flagged
the whole ring of elements in the bay beside the row as straddling and gave them none of the
layer, so a consumer that refuses straddling elements refused the mesh. On gallery layout
`2D-F-PA-3R` (a rib at 6 m) with a ply on every skin host ending at 6.003 m, 31 skin elements
straddle at `h=0.12` and 25 at `h=0.2`; at a size fine enough for the end's own row there are none.

**Root cause.** The straddle test and the coverage allowed for a layer edge whose mesh line
stands a little off it across the chord (R9.36, R9.38) and had no such allowance along the span.

**Fix.** A window end that shares a mesh row is carried at its covered share (R9.45): the elements
of the bay it lies in take the layer at the share of their span the window covers, with the 1 %
floor of the chordwise rule, and are not straddling. The layer's volume is kept, for an end just
before the row or just past it and for a start as for an end. No mesh changes.

**Test.** `tests/mesh/test_shell_span_window_shares.py`.

**Status.** Fixed (#637, closes #631).

## BG-228

**Symptom.** On a blade with a sharp trailing edge at the tip, the tip closure has one triangle with
a low scaled Jacobian (under 0.2 on one published blade at a coarse size), its three nodes all on the
closure's boundary. A consumer's count of thin cells reports it as a fault of the mesh.

**Root cause.** The triangle is the ear at the trailing-edge corner of the tip outline. The closure
uses the skin's nodes on the tip row as they are, so the two boundary edges at that corner are two
sides of one triangle whatever the mesher does: the best triangulation of that boundary, found
exactly over all triangulations, has this ear. It is thin because the corner is sharp, and thinner
where the skin's two edges at the corner are unequal. `mesh.fill.triangulate_ring` cannot improve
it; the judgement was wrong, not the mesh.

**Fix.** An ear is judged against what its corner allows (R9.44): `mesh.quality.ear_quality` reports
each ear's corner angle, the ratio of its two boundary edges, its scaled Jacobian, the scaled
Jacobian of the triangle with the same corner and equal edges, and the ratio of the two. Unequal
edges stay visible in that ratio. No mesh changes. Like-length skin edges at a sharp trailing edge on
a row with a closure would raise the ratio; that is left in the issue as the cure if a consumer
needs it.

**Test.** `tests/mesh/test_ear_quality.py`.

**Status.** Fixed (#637, closes #616).

## BG-246

**Symptom.** `section_solid_mesh` refused sections whose blunt trailing-edge base is about as
high as a skin is thick, with `trailing_edge="pinch"` and with `"medial"`: "N elements of the
section solid mesh are inside out", or the region area check. On unit-chord NACA thickness forms
with a base (layout `2D-F-LC-0R`, 20 mm elements, three sub-layers a skin) a 24 % section with a
3 mm base and 3 mm skins, a 12 % one with 3 mm and 2 mm, and bonded ones with 3 mm and 2 mm or
6 mm and 6 mm were refused. Sections that did build could be wrong with no error: a pinched edge
left a triangle beside the base out, a bond on a slender wedge had more than twice its area, and
the section's own regions gave a strip of one trailing skin to the other (77 mm2 of 1050 with a
6 mm base and 2 mm skins). Of 132 such meshes (two trailing edges, three aerofoils, bases of 0 to
3 skins, two element sizes) 103 built and 39 had the section's areas. Found by a consumer (#641).

**Root cause.** Where the base is lower than two walls are thick the two skins close on each
other before the base, and three places did not follow the outline there. (1) In
`blade.solid_regions` a column through the joint of two runs' mid-lines parts their regions. For
a base of one to two skins one mid-line turns a short edge into the base, and the column through
that joint lies along the wall: its box, as long as the caps' reach, cut a strip off the skin and
left it to the other. (2) The mesh's wedge at a pinched edge closed onto one vertex of the
outline, one corner of the base (R14 Limit 9). The triangle to the other corner was left out, and
with sub-layers a quadratic edge beside it folded. (3) With a bond the wedge's tip was the mitre
point of the loop's corner, where the two outer lines would meet: beyond a base, so the end
columns crossed, and on a slender wedge the bond's elements ran on past the base.

**Fix.** The base is read from the outline (`mesh.solid.blunt.base_face`): its two corners, the
centre of the last disc inside the section and the point where that disc touches the base. The
wedge's paired columns stop at that centre, where the outline's medial axis forks, and the last
pair runs to the base's two corners; the wedge starts where each side first has its whole stack,
however slender it is (R14 Section 3.3). The base's elements take the region the section gives
them. In the regions a run's end edge shorter than its wall that turns into the next gets no
column, and the two skins are parted by the medial axis of the two parts of the outline
(`_nearer_side`); a column's box cuts only the material joined to its own joint. All 132 meshes
build and 126 have the section's areas within 0.7 mm2; the other six are within 2.1 mm2 (R14
Limit 9). No stored reference value moves. The layered solid keeps the old closing (R14 Limit 9).
On GEOS 3.12.1 the overlay left the two parts of one trailing skin with an end of their shared
edge 2e-11 m apart, so the region had its right area but came back in two parts; 3.14.1 gave one.
Two parts of one region that share an edge within the coincidence tolerance are now joined on it
(`_rejoined`).

**Test.** `tests/mesh/test_solid_blunt_base.py`.

**Status.** Fixed (#643, closes #641).

## BG-248

**Symptom.** `section_solid_mesh` built some sections with the rear web short of its area and no
error: 181 mm2 where the section has 237, on a unit-chord NACA 0012 thickness form with a 30 mm
base, 2 mm skins and webs, 8 mm caps and a pinched trailing edge at 20 mm elements; with a 40 mm
base it was right. The web's edge on the cap's side leaned from the cap's end face at one foot
to the web's mid-line at the other. The area check allows three elements of the thinnest wall
and let it through. Found by a consumer (#642).

**Root cause.** The skin loop starts at the rear web's foot on the suction side, where the
suction cap ends, and the web's first row line stands on the cap's end face 1 mm before the
start. `_Loop.at(a, side)` reads a position on the run after a run end when `side` is +1. A
position a round-off short of the loop's length is the loop's start, and its run is the first;
its place on that run was then taken from the position itself, which is past the run's end, so
the point returned was the first run's far end. The wall's inner face jumped at that position,
the search for the foot of the web's line found the jump, and the foot was put on the loop's
start. Whether a search lands on that position depends on the section's size to the last bit.

**Fix.** A position past the first run's end that is read on the first run is taken one loop
length back, as one before the last run's start is taken one forward.

**Test.** `tests/mesh/test_section_solid_mesh.py::test_a_web_at_the_loops_start_keeps_its_width_beside_a_caps_end_face_bg248`.

**Status.** Fixed (#643, closes #642).

## BG-250

**Symptom.** With `trailing_edge="medial"` on an aerofoil with a cusped trailing edge,
`section_solid_mesh` built the trailing-edge bond short of its area with no error: 29.9 mm2 where
the section has 37.4, on a unit-chord aerofoil with the NACA 0018 thickness form times
$1 - x^6$ on a 4 % parabolic camber line with 3 mm skins. The walls' total was short by the same
amount, so the mesh did not fill the outline. Found on the tip station of a published blade,
where the section is a few elements long (#644).

**Root cause.** A bond's elements ran straight from the two skins' ends to the mitre point of the
loop's corner, the point where the skins' outer lines would meet if they were straight. On a cusp
the outline closes more slowly than that and runs on past the point, bent by the camber. A
pinched edge already ended on the outline's own tip, with columns along its tail; a bond had
none.

**Fix.** A bond ends on the outline's own tip where that lies past the mitre point, and on the
base where the cusp is cut off (the base is looked for at the outline's end, not within a few
stacks of the loop's corner). Its tail has columns no more than a skin's stack apart, each the
outline's two crossings of the line across the tail, so both sides follow the outline (R14
Section 3.3). The tail's nodes are the bond's and are on no run, as the bond's other nodes.
**The bond of every bonded section has more elements; its area changes only where the outline
is not straight there.**

**Test.** `tests/mesh/test_solid_blunt_base.py::test_a_bond_follows_a_cusped_trailing_edge_to_its_tip_bg250`.

**Why the tests missed it.** The bonded sections in the tests had straight sides at the trailing edge,
and the area check allows a thin region three wall elements.

**The same fault elsewhere.** A pinched edge ended on the outline's tip already. The layered solid
closes its own way and is not changed.

**Caught now by** the test below, against the section's own regions (numerics).

**Affects.** 0.9.19 and earlier: the bond's area, so the section's stiffness and mass, by up to a fifth
of the bond.

**Status.** Fixed (#656, closes #644).

## BG-251

**Symptom.** After BG-246, sections 30 to 50 % thick with a blunt base 0.8 to 1.2 skins high are
still refused by `section_solid_mesh` or built with a region off by up to 0.5 %. Of eleven such
unit-chord sections (NACA thickness forms with a base, layout `2D-F-LC-0R`, 20 mm elements) three
bonded ones were refused and eight were 5 to 51 mm2 off a region. Found by a consumer.

**Root cause.** Two causes at the trailing edge. (A) On a pinched edge with a base about one skin
high, both corners of the base are nearest the same skin's mid-line, since the two mid-lines
cross right at one corner. `mesh.solid.blunt.wedge_on_base` looked for the loop's corner between
the two corners' feet, found none and dropped the wedge on the base, so the edge closed onto one
corner as before BG-246. (B) A short, wide wedge is not recognised as a wedge at all: it is
looked for in samples 2 mm apart along the mid-line, and only where the two walls face each
other within 60 degrees (BG-190). Its base is then meshed as two square corners, which fails
where the base is lower than two walls.

**Fix.** (A) Each side of the wedge starts at the loop's corner where the base's corner projects
past it. This cures the pinched cases at 30 and 40 % and two of the four at 50 %.
(B) Where the samples show no wedge with a corner of the loop in it, `_Mesher._wedge_from_outline`
looks for the base on the outline beside the loop's run ends and takes the wedge from it, if the
last disc on the base is no wider than a wall; where it is wider a hollow reaches the base and
there is no wedge. Where the samples were thin only across a closure that is a run of the loop,
the closure stays a wall of its own. An element beside the base that spans a short closure's end
takes the name of the region that holds its middle; it took the run of its middle station, which
put up to 16 mm2 of a skin under the closure's name with the walls' sum right.
Of 112 sections 24 to 50 % thick with a base 1 to 2 skins high, bonded and pinched, 103 matched
the section before (B) and 110 do after it. (C) The other two, 50 % thick with a base 1.1 and
1.2 skins high, were up to 3.3 mm2 off a region: a skin there ends with the base's mid-line, or
half of it under a bond, and the loop's curve rounded off the corner before that short edge.
`mesh.solid.blunt.base_edges` finds such an edge, and the curve breaks at its corner. The last disc on the base was also read
10 % too wide where a side stands more than 30 degrees off the base's normal, because a side's edge
near the disc's start was taken for the base's own. All 112 match.

**Test.** `tests/mesh/test_solid_blunt_base.py::test_a_base_one_skin_high_on_a_thick_aerofoil_closes_on_both_corners_bg251`
and `::test_a_short_wide_wedge_is_found_from_the_base_bg251`.

**Why the tests missed it.** The trial sections were 12 to 24 % thick, and the area check allows a
trailing skin three wall elements, more than the 12 mm2 that was missing.

**The same fault elsewhere.** The layered solid, and any mesh with prescribed columns, still closes a
pinched base onto one corner (R14 Limit 9).

**Caught now by** the tests below, against the section's own regions (numerics).

**Affects.** 0.9.19 and earlier: a trailing skin up to 0.7 % short with no error, or the section refused.

**Status.** Fixed (#656, closes #655).

## BG-274

**Symptom.** `SectionSolidMesh.thickness_velocities` is wrong, with no error, where the two trailing-edge
skins are pressed into the wedge, pinched or bonded. The layers fill a fixed depth there, so a ply that
thickens pushes its neighbours thinner; the rates let the pressed layers grow as if there were room. On a
NACA 0012 of 1 m chord with 9 mm skins of two plies, for the inner ply's thickness, the area of the outer
ply changes by 0.002 m where a mesh built again has -0.034 m, and that of the inner ply by 1.863 m where
it has 1.907 m. The element size makes no difference. The node where the two skins meet takes one skin's
rate instead of sliding along the mid-line. `node_velocities`, and so `span_rates` and the layered
solid's rates, kept each pressed column's depth scale fixed: area rates for chord and skin thickness
were up to 1.4 % off. `node_positions` on the mesh's own field put a pinched tail's tip 3 cm from its
node and the nodes of a corner on the medial axis 4 mm off. Found by a consumer whose section analysis reads these
rates: its thickness derivatives of a skin of six plies are 39 % off in the flapwise shear stiffness, 10 % in
the torsional and 7 % in the chordwise bending stiffness, and right within 0.4 % with the rates of meshes
built again. The script is in #675.

**Affected versions.** 0.9.19 and `main` at 79cf376. Rates per sub-layer came with 0.9.16; the versions
before 0.9.19 were not run. No mesh, area or stored value is affected.

**Root cause.** A pressed node stands at `scale * c`, with `c` its depth in the full stack of thickness
`T` and `scale = d / T` (`node_scale`), `d` the depth there is. The method differentiates `c` and holds
`scale`, which falls as `T` grows: the term `- scale * c / T` for each unit of `T` is left out. It is what
keeps the nodes on the mid-line at rest. At the node where the skins meet both inner faces move, and the
rate along the outward normal of one of them does not keep the other.
Nodes beside a corner of the medial axis were recorded with the scale at their foot, not their column's.

**Why the tests missed it.** `test_sub_layer_thickness_velocities_add_up_to_the_layers` does take the area
rates of a skin's sub-layers, but compares them with the skin's length, not with a mesh built again, and
allows 2 % for the wall's curvature. The lost area is about 2 % of that length here. A whole layer's area
hardly depends on the pressed interfaces.
The rates for blade parameters were compared with the motion of rebuilt nodes at the 90th percentile,
which the wedge's few nodes do not reach, and `node_positions` was allowed one skin thickness.

**Similar code.** The layered solid reads each station's `node_positions`, so it had the same fault and
gets the fix. The mesh with layer extents read wedge nodes again with the scale at the foot
(`web_extents.py`); it takes the column's scale too. The shell mesh's rates have no pressed columns: its
nodes are on the mid-surface.

**Fix.** R14.15. A thickness rate takes the term `- scale * (c / T)` for each unit of `T` too, so the
medial axis stays. `node_positions` reads the depth on the field's own outline (`node_wedge_scale`). The
node where the skins meet moves with both inner faces, by the least motion (`meets`). A column's nodes
keep the column's scale. A pinched tail's outline nodes move with the outline and its inner nodes have no
record (`tail`), and every rate is refused where the tail's column count switches (`rate_switch`). What
is left is first order in the element size, from the element where the wedge starts: 0.6 % of the ply's
rate at 20 mm and 0.3 % at 10 mm on the section above. No mesh, area or stored value moves.

**Check that now catches it (numerics).** `tests/mesh/test_solid_wedge_rates.py`: each sub-layer's area
rate in the wedge against meshes built again, the medial axis at rest, `node_positions` on the mesh's own
field, area and second-moment rates for `chord[0]` and `skin_thickness`, and the refusal at a switch.

**Status.** Fixed (#754, closes #675).

## BG-277

**Symptom.** Quads of the shell mesh lean 30 to 50 degrees off square, in short rows, at the span positions
where the number of columns round the section changes. The mesh is valid: no cell is folded and every
region is covered. A consumer found it on a tapered blade and took it for a fault of its own.

**How to recognise it.** `mesh.quality.class_quality(mesh)` has `over_30_degrees` above 0 in the classes
`in_change` and `beside_change`, and 0 in `plain`.

**Reproduce.** A made-up blade 2 m long: NACA 00xx sections, chord 0.30 m to 0.08 m, layout `2D-F-LC-0R`,
skin of 14, 10 and 6 plies of 0.25 mm with ends at 0.8 m and 1.3 m, caps and webs 3 mm, pinched trailing
edge, `h` = 0.02 m. Angles are the worst corner's distance from 90 degrees.

| Call | Elements | Quads over 30 degrees | Worst | Quads longer than 4 to 1 |
|---|---|---|---|---|
| `shell_mesh(geo, h=h)`, the default | 4167 | 41 | 45 | 598 |
| `column_shell_mesh(geo, h=h, counts="span")` | 5356 | 0 | 9 | 678 |
| the same with a row every 0.02 m (`zs`) | 4792 | 0 | 6 | 862 |
| `counts="width"`, rows closing in with the chord | 6471 | 47 | 56 | 176 |
| `counts="span"`, rows closing in with the chord | 8599 | 0 | 13 | 176 |

`tests/mesh/test_shell_known_bad_meshes.py` holds a smaller blade of the same kind that meshes in seconds.

**Affected versions.** 0.9.18, 0.9.19 and `main`. Versions 0.9.12 and 0.9.17 were run on this blade and have
no such quad: they kept one column count along the span.

**Root cause.** Since 0.9.18 the column count of a region follows its width along the span (decision 0052,
rule 2), so that columns do not become slivers towards the tip. A count changes inside one bay, by an
all-quad pattern with three quads on one edge of the narrow row. The corners of that pattern cannot all
be near 90 degrees: at best 30 degrees off away from a mesh line and 45 degrees off at one (R9,
Section 3.29). The columns beside it take the rest of the shift.

**What avoids it.** `column_shell_mesh(geo, h=h, counts="span")`: one count from root to tip. Here it costs 29 %
more elements with the mesher's own rows. Its columns narrow with the chord, so quads get long near the
tip. Rows that close in with the chord, given with `zs`, cure that length. They do not cure the lean: without
`counts="span"` they made the worst quad worse. Both together cost about twice the default's elements.
`shell_mesh(geo, h=h, transitions="pentagon")` is for consumers with a five-node element.

**Why the tests missed it.** The mesh tests hold the scaled Jacobian, folds and edge lengths. A quad 45 degrees off
square has a scaled Jacobian of 0.71 and passes them. The pattern's floor was known and recorded in
issue 615, but as a limit on web quality and not as a fault a user would meet with the defaults.

**Similar code.** Webs change count by the same pattern. The layered solid follows the shell's columns.

**Check that catches it now.** `test_shell_known_bad_meshes.py` (numerics): the default's leaning quads are all
in a count change, `counts="span"` has none, and closing rows alone do not cure it.

**Fix.** Not known yet. Wider patterns that spread a change over two bays are designed and not built.

**Status.** Open (#615).

## BG-278

**Symptom.** At a span position where the skin loses plies, the trailing edge of the shell mesh jumps aft within
one bay, and the quads of the two trailing-edge panels are skewed there. With `trailing_edge="pinch"` the
jump is on the mesh's outer edge. With `trailing_edge="medial"`, the default, the outer edge is straight and the
same jump is inside the mesh, on the line where the two skins meet and the bond starts. It is easy to
miss there.

**How to recognise it.** Do not judge by the outer edge. `class_quality(mesh)` reports `step_max` for the
`plain` class (R9.50), and `mesh.quality.outline_step(mesh)` gives it per element: it is high in the two
trailing-edge panels in the bay before the ply end. The measure has a blind spot: it needs a bay on
both sides without a count change, so measure a mesh with `counts="span"`. By hand: take the aft-most node of
the panel `skin_suction_surface:trailing_edge` on every row, and compare its move from row to row with the
length of the bay.

**Reproduce.** `tests/mesh/test_shell_known_bad_meshes.py`: a made-up blade 0.6 m long, NACA 0020, chord 0.30 m to
0.09 m, skin 3 mm inboard of 0.35 m and 2 mm outboard.

| Skin | Bay before the end | Jump | Outer edge, pinch | Outer edge, medial | Line where the skins meet, both |
|---|---|---|---|---|---|
| Steps at the end | 20 mm | 2.2 mm | 6 degrees | 0 | 6 degrees |
| Steps at the end | 5 mm | 2.2 mm | 24 degrees | 0 | 24 degrees |
| Thins over 100 mm | 20 mm or 5 mm | none in one bay | 1 degree | 0 | 1 degree |

**Affected versions.** The jump was measured, equal in size, in 0.9.12, 0.9.17, 0.9.19 and `main`, with both
trailing-edge options. The versions between follow the same rule and were not all run.

**Root cause.** The shell lies on the mid-surface of each wall, half a skin inside the outline. The two
mid-surfaces meet where the section has just room for both halves. For a loss of thickness $\Delta t$ on
each side and a trailing edge of half angle $\beta$ that point moves aft by $\Delta t / (2 \sin \beta)$, about twice the loss here.
The definition says the loss happens at one point of the span, so the mesh has it in one bay. The jump
does not depend on the element size, so a finer mesh makes the step steeper.

**What avoids it.** Let the skin thin over a length in the blade's definition, as plies that end one after
another do. The meeting line then leans by the jump over that length. This changes the blade's definition; it
is not a fix in the kernel. A regular row beside a ply end no longer makes the bay very short (BG-234).

**The ply thickness of the bond.** The bond ends where the section is two plies thick, by
`BladeGeometry(trailing_edge_ply_thickness=)`, 1 mm by default. Where the skin is thinner than two of those plies
there is no bond, and the jump is on the outer edge again, as with a pinch. Give the real ply thickness.
A bond that ends inside the span can also stop the mesher (issue 669).

**windIO blades.** Values at grid points are joined by straight lines, so a table whose values fall from one grid
point to the next has a skin that thins over that interval and no step. A blade meets the step by default
where a layer's own table stops with thickness left, because the reader ends the layer there, or where
two grid points a hair apart hold different values.

**Why the tests missed it.** The catalogue's test blades have a constant skin, and the tests of ply ends measure walls
and layers, not the shape of the quads.

**Similar code.** A cap's ends or a web's foot do not move with the skin's thickness in this way. Whether the
layered solid has the same step is not known yet.

**Check that catches it now.** `test_shell_known_bad_meshes.py` (equations): the jump equals the closed form within 5 % on
both trailing-edge options, grows steeper with refinement, is not on the outer edge with a bond, and is gone when
the skin thins over a length.

**Fix.** Not known yet. The mesher follows the definition. Spreading the jump over several bays would put the mesh off
the mid-surface of the blade as defined.

**Status.** Open (#679).

## BG-280

**Symptom.** Where a web nearer the leading edge is outside its span window and a web aft of it is
live, `section_at` built no web, or the wrong one, with no error. Public reproduction: the two-web
blade of `tests/blade/test_windio_web_span_windows.py` with the fore web from 40 % of the span to the tip
and the aft web along the whole span. Inboard of 40 % the section had no web, the shell mesh no web
element (none of 12 at 0.4 m elements) and the section's solid regions no web region; outboard both
webs were right.

**Effect on results.** A silent wrong section: a web missing over part of the span, with its area,
stiffness share and mass, and the cells it closes. Blades whose webs start and end together, or
whose leading web is the longest, are not affected.

**Affected versions.** 0.9.9 to 0.9.19 by the code (the windIO web feet and the drop of a web by its
span window are both in 0.9.9); reproduced on 0.9.19.

**Root cause.** A `web_positions` callable gives the feet of the live webs only (the windIO reader's
does), so the layout at that `z` holds one web, the aft web, at position 0. The section then drops
the webs outside their window by their index in the region graph (BG-066): index 0, the fore web,
which is the aft web's place in the shortened layout. Every index after an absent web was off by
one in the same way, also in `feasibility_margins`.

**Why the tests missed it.** The span-window tests (BG-066, BG-132, BG-142) end or start the aft
web, the last in the list, so the shortened layout's indices still matched the graph's.

**Similar code.** `feasibility._web_feet` and `mesh.shell.spanwise._web_fraction_pairs` read the
same feet and now get the full list too. A layout given chord fractions by span table already
holds every web.

**Fix.** `_web_feet_at` gives a stand-in foot, at the web's own chord fraction, for each web outside
its window where the live feet and the absent webs together make the graph's webs
(`_feet_with_absent_webs`), so every index names its own web and the section drops the absent one.

**Check that now catches it.** `test_a_live_web_aft_of_a_web_that_starts_later_is_built_bg280`.

**Test.** `tests/blade/test_windio_web_span_windows.py`.

**Status.** Fixed (#685, closes #683).

## BG-261

**Symptom.** `SectionCut.solid_regions` refused a thin section with "the section's solid regions
overlap": a trailing-edge skin and the spar cap across the hollow shared 4.2 mm2. The long fuzzer
drew the blade (`3D-F-PA-10R`, 4 mm skins, a web in the tail of a 0.52 m chord), on GEOS 3.14.1.

**Root cause.** A GEOS overlay that is wrong with no error. The piece both walls held was to be taken
off the skin. GEOS's difference gave the skin back whole, and its intersection of the same operands
was empty. The two checks of BG-225 passed: the areas add up, and the one inner point tested in the
difference is not in the piece left out.

**Fix.** `geos.lib` also tests an inner point of each part of the second operand: where it lies in
the first, it must lie in the intersection. An overlay that fails is redone on the fine grid, as
before. A union has an inner point of each of its polygons tested too, and is redone the same way.
Where the inner point GEOS gives lies on the part's own edge, to round-off, the centre of the part's
largest circle is asked as well, and a part no wider than the round-off of its coordinates is not
tested, so that a right overlay is not refused. A point of the second operand counts as in the
first only where it is further from the first's edge than round-off: the centre of a short web can
stand on a cap's face. The tests cost no measurable time.

**Why the tests missed it.** The long fuzzers run after a merge, not on a pull request. The change of
BG-246 to which material a wall keeps across a narrow hollow first made this overlay.

**The same fault elsewhere.** Every difference and intersection of the kernel goes through this one
function. A union had no check, and had the fault: of 400 sections at random stations of the example
blade in the 40 layouts, one (`5A-F-LC-0R`) was refused because the union of its walls left a whole
trailing skin out (396 mm2), and the trailing-edge bond took part of it.

**Caught now by** `tests/geos/test_checked_overlay.py::test_a_difference_and_an_intersection_that_miss_the_same_piece_are_redone_bg261`
(numerics), `::test_the_regions_of_a_thin_section_with_a_web_in_its_tail_do_not_overlap_bg261`
(numerics), `::test_a_wall_the_union_leaves_out_is_put_back_bg261` (numerics) and
`::test_a_point_on_a_pieces_own_edge_does_not_refuse_a_right_overlay_bg261` (numerics).

**Affects.** The overlay: main after #643, no release. The union: 0.9.19, run on its tag, and earlier
releases by the same code. The section was refused; no result was wrong.

**Status.** Fixed (#700, closes #665).

## BG-252

**Symptom.** On a section 50 % thick with 9 mm skins and 8 mm caps each spar cap of
`section_solid_mesh` was 22 mm2 short of 5147 mm2, at every element size and with no error; at 40 %
9 mm2. The section's own regions are right.

**Root cause.** The skin loop is cut into runs at the web's mid-line, and only the cap's run has the
cap's layers. On a thick section the web meets the skin at an angle, and the cap's end face, which
stands on the web's face, met the skin's mid-line up to a wall's thickness outside that run. The
mesher made the face's column where it met the mid-line, among columns with no cap layer, so the
strip of cap between the run's end and the face had no element.

**Fix.** `_Mesher._partials` puts such a face's column on the run's end: a face that stands on a web's
face, less than a wall's thickness outside its own run, beside a run without the layer. The move is
a `clamp` event. The caps are then within 2 mm2.

**Test.** `tests/mesh/test_solid_blunt_base.py::test_a_cap_that_ends_under_a_web_outside_its_own_run_has_its_area_bg252`.

**Why the tests missed it.** The area check allowed a cap 2 % of its area, and the tests on thick
sections compared the trailing edge's regions only (BG-251).

**The same fault elsewhere.** `layered_solid_mesh` builds its sections with the same routine and had
the same caps short, by the same 22 and 9 mm2; the fix cures it there too (within 2 mm2). No section
of the catalogue has the fault.

**Caught now by** the test above, against the section's own regions (numerics).

**Affects.** 0.9.18 and 0.9.19: a cap up to 0.4 % short with no error. 0.9.15 to 0.9.17 refuse the
sections it was found on.

**Status.** Fixed (#700, closes #660 and #667).

## BG-268

**Symptom.** `section_solid_mesh(cut, extents=)` left out a layer given to a whole spar cap at a section
where a web's foot parts the cap in two, with no error. The area of the layer was missing from the
mesh, and `wall_stacks` did not name it. A layer given to a whole skin was missing at every section
with a cap or a web, since a skin is in panels there.

**When a layer is on a whole host and when on its pieces.** The caller says which, by the `host` of the
`LayerExtent`. `spar_cap_suction_surface_0` is the whole cap, and `spar_cap_suction_surface_0:bay_3` is
the piece of it in that bay. The windIO reader (`layer_extents_from_windio`) gives a layer to each
piece it lies on, so meshes made from its layers are right. Layers written by hand, or by a tool that
names the cap, are on the whole cap.

**Root cause.** The mesher compared the layer's host with each wall's own name. The shell mesh and the
laminates of a cut had the same fault until BG-239, and its fix (`blade.hosts.extents_on`, R9.43) was
not made in the section solid.

**Fix.** The section solid reads its layers through `extents_on`, so a layer on a whole host covers the
pieces in turn, its window and its thickness read in the host's own `t`. A layer given to a piece
stands for that layer there, as on the shell mesh. The span rates of a layer's end use the same map. A
layer with no wall at the section is recorded as a `clamp` event.

**Test.** `tests/mesh/test_section_solid_mesh_extents.py::test_a_layer_on_a_cap_that_a_web_splits_is_on_both_pieces_bg268`,
`::test_a_layer_on_a_whole_skin_is_on_every_panel_bg268` and
`::test_span_rates_follow_a_layer_that_ends_on_a_split_cap_bg268`.

**Why the tests missed it.** The tests of the section solid's layers gave each to a wall that is one
piece. The test of BG-239 covers the shell mesh and the cut's laminates only.

**The same fault elsewhere.** The shell mesh and the cut's laminates have been right since BG-239
(0.9.19). `layered_solid_mesh` takes no extents. A `SubPartition` on a whole cap still has the fault
on the shell mesh: the elements of the pieces keep the cap's own thickness, with no error (BG-271,
not fixed here). Until then give the sub-partition to each piece.

**Caught now by** the tests above: the mesh of a layer on the whole host is the mesh of the layer given
on each piece, node for node (code to code, two ways through the kernel), and its area is bounded by
its thickness times its length (equations).

**Affects.** 0.9.18 and 0.9.19, run on both. The layer's area is missing from meshes made with a layer
on a whole host that is in pieces. Meshes without `extents=`, and with layers on the pieces, are right.

**Status.** Fixed (#700, closes #672).

## BG-269

**Symptom.** On a sharp pinched trailing edge `SectionCut.solid_regions` gave one trailing-edge skin more
than the other. A NACA 0009 of 1 m chord with 3 mm skins had 1459.2 mm2 on the suction side and
1466.1 on the pressure side, where symmetry makes both 1462.7. A NACA 0012 with 6 mm skins had 2883.0
and 2894.7, the first in two pieces. The section solid mesh splits the skins evenly.

**Root cause.** The two mid-lines meet where the section is one gauge thick, and the tail runs on from
there to the tip. The column through that joint parts the two skins. The fix of BG-213 shortened the
column to two wall thicknesses, and the medial axis that was to split the rest is built from the
mid-lines, which end at the joint. The tail beyond the column was on no side, and the code gave what
the first skin did not claim to the second. On a slender edge with thick skins the tail is also longer
than the partitions' bands reach.

**Fix.** At a sharp edge the outline itself parts the skins, as at a blunt base (BG-246): each point goes
to the skin whose side of the outline is nearer. The outline past the joint is as near one mid-line as
the other, so it is divided at its sharpest corner, the tip. Both bands hold the whole tail.

**Test.** `tests/canonical/test_trailing_edge_regions.py::test_the_two_skins_of_a_symmetric_sharp_edge_have_the_same_region_bg269`.

**Why the tests missed it.** The test of BG-213 allows a skin's region 1 %, and this fault is up to
0.4 %. The mesh's area check allowed 2 %, and no test compared the two sides of a symmetric section.

**The same fault elsewhere.** A bonded edge has no such tail: the bond takes it. A blunt base has been
parted on the outline since BG-246.

**Caught now by** the test above: the two regions of a symmetric section are equal (equations).

**Affects.** 0.9.19, run on its tag; 0.9.18 gives the two skins the same area. The areas and outlines of
the two trailing-edge skins' regions on sharp pinched sections, and what is read from them. The
section's total area and the solid mesh are right.

**Status.** Fixed (#700, closes #673).

## BG-316

**Symptom.** A region of `SectionCut.solid_regions` at a closing trailing edge had an edge 6 to 170 nm
long. OpenCascade takes points closer than 0.1 um as one, so its area for the region differed from the
kernel's by up to 2e-6, over the 1e-6 of `tests/validation/test_occ_section_regions.py`, and the weekly
validation run failed on four sections. The kernel's own checks passed.

**Evidence.** On 168 sections (six layouts of a twisted and an untwisted blade that runs from a NACA 0024
to a NACA 2412, pinched and bonded) 60 had an edge under 0.2 um. Nearly all were in the pressure-side
skin's trailing-edge region.

**Root cause.** Where the two walls' bands share material the medial line of the two outer mould lines
parts it (BG-213, BG-269). That line starts at the corner where the walls' inner faces meet. It is worked
out at samples a tenth of the bands' reach apart and is straight between them, so it passed the corner a
little to one side and one region kept the sliver of an edge between the two.

**Fix.** The parting line goes through a corner of the shared material that it passes within a
ten-thousandth of the reach (`_through_corners`). The check's tolerance is as it was. A region's area
moves by up to 1.2e-6 of itself and the section's total by 1e-9, towards the area of the material the
regions tile; the section solid mesh's nodes move by less than 0.1 nm.

**Verification.** No edge under 0.2 um on the 168 sections;
`test_the_line_between_the_skins_starts_at_the_corner_of_their_inner_faces_bg316` in
[`tests/canonical/test_trailing_edge_regions.py`](../../../tests/canonical/test_trailing_edge_regions.py);
the OpenCascade checks pass.

**Status.** Fixed (#747, closes #732).

## BG-249

**Symptom.** Where a trailing-edge base has rounded corners whose radius is less than the wall's
thickness, `section_solid_mesh` folds elements of the wall and the closure at the corner once the
elements are finer than the wall. A fold that reaches a Gauss point was refused ("inside out"). A fold
at an element's corner only was returned with no error: the mesh has a zero or negative Jacobian there
(`min_jacobians()`), and a positive one at every Gauss point. Of 288 meshes of 72 sections (NACA forms
20 to 40 % thick, bases of 30 to 90 mm rounded at 4 to 15 mm, skins of 4 to 20 mm, elements of 20 to
2.5 mm), 84 were refused and 18 of the 204 returned had such a fold.

**Reproduce.** The script of #659: a 30 % section of 1 m chord, a 60 mm base rounded at 10 mm, 20 mm
skins. 20 mm elements are right, 8 mm elements gave two folded elements with no error, and 4 mm
elements are refused.

**Root cause.** A wall whose outline turns more tightly than the wall is thick has no inner face there
that follows the outline: the normals of the bend cross before they reach it. The mesher's columns
stand on those normals. With elements coarser than the wall no column falls in the bend.

**First step.** The element check asks the corners as well as the Gauss points, so every such mesh is
refused with the place of the worst element (#700).

**Workaround.** Elements no finer than the skin beside such a base. On an earlier release, check
`min_jacobians().min() > 0`.

**Test.** `tests/mesh/test_solid_blunt_base.py::test_a_fold_at_an_elements_corner_is_refused_bg249`
(numerics).

**Why the tests missed it.** The trailing-edge tests have sharp base corners, or round ones with a
radius above the skin's thickness, and the element check asked at the Gauss points only.

**The same fault elsewhere.** BG-198 may be the same at a leading edge whose radius is near the wall's
thickness.

**Affects.** 0.9.18 and 0.9.19, run on both. 0.9.18 has no element check and also returns the meshes
that are inside out at a Gauss point. 0.9.15 to 0.9.17 refuse the section. The regions' areas are off
by up to 1.2 % for the closure on the folded meshes.

**Status.** Open (#659). The intended fix puts the bend's columns through the point where the inner
faces of its two sides meet.

## BG-247

**Symptom.** Where a spar cap is there and a web beside it is not (inboard of the web's start or
outboard of its end), the columns of skin elements beside the cap's edge slid across the edge in
one bay. On a made-up blade (elliptic section of constant chord, layout `2D-F-LC-0R`, the aft
web's span window starting part way along the span, the cap's aft edge moving past the place the
web will stand on, `h=0.2`) two skin elements of one bay stood on two partitions and the worst
skin cell was 0.50, where 0.69 is reached with the edge kept as one line (#640).

**Effect.** The shape of a few elements was wrong. Their layers were right, each element taking each
partition at its share (R9 Section 3.23). With the fix nodes move and element counts change on a
blade whose cap runs past where a web starts or ends; no other mesh changes.

**Affected versions.** 0.9.12 to 0.9.19 (0.9.12, 0.9.17, 0.9.18 and 0.9.19 checked on the blade in
#640; earlier versions not checked).

**Reproduction.** The blade in #640, which the tests build.

**Root cause.** A partition boundary is followed along the span under a key that holds the
web-foot line before it round the ring, held feet included (`_track_boundaries`). A held foot was
placed among the feet alone, so a cap edge could be on one side of it at one station and on the
other at the next. Nothing crossed, since the web is not there, but the boundary became a new line
with the old one held beside it. A skin bay joins ring segments by index, so the columns between
the two slid across the edge.

**Fix.** A held foot stands on the side of a boundary that it has at the station nearest to where
its web is, and runs straight on from the boundary's end
(`mesh.shell.held_feet.settle_held_feet`). The boundary keeps its key, so a partition's edge is one
mesh line and each count change stays inside its partition. A foot that is really there is not
moved. A boundary on the ring's start (the trailing edge) is left as it was.

**Why the tests missed it.** No layout of the gallery or the catalogue has a cap edge that passes
the place of an absent web, so all 360 catalogue meshes are the same before and after the fix. The
checks on the mesh (conforming, sizes, scaled Jacobian of at least 0.2) allow a quad that leans
across an edge, and the layer checks passed because the shares were right.

**The same fault elsewhere.** The foot before a line is also read where a cap's end is put on a web
foot (`_ends_on_feet`); it reads the same held feet, so it follows the fix. The edges of a layer's
band are keyed by the band's name and a web's rows by the web, so neither can change identity.

**Check.** `tests/mesh/test_shell_edges_are_mesh_lines.py` (numerics): on the made-up blade, with
the web starting or ending part way along the span and at two element sizes, no skin element stands
on two partitions, and the cap's edge keeps one key past the absent web.

**Status.** Fixed (#713, closes #640).

## BG-127

**Symptom.** On the gallery's four- and five-web layouts anchored to the pitch axis, caps and aft
web feet interrupt the trailing-edge closure where the cylindrical root becomes an aerofoil, and
skin columns beside it bunch or skew. When reported, `5D-F-PA-10R` at 80 mm had a closure triangle
with a 3.7 degree angle and a skin quad of 34 to 1 (#441).

**Effect.** Poor elements in a few bays near the root. The mesh is conforming and its areas and
layers are right.

**Affected versions.** Reported before 0.9.17. The sizing rules since then (decision 0052) and the
root strip fix removed most of it; the report's own case has not been measured again.

**Reproduction.** `python examples/blade/09_blade_concepts/blade_concepts.py --keys 4D-F-PA-10R
5D-F-PA-10R`.

**Root cause.** Not traced for what is left.

**Fix.** None yet. Measure the report's case again first.

**Status.** Open (#441).

## BG-206

**Symptom.** `mesh.gmsh` raises on a section or blade whose regions have an edge a fraction of a
micrometre long. The native meshers build it.

**Effect.** No mesh from the wrapper, which is a benchmark only. Nothing wrong is returned.

**Affected versions.** Not known yet.

**Reproduction.** Seen on one published blade. There is no synthetic case yet.

**Root cause.** Not traced yet.

**Fix.** None yet.

**Status.** Open.

## BG-221

**Symptom.** `mesh.layered_solid_mesh` refuses the root chunk of the gallery layouts `4D-F`,
`5D-F` and `4D-CN`, in which a web's foot and the end of a cap's run change places along the span.

**Effect.** No solid mesh of those chunks. It raises an error, so nothing wrong is returned.

**Affected versions.** Seen before 0.9.19. Not checked again since.

**Reproduction.** The root chunks of those layouts in the solid mesher's catalogue run.

**Root cause.** The chunk's two sections do not have the same order of lines, and the mesher joins
like with like.

**Fix.** None yet.

**Status.** Open.

## BG-223

**Symptom.** Wall elements that are needles: a strip of the wall a fraction of a millimetre wide
at one station that closes to a line at the next. Their Jacobians are positive, so nothing is
raised (#611).

**Effect.** Needle elements in chunks where a web passes through a cap's edge along the span.

**Affected versions.** None released. It shows only with the work that joins such chunks; released
versions refuse them.

**Reproduction.** Five inboard chunks of the layout catalogue, with that work.

**Root cause.** A cap's end face is square to the chord line and the end of its run is square to
the wall. They are one edge, but stand a fraction of the cap's thickness apart, and a section
joins them only within its own snap.

**Fix.** With that work: the cap's face stands on its run's end at every station of such a chunk,
and two guards refuse what is left.

**Status.** Open (#611).

## BG-231

**Symptom.** The section cut of a circular or elliptical blade with a web at mid-chord held two
wall segments of a few nanometres ($5\times10^{-9}$ m at a chord of 1 m), beside segments of
$6\times10^{-5}$ m and more. A consumer's thin-walled method lost its axial stiffness to
round-off on them, with no warning. A spar cap that ends inside a skin panel could leave the same
segment at its end; no blade is known to show it.

**Root cause.** The skin half-ring is cut at each web foot and at each cap's end, and a cut kept
every vertex of the half-ring more than $10^{-9}$ m from it. The cosine spacing has a sample at half
chord, so a web there stands on a vertex but for a few nanometres, and both points stayed.

**Fix.** The symptom as reported, at a web's foot, was cured by SG-047 (#564): a vertex within a
thousandth of the skin gauge gives way to the foot. That rule is not applied at a cap's end. Now a
vertex within the solve tolerance times the half-ring's arc length of any cut is the cut
(`_VERTEX_AT_CUT_FRAC` in `section/midlines/skin_split.py`): the cut's position comes from a
solve converged to that tolerance, so the two cannot be told apart. The cut does not move, and no
golden number moves.

**Test.** `tests/section/test_web_foot_skin_vertex.py::test_a_caps_end_beside_a_vertex_takes_its_place_bg231`
(a cap's end; fails without this change) and
`tests/test_shell_topology.py::test_a_web_foot_on_an_outline_sample_leaves_no_hairline_segment_bg231`
(the reported case; passes since #564).

A mid ring can still hold a segment some thousand times shorter than its neighbours where the
corner of an offset falls beside a sample (micrometres at a thin blunt trailing edge). Those
are the offset's own geometry, not a duplicate of a cut, and they stay.

**Affected versions.** 0.9.18 and 0.9.19 at least. Earlier versions not checked.

**Why the tests missed it.** No test looked for a wall segment far shorter than its neighbours. The
two tests above do, at a web's foot and at a cap's end (numerics checks).

**Status.** Fixed (#719, closes #649).

## BG-233

**Symptom.** Where a cap's end stands close to a web's foot, but not within a tenth of the element
size, the gap is one element wide from root to tip. `2D-F-PA-0R` at `h=0.12` has two such strips,
1.1 to 4.1 % of the perimeter wide, and `3C-F-LE-0R` has eleven (#658).

**Effect.** Long thin quads. Areas and layers are right.

**Affected versions.** 0.9.19 and `main` after it. Earlier versions not checked.

**Reproduction.** `shell_mesh` of those two gallery layouts at `h=0.12`.

**Root cause.** A cap's end is put on a web's foot only within 0.1 h (`Tolerances.mesh_line`,
decision 0052 rule 1).

**Fix.** None yet. A longer reach needs the cap share of every skin element measured first: a
trial without that gave wrong cap areas.

**Status.** Open (#658).

## BG-238

**Symptom.** In `mesh.layered_solid_mesh` a region that has width at only one end of a chunk is
meshed as part of the region beside it, under that region's name.

**Effect.** Under 0.1 % of the volume has the wrong region name.

**Affected versions.** Measured with work that is not released. `main` has not been checked.

**Reproduction.** The solid mesher's catalogue run. There is no short case yet.

**Root cause.** A region is named by the chunk's section where both ends have it.

**Fix.** None yet.

**Status.** Open.

## BG-253

**Symptom.** With `wall_reference="oml"` the skin's nodes stand on the outer mould line, but
`ShellMesh.eccentricity` and `mesh.layer_intervals` stay those of a mesh on the mid-surface: the
outer face of a 4 mm skin is reported 2 mm outside the mould line (#646).

**Effect.** A consumer that places its laminate by the reported offset puts the whole wall half a
skin too far out. The default, `"mid"`, is right.

**Affected versions.** 0.9.19 and `main` after it. Earlier versions not checked.

**Reproduction.** The script in #646.

**Root cause.** `outer_surface_loop` (`blade/shell_graph_build.py`) replaces only the points of
each run; the offsets and `mesh/shell/fields.py` assume the mid-surface.

**Fix.** None yet. The offsets are to follow from where the nodes stand (decision 0036).

**Status.** Open (#646).

## BG-254

**Symptom.** On a synthetic NACA 2418 blade with a 5 mm mesh and `wall_reference="oml"`, a skin
corner near the trailing edge is 46 degrees off square, where the mesh on the mid-surface has 3.
With a skin that steps along the span it is 55 degrees with a pinched edge, and
`PartitionMeshError` with a bonded one (#647).

**Effect.** Badly shaped elements, or no mesh, with that option only.

**Affected versions.** 0.9.19 and `main` after it. Earlier versions not checked.

**Reproduction.** The script in #647.

**Root cause.** Not traced yet.

**Fix.** None yet.

**Status.** Open (#647).

## BG-255

**Symptom.** `section_at` raises `ValueError` on a blade whose suction and pressure skins differ
in thickness, because the two skins' strips do not meet at the nose: 0.5 mm apart for skins of 5
and 4 mm without webs, 1.0 mm with two (#648).

**Effect.** No section and no mesh. Nothing wrong is returned.

**Affected versions.** 0.9.19 and `main` after it. Earlier versions not checked.

**Reproduction.** The script in #648.

**Root cause.** Not traced yet.

**Fix.** None yet. It is open whether a blade is to take unequal skins; if not, the input is to be
refused with a message that says so.

**Status.** Open (#648).

## BG-256

**Symptom.** `blade_from_windio` gives skin walls several times too thick when the file gives the
skin as sectors round the loop. On a synthetic NACA 4418 blade (`0A-LC-0R`, chord 2 m to 1.5 m
over 6 m) whose skin is four 4 mm sectors that tile the loop, every section's skin walls are 16 mm
(#657).

**Effect.** For such files the skin walls, the section's areas, the shell mesh's thickness and
offsets and the trailing-edge measures are wrong. Files whose skin layers each cover the whole
loop are not affected.

**Affected versions.** 0.9.18 and 0.9.19 at least. The rule may be older.

**Reproduction.** The script in #657.

**Root cause.** The skin's gauge (`windio_blade._layer_gauge`, through `_skin_table` and
`windio_gauges`) adds the thickness of every layer named as a skin, whatever part of the loop each
covers.

**Fix.** None yet.

**Why the tests missed it.** Every windIO fixture in the tests gives the skin as layers that each
cover the whole loop. No fixture has a sector layup.

**Similar code.** `_cap_tables` adds the cap layers of one side the same way, so caps given as
chordwise pieces of one side would be summed too. `_web_gauge` adds per web, which is right for
stacked web layers. Neither is checked against a sector layup.

**Check that catches it.** None yet. The fix should add the reproduction in the issue as a test
(code to code).

**Status.** Open (#657).

## BG-257

**Symptom.** With a bonded trailing edge the normal of the `trailing_edge_bond` elements points to
the suction side on an untapered blade and to the pressure side on a tapered one, while
`mesh.layer_intervals` always lists the bond's suction skin first (#572).

**Effect.** On the untapered blade the suction side's stack is placed on the pressure side. A bond
of two equal, symmetric stacks does not show it.

**Affected versions.** 0.9.17 to 0.9.19 and `main` after it.

**Reproduction.** The script in #572.

**Root cause.** Not confirmed: `mesh/shell/orient.py` takes the direction to the trailing edge
from the station's trailing-edge point, which may lie ahead of the bond's middle.

**Fix.** None yet. One stated side for the normal, and the layers in that order.

**Status.** Open (#572).

## BG-258

**Symptom.** With Gmsh importable, `test_gmsh_meshes_the_same_partitions` and
`test_gmsh_per_bay_keeps_the_native_stations` (`tests/test_gmsh_partitions.py`) fail: skin
triangles outside the trailing-edge closure, and trailing-edge bond rows without a skin node
(#523).

**Effect.** The benchmark mesh from Gmsh does not meet the shell mesh's own invariants. The native
mesh is not affected.

**Affected versions.** From the commit that made the medial trailing edge the default (#418, 0.9.15) to 0.9.19.

**Reproduction.** Those two tests, with Gmsh and `libGLU.so.1` installed.

**Root cause.** The tests are out of date, not the wrapper. Since #418 the trailing edge has a closure and
a bond by default (decision 0030). `check_shell_mesh` holds the rows the native mesher makes there to two
rules. Gmsh meshes each partition with rows of its own (decision 0019), so a row of its bond need not meet a
skin node, and its triangles may stand anywhere in a skin. The two reports are about those rules only.

**Fix.** The tests state that the two rules do not hold for the benchmark mesh, and check in their place what
the rule on the bond is for: every edge of the bond that is on the skin is shared by two skin elements, and
together they are as long as on the native mesh. Every other invariant is checked as before.

**Verification.** Both tests pass with Gmsh 4.15.0. The two lengths agree within 2e-8 (numerics; the
tolerance is 1e-6).

**Status.** Fixed (#761, closes #523).

## BG-244

**Symptom.** On a blade with a cap pad at each web, the caps at every web thinned together where
one web's pad was running out. On `3C-F-LE-0R` the cap walls of the cut were 4.8 mm at 9.2 m,
1.0 mm at 9.5 m and 4.8 mm again at 9.6 m, at the forward web as at the aft one. Section
properties and solid regions lost most of their cap material over that part of the span (#630).

**Root cause.** `fill_per_web_pads` made the heights common, the smallest over the pads that had
not run out, and clamped every pad again with it, as R10 Section 3.8 stated. A pad's height was
then set by the room at another web. Found while tracing BG-241.

**Fix.** Each pad keeps the heights that fit at its own web; R10 Section 3.8 says so now. On the
gallery blades of the thirty layouts with a pad at each web, the sixteen with two or more webs
anchored from the leading edge or the pitch axis change, at 3 to 17 of 120 cuts each, and only
upwards; the largest step of the caps' material between cuts 0.1 m apart falls from 20 992 % to
38 %. Layouts with one web or with webs at fractions of the local chord, the golden sections, and
blades whose caps come from a file's windows are unchanged. Tests:
`tests/blade/test_per_web_pads_along_span.py`.

**Affected versions.** 0.9.0 and 0.9.19 both have the faulty lines, so probably all between. Earlier
versions not checked.

**Why the tests missed it.** The common height was the documented rule, and the golden sections
have webs at fractions of the local chord, where no pad runs out before the others. The tests above
compare each pad with the room at its own web (a numerics check). A cap between two webs is one
band, clamped once for both sides, and caps with a window for each side are clamped apart, so
neither takes its height from another web.

**Status.** Fixed (#630, #703).

## BG-235

**Symptom.** On GEOS 3.14.1 a trailing-edge skin region of some box spars with a pinched trailing
edge came back with about half its material missing, and `section_solid_mesh` refused the section.

**Root cause.** That of BG-225, on the GEOS version that is right for BG-225's own pair: the
difference of two valid polygons that touch along an edge comes back empty where it is the whole
skin piece ($1.58\times10^{-3}$ m$^2$), and their intersection is $3.8\times10^{-5}$ m$^2$ where they
share none. GEOS 3.12.1 gives this pair right.

**Fix.** The checked overlays of BG-225 (#617) find it and redo it on a precision grid. Nothing more
was needed; the pair is kept as a test.

**Test.** `tests/geos/test_checked_overlay.py::test_a_second_touching_pair_keeps_the_skin_bg235`.

**Status.** Fixed (#617).

## BG-312

**Symptom.** Where a spar cap ends within 1 % of the skin side's length of a web's foot, the section had no cut at
the cap's end. Nothing is raised (#727).

**Effect.** Two. The panel between the foot and the next one is all cap or all skin, whichever covers more of it:
on `2C-F-PA-0R` the cap in the 10 mm nose panel is all of it up to 9.063 m, none of it at 9.068 m and 3 mm at 9.075 m.
And on some sections the runs of the skin loop are listed out of order, a piece of skin before the cap it follows, and
the cap is named in two pieces at the web's foot where its neighbours have it whole. The runs still join end to end
into the right loop, with the right lengths, so areas and second moments of those sections are right.

**Affected versions.** 0.9.12 to 0.9.19 have the limit (0.9.12 and 0.9.19 read).

**Reproduction.** `shell_graph_at(_09_geo("2C-F-PA-0R"), z)` at the places above, and at 8.0 m for the order.

**Root cause.** `split_skin_at_cap_footprints` drops a cut closer than `0.01 L` to a panel's end, `L` the length of
the whole side. On a short panel that is most of the panel.

**Fix.** None yet.

**To find it.** Compare the order of `shell_graph_at(geo, z).loop` with `closed_loop_chain()`, which joins the runs at
their ends.

**Why the tests missed it.** They compare areas and properties at a few stations, which hold to a few millimetres of
cap, and no test read the order of the loop's runs.

**The same fault elsewhere.** BG-207 was the same limit applied to a piece of cap, in the same function. No other
cut of the skin is judged against the length of the side.

**Status.** Open (#727).

## BG-313

**Symptom.** `section_at` stopped with `ValueError: a bond point is not a vertex of its strip` at a few cuts of a
blade, and so did any table or mesh with a row there (#729).

**Effect.** An error, no wrong number. It needs a cap that ends within a millionth of the skin half-ring's length of a
web's foot, about a micrometre at a chord of 1 m, so few cuts of a blade meet it.

**Affected versions.** `main` since cf8ae9af (#719). No release.

**Reproduction.** Layout `1B-F-LC-0R` on a NACA 0024 of 1 m chord, skin 4 mm, cap 8 mm, pitch axis 0.3, the web at
0.3498156014 of the chord: `section_at` anywhere.

**Root cause.** The fix of BG-231 leaves out a skin vertex that close to a cut. The end of a cap is a vertex of the
skin of its own, and the cap's bond names that vertex by its coordinates. Where the cap ends a hair short of a web's
foot the vertex was left out and the bond still named it.

**Fix.** The end of the bond moves onto the cut with its vertex (`_ending_at_the_cuts` in
`section/midlines/skin_split_footprints.py`). The cap's own points do not move.

**Why the tests missed it.** The test of BG-231 for a cap's end reads the skin's arcs and not the bond. The
comparison before that change was merged cut two blades at 60 places each with one reading of the caps, and none
had a cap ending that close to a web.

**The same fault elsewhere.** Not found. A bond is the only record that names skin vertices when the skin is cut at the caps' ends:
the cut at the webs' feet comes before the bonds are made, the webs' feet are the cuts themselves, and the cells are
polygons of their own.

**Check that now catches it.**
`tests/section/test_web_foot_skin_vertex.py::test_a_cap_that_ends_a_hair_from_a_webs_foot_stays_bonded_to_the_skin_bg313`
(numerics: the cap's end on the skin against the web's foot, to 20 nm, the round-off of placing the web).

**Status.** Fixed (#733, closes #729).

## BG-325

**Symptom.** `section_at` stopped with `ValueError: a bond point is not a vertex of its strip` where a spar cap
ends within about a micrometre past a vertex of the skin (#744). So did any table or mesh with a row there, and
`layer_extents_from_windio`, which looks for the places where the partitions change, could stop on a whole blade.

**Effect.** An error, no wrong number. On the hollow side of a section every vertex of the skin that a cap's end
passes along the span has such a place, within a millionth of the skin half-ring's length. On the other
side the cap's end jumps over the vertex, since the foot of the cap's end on the skin does.

**Affected versions.** `main` since cf8ae9af (#719). No release; 0.9.19 cuts these sections.

**Reproduction.** Layout `2D-F-LC-0R` on a NACA 6412 of 1 m chord, skin 4 mm, cap 8 mm, webs at 0.25 and 0.4, the
cap's window from 0.2 to 0.548813251 of the chord: `section_at` anywhere.

**Root cause.** The skin is split at the caps' ends after the caps are bonded to it, and since BG-231 the split
leaves out a vertex that close to a cut. The bonds name the skin's vertices by their coordinates. BG-313 moved an
end of the bond onto the cut. A cap that ends just past a vertex has two pairs there, one at the vertex and one at
its own end, which is the cut. The first is not an end of the bond and still named the vertex.

**Fix.** The bond follows the split in every place a vertex can have in it: an end moves onto the cut and a pair
between the ends goes with its vertex, so a bond has one pair for each vertex of the skin under the cap
(`_ending_at_the_cuts` in `section/midlines/skin_split_footprints.py`). The pair's own vertex on the cap goes too, so
consecutive pairs stay consecutive vertices of both, as `StripBond` states. A bond that lost no vertex is
unchanged, so no section that could be cut before moves. A bond that names a point the split did not leave out is
still refused.

**Why the tests missed it.** The test of BG-313 moves a web past a cap's end and never the cap's end past a vertex
of the skin.

**The same fault elsewhere.** Looked for by cutting blades and catalogue sections at the places where a cap's end
passes a vertex of the skin or a web's foot, found by halving. No other case. A bond is the only record that
names the skin's vertices when the skin is split at the caps' ends.

**Check that now catches it.**
`tests/section/test_web_foot_skin_vertex.py::test_a_cap_that_ends_a_hair_past_a_skin_vertex_stays_bonded_to_the_skin_bg325`
(numerics: one pair for each vertex of the skin under the cap, in order) and
`::test_a_cap_that_ends_a_hair_past_a_skin_vertex_keeps_its_pairs_consecutive_bg325` (the cap's area and its distance from the skin too).

**Status.** Fixed (#750, closes #744).

## BG-281

**Symptom.** In some bays of the shell mesh the skin elements carry the wrong area of spar cap, and the panels
beside the cap the difference. Nothing is raised. On gallery layout `2D-F-PA-0R` at `h=0.2` the bay from
8.98 m to 9.18 m carries 44 % less cap than the section has, 1 % of the whole blade's caps.

**Reproduce.** `shell_mesh(_09_geo("2D-F-PA-0R"), h=0.2)`, and compare the cap area by `partition_shares` in that
bay with sections through it.

**Root cause.** Four, all in `mesh.shell.partition_shares`.
1. Whether a bay's layout changes was read from the partitions at its two rows (BG-240). On this blade the two
   panels at the nose are gone from 2 mm before a row and back on it, so both rows have the same
   partitions. The bay was measured as if it had one layout.
2. An element of a column count change, with a node between two rows, was not measured in a bay with one
   layout. It counted wholly as its own partition. Near the tip of `3D-CN-LE-0R` at `h=0.4` such elements
   hold half of the caps of the bay from 9.95 m to 10.29 m, and the bay was 50 % short.
3. Only the partitions' names were compared. Where a web of `2D-CN-LE-0R` ends on a row, a cap 0.38 m wide
   becomes one of 0.045 m under the same name. At `h=0.2` the bay before that row was 16 % short.
4. A bay was read at its rows only, and a cap can jump in width between them, or a little further before a
   row than the reading just inside it. The caps of `4D-CN-LE-0R` jump from 0.22 m to 0.04 m each just before the tip.
   At `h=0.4` the last bay was 42 % short.

**Affected versions.** 0.9.18 and 0.9.19. Those are the versions that measure shares. In 0.9.17 the bay above is
1.3 % off.

**Fix.** The section half-way along a bay is read too. A bay has one layout only where that section has the partitions
of both rows, each as wide as the mean of its widths on them. In a bay that changes, every jump in width is placed by
halving, as every change of name is. An element of a count change is measured at the rows and at the bay's inside
nodes (R9 Section 3.23). A loop that halves inside a bay near a tip is followed as a part of its own length.
More bays and elements are now measured where the section is thin, so this needed the fix of BG-304 too.

**Why the tests missed it.** BG-240's test takes the bays whose two rows differ, which is the same reading as the
fault. The checks over all layouts ran at `h=0.4` only. The first check of this fix read only the bays the fix treats, and missed
the third and fourth causes; the check now compares every bay of every layout with sections through it.

A layout that comes and goes between a row and the middle of a bay is still not seen, nor is the part of a cap that an
element of the trailing-edge closure covers (BG-282).

**Similar code.** `assign_layer_extents` reads the same two methods, so layers follow the fix.

**Tests.** `tests/mesh/test_shell_share_levels.py::test_the_caps_keep_their_area_where_the_layout_changes_just_beside_a_row`,
`::test_the_caps_keep_their_area_where_their_width_jumps_on_a_row`,
`::test_the_caps_keep_their_area_where_their_width_jumps_between_two_rows` and
`::test_the_elements_of_a_count_change_have_their_share_of_a_cap` (numerics).

**Status.** Fixed (#735, closes #688).

## BG-282

**Symptom.** Near the root of some layouts a narrow skin panel lies between the last cap and the trailing-edge
closure. At a coarse size one element covers the panel, part of the cap and a little of the closure, and
carried the cap's wall whole: the panel's skin was missing there and the cap too large, by up to 1.0 % of the
bay's skin area (`5C-F-LC-0R` at `h=0.4`, the bay from 1.19 m to 1.58 m: 0.054 m2 of one cap piece against 0.041 m2).

**Root cause.** The closure's bonded wall cannot be stacked with another wall, and `with_shared_walls` then dropped
every share of the element, not only the closure's.

**Affected versions.** 0.9.18 and 0.9.19, which drop the shares in the same way.

**Fix.** Only the closure's share is left out. It goes to the element's own partition, and the other shares stay
(R9 Section 3.23). On the bay above the cap is within 0.06 % of the bay's skin area.

**Why the tests missed it.** No test compared a bay's cap with the section's where one element covers three partitions.

**Similar code.** The closure's own elements still keep their wall whole, and the `fallback` event still counts
every element with a share left out.

**Tests.** `tests/mesh/test_shell_share_levels.py::test_a_share_of_the_closure_does_not_drop_the_other_shares` (equations).

**Status.** Fixed (#735, closes #687).

## BG-291

**Symptom.** A layer's span window ends within a tenth of an edge of a mesh row, and the blade's own wall steps there. Some
elements of the bay past the end keep the wall from before it, one ply too thick in `ShellMesh.thickness`. Their
layers from `assign_layer_extents` are right. On gallery layout `2D-F-PA-3R` at `h=0.4`, with a skin of 3.4 mm inboard of
the end and 2.4 mm outboard: two elements for an end 10 mm past the rib at 3 m, and every cap element of the bay
for an end 10 mm past the rib at 9 m.

**Reproduce.** The test below, on the merge commit of #637.

**Root cause.** What the fix of [BG-242](#bg-242) (#637) left over.
1. It looked for the end inside the element. An element of a column count change can start inside the bay, past the
   end, and took the wall of the bay's root row.
2. It took the step from the partition of the element's own name. Where a web foot splits a cap at the end and not
   on the row, no partition of that name is past the end, and nothing moved.
3. It ran after the walls of an element on several partitions were mixed, and could not take such a wall apart.

**Affected versions.** 0.9.19, where all elements of such a bay have the row's wall (BG-242).

**Fix.** The end is looked for in the element's bay, a piece of a cap has the step of its region, and each partition's
wall is taken at the element's own side of the end before the walls are mixed (R9.46, `mesh.shell.span_walls.SpanEnds`).

**Why the tests missed it.** BG-242's test has a rib whose bay has neither a count change nor a split cap.

**Similar code.** The layers' share across the end (R9.45) is read from the element's own span, and was right.

**Tests.** `tests/mesh/test_shell_span_window_shares.py::test_every_element_of_the_bay_has_the_wall_of_its_own_side_of_the_end` (numerics).

**Status.** Fixed (#735, closes #701).

## BG-283

**Symptom.** A section cut close to the place where a cap's thickness grows from zero takes seconds to
minutes and up to tens of gigabytes. The section that comes out is right.

**Reproduce.** A blade with `spar_cap_thickness=lambda z: 0.005 * z`, and `section_at(1e-6)`.

**Root cause.** A section with a wall under the builder's minimum is built $k$ times larger and scaled back
(R8.3). `default_camber_clip_n_samples` takes the points along the cap's cavity mid-line from an absolute
error of 1 micrometre at the size built, so the count grows as $\sqrt{k}$: 266 points at
0.4 m from the root of this blade, 5,320 at 1 mm and 168,216 at 1 micrometre. Each is a column of depth samples.

**Affected versions.** All that cut thin walls this way (BG-058), 0.9.19 included. It shows where a caller asks for
such a section. The cut beside a row that the fix of BG-281 makes asks for one on a blade whose caps start at the root.

**Fix.** At most 4,096 points, an error of about $10^{-9}$ of the cap's width. A `clamp` event gives the count and
the error where the limit acts. That is where a wall is thinner than about a hundredth of the minimum.

**Why the tests missed it.** No test cut a section where a wall is almost nothing.

**Still open.** Coordinates grow with $k$ too. Below a thickness of about $10^{-11}$ m the web's foot no longer
meets the skin within the builder's tolerance, and the cut raises a `ValueError`. The shell mesher stops with it
on the blade above when its cap grows ten times more slowly, in 0.9.19 too.

**Tests.** `tests/blade/test_cap_from_zero_thickness.py` (numerics).

**Status.** Fixed (#735, closes #689).

## BG-304

**Symptom.** In a bay of the shell mesh whose layout changes along the span, an element of one skin can get a
share of the partition across the section. Nothing is raised (#720).

**Effect.** Wall and plies of such an element are mixed with the other side's at that share. On `main` it was
small on the gallery: at most 0.2 % of the area of an element that shares its wall. One element of the
trailing-edge closure of `4D-CN-LE-0R` at `h=0.4` was measured with 16 % of its area on the wrong side, and an
element of the closure keeps its own wall (BG-282). The fix of BG-281 measures more bays near the tip; without
this one it would have put elements wholly on the wrong skin there.

**Affected versions.** `main` since #662. No release.

**Reproduction.** `shell_mesh(_09_geo("4D-CN-LE-0R"), h=0.4)`, the bay from 2.79 m.

**Root cause.** An element there is cut at levels of the span, and each corner of a cut took its place on the skin
loop from the nearest point of the loop (`_Bays.arc`). A straight edge runs inside a curved skin, so where the
section is thin the nearest point can be on the other skin.

**Fix.** The two skins run opposite ways round the loop. The place is looked for only where the loop runs the way
the element does, which its corners' own places on the loop tell (`_Bays.along`, R9 Section 3.23).

**Why the tests missed it.** They compare the cap area of a bay. A share moved from one side's skin to the other's
leaves it as it was. The check over all layouts now compares each side's skin too.

**The same fault elsewhere.** `assign_layer_extents` reads the same cuts and follows the fix. The rows' own nodes
have their place from the mesher, not from the nearest point.

**Check.** `tests/mesh/test_shell_share_levels.py::test_an_element_of_a_changing_bay_stays_on_its_own_side_of_the_section`
(equations and numerics).

**Status.** Fixed (#735, closes #720).

## BG-310

**Symptom.** Near a round root an element of the trailing-edge closure can also cover the start of a spar cap. It
carried the closure's wall for all of its area. No error; a `fallback` event gave the number of such elements and
the largest share left out (#726).

**Effect.** Too little cap and too much closure in that bay. In the root bay of `4D-CN-PA-0R` at `h=0.4` the caps
had 0.467 m2 against 0.688 m2 in the sections, 32 % too little. Of the 80 gallery layouts without ribs, at
`h` = 0.2 m and 0.4 m, 12 have bays with an area off by more than 0.6 % of the bay's skin area; all have
webs placed from the pitch axis. A blade with no trailing-edge closure is not affected.

**Affected versions.** 0.9.18 and 0.9.19, the versions that measure shares.

**Reproduction.** `shell_mesh(_09_geo("4D-CN-PA-0R"), h=0.4)`, the bay from the root.

**Root cause.** The closure's wall names the skins of both sides and has one thickness, which they share. Walls are
mixed layer by layer, and `with_shared_walls` left out a wall with fewer thicknesses than layers. On this
blade the closure is 0.85 m of the root section and gone 0.05 m further on, where the caps start, so its elements
in the first bay lie mostly on the caps.

**Fix.** None yet. Mixing the closure's one thickness as two layers of half of it gives every share a place.

**Why the tests missed it.** The rule was stated by a test as intended, and no test compared the root bay's cap with the
sections of a blade whose caps start inside the first bay.

**The same fault elsewhere.** `assign_layer_extents` reads the shares, so layers follow the wall. Nothing else leaves a
wall out for its layers.

**Status.** Open (#726).

## BG-293

**What.** `section_solid_mesh` with `extents` returned a mesh with a hole and an overlap beside each
spar cap end, with no error, where the section's own skin is much thinner than the layers put on it.

**Numbers.** A circle 4.6 m across, a skin of 0.5 mm, 80 mm layers. With an 80 mm cap: a hole of
251 mm2 at each cap end and 1005 mm2 of overlap in all, with the layers' areas 0.05 % low. With a
5 mm cap: 3773 mm2 of overlap, and the areas 0.3 % high. With a skin of 40 mm or more: none.

**Cause.** Beside a cap the mesher takes the skin's depth from the section, not from the layers. The
skin's last column stands square to the wall and the cap's end face is a slanted line placed for the
thin skin. With thick layers on the skin the two lines cross.

**Why the tests missed it.** Every element is the right way round, and the hole and the overlap
nearly cancel in the areas. The region check leaves areas out when `extents` is given. The tests'
layers were as thick as the section's walls or thinner.

**The same fault elsewhere.** BG-296 and BG-297 come from the same rule and refuse the section.
`layered_solid_mesh` takes no extents, so its cap ends and skins have one depth.

**Affects.** Read back to 0.9.19 (run) and `main`; versions before 0.9.19 were not run. The wall is
open for shear at the cap's ends, so torsion stiffness taken from such a mesh is far too low.

**Check.** None yet: such a mesh is returned. A check that compares the elements' summed area with
their union's is written and comes with the fix of BG-276.

**Status.** Open (#704). The intended cure takes the skin's depth beside a cap from the layers.

## BG-294

**What.** A spar cap that ends exactly on a web's face folds an element of `section_solid_mesh`. Most
such sections are refused. 0.9.19 returned one with no error.

**Numbers.** NACA 2430, 3 m chord, `2D-F-LC-0R`, webs at 0.24 and 0.45, a 5 mm cap whose front end
stands half a web thickness ahead of the web. With a 20 mm skin and a 20 mm web the folded mesh was
returned. Five more pairs of skin and web between 20 and 40 mm were refused. With the end 0.45 of a
web thickness ahead, all of them mesh.

**Cause.** Not traced yet.

**Why the tests missed it.** No test ends a cap on a web's face, and the element check asked at the
Gauss points only (BG-249).

**Affects.** 0.9.19, run. The corner check of BG-249 refuses the returned mesh.

**Status.** Open (#705).

## BG-296

**What.** Some refusals of `section_solid_mesh` with `extents` name an element at a coordinate near
1e302. The mesher had moved a cap's end there, so the section was refused for the mesher's fault.

**Cause.** `_fit_faces` moves a cap's end face to the depth of the skin layers along the face's own
line. Where those layers are thicker than the section's skin and cap together, the length left on the
line is zero or negative, and the step is divided by the smallest number allowed.

**Why the tests missed it.** No test puts layers thicker than the section's whole wall beside a cap.

**Affects.** 0.9.19 and `main`, run. No mesh is returned. Same rule as BG-293.

**Status.** Open (#706).

## BG-297

**What.** `section_solid_mesh` with `extents` stops with `IndexError: list index out of range` where
every layer on a spar cap's run is taken for the cap's own.

**Cause.** A layer more than half deeper than the section's skin counts as the cap's. Between the end
of the cap's run and the cap's end face only the skin's layers are kept. With a thin section skin
none is left, and the node records look for a layer that is not there.

**Why the tests missed it.** As for BG-296.

**Affects.** 0.9.19 and `main`, run. No mesh is returned. Same rule as BG-293.

**Status.** Open (#707).

## BG-299

**What.** `section_solid_mesh` with `extents` ends the inner skin square at every step in the
thickness of the layer under it, with no error. The skin is given as one unbroken layer.

**Numbers.** NACA 0030, 3 m chord, a 2 mm inner skin on every run over 30 mm of foam, a 3 mm cap and
30 mm of foam: the inner skin's elements are in 4 pieces that share no node. On a made-up box 4 m by
1 m, a separate warping solution gives a torsion stiffness 0.975 to 0.926 of the closed form for thin
walls with foam of G = 50 MPa, and 1.000 to 1.005 with the skin joined down the step. With no step it
gives 1.004.

**Cause.** The layers are stacked on each column's normal and a layer's end is a blunt face on that
normal (decision 0050 rule 7). The layers above the end step with it, and nothing joins their two
parts.

**Why the tests missed it.** Every layer has its right area and the mesh conforms. No test asks
whether a layer given as one piece is meshed as one piece.

**The same fault elsewhere.** A web's layers are built by the same rule (R14 Section 3.7). The shell
mesh has one mid-surface and is not affected.

**Affects.** 0.9.19 and `main`, run. Torsion stiffness, and warping shear, from any layered section
mesh with a step under an inner skin. Axial and bending stiffness do not need the skin joined.

**Status.** Open (#709). R14 Limit 14 says that such a mesh is not a reference for torsion.

## BG-295

**What.** Where a leaning web meets the end of a spar cap, `section_solid_mesh` puts the two sides of
the web's end in the wrong order. The section is refused; it should build.

**Numbers.** NACA 2430, 3 m chord, `2D-F-LC-0R`, 2.5 mm skin, 5 mm cap, a 20 mm web that leans by 0.99
of its thickness, the cap's end 0.055 of a web thickness past the web's middle: one element inside
out. Without the check the web's area is 1.23 times the section's own.

**Cause.** One side of the web lands on the cap and the other beside it, and the two feet come out
crossed. The line of code is not traced yet.

**Why the tests missed it.** The tests' webs stand upright or away from the cap's end.

**Affects.** 0.9.19 and `main`, run. No mesh is returned.

**Status.** Open (#715).

## BG-302

**What.** `section_solid_mesh` with `extents` returned a mesh in which one layer had taken the place of
another over a whole wall, with no error.

**Numbers.** NACA 4430, 3 m chord, a cap of 5 mm with a 50 mm layer on it that runs 2 mm onto the
front skin, which carries 15 mm of another layer. On that skin the mesh held 52211 mm2 of the cap's
layer where 100 was given, and none of the skin's own, where 16245 was given.

**Cause.** `_fit_faces` starts a cap's end face at the depth of the layers beside it, along the face's
own line. Its step is divided by the length left on that line, which is zero or negative where the
section's cap is thinner than the layers. The face lands on the far side of the section and
`_snap_edges` then moves every layer edge in between to it. BG-296 divides by the same number.

**Why the tests missed it.** The elements tile the wall, so none is inside out or over another. The
region check leaves areas out when `extents` is given. The tests' caps were as thick as their layers.

**The same fault elsewhere.** `layered_solid_mesh` takes no extents and moves no cap face.

**Affects.** 0.9.19 and `main`, run. Every stiffness, mass and stress from such a mesh is wrong.

**Check.** None yet: such a mesh is returned. A check that compares each layer's area on each run with
the area it was given is written and comes with the fix of BG-276.

**Status.** Open (#716).

## BG-303

**What.** Where a spar cap runs on a little past a web, `section_solid_mesh` moves the web's side to the
cap's end corner. The web comes out too large, with no error.

**Numbers.** NACA 2430, 3 m chord, `2D-F-LC-0R`, 2.5 mm skin, 5 mm cap, a 20 mm web that leans by 0.78
of its thickness: 0.8 % too large with the cap's end 1.3 mm past the web's middle, 2.0 % at 1.8 mm,
right at 1.0 mm and at 2.3 mm. The size of the elements does not matter. An upright web does it too: between
flat walls 0.9 m apart, with the same gauges, a cap that ends 0.1 mm past the web's rear face makes the web
0.5 % too large, and at 0.3 and 0.5 mm the elements also overlap by about 1 mm². From 1 mm on it is right.

**Cause.** The web's side meets the wall beside the cap end face's inner corner, on the face or on the
cap's inner face. The mesh
has a column at the corner only, and the web's side is put on it.

**Why the tests missed it.** The region check allows 2 % of a region's area, and no test compares a
web beside a cap's end with the section more closely.

**In the 3D span mesh.** `layered_solid_mesh` puts the web's side on the same corner at every station, with no
error. On the leaning web above, meshed over 0.5 m of a straight blade, the web's volume is up to 2.0 % too
large, for a cap's end within about a millimetre of the place where the web's side meets it. It needs its own
cure: a side that is on the end face at one station only has no partner at the next. This part stays open when
the section mesh is cured.

**Affects.** 0.9.19 and `main`, run. The area and shear stiffness of a web beside a cap's end.

**Check.** None. The elements do not lie over each other and no layer moves, so the checks written for
BG-293 and BG-302 do not see it either.

**Status.** Open in `section_solid_mesh` and open in `layered_solid_mesh` (#717).

## BG-305

**What.** `section_solid_mesh` with `extents` turns a blunt trailing edge into a point past the blade, or
ends the section short, with no error, where the skin gauge is deeper than the base is high and the
layers are thinner than the gauge.

**Numbers.** An 18 % section of 4 m chord with a 40 mm base and 17 mm of layers. With a gauge of 6.5 to
30 mm the mesh is 4000 mm long. With 60 mm it is 4095 mm long and the layers have 1.2 % too much area.
An 80 mm base with a gauge of 100 mm gives 4195 mm and 3.6 %. The largest gauge that was right was 0.75
of a 40 mm base, and the smallest that was wrong 0.81 of an 80 mm base on a cambered section. Up to half
the base's height the two walls stand side by side in it, and there is no such fault.

**Cause.** The section's mid-line lies half a gauge inside the outline, and with such a gauge the two
walls' mid-lines meet in a point, with no part for the base. The mesher looks for the base only where
the layers close the edge, and thin layers do not. It then sets the edge's outer corner where the two
walls' outer lines would meet, which is past the base.

**Why it is not refused at the start.** The gauge is a sound one for the section itself, whose walls fill
the edge, and without `extents` it meshes with the base in place. Nothing compares the gauge with what
the layers add up to.

**Why the tests missed it.** The tests' layers are the section's own thickness or close to it, and the
region check leaves areas out when `extents` is given.

**The same fault elsewhere.** `layered_solid_mesh` takes no extents and is not affected.

**Affects.** 0.9.19 and `main`, run. Mass and stiffness, edgewise most of all.

**Check.** None yet: such a mesh is returned. The layer area check of BG-302 refuses it.

**Status.** Open (#718).

## BG-276

**What.** Where a web stands inside a spar cap's width, `section_solid_mesh` with `extents` gives the web
some of the cap's ground, with no error. The cap's layers end on both faces of the web, or the web's
elements and the cap's fill the same ground twice.

**Numbers.** NACA 2418, 1 m chord, 8 mm caps from 0.18 to 0.48 of the chord, two webs of 18 mm: each cap
has 2117 mm2 of the 2418 mm2 its thickness and length give, 12 % short.

**Cause.** The section's cap stops at the faces of a web that passes through it, and the mesher ends a
layer given on the cap there too. A layer given as an extent should cover its whole window.

**Why the tests missed it.** Every layered test has webs 2 mm thick, or on the caps' ends, and the region
check leaves areas out when `extents` is given.

**The same fault elsewhere.** `layered_solid_mesh` takes one stack per wall from the section itself, and
there the cap is parted by design.

**Affects.** Meshes with extents in 0.9.18, 0.9.19 and `main`, run. Thin webs lose little.

**Check.** None yet: such a mesh is returned.

**Status.** Open (#682). The fix is written and is to follow.

## BG-318

**Symptom.** With `trailing_edge="medial"` the skins' mesh lines sheared by up to 73 degrees in the row where the
trailing-edge closing wall stops (#731). Nothing was reported.

**Effect.** 26 of 818 elements over 45 degrees off square on a made-up blade 0.3 m long at `h` = 20 mm with one column
count along the span, all in one row. The rows further out had many short elements at the trailing edge.

**Affected versions.** 0.9.17 and 0.9.19 (reported), and `main` at 8787bfcb (measured).

**Reproduction.** The blade of the test below.

**Root cause.** A face lower than two plies has no closing wall (decision 0030, amendment 1), and each skin keeps about
half of it: 0.06 mm to 0.22 mm, 65 to 72 degrees off the skin. The edge measure (R9.4) read that corner as a tight curve
and asked for elements a few millimetres long. One row inboard the closing wall had the face and the skin ended at the corner, so
nothing was asked for there, and the columns crowded towards the trailing edge from one row to the next.

**Fix.** An end piece past a corner that is no longer than two plies is left out of the curvature (`graded_edge`, `stub`), so
the rows on both sides of the wall's end are sized the same. The worst quad of that mesh is 13 degrees off square, with 613
elements for 818. Only `trailing_edge="medial"` is changed; a pinched edge has no closing wall that could stop.

**Not covered.** With `counts="width"` quads where the column count changes stay up to about 41 degrees off square on this blade, as
on any (BG-277).

**Why the tests missed it.** The tests of the medial trailing edge read its thickness and its nodes, not the shape
of the skin's elements in the row where the wall stops.

**Similar code.** The span's rows are set from the same edges and take the same limit. Webs are not sized by
curvature. The partition mesher is the only reader of this edge.

**Check.** `tests/mesh/test_shell_blunt_remnant.py`: no skin quad over 30 degrees at two sizes (numerics), and the edge asked for
beside a corner, at a smooth end and past the limit (equations).

**Status.** Fixed (#768, closes #731).

## BG-319

**What.** With `trailing_edge="pinch"`, `section_solid_mesh` runs past the two corners of a wide blunt base
where the two skins share the base, as where it bulges aft. No column of the mesh stands at the corners.

**Numbers.** A section 30 % thick, 1 m chord at the blade's end, with a base of 10 % of the chord that bulges by 2 %: the
trailing skins are 13 mm2 short of 4262 and 9 of 4121. Smaller elements do not remove it.

**With layers.** Layers that add up to the section's own wall are as short, with no error (0.9.18 and 0.9.19). Layers
three times as deep are refused at 20 mm elements, because an element at the missing corner turns inside out. At
50 mm 0.9.18 refuses them and 0.9.19 returns the mesh.

**Cause.** The mesher breaks a skin's curve at a base's corner only where the skin ends with the base's whole
mid-line as one edge. A base in two parts is not found, and the curve rounds the corner off.

**Why the tests missed it.** The bases of the made-up sections are straight, and there one skin has the whole
base. The region check allows 2 % of a skin.

**The same fault elsewhere.** The shell mesh has a column within 1 mm of each corner. The medial closing gives
the base a wall of its own.

**Affects.** 0.9.18, 0.9.19 and `main`, run, with one layer or several. 0.9.15 and 0.9.17 refuse the section.

**Check.** None yet: such a mesh is returned.

**Status.** Open (#734). The fix is written and is to follow.

## BG-321

**Symptom.** With `IGK_REDISTANCE=1` under NumPy 1.x, the grid property backend never re-distanced its field: the
copy `np.asarray(phi, dtype=np.float64, copy=True)` in `section/properties/eval_cache.py` raised a `TypeError`
(`asarray` takes `copy=` from NumPy 2.0 only, the package allows `numpy>=1.22`), which the caller caught, recorded as
a `fallback` event, and the raw field was kept (#736).

**Effect.** Under NumPy 1.x the option did nothing beyond that event. Default results are not affected (the option is
off by default). By chance it kept NumPy 1.x users from BG-322.

**Affected versions.** Every release that has the option, under NumPy 1.x (the call is in 0.2.0 and every release
since; the event since 0.9.15).

**Reproduction.** Under NumPy 1.26 with `IGK_REDISTANCE=1`, `SectionEvalCache().get_or_eval("c", f, grid)` with
`f(x, y) = hypot(x, y) - 0.5` on `SDFGrid.from_bbox(-1, 1, -1, 1, nx=64, ny=64)`: the captured events show `fallback`.

**Reached from.** Only with `IGK_REDISTANCE=1` and the grid backend: `compute_section_properties(backend="grid")`,
`SectionPropertiesReport`, `export_section_json` and the section plots, through `SectionEvalCache.get_or_eval_with_owner`.

**Root cause.** A NumPy 2 keyword in a package that declares NumPy 1.22, and a broad `except` that turned the error
into an event.

**Fix.** `np.array(phi, dtype=np.float64, copy=True)`, which every supported NumPy takes; the `except` is gone with
the option (BG-322).

**Why the tests missed it.** CI runs NumPy 2 only, and no test set `IGK_REDISTANCE`.

**The same fault elsewhere.** No other `copy=` on `np.asarray` in `src/`. `np.trapezoid` (NumPy 2 only) was in
unmerged work and is replaced there by SciPy's `trapezoid`.

**Check that now catches it.** `tests/section/test_eval_cache.py::test_the_redistancing_step_runs_on_every_supported_numpy`
(fails under NumPy 1.26 before the fix) and `::test_the_redistancing_option_is_refused_not_swallowed`.

**Status.** Fixed (#746, closes #736).

## BG-322

**Symptom.** With `IGK_REDISTANCE=1` under NumPy 2, the grid property backend's section properties were wrong, with no
error (#737). On a circle of radius 0.5 on a 64 x 64 grid over [-1, 1]², the area was 3.17 for 0.794; on 400 x 400 it
was 3.23 for 0.786.

**Effect.** Wrong area, centroid and second moments from the grid backend whenever the option was set. Default
results are not affected (the option is off by default, and the default backend is `hybrid`).

**Affected versions.** Every release that has the option, under NumPy 2 (under NumPy 1.x BG-321 skipped it).

**Reproduction.** As above under NumPy 2: `SDFGrid.section_properties` of the returned field.

**Root cause.** `_eikonal_redistance_2d` takes 12 explicit steps of `dt = 0.15` in the field's own units. A stable
step is below the grid spacing (0.005 to 0.03 here), and the central-difference gradient is not upwinded, so the
steps diverge: the field reaches 8e3 on 64 x 64 and 1e13 on 400 x 400.

**Fix.** `IGK_REDISTANCE=1` is refused with a `ValueError` that names the option and this bug, outside any `except`.
A stable re-distancing (step from the grid spacing, Godunov upwind gradient, stop at |grad| near 1, checked against
an exact distance field) is a later item.

**Why the tests missed it.** No test set `IGK_REDISTANCE`; the only test of the option read the flag, not the field.

**The same fault elsewhere.** No other explicit time-stepping in `src/`. The solid mesher's `_relax_cores`
(`mesh/solid/layered.py`) iterates Laplace's equation by neighbour means, a convex average with no step size, so it
cannot diverge.

**Check that now catches it.** `tests/section/test_eval_cache.py::test_the_redistancing_option_is_refused_not_swallowed`
(the refusal reaches the caller, and no event stands in for it, under NumPy 1.26 and 2).

**Status.** Fixed by refusal (#746, closes #737); stable scheme not built.

## BG-273

**Symptom.** A windIO layer whose thickness table grows from zero, or fades to zero, was placed from
its first row with a positive thickness to its last one, with no error. With the rows 0, 0, 20, 20,
0, 0 mm at 0, 2, 4, 6, 8 and 10 m the extents ran from 4 to 6 m; the file gives the layer from 2 to
8 m, twice the volume (#678).

**Effect.** Material is missing over each taper, unless another sample of the blade falls inside it.
A step written as two rows at one span position was misread as well: interpolation at the position
gives the second value, so the layer thinned all the way from the row before (4, 4, 2, 2 mm at 0,
0.5, 0.5 and 1 of the span gave 3 mm at a quarter). The wall thicknesses
the reader gives the blade had the tapers, and misread the steps in the same way.

**Affected versions.** 0.9.9 to 0.9.19. A model that takes its layers from a file with such tapers
has to be built again.

**Root cause.** `windio_layer_extents` kept the samples where the layer has thickness and began and
ended the extent at the first and last of them. The samples hold the row where the thickness
reaches zero, and that row was dropped with the rest. The windIO documentation gives no rule for
values between rows; the reader is linear there everywhere else, and other readers of the format
also reach zero at the zero row.

**Fix.** The table is read as pieces (`_live_pieces`), each with the zero row it grows from or fades
to. Two rows closer together than the thickness that comes or goes between them are a step, not a
taper, and so are a missing value, the table's own ends (BG-227) and a position given twice, whose
first value `_nd_table` moves inboard by 1e-8 of the span. A layer with thickness on both sides of
such a position is two extents that meet there, so the mesh has a row on the step, and a cut on it
keeps the one that begins there (`blade.hosts.extents_at`). A layer's arc window often closes
on the zero row, or leaves a partition there; the extent then has the narrowest window at that row.
A layer thinner than the coincidence tolerance is not listed: not on a shell element
(`assign_layer_extents`), in a section cut or at a point (`SectionJet.layer_assignment`,
`point_layers`), or in `section_solid_mesh`. A wall thinner than that takes the reader's floor,
since a section with a wall of a few picometres cannot be built.

**Limit.** A web still begins and ends at the first and last rows where its layers have thickness
(BG-279).

**Test.** `tests/blade/test_windio_layers.py`, the tests that name BG-273.

**Status.** Fixed (#752, closes #678).

## BG-279

**Symptom.** `blade_from_windio` starts a web at the first grid row where one of its layers has
thickness and ends it at the last. Where the layers grow from zero or fade to zero between two rows,
the web and its layers are missing over the taper, with no error. With the rows 0, 0, 4, 4, 0, 0 mm
at 0, 0.2, 0.4, 0.6, 0.8 and 1.0 of the span the web runs from 0.4 to 0.6 (#680).

**Root cause.** `end_webs_with_their_layers` narrows a web to the rows where its layers' tables are
positive (BG-142), as the layer extents did before BG-273. A web cannot simply run to the zero row:
its wall would have no thickness there, and the reader's floor for a missing gauge would put a full
wall at that row.

**Status.** Open (#680).

## BG-289

**Symptom.** A windIO layer whose edge moves from one partition of the section into the next between two
span samples is too narrow on both of them over that bay, with no error (#698). Beside a web's foot, two layers
that share an edge in the file then leave a strip of wall between them that has only the layers around it.

**Effect.** The strip is narrow, but it opens the wall of a cell: a section
analysis that takes its laminates from the layers gets far too little torsional stiffness there.

**Affected versions.** 0.9.9 to 0.9.19 and `main`.

**Root cause.** `windio_layer_extents` finds the partitions a layer covers at span samples and joins them. The
place where an edge crosses a partition's end is not a sample. The part on the partition it enters begins at the
next sample that has it, or is dropped where that is the last; on the one it leaves, the edge runs straight to
the next sample. There is a second cause, with a much narrower strip. Each layer is read at the rows of its own tables. Two
layers that share an edge but have other rows, one with thickness rows at 0, 0.5 and 1 of the span and one at 0 and
1 say, follow the same edge along slightly different lines between those rows, so a gap or an overlap of well under a
millimetre stays between them.

**Workaround.** Pass more span samples (`zs`) to `layer_extents_from_windio`; the strip gets shorter along the
span with their spacing.

**Status.** Open (#698).

## BG-331

**Symptom.** `section_solid_mesh` refuses a section whose blunt trailing edge is just as deep as a skin is thick:
"2 elements of the section solid mesh are inside out". A base 5 µm lower or 30 µm higher meshes. Reproduction:
the script in #756, a 21 % thick symmetric section of 1 m chord with a 4.6808 mm base and 3 mm skins, pinched or bonded.

**Effect on results.** None is wrong: the section has no mesh.

**Affected versions.** None that is released. `main` from #656 until this fix; the check added in #700 refuses
it. 0.9.18 and 0.9.19 mesh it.

**Root cause.** The last disc on the base touches the base and both sides. Its radius is 3.002 mm here, for a skin of
3.000 mm. A base is taken as closed by the two skins up to one merge distance (0.001 of the element size) past the skin's
thickness. The wedge between the skins then starts 2 µm behind that disc's centre, where the base's own
two columns start, so its first column crosses them.

**Why the tests missed it.** The range of bases is 30 µm wide, and the tests' bases were round multiples of the skin.

**Similar code.** `layered_solid_mesh` takes its columns from the shell mesh, not from this rule, and does not have the fault
(run at a base 10 µm under, at and 10 µm over).

**Fix.** A wedge that starts at that centre to rounding, or behind it, has no columns of its own: the
base's columns follow the walls directly. Other sections keep their meshes.

**Check that now catches it (code to code).** In `tests/mesh/test_solid_blunt_base.py`,
`test_a_base_just_as_deep_as_a_skin_has_no_folded_element_bg331` takes bases from 5 µm under to 40 µm over, and
`test_blunt_bases_near_one_and_two_skins_high_mesh_bg331` takes 16 random sections with bases of one to two skins. Every
wall's area is the section's own to 1 mm².

**Status.** Fixed (#758, closes #756).

## BG-328

**Symptom.** On an aerofoil with a sharp trailing edge and a bonded (medial) closure, `section_solid_mesh`
puts the bond's last node where the two skins' outer lines would meet if they were straight, and not at
the outline's tip. No error is raised. Public reproduction: the script in #751, a NACA 0012 of 1 m chord with
9 mm skins and no web.

**Effect on results.** The mesh of that section ends 0.62 mm behind the outline, and its bond has 1.3 % too
much area in 0.9.15 to 0.9.19 and 0.43 % too much (0.6 mm²) on `main`, where the bond has more columns (BG-250).
With 3 mm skins the node is 0.06 mm out. The skins are not affected.

**Affected versions.** 0.9.15, the first with this mesh, to 0.9.19 (each was run), and `main` at df46b5e6.

**Root cause.** `_tip_point` gives the outline's farthest vertex for a pinched edge. For a bond it gave the mitre's
point of the loop's corner, half a gauge over the sine of the half angle past the corner. That is the tip only
where both sides are straight from the corner on. BG-250 made it the outline's vertex where the outline runs on
past the mitre's point (a cusp), and left the other side: a wall that curves inwards towards the tip closes
short of that point, which is then behind the blade.

**Why the tests missed it.** The test of BG-250 has cusped aerofoils only, whose tip is the farther of the two
points, and no test compared the end of a bonded mesh with the outline's end. The area checks allow 2 % of a wall
region, and the surplus is 0.43 %.

**Similar code.** `layered_solid_mesh` closes its sections with the same routine and has the same fault. A pinched
edge and an edge with a base use the outline's own points and are right.

**Fix.** Known, not merged: the bond ends on the outline's own tip wherever that is not the mitre's point. The bond's
area is then within 0.05 %. The bond's last nodes move on every bonded sharp edge, a default mesh, so the change
waits for the next release.

**Status.** Open (#751).

## BG-308

**Symptom.** `quadratic_shell_mesh` put mid-side nodes far off their edges, with no warning, where a
run of the shell graph has points close together beside one long straight piece, as a
pinched blunt trailing edge (`trailing_edge="pinch"`) gives. On a made-up windIO blade (round root,
blunt foil, 241 aerofoil points, `trailing_edge="pinch"`, `h=0.5`) 76 edges had the mid-node more
than a quarter of the edge from its middle, the worst 0.89 m from an edge 52 mm long (#724).
Where a node so far off folds an element, `quadratic_shell_mesh` raises a `FoldedElementsWarning`
and still returns the mesh (`strict=True` refuses it); where it does not fold one, there is no
warning. On the made-up flatback-to-sharp blade of `tests/test_quadratic_fold_warning.py`
(`2D-F-LC-0R`, `trailing_edge="pinch"`, `h=0.4`) 13 of 813 curved elements fold; with
`trailing_edge="medial"` none do.

**Affected versions.** 0.9.18, 0.9.19 and `main` at a9031f4 measured (the 13 folds above on each;
the field's overshoot on 0.9.17 too); the
patch's spline is older (plan G20), so earlier versions are likely affected; not known yet which.
Linear shell meshes are not affected: their nodes lie on the cut.

**Effect on results.** Every value read from a partition's patch where such a run is: the quadratic
shell mesh's mid-side nodes, and the folded elements and wrong stiffness and mass they give, node curvature fields (`mesh/shell/fields.py`), joint angles
(`blade/joints.py`), fibre rules and tows. The blade field's run curves (`blade/field.py`,
`RunCurve`), so `BladeField` and the probe, between a run's points. At a pinched blunt trailing edge the field ran past the edge: on a made-up prismatic section (21 % thick, 1 m chord, 3 mm skins) by 0.15 mm at a 3 mm base, 1.05 mm at 5.5 mm, 3.5 mm at 12 mm, 8.3 mm at 25 mm and 14 mm at 40 mm (0.9.17, 0.9.19 and `main`). Its frames there (`reference_frame`, and the `e1`/`e3` of the section and layered solids that read them) were off by up to 77 degrees over the base's length, with no warning, and the field added stations up to its cap of 257, which no count of stations closes, so `layered_solid_mesh` took minutes; only `report.cap_hit` said so. Runs without such a piece
(the default trailing edge, webs, caps) are off by a fraction of a millimetre.

**Root cause.** `PartitionPatch` threads one not-a-knot cubic spline (`_spline_second`) through all
of a run's points at each station, and `RunCurve` does the same. Beside points close together the
spline over a long straight piece bows far off it.

**Why the tests missed it.** The patch tests use made-up runs with evenly spaced points, and the
quadratic mesh's checks (`check_quadratic_shell_mesh`, the fold warning) test the elements' Jacobians,
not where the mid-side nodes lie: a node metres off can still give a positive Jacobian. Where one
did fold an element the mesh was returned with only a warning, which a long run can lose. The fold
warning's own test folded a pinched trailing-edge skin only through this overshoot, so it was read as
a property of the pinch; it now forces the fold by putting the free spline back, and a second test
checks that the same mesh no longer folds.

**Similar code.** `mesh/solid/section.py` already keeps such an edge straight (`_edge_curvatures`,
bowed by at most a share of the wall's gauge), so the solid mesher does not have the fault.
`blade/field.py`'s `spline_derivatives` uses the plain spline too; it is not called on cuts.

**Fix.** `blade/patch.py` `bowed_seconds` keeps an edge straight wherever the spline would bow more
than the cut's own tolerance (`Tolerances.fidelity` times the chord; the bound `(|m_k| + |m_k+1|) h^2 / (9 sqrt 3)` holds along
the whole edge, an S-shaped one too), and splines the points either
side on their own. A straight edge is the cut's own outline, so keeping one never puts the patch
further from the blade than the cut is. `PartitionPatch` and `RunCurve` use it. `quadratic_shell_mesh`
then checks the mid-side node of every edge along a station on a sheet (`_hold_to_curvature`); an
edge across a bay is left out, as its offset can come from the span's curvature (a root transition,
prebend, a curved taper), which no cut gives. An edge is judged on the piece of its partition it
lies on (a partition can come in pieces); one with no piece within the cut's tolerance of both its
ends, as on a sizing row between the patch's stations, is not judged and is counted as `unchecked`
in the event. Of all curves joining the edge's
ends with curvature at most `k`, the circular arc lies furthest from the chord:
`(1 - sqrt(1 - (k L / 2)^2)) / k` for an edge `L` long while `k L <= 2`, else half the arc length.
`k` is the largest curvature of the circle through three neighbouring points of the cut between the
corners (exact on a sampled circle). The limit is never less than the outline's own height over the
edge (a corner of a pinched edge), plus the cut's tolerance. A node beyond it goes on the cut, with a
`fallback` event. If the cut has none nearer, it is refused. On the made-up blade, no edge is
then off by more than a quarter, and the worst is 7 mm on a 19 mm edge at a true corner.

A field that stops at `max_stations` with a bay still further from the blade than the fidelity
tolerance now records a `clamp` event that names the bay, its run and its gap, beside
`report.cap_hit`.

**Check that now catches it.** `tests/blade/test_patch_overshoot.py`: the plain spline's overshoot,
the bowed spline, an S-shaped edge, `RunCurve` and `PartitionPatch` within the cut's tolerance, the limit against a
circle's sagitta (equations), and a far mid-node put on the cut. `tests/test_quadratic_fold_warning.py`
counts the folded curved elements of the made-up pinched blade: none (13 without the cure). `tests/blade/test_field_probe.py` checks the `clamp` event of a field stopped at its cap.

**Status.** Fixed (#763, closes #724).

## BG-309

**Symptom.** In 0.9.18 a layer's span window end a hair past a regular row of the partition shell
mesh became a row of its own, so the mesh had a bay a fraction of a millimetre long, a row of sliver
elements, with no warning. On the gallery layout 2D-F-LC-0R at `h=0.12` a cap layer ending 0.04 mm
past a regular row gives a bay 0.04 mm long (#725).

**Affected versions.** 0.9.18 (window ends as rows came with it); fixed in 0.9.19.

**Effect on results.** Meshes with layer extents: a row of elements a fraction of a millimetre long,
whose stiffness and time step are those of slivers.

**Root cause.** That of BG-224: `_partition_mesh` placed the regular rows first and added the window
ends after them, so an end close to a regular row did not stand on it. BG-216's merge joined an end
only to rows placed before it, not to the regular rows. BG-224's entry gives the short pieces as 0.1
to 0.5 of an edge; this is the extreme of the same fault.

**Why the tests missed it.** BG-224's test puts the end 0.3 of an edge from a row, and BG-216's two
ends a hair apart from each other, not an end a hair from a regular row.

**Similar code.** Ribs and observed events were placed before the regular rows already.

**Fix.** That of BG-224 (#625): the window ends are rows before the regular rows are filled in.

**Check that now catches it.** `tests/mesh/test_shell_event_rows.py::test_a_window_end_a_hair_past_a_regular_row_makes_no_sliver_bay`
fails on 0.9.18 and passes on 0.9.19 and `main`.

**Status.** Fixed (#625, closes #725).

## BG-330

**Symptom.** `section_solid_mesh` refuses some sections with a blunt trailing edge between one and two skins high:
"the section is thinner than two wall stacks in more than one place". The edge is the only thin place.
Reproduction: the script in #755, an 18 % thick symmetric section of 1 m chord with a 4.5 mm base and 3 mm skins, pinched.

**Effect on results.** None is wrong: the section has no mesh.

**Affected versions.** 0.9.18, 0.9.19 and `main` at 27deb0d0. 0.9.15 to 0.9.17 mesh it (each was run).

**Root cause.** The mesher looks for the thin stretch at 1024 places round the loop. On this section one place
on each side of the edge is thin, with a medial depth of 2.989 and 2.994 mm in a skin of 3.000 mm. The two places
between them stand on the base. The base is thin too, 1.5 mm, but a quick screen on the distance across
the section passes over it: square to a base that distance is the blade's length. So one stretch counted as two, and
two were joined only where they were less than a skin apart. Here they are 4 mm apart. The depths are right, and the
tolerance on them is not the cause.

**Workaround.** Use a slightly different base height or skin thickness.

**Status.** Open (#755).

## BG-332

**Symptom.** On a blade with a pinched blunt trailing edge, `layered_solid_mesh` leaves out one corner of the base. The outer
face runs from the base's other corner straight to a point on the skin 3 to 10 mm ahead. For some bases the elements beside that cut turn over and the blade is refused: "2 elements of the layered solid are inside out".
Reproduction: the script in #757.

**Effect on results. Silent.** On a 21 % thick section of 1 m chord with 3 mm skins and bases of 4.3 to 6.5 mm, the mesh is
16 to 27 mm² of trailing skin short per section, 0.2 % of the walls. Lower and higher bases lose less: 3 to 8 mm² from 0.5 to
3 mm, 11 to 12 mm² at 9 and 14 mm. Smaller elements do not cure it.

**Affected versions.** 0.9.18, 0.9.19 and `main` (each was run). `section_solid_mesh` does not have it. Bonded (`medial`) edges have a
larger fault of the same kind (BG-334).

**Root cause.** `layered_solid_mesh` takes its columns from the shell mesh. The section mesher then does not look for a base that
the two skins share, so the wedge ends on one corner and no column stands on the other.

**Why the tests missed it.** The tests of blunt bases mesh one section. No test compares a layered blade's wall areas at a pinched
blunt edge with the section's own.

**Workaround.** Compare the walls' area with `section_at(z).solid_regions()`, or mesh the sections with `section_solid_mesh`.

**Status.** Open (#757).

## BG-333

**Symptom.** At a bonded (`medial`) blunt trailing edge, `section_solid_mesh` gives more than half of the bond to the two skins
beside it. It happens in a narrow range of base heights just below the one where the section's bond goes.
Reproduction: the script in #759.

**Effect on results. Silent.** On a 21 % thick symmetric section of 1 m chord with 3 mm skins and bases of 2.1 to 2.3 mm, the
bond has 1.4 to 1.7 mm² where the section has 4.5 to 3.7 mm². The skins hold the rest: the outline and the total area are right.
The bond's own stress and its share of a load are wrong; the section's stiffness hardly moves.

**Affected versions.** `main` at 27deb0d0. 0.9.15, 0.9.17, 0.9.18 and 0.9.19 (each was run) have too much bond there instead, 8.9 mm²,
as at other low blunt bases (BG-250, BG-251). Pinched edges have no bond. `layered_solid_mesh` has too much bond
there for a reason of its own (BG-334).

**Root cause.** The wedge leaves out a column that is less than half the last disc ahead of the base's own columns, to have no
sliver there. It asked the same of the column where each skin ends. That column is the border between the skin and the bond, so the
border moved to the base's column.

**Why the tests missed it.** The tests of bonded blunt bases allow 1 mm² a region, and none of their bases is in the range. The area
check allowed a region an element's worth of difference, some 100 mm², so a bond of 4 mm² could not fail it.

**Workaround.** Compare the mesh's `region_areas()` with `solid_regions(cut)`, or change the base's height by a tenth of a skin.

**Status.** Open (#759).

## BG-334

**Symptom.** On a blade with a bonded (`medial`) blunt trailing edge, `layered_solid_mesh` runs the bond on behind the base, to the
point where the two skins' outer lines would meet. Reproduction: the script in #760.

**Effect on results. Silent.** On a 21 % thick section of 1 m chord with 3 mm skins the mesh ends 1, 2 and 4 mm behind the edge for
bases of 0.5, 1 and 2 mm, and has 8.9 mm² of bond where the section has 8.6, 7.9 and 4.9 mm². With 4 mm skins and a 3.5 mm base it
has 28.6 mm² of bond where the section has none. With a 4 mm base and 3 mm skins, where there is no bond either, one corner of the
base is left out, 3.3 mm². Smaller elements do not cure it.

**Affected versions.** 0.9.15, 0.9.17, 0.9.18, 0.9.19 and `main` at 27deb0d0 (each was run). `section_solid_mesh` ends the
bond on the base (its own fault there is BG-333).

**Root cause.** `layered_solid_mesh` takes its columns from the shell mesh. The section mesher then does not look for a base, so the
wedge ends in one point. BG-332 is the same fault at a pinched edge.

**Why the tests missed it.** The tests of blunt bases mesh one section, and those of layered blades have sharp or wide edges. No test
compared a layered blade with an exact volume, or its outermost node with the outline.

**Workaround.** Mesh the sections with `section_solid_mesh`, or compare the bond's `region_volumes()` with the section's `solid_regions`.

**Status.** Open (#760).

## BG-284

**Symptom.** A windIO layer whose start and end arcs meet between two span samples stopped at the last
sample where it was still open, with the width it had there, and with no error. With the arcs 0.05 to
0.35 and 0.2 to 0.2 over the span, and thickness rows at every quarter, the layer ran to a quarter of
the span; its edges meet at a half (#693). A layer that opens between two samples started late in the
same way, and one that is open at one row only was lost, or read as a wrap of the whole loop.

**Effect.** The rest of the layer is missing, up to half of it on the example. The mesh has a blunt end
where the file has a point.

**Affected versions.** 0.9.18 and 0.9.19 (the rule that a closed window places nothing came with BG-130).
A model that takes its layers from a file with such a layer has to be built again.

**Root cause.** The fault of BG-273, in width: `windio_layer_extents` kept the samples where the window
is open, and the place where the edges meet was not a sample.

**Fix.** The arc tables are linear between their rows, so the place where the two edges cross is known
(`_closings`). It is a sample, and the layer has the narrowest window there, on the partitions it has
beside it. Two rows closer together than the width that comes or goes between them, in metres along
the outline, are a step and not a taper, as in BG-273: the layer stops with its width.

**Limit.** Where a layer's edge crosses from one partition of the section to the next between two
samples, its part on each partition still ends at a sample. windIO gives no rule for values between
rows; the reader is linear.

**Test.** `tests/blade/test_windio_layers.py`,
`test_a_layers_edges_follow_their_own_rows_and_meet_where_the_file_says`: a layer that closes, one that
opens, one open at one row only and one that closes in a step, each with the file's area.
`test_a_zero_width_window_places_nothing_there` expected the fault (a start at the first sample with
width) and now expects the start at the row where the layer opens.

**Status.** Fixed (#765, closes #693).

## BG-286

**Symptom.** A windIO layer's edge that bends at a row of its own arc table ran straight past the bend,
with no error, unless the layer's thickness table or the blade had a row there too. With the end arc
0.05, 0.18, 0.05 at 0, a half and 1 of the span, and thickness rows at 0 and 1, the layer had the
width of its ends all along (#694).

**Effect.** The layer is too narrow or too wide between the samples.

**Affected versions.** 0.9.9 to 0.9.19.

**Root cause.** Each windIO table has its own span grid, and one table was read at the rows of another.
`windio_layer_extents` sampled the thickness rows and not the arc rows. The same pattern was in two more
readers: `web_position_table_from_windio_structure` read a web's end arcs at the rows of its start arcs,
and the skin gauge asked at the thickness rows alone whether a layer goes all round.

**Fix.** Each reads the rows of all the tables it combines.

**Still open.** `resolve_arc_widths` turns a width in metres into an arc at the aerofoil positions and
at the width's own rows, not at the rows of the chord. Where the chord bends between them, a band of
constant width in the file is a little too wide or too narrow, with no error.

**Similar code.** The cap windows, the web feet and the chord with the pitch axis already use the rows
of both tables. A web layer covers its web whole, so its web's arcs only choose the web.

**Test.** `tests/blade/test_windio_layers.py` and `tests/test_windio_web_positions.py`, the tests that
name BG-286.

**Status.** Open in part (#694): widths in metres. Fixed for the arc tables and the web ends in #765.

## BG-317

**Symptom.** Where the skin slants across a web, a spar cap that stops in the web was given a few millimetres of skin
past the web's foot in the section cut (#730). The shell mesh then kept a column of narrow elements beside the foot, with
one count along the span from root to tip. There was no warning and no recorded event.

**Effect.** The section's solid regions keep their total area; about 8 mm2 of skin at each end changes its name. A
reader that gives the cap's run the cap's thickness counts more cap than there is. On a made-up blade 2 m long with 30
degrees of root twist and 9 mm caps, the suction side's run at the root was 118.1 mm long where the cap's own wall is
114.6 mm and the skin between the webs' feet 114.1 mm: 66 mm2 of extra cap, 1.4 % of the section's area. A user measured
1.4 % on mass per length and 0.7 to 1.7 % on bending stiffness there. The shell mesh had elements 1.3 mm to 4.0 mm wide
beside the feet at 25 mm elements. On a second made-up blade, 1.4 m long, a node was 0.44 mm from a foot at 12 mm elements.

**Affected versions.** 0.9.18 and 0.9.19 (measured). 0.9.17 cuts the section right; the fix of BG-207 (#598) brought it in.

**Reproduction.** The two blades of the test below.

**Root cause.** A cap's end is paired with the skin square to the skin. A web that is not square to the skin puts its foot
elsewhere, off by the cap's depth times the tangent of the slant: past the pair at one web, short of it at the other.
`split_skin_at_cap_footprints` judged the piece past the foot by its length. Since BG-207 it is kept as cap when it is
longer than the skin is thick and than half the web, which a slant of 30 degrees reaches with a cap 9 mm thick. Length
cannot tell a cap that runs on past its web from one whose end is only projected past it.

**Fix.** `feet_where_it_stops` looks at the cap's own end. Where it is within half the web's thickness of the web's
mid-line, and the cap goes across the web there, the cap stops in that web, and its place on the skin is the web's foot,
on either side. A cap that runs on past the web's face keeps its piece, as BG-207 asks. So does one that turns to lie along
the web at a round nose, short of the mid-line: near the tip of some layouts the nose is no deeper than that, and the cap is
bonded to the skin past the foot. A cap whose end pairs short of the foot is filled up to the foot. Where the skin panel
past the web is bonded only from the foot to the projected end,
`only_past_the_foot` says so and the panel gets no cap. `_check_cap_runs` measures the footprint the same way. In the shell
mesh a cap's end and the foot of the web it stops in are now one line at every station, where they were two lines that the
mesher had to join.

**Why the tests missed it.** BG-207's test has a cap that runs on past its webs by 40 mm on an untwisted section, and the
catalogue's sections are nearly square to their webs: 115 of 5,530 cuts tried on 114 layouts have the fault, at 0.3 to 1.5 %
of the cap's width, most of them in the first fifth of the span and the rest where a cap nears the nose
further out. No check compared a cap's run with the inputs where a cap ends on a web.

**Similar code.** The section solid mesh takes its region names from the same split, so it had the fault too: on the
first blade 7.9 mm2 and 6.8 mm2 of skin were named cap at the root, 0.6 % of each cap. The same fix cures it. The shell
mesh reads the same runs. So does the layered solid mesh of a span: on the first blade it had 7.9 mm2 and 6.9 mm2 too much
cap at the root, and the same fix cures it.

**Check.** `tests/section/test_cap_stops_in_its_web.py`: a cap's run goes from foot to foot at five twists and two cap
thicknesses (equations), the rule itself, for a cap that crosses a web and one that lies along it (equations), and no narrow
column beside a foot (numerics).

**Status.** Fixed (#764, closes #730).

## BG-336

**Symptom.** A section cut exactly at the span position where one layer extent ends and another begins
has both of them, with no error. A spar cap of 6 mm in two ply groups that meet at 3 m has 12 mm of plies in
the cut at 3 m, and 6 mm in a cut a micrometre to either side (#766).

**Effect.** `SectionJet.layer_assignment` and `point_layers` report a wall that is too thick, and
`section_solid_mesh(extents=)` builds it. Section stiffness taken from such a cut is too high. A layer that ends
where nothing begins is still in the cut at its end, though the blade's own wall there is the one past the end.
A shell mesh that is given the extents is right: each end is a row, and an element takes its layers at its
middle. In a shell mesh built without them, an element whose middle is exactly on such a position has both
layers and is flagged in `straddles`.

**Affected versions.** 0.9.12 to 0.9.19; `section_solid_mesh` from 0.9.18, where it began to take extents. A
cut moved by a micrometre avoids it.

**Root cause.** A layer's span window was read with both its ends in it, so two windows that meet share a
position. BG-273 dropped the one that ends, but only where the one that begins has the same layer key.

**Fix.** One rule for every reader of a cut (`extents_at`, decision 0061): a window holds its start and not its end, except
where the layer's wall ends there too: at the tip, or at the end of a web, a cap or a bay of the skin. Which walls
go on is read from the section just outboard, and only where a layer ends on the cut. The element's middle follows the rule in `assign_layer_extents` (R9, section 3.27).

**Similar code.** `LayerExtent.contains` still includes both ends: it says whether a point is in the band, not
which layers a wall has there. `layered_solid_mesh(layers=)` refuses `SpanLayer` sub-layers that meet at a
station, with an error, since it reads both ends too; that is not changed here.

**Test.** `tests/blade/test_layer_ends_on_a_cut.py`.

**Status.** Fixed (#771, closes #766).

## BG-338

**Symptom.** A user reports that `BladeGeometry.section_at` raises a `TypeError` at `z = 5.55e-17`, a span
position that is zero up to round-off (#772). The traceback and the blade's options are not known yet.

**Effect.** The call stops with an error, so no wrong number is given. A run that cuts at such a position
cannot go on.

**Affected versions.** 0.9.19 as reported; others not known yet.

**Reproduce.** Not found yet. On a made-up blade, none of these raise on main or on 0.9.19: `section_at`
at `5.55e-17`, `-5.55e-17` and `1e-13` with the pinch and the medial trailing edge, on blades whose root
station is at `0`, `5.55e-17`, `-5.55e-17` or `1e-10`; `probe` at `s = 0` and `s = 5.55e-17` on both planes,
with `layer_assignment` of extents that start at `0`; `shell_mesh` and `column_shell_mesh`; and a blade
from `BladeGeometry.from_section` with a root circle blend. The script list is on #772.

**Root cause.** Not known yet. `section_at` rounds `z` to 9 decimals before it builds a cut (`_cut_key`),
so every call inside it sees `0.0`. A fault that needs the raw value would be in code that reads `z` outside
that key: a caller's own span law, a section jet's `z` (`probe` keeps `z_at(s)` unrounded, `5.548e-17` at
`s = 5.55e-17`), or a field station.

**Fix.** Not known yet.

**Status.** Open (#772).

## BG-340

**Symptom.** The shell mesh's own `thickness`, `layers` and `layer_thicknesses` come from one section, the row
at the root end of the element's bay (BG-067). A wall that thins along the span is therefore too thick in
every bay, and one that thickens too thin, with no error: the volume is out by half a bay times the change of
gauge, on one side always, and falls only in step with the bay length. A change that starts and ends inside a
bay is missed. A mesh whose layers are put on with `apply_layer_extents` reads its layers at the element's
centre and is not affected in that way (BG-342).

**Affected versions.** 0.9.19 and main fbf5877f; earlier releases not checked.

**Reproduction.** A 4 m elliptic blade (thickness ratio 0.4, chord 2 m), layout `2D-F-LC-0R`, webs at 0.35 and
0.60 of the chord, skins 10 mm, webs 10 mm, caps 20 mm over 0.45 to 0.65; `shell_mesh(blade, h=0.4)`, whose
rows are 0.2 m apart. With a cap that grows from 5 mm to 30 mm between 1.3 and 2.7 m, both caps have 3.6 %
less volume than the sections integrated along the span. With skins that thin from 20 mm to 5 mm there, every
skin panel has 2.9 to 3.0 % more. With constant gauges the caps agree to 0.01 %.

**Root cause.** `_partition_mesh` (`mesh/shell/partition_mesh.py`) takes one owning station per element so
that a stack and its eccentricity belong together (BG-067), and that station is the bay's root row.

**Fix.** The wall is the partition's in the section half-way along the bay, still one section per element
(R9.11): the mean of a gauge that runs straight along the bay, with a second-order error otherwise. `ShellMesh.wall_z` says
where; `owner_z` still names the partition, at the bay's root row. Walls shared between partitions and the
trailing-edge bond read the same section. Where that section does not have the partition the root row's wall
stands. A change of gauge inside a bay is still seen only if it is there half-way (as BG-342). On the blade
above the caps and the skins agree with the sections as with constant gauges: the caps within 0.01 %, the
skins within 0.15 %. No node, element or partition moves.

**Similar code.** `assign_layer_extents` reads a layer at the element's centre, so it did not have the fault. A
reader that takes a section at `owner_z` or `z0` to rebuild an element's wall has it still, and should use
`wall_z`.

**Why the tests missed it.** Tests compared an element with the section at its owning station, which it
matched by construction. `tests/mesh/test_shell_wall_station.py` now compares each wall layer with
its gauge integrated over the element's bay, on a tapered blade.

**Status.** Fixed (#786, #778).

## BG-341

**Symptom.** On a shell mesh built without the extents' own lines, an extent that lies inside one element and
holds none of its nodes gives the element all of the layer or none of it, and `straddles`, the flag that is
there to say so, is false. The same holds for `assign_sub_partitions`. An extent with `mesh_lines="span"`
whose span window ends inside an element is also all or none, and is never flagged. A mesh built with the
extents as its `sub_partitions` has rows and lines at their edges and is not affected.

**Affected versions.** 0.9.19 and main fbf5877f; earlier releases not checked.

**Reproduction.** A 4 m elliptic blade (thickness ratio 0.4, chord 2 m), layout `2D-F-LC-0R`, webs at 0.35 and
0.60 of the chord, skins 10 mm, webs 10 mm, caps 20 mm over 0.45 to 0.65; `shell_mesh(blade, h=0.4)`, whose
rows are 0.2 m apart. A 2 mm layer over `t` 0.02 to 0.05 of a skin panel or a web, `mesh_lines="all"`, is on
no element; one over `t` 0.1 to 0.2 of a cap has 3.6 times its volume. A layer over 0.2 to 0.7 of a bay's
length has twice its volume, with either `mesh_lines`. No element is flagged in any of them.

**Root cause.** `_strictly_both_sides` (`mesh/shell/fields.py`) asks whether some nodes are inside the band
and others outside; a band between the nodes has none inside. `_span_share` measured a span end only within `e
h` of a row.

**Fix.** Proposed: the flag is also true where nodes lie on both sides of the band, across the host or along
the span. A "span" extent takes the share of the element's span that its window covers, wherever its ends are.

**Why the tests missed it.** The tests of the flag use bands wider than an element.

**Status.** Open (#779).

## BG-342

**Symptom.** `assign_layer_extents`, `assign_sub_partitions` and `sample_thickness` read a thickness law at
the element's centre. Where the law bends or steps inside the element, the element's volume of the layer is
wrong, with no error, also on a mesh built with the extents as `sub_partitions`: only the ends of a window get
rows, not the knots of its thickness. A law that is linear over the element is right.

**Affected versions.** 0.9.19 and main fbf5877f; earlier releases not checked.

**Reproduction.** A 4 m elliptic blade (thickness ratio 0.4, chord 2 m), layout `2D-F-LC-0R`, webs at 0.35 and
0.60 of the chord, skins 10 mm, webs 10 mm, caps 20 mm over 0.45 to 0.65; `shell_mesh(blade, h=0.4)`, whose
rows are 0.2 m apart. A 2 mm layer on a skin panel that rises to 20 mm and back within 0.12 m, about the
middle of a bay, has 14.5 % too much volume over the blade. The same peak beside a row would be missed.

**Root cause.** One evaluation of `thickness_at` per element in `mesh/shell/fields.py`.

**Fix.** Not made. Rows at the knots of the thickness laws would change meshes; the mean of the law over the
element would change layer thicknesses. Either is the maintainer's decision. Until then: give `zs`, or an
extent for each stretch, with rows at the knots.

**Why the tests missed it.** Tests use constant thicknesses or laws linear over an element. The check that
would catch it: a layer's volume on the mesh against the integral of its law.

**Status.** Open (#780).

## BG-343

**Symptom.** Where the section's partitions change and change back between a mesh row and the middle of the
bay, the shell mesh gives the bay's elements the layout of the rows, with no error. A cap edge that dips off a
web foot and back at one knot of its table does that. The partitions of the short stretch are on no element,
and the cap is too wide there.

**Affected versions.** 0.9.19 and main fbf5877f; earlier releases not checked.

**Reproduction.** A 4 m elliptic blade (thickness ratio 0.4, chord 2 m), layout `2D-F-LC-0R`, webs at 0.35 and
0.60 of the chord, skins 10 mm, webs 10 mm, caps 20 mm over 0.45 to 0.65; `shell_mesh(blade, h=0.4)`, whose
rows are 0.2 m apart. With the cap's aft edge at 0.65 but for 0.55 at 2.05 m, with knots at 2.02 and 2.08 m,
`skin_pressure_surface:bay_2` lives from 2.034 to 2.066 m and no element has a share of it; both caps have
0.37 % too much volume over the blade.

**Root cause.** `_Bays.changes` (`mesh/shell/partition_shares.py`) compares the two rows and the section
half-way between them only (BG-240). The windIO reader had the same fault (BG-137).

**Fix.** Proposed: the bay is also read at the knots of the blade's span laws inside it
(`blade.topology.span_law_knots`); a knot whose partitions are those of neither row makes the bay one whose
layout changes, and is a level of it.

**Why the tests missed it.** The tests of BG-240 put the change across the middle of a bay.

**Status.** Open (#781).

## BG-344

**Symptom.** On a mesh from `quadratic_shell_mesh`, a layer that covers part of an element across its host
(`mesh_lines="span"`, or an edge beside a mesh line) gets a wrong share, with no error. Linear meshes are
right.

**Affected versions.** 0.9.19 and main fbf5877f; earlier releases not checked.

**Reproduction.** The blade of BG-341 at `h=0.5`, made curved. A 2 mm layer over `t` 0.02 to 0.05 has 11 % too
little volume on a skin panel and 20 % too little on a web; over `t` 0.1 to 0.63, up to 0.15 % off.

**Root cause.** `_element_shares` (`mesh/shell/fields.py`) clips the polygon of all the element's nodes in
order. A curved element lists its corners, then its mid-side nodes, so that polygon crosses itself.

**Fix.** Proposed: the corners alone are the element's outline. `layer_share_rates` reads the same corners.

**Why the tests missed it.** The tests of shares and their rates use linear meshes.

**Status.** Open (#782).

## BG-345

**Symptom.** `assign_layer_extents` passes over an extent whose host is not on the mesh, a misspelt name
included. `SectionJet.layer_assignment` passes over an extent on the trailing-edge bond of a medial closure,
which the shell mesh does place, because a cut's segments are those of the loop and the webs. Neither raises
nor records an event. The section solid mesh does record one.

**Affected versions.** 0.9.19 and main fbf5877f; earlier releases not checked.

**Reproduction.** A 4 m elliptic blade (thickness ratio 0.4, chord 2 m), layout `2D-F-LC-0R`, webs at 0.35 and
0.60 of the chord, skins 10 mm, webs 10 mm, caps 20 mm over 0.45 to 0.65; `shell_mesh(blade, h=0.4)`, whose
rows are 0.2 m apart. An extent on `"nosuchhost"` is accepted and covers no element. On the same blade with a
NACA 0018 section and `trailing_edge="medial"`, an extent on `trailing_edge_bond` covers 20 elements of the
shell mesh and no segment of the cut.

**Root cause.** Both look extents up by the host of each element or segment and never ask which were not used.

**Fix.** Proposed: an extent whose region has no wall on the mesh raises `ValueError`; one whose partition has
no element on this mesh, and one on a cut's bond, is reported as a `clamp` event.

**Why the tests missed it.** No test gave an extent a host that is not there.

**Status.** Open (#783).
