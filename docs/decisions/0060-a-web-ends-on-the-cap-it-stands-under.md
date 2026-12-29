# 0060. A web ends on the cap it stands under

*Accepted by the maintainer on 2026-12-29, with the default changed. A change of
convention, not a bug fix: (R5.7) cut the webs out of the caps on purpose, and the
polygons and the distance fields followed it. Related: the layered case, BG-276, and
[0042](0042-section-regions-tile-the-section.md), which says that regions tile and is
silent on which member has the ground where two meet.*

**Decision.** Where a web and a spar cap claim the same ground:

1. **The cap goes on past the web on both sides:** the cap is whole and the web ends on
   the cap's inner face. A leaning web ends on the same face, along its own lines, so its
   foot is cut at the angle it leans.
2. **The cap ends at the web** (a box cap between two webs, or a band whose edge falls
   inside the web's width): as before, the web runs to the skin and the cap ends on the
   web's face.
3. **The web covers the whole width of the cap:** refused with an error where the cap is asked for
   no wider than the web. Before, the cap disappeared from the section with no error. Where the
   cavity has trimmed a wider cap to less than the web (near the tip, or where an aft web's bay
   closes), the cap has run out: the web takes its place, as before, and a `clamp` event
   (`section.assembly.web_on_cap`) names the web and gives the cap's width and area that gave way.

The regions still tile the section (0042).

**How blades are built.** The usual web is made apart and glued in: its flanges are bonded
to the two spar caps, which are part of the blade's shells or bonded inside them
(Vestas patent US 11760041 B2, background). The cap's plies run under the web. A web
that passes through a cap would cut its unidirectional plies, the plies the cap is for.

**What others assume.**

| Source | Where a web meets a cap |
|---|---|
| windIO 2 | Webs are planes joining the suction and the pressure side; web layers name their web, shell layers have their own arcs. It does not say which has the ground, and no rule that shortens a shell layer at a web was found |
| SONATA (Feil et al. 2020, doi 10.1016/j.compstruct.2020.112755, Section 2.3) | Webs are attached to the innermost layer of the shell's layup: the cap is whole |
| NuMAD (user's manual, OSTI 1051715) | A web joins two points of the shell; a shell segment split by such a point keeps its material on both sides: the cap is whole |
| PreVABS (guide, laminate components) | Parts at a T joint are made in order, the second after the first is finished: the author chooses |
| PreComp (user's guide, NREL/TP-500-38929) | Not stated |
| This kernel, wall graph | Cap and skin are one stack that runs past the web's foot: the cap is whole |

No source was found that cuts a cap by a web. PreVABS and SONATA were read in their
documents, not run.

**What moves.**

- Stored sections: 54 of 120 entries, 18 of 40 layouts, in the table below. Cap area +1.0 to
  +8.7 %, web area −5.7 to −28.8 %. The caps and the webs together keep their area, and the
  walls' second moments are the same to 0.001 %.
- Stored blade (`blade.json`): none of its 1,045 numbers.
- Two tests that hold areas. BG-272's web no longer passes through the cap; its test now holds
  that the cap is whole and in one part. `test_green_is_as_close_as_hybrid_to_a_dense_reference`
  allows the Green backend, on a 161-point outline, 2 × 10⁻⁵ of a cap's area from the other backend
  on 2001 points. That limit was chosen, not derived, and on 2C-CN the error was just inside it,
  1.9 × 10⁻⁵. The cap is another shape now and the error is 2.3 × 10⁻⁵. It is the 161-point outline's
  own: 5.2 × 10⁻⁶ at 321 points, 1.5 × 10⁻⁶ at 641, and the two backends agree within 6 × 10⁻⁷ from
  2001 points up. A cap is therefore held to the same 2 × 10⁻⁵ at 321 points too, and at 161 points
  may also be off by the second-order error of a sampled outline, 4/3 of the backend's own change
  from 161 to 321 points (2.4 × 10⁻⁵ here).
- Beam stiffness, from `anisotropic-section-model`'s solid section on this kernel's mesh, of
  a made-up glass section (NACA 0024, chord 3 m, skin 6 mm, unidirectional caps 30 mm,
  ±45° webs 20 mm):

  | Layout | Axial | Flapwise | Edgewise | Torsion | Mass |
  |---|---|---|---|---|---|
  | 1C-F | +2.1 % | +2.6 % | +0.3 % | 0.0 % | 0.0 % |
  | 3D-F | +0.7 % | +0.8 % | +0.1 % | 0.0 % | 0.0 % |

  The thin-walled section of the same cut does not move: its caps were whole already. For
  1C-F its axial stiffness was 3.4 % above the solid's and is 1.3 % above it with the
  change. Carbon caps on glass webs would move more; not measured.

The stored areas, in mm² (chord 1 m, twists 0°, 15° and 35°), caps and webs each summed:

| Entries (layout, twist) | Caps, old | Caps, new | | Webs, old | Webs, new | |
|---|---|---|---|---|---|---|
| `1C-CN` 0°, 15°, 35°; `1C-F` 0° | 1803.8 | 1924.0 | +6.7 % | 488.6 | 368.3 | -24.6 % |
| `1C-F` 15° | 1793.9 | 1918.0 | +6.9 % | 504.3 | 380.2 | -24.6 % |
| `1C-F` 35° | 1760.0 | 1905.4 | +8.3 % | 591.7 | 446.3 | -24.6 % |
| `2C-CN` 0°, 15°, 35°; `2C-F` 0° | 3617.4 | 3858.5 | +6.7 % | 983.7 | 742.6 | -24.5 % |
| `2C-F` 15° | 3626.0 | 3876.8 | +6.9 % | 1024.4 | 773.7 | -24.5 % |
| `2C-F` 35° | 3584.5 | 3880.5 | +8.3 % | 1216.3 | 920.4 | -24.3 % |
| `3C-CN` 0°, 15°, 35°; `3C-F` 0° | 5417.3 | 5778.4 | +6.7 % | 1315.0 | 953.9 | -27.5 % |
| `3C-F` 15° | 5394.5 | 5767.7 | +6.9 % | 1362.1 | 989.0 | -27.4 % |
| `3C-F` 35° | 5298.8 | 5736.4 | +8.3 % | 1605.3 | 1167.6 | -27.3 % |
| `3D-CN` 0°, 15°, 35°; `3D-F` 0° | 11789.1 | 11909.4 | +1.0 % | 1315.0 | 1194.8 | -9.1 % |
| `3D-F` 15° | 11775.5 | 11899.6 | +1.1 % | 1362.1 | 1238.0 | -9.1 % |
| `3D-F` 35° | 11700.6 | 11846.0 | +1.2 % | 1605.3 | 1459.9 | -9.1 % |
| `4C-CN` 0°, 15°, 35°; `4C-F` 0° | 7226.8 | 7708.6 | +6.7 % | 1706.0 | 1224.2 | -28.2 % |
| `4C-F` 15° | 7196.7 | 7694.5 | +6.9 % | 1767.6 | 1269.8 | -28.2 % |
| `4C-F` 35° | 7069.5 | 7653.3 | +8.3 % | 2084.2 | 1500.3 | -28.0 % |
| `4D-CN` 0°, 15°, 35°; `4D-F` 0° | 14079.0 | 14319.6 | +1.7 % | 1706.0 | 1465.5 | -14.1 % |
| `4D-F` 15° | 14059.1 | 14307.3 | +1.8 % | 1767.6 | 1519.3 | -14.0 % |
| `4D-F` 35° | 13950.5 | 14241.4 | +2.1 % | 2084.2 | 1793.3 | -14.0 % |
| `5B-CN` 0°, 15°, 35°; `5B-F` 0° | 2281.0 | 2401.0 | +5.3 % | 2090.9 | 1970.9 | -5.7 % |
| `5B-F` 15° | 2288.0 | 2412.7 | +5.5 % | 2167.6 | 2043.0 | -5.7 % |
| `5B-F` 35° | 2267.9 | 2414.7 | +6.5 % | 2557.8 | 2411.0 | -5.7 % |
| `5C-CN` 0°, 15°, 35°; `5C-F` 0° | 8600.9 | 9203.4 | +7.0 % | 2090.9 | 1488.5 | -28.8 % |
| `5C-F` 15° | 8570.4 | 9193.1 | +7.3 % | 2167.6 | 1544.9 | -28.7 % |
| `5C-F` 35° | 8419.3 | 9149.7 | +8.7 % | 2557.8 | 1827.3 | -28.6 % |
| `5D-CN` 0°, 15°, 35°; `5D-F` 0° | 15567.8 | 15928.7 | +2.3 % | 2090.9 | 1730.1 | -17.3 % |
| `5D-F` 15° | 15541.9 | 15914.5 | +2.4 % | 2167.6 | 1795.0 | -17.2 % |
| `5D-F` 35° | 15402.2 | 15839.0 | +2.8 % | 2557.8 | 2121.0 | -17.1 % |

**Options that were not taken.** A setting with the old rule as the default: the fields, the
polygons, the regions and the meshes would each carry two rules, and a user who does not know of
the setting would still get the cut cap. Leaving it and refusing a blade file whose webs run full
depth under a cap: a file that asks for whole caps and full-depth webs would be refused.

**What follows.**

- In (R5.7) a cap loses only the webs that end it, and in (R5.9) a web loses the caps it ends on.
  One function decides which, `section.assembly.web_on_cap`, and the wall recipes record it for the
  fields and the polygons. `tests/section/test_web_on_cap.py` holds that the fields, the polygons
  and the section's regions give the same areas in cases 1 and 2, and that case 3 is refused.
- The layered span mesh has to follow a web's foot that changes hands. Where the aft web of a box
  ends, the cap that went on past the next web now ends at it, so that web's foot steps from the
  cap's inner face to the skin. The mesh cuts the cap into two parts at that web: the part past it
  stops as in (R14.11), and the rows under the web become the web's own. A shell column that a
  web's foot crosses along the span is a column of the solid at no station (R14 Section 3.5). Both
  were found by the span mesh's own tests, whose limits have not changed.
- Of 160 span chunks of the catalogue (40 layouts; root, inboard, mid and tip), 77 build as a
  layered solid before and after, and none is newly refused. One more builds, the tip of `5C-F`,
  where the old section put a web's foot on another part of the cap from one station to the next.
  The solid's volumes move in 33 of the 77, all mid and tip chunks: a cap by +0.3 to +4.3 %, a web
  by −5.3 to −53 %, the total by at most 16 parts in a million. No chunk uses the `clamp` event.
  The 53 % is the aft web of `5C` at the tip. It is 21.8 mm high between the skins at z = 10 m and
  14.8 mm at z = 12 m, and the two caps are 4.8 mm thick each. What it loses is the 9.6 mm that
  stood inside them, and the caps gain it.
- Anything stored from a cap's or a web's area or stiffness on one of the 18 layouts has to be
  computed again; see the migration notes.
