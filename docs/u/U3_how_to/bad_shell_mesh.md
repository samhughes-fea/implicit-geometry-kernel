# Find out why a shell mesh looks wrong

A shell mesh can be valid, with no folded cell and every region filled, and still have badly shaped
quads. This page goes from what you see to the cause, what avoids it, and the bug log entry that holds
the evidence.

↑ [U · Use](../index.md) · every defect: [D7 bug log](../../d/D7_bug_index.md) · quality measures: [R9, Section 3.29](../../r/R9_shell_mesh.md)

## Measure it first

`class_quality` sorts the elements by what shapes them, which is most of the diagnosis:

```python
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality import class_quality

mesh = shell_mesh(geo, h=0.02)
for q in class_quality(mesh):
    print(q.name, q.n, "corner", round(q.corner_max, 1), "over 30 deg", q.over_30_degrees,
          "step", round(q.step_max, 1), "edge ratio", round(q.edge_ratio_max, 1))
```

`corner` is how far a quad's worst corner is from 90 degrees. `step` is how much a region's edge leans
in one bay and not in the next (a bay is the strip between two rows of nodes along the span).

## From the sign to the cause

| What you see | What `class_quality` says | Cause | What avoids it | Log |
|---|---|---|---|---|
| Short rows of quads leaning 30 to 50 degrees, where the number of columns round the section changes | `over_30_degrees` above 0 in `in_change` or `beside_change`, 0 in `plain` | The default lets the column count follow the width along the span | `column_shell_mesh(geo, h=h, counts="span")`: one count from root to tip, more elements and longer quads near the tip | [BG-277](../../d/D7_bug_log/blade.md#bg-277), open |
| The trailing edge jumps at each ply end | `step_max` of `plain` far above its value elsewhere | The skin thins at one point of the span, so the line where the two skins meet jumps aft | Let the skin thin over a length in the blade's definition | [BG-278](../../d/D7_bug_log/blade.md#bg-278), open |
| A straight trailing edge, but skewed quads just ahead of it at each ply end | As the row above | The same jump: `trailing_edge="medial"` moves it from the outer edge to the start of the bond | As the row above | [BG-278](../../d/D7_bug_log/blade.md#bg-278), open |
| Far more elements than the size asks for, in bands of very short rows | High `edge_ratio_max`; many rows in `mesh.stations` a small part of `h` apart | Two mesh lines cross within a hair of each other along the span | Give the rows with `zs=` | issue 674 (BG-270), open |
| One column of long thin quads from root to tip beside a web | High `edge_ratio_max` in `plain` | A narrow gap between a cap's end and a web's foot | None yet | issue 658 (BG-233), open |
| Quads that get longer towards the tip | `edge_ratio_max` grows along the span, corners stay good | The columns narrow with the chord and the rows do not close in | Rows whose pitch falls with the chord, given with `zs=` | none: it follows from the settings |
| `BlockGraphError` or repeated nodes at `trailing_edge_bond` | no mesh to measure | The bond ends inside the span | None yet; `trailing_edge="pinch"` has no bond | issues 669 and 670 (BG-265, BG-266), open |

## Two cures that do not work

- **Closing the rows in with the chord does not remove the leaning quads** of the first row of the table.
  It keeps quads from getting long. On the blade of BG-277 it takes the worst corner from 45 to 56
  degrees where the count still changes. Use `counts="span"`; add closing rows only for the shape near
  the tip, at the cost of more elements.
- **Refining does not remove the step at a ply end.** The jump keeps its size and the bay gets shorter,
  so the angle grows. Nor does `trailing_edge="medial"`, which hides it from the outer edge.
