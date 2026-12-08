# section examples

Numbered worked examples plus print-first teaching scripts.

↑ [examples](../README.md) · [docs/section](../../docs/u/U7_packages/section.md)

## Numbered

| # | Folder | API |
|---|---|---|
| 01 | [01_layout_catalogue](01_layout_catalogue/) | `SYSTEM_TYPE_KEYS` |
| 02 | [02_section_properties](02_section_properties/) | gated `"properties"` |
| 03 | [03_mid_surface_and_cells](03_mid_surface_and_cells/) | walls, cells, `mid_surface()` |
| 04 | [04_layout_construction](04_layout_construction/) | catalogue, wall fields, web axes and anchoring (Figure R5.1) |
| 05 | [05_midsurfaces_cells](05_midsurfaces_cells/) | skin mid ring, web feet, cap eccentricity, cells and the thin-wall idealisation (Figure R6.1) |
| 06 | [06_feasibility_checks](06_feasibility_checks/) | thickness floors, web drops and step-down, cap clamp and run-out (Figure R10.1) |

## Teaching

```bash
python examples/section/teaching/01_first_station.py
```

1. [01_first_station.py](teaching/01_first_station.py) — one twin-web station, all gates
2. [02_read_properties.py](teaching/02_read_properties.py) — `properties_map` table
3. [03_resolve_then_size.py](teaching/03_resolve_then_size.py) — resolve once, two thickness trials
4. [04_spanwise_web_anchors.py](teaching/04_spanwise_web_anchors.py) — anchored webs vs local fractions
5. [05_midline_handoff.py](teaching/05_midline_handoff.py) — print `ShellMidlineStrip` fields (no mesher)
6. [06_consumer_seams.py](teaching/06_consumer_seams.py) — `ThicknessLaw`, named edges, size fields, merged cap+skin

Guides: [quickstart](../../docs/u/U3_how_to/quickstart.md),
[geometry_to_mesh](../../docs/u/U3_how_to/geometry_to_mesh.md).
Gallery: [../demos/section/](../demos/section/).
