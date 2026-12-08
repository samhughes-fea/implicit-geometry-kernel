# U11 · Structural systems gallery

All 40 orientation cores. Pass any key to `resolve_system_type(...)` and put
that spec on `SectionSpec.layout` for `SectionGeometry(spec, options)`.
Keyword `layout=` still works this minor. Grouped by web count **W** (spar-cap
family is **X**). Decode: [blade-concept taxonomy](U10_blade_concepts/taxonomy.md).
Station figures of the W/X/Y slice; Z and R are loft concerns.

↑ [`section_geometry`](U7_packages/section.md) · [`../guides/quickstart.md`](U3_how_to/quickstart.md)

Figures: NACA 2412 + demo thicknesses from `structural_family_grids_demo.py`
(`../../../examples/demos/figures/structural_family_grids/`;
committed — regenerate to refresh; see
[`../../examples/demos/section/ARTIFACTS.md`](../../examples/demos/section/ARTIFACTS.md)).
Production builds set `skin_thickness` /
`spar_cap_thickness` / `shear_web_thickness` (optional `web_offsets`).

## Table of contents

1. [Web count X = 0](#web-x-0)
2. [Web count X = 1](#web-x-1)
3. [Web count X = 2](#web-x-2)
4. [Web count X = 3](#web-x-3)
5. [Web count X = 4](#web-x-4)
6. [Web count X = 5](#web-x-5)
7. [See also](#see-also)

**Regenerate** (from repo root; full artefact list in
`ARTIFACTS.md`):

```bash
python examples/demos/section/structural_family_grids_demo.py
```

---

<a id="web-x-0"></a>
## Web count X = 0 — no shear webs

Skin (optional single-band caps). `0A` / `0B` remain catalogue keys; shell-mesh
handoff is skin ± caps with no web junctions
([`ADR_ZERO_WEB_SHELL_MESH.md`](../internal/section/ADR_ZERO_WEB_SHELL_MESH.md)).

| Key | Meaning |
|-----|---------|
| `0A` | Outer skin only (no spar caps) |
| `0B` | Skin + one upper/lower spar-cap band |

### `0A`

!0A

### `0B`

!0B

---

<a id="web-x-1"></a>
## Web count X = 1 — one shear web

Single web plus spar-cap family **Y** = **A** / **B** / **C**. Continuous box
(**Y** = **D**) is not registered for one web.

| Key | Meaning |
|-----|---------|
| `1A-CN` / `1A-F` | One web, no spar caps; CN or flapwise |
| `1B-CN` / `1B-F` | One web + single fixed cap band |
| `1C-CN` / `1C-F` | One web + discrete cap band at the web |

### `1A-CN`

!1A-CN

### `1A-F`

!1A-F

### `1B-CN`

!1B-CN

### `1B-F`

!1B-F

### `1C-CN`

!1C-CN

### `1C-F`

!1C-F

---

<a id="web-x-2"></a>
## Web count X = 2 — two shear webs

Typical twin-web / torsion-box station. Includes continuous box (**Y** = **D**).

| Key | Meaning |
|-----|---------|
| `2A-*` | Two webs, no spar caps |
| `2B-*` | Two webs + one fixed cap band |
| `2C-*` | Two webs + discrete caps per web |
| `2D-*` | Two webs + continuous box caps between outer webs |

### `2A-CN`

!2A-CN

### `2A-F`

!2A-F

### `2B-CN`

!2B-CN

### `2B-F`

!2B-F

### `2C-CN`

!2C-CN

### `2C-F`

!2C-F

### `2D-CN`

!2D-CN

### `2D-F`

!2D-F

---

<a id="web-x-3"></a>
## Web count X = 3 — three shear webs

Same Y/Z grid as X = 2, with a third web (more cells along chord).

### `3A-CN`

!3A-CN

### `3A-F`

!3A-F

### `3B-CN`

!3B-CN

### `3B-F`

!3B-F

### `3C-CN`

!3C-CN

### `3C-F`

!3C-F

### `3D-CN`

!3D-CN

### `3D-F`

!3D-F

---

<a id="web-x-4"></a>
## Web count X = 4 — four shear webs

Higher web count; default chord fractions come from the layout registry.

### `4A-CN`

!4A-CN

### `4A-F`

!4A-F

### `4B-CN`

!4B-CN

### `4B-F`

!4B-F

### `4C-CN`

!4C-CN

### `4C-F`

!4C-F

### `4D-CN`

!4D-CN

### `4D-F`

!4D-F

---

<a id="web-x-5"></a>
## Web count X = 5 — five shear webs

Maximum registered web count in the layout catalogue
([`catalogue/system_layout.py`](../../src/implicit_geometry_kernel/catalogue/system_layout.py)).

### `5A-CN`

!5A-CN

### `5A-F`

!5A-F

### `5B-CN`

!5B-CN

### `5B-F`

!5B-F

### `5C-CN`

!5C-CN

### `5C-F`

!5C-F

### `5D-CN`

!5D-CN

### `5D-F`

!5D-F

---

## See also

- [`../guides/quickstart.md`](U3_how_to/quickstart.md) — progressive call guide
- [blade-concept taxonomy](U10_blade_concepts/taxonomy.md) — id decode, cascade
- [`../guides/caller_patterns.md`](U3_how_to/caller_patterns.md) — sizing loop and spanwise webs
- [`../layout/README.md`](../internal/section/modules/layout.md) — layout resolve and web drop
- Demo script: `examples/demos/section/structural_family_grids_demo.py`
