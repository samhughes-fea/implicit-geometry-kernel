<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.catalogue`

WX-Y-Z-NR catalogue: tokens, `SystemLayoutSpec`, and the web-count cascade.

3 modules, 452 lines, 7 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.catalogue`

WX-Y-Z-NR catalogue: tokens, `SystemLayoutSpec`, and the web-count cascade. Package, 40 lines, [source](../../../src/implicit_geometry_kernel/catalogue/__init__.py).

## `implicit_geometry_kernel.catalogue.structural`

Structural family labels on a catalogue token (letter X). Module, 20 lines, [source](../../../src/implicit_geometry_kernel/catalogue/structural.py).

| Name | Kind | Summary |
|---|---|---|
| `parse_structural_family` | function | Normalise a structural family to one of `"A"`, `"B"`, `"C"`, `"D"`; anything else is a `ValueError`. |

## `implicit_geometry_kernel.catalogue.system_layout`

SystemType-style layout keys → frozen layout specs (SDF-first; no Shapely). Module, 392 lines, [source](../../../src/implicit_geometry_kernel/catalogue/system_layout.py).

| Name | Kind | Summary |
|---|---|---|
| `SystemLayoutSpec` | class | Catalogue layout intent for one `[W][X]-[Y]-[Z]-[R]` token. |
| `resolve_system_type` | function | The frozen `SystemLayoutSpec` of a full catalogue key such as `"2D-F-LC-10R"`. |
| `family_min_webs` | function | Fewest webs the catalogue defines for `family`. |
| `effective_layout_for_web_count` | function | Assemble recipe for a station that can carry only `n_webs`. |
| `layout_without_spar_caps` | function | The cap-less sibling of `layout` — same web count and orientation, family `A`. |
| `step_down_cascade` | function | Full ladder of **assemble-recipe** keys from `layout` down to its floor. |
