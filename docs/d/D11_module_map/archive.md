<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.archive`

Save kernel results to one versioned archive and load them back (decision 0047, U8).

2 modules, 440 lines, 10 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.archive`

Save kernel results to one versioned archive and load them back (decision 0047, U8). Package, 235 lines, [source](../../../src/implicit_geometry_kernel/archive/__init__.py).

| Name | Kind | Summary |
|---|---|---|
| `Archive` | class | What `load` read. |
| `Archive.reprobe` | method | Make jet `index` again by probing the loaded field (or blade) at its saved key. |
| `recipe_digest` | function | SHA-256 of a blade's definition record (decision 0054), as the archive encodes it. |
| `save` | function | Write an archive (see the module docstring) and return its path. |
| `load` | function | Read an archive written by `save`. |

## `implicit_geometry_kernel.archive.codec`

Encode kernel objects as JSON plus NumPy arrays, and decode them again (decision 0047). Module, 205 lines, [source](../../../src/implicit_geometry_kernel/archive/codec.py).

| Name | Kind | Summary |
|---|---|---|
| `ArchiveError` | class | A value cannot be archived, or an archive cannot be read. |
| `Encoder` | class | Turns values into JSON types; arrays are kept in `arrays` under keys. |
| `Encoder.encode` | method |  |
| `Decoder` | class | Reverses `Encoder` given its JSON and its arrays. |
| `Decoder.decode` | method |  |
