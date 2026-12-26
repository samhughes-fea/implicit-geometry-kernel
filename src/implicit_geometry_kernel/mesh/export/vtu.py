"""Write a :class:`~implicit_geometry_kernel.mesh.shell.ShellMesh` as binary XML VTK (``.vtu``).

The file is a VTK ``UnstructuredGrid`` with base64-encoded binary data arrays
(``format="binary"``, a ``UInt64`` byte-count header per array, little-endian),
which ParaView and the ``vtk`` package read directly. It is several times
smaller and faster to write than the legacy ASCII file from
:func:`~implicit_geometry_kernel.mesh.export.write_vtk`.

A :class:`~implicit_geometry_kernel.mesh.shell.quadratic.QuadraticShellMesh`
is written with VTK's quadratic cells (``VTK_QUADRATIC_QUAD`` = 23 for its
8-node quads, ``VTK_QUADRATIC_TRIANGLE`` = 22 for its 6-node triangles), whose
node order is the mesh's own.

Cell data: ``thickness``, ``eccentricity`` and integer codes for ``surface``,
``partition`` and ``constructor``. The code legends and the mesh
:meth:`~implicit_geometry_kernel.mesh.shell.ShellMesh.provenance` are written as
JSON in an XML comment at the top of the file, so the file says which mesh it is.

``cell_data`` adds the caller's own per-element fields (results, other stacks) to
the same file, so a study writes its mesh and its numbers once: floats are written
as ``Float64``, integers as ``Int64`` and booleans as ``UInt8``; a 2-D array of
shape ``(n_cells, k)`` is one field with ``k`` components.

The solid meshes have their own door, :func:`write_solid_vtu` (provisional, as they are),
which writes the same kind of file. A
:class:`~implicit_geometry_kernel.mesh.solid.section.SectionSolidMesh` is written with
its ``Q4``/``Q8`` and ``T3``/``T6`` cells (VTK 9/23 and 5/22) at its ``z`` (a
normal-plane mesh in its plane's own axes, at 0), a
:class:`~implicit_geometry_kernel.mesh.solid.layered.LayeredSolidMesh` with ``Hex8``/``Hex20``
and ``Wedge6``/``Wedge15`` cells (VTK 12/25 and 13/26), and a ``Penta10`` prism as VTK's
pentagonal prism (15), a ``Penta25`` by its ten corners, which VTK interpolates in its own way (R15 Limit 4); the mesh's node order is VTK's
(the face at the lower station counter-clockwise seen from the tip, then the upper
face, then the mid-side nodes of the lower face, the upper face and the span edges).
For wedges this is VTK's winding from VTK 9.7 on, the usual finite element one; VTK 9.6
and ParaView builds on it read the same wedges as inside out (a negative volume), and
hexahedra the right way round.
Cell data: integer codes for ``region``,
``region_kind`` and ``layer`` (legends in the JSON comment, with the provenance), the
frame vectors ``e1`` and ``e3`` (NaN in a fill region), and on the layered solid ``bay``
and ``section_element``. Point data: ``a`` and ``n`` on the section mesh; ``station`` and
``shell_node`` on the layered solid.
"""
from __future__ import annotations

import base64
import json
import re
from collections.abc import Mapping
from pathlib import Path

import numpy as np

from implicit_geometry_kernel.mesh.shell import SURFACES, ShellMesh
from implicit_geometry_kernel.mesh.shell.quadratic import QuadraticShellMesh
from implicit_geometry_kernel.mesh.solid.layered import LayeredSolidMesh
from implicit_geometry_kernel.mesh.solid.section import SectionSolidMesh
from implicit_geometry_kernel.mesh.tables import CONSTRUCTORS

_VTK_TRIANGLE, _VTK_QUAD, _VTK_POLYGON = 5, 9, 7
_VTK_QUADRATIC_TRIANGLE, _VTK_QUADRATIC_QUAD = 22, 23
_VTK_SOLID = {"T3": 5, "Q4": 9, "T6": 22, "Q8": 23, "Hex8": 12, "Wedge6": 13, "Hex20": 25, "Wedge15": 26, "Penta10": 15, "Penta25": 15}
_TYPES = {np.dtype("<f8"): "Float64", np.dtype("<i8"): "Int64", np.dtype("u1"): "UInt8"}


def _codes(names, values) -> np.ndarray:
    lookup = {name: i for i, name in enumerate(names)}
    return np.fromiter((lookup.get(str(v), len(names)) for v in values), np.int64, count=len(values))


def _array(name: str, values: np.ndarray, components: int = 1) -> str:
    arr = np.ascontiguousarray(values)
    raw = arr.tobytes()
    header = np.asarray([len(raw)], dtype="<u8").tobytes()
    payload = base64.b64encode(header + raw).decode("ascii")
    kind = _TYPES[arr.dtype]
    comp = f' NumberOfComponents="{components}"' if components != 1 else ""
    return f'<DataArray type="{kind}" Name="{name}"{comp} format="binary">{payload}</DataArray>'


_RESERVED = frozenset({"thickness", "eccentricity", "surface", "partition", "constructor"})
_SOLID_RESERVED = frozenset({"region", "region_kind", "layer", "e1", "e3", "bay", "section_element"})


def _cell_field(name: str, values, n_cells: int, reserved: frozenset = _RESERVED) -> str:
    if name in reserved or not re.fullmatch(r"\w+", name):
        raise ValueError(f"cell_data name {name!r} is reserved or not a word ([A-Za-z0-9_])")
    arr = np.asarray(values)
    if arr.ndim not in (1, 2) or arr.shape[0] != n_cells:
        raise ValueError(f"cell_data {name!r} has shape {arr.shape}; needs ({n_cells},) or ({n_cells}, k)")
    if arr.dtype == bool:
        arr = arr.astype("u1")
    elif np.issubdtype(arr.dtype, np.integer):
        arr = arr.astype("<i8")
    elif np.issubdtype(arr.dtype, np.floating):
        arr = arr.astype("<f8")
    else:
        raise TypeError(f"cell_data {name!r} has dtype {arr.dtype}; give numbers or booleans")
    return _array(name, arr.reshape(-1), components=1 if arr.ndim == 1 else arr.shape[1])


def write_solid_vtu(
    mesh: SectionSolidMesh | LayeredSolidMesh,
    path: str | Path,
    cell_data: Mapping[str, np.ndarray] | None = None,
) -> tuple[str, ...]:
    """Write a solid mesh to ``path`` as binary ``.vtu``; returns the region names in id order.

    The file carries the mesh's provenance and the legends of its region, region kind
    and layer codes in its JSON comment (decision 0050 rule 11);
    :func:`read_vtu_arrays` reads it back. Provisional (U5).

    Parameters
    ----------
    mesh : SectionSolidMesh or LayeredSolidMesh
        The section-plane solid mesh or the layered solid of a blade.
    path : str or pathlib.Path
        Output ``.vtu`` file.
    cell_data : collections.abc.Mapping, optional
        Extra per-element fields, as for :func:`write_vtu`.

    Returns
    -------
    tuple of str
        Region names in id order.

    Raises
    ------
    ValueError
        If a ``cell_data`` name is not a word, clashes with a mesh field, or has the
        wrong length.
    TypeError
        If a ``cell_data`` field is not numeric or boolean.
    """
    path = Path(path)
    n_points, n_cells = mesh.n_nodes, mesh.n_elements
    # (VTK has no quadratic pentagonal prism: a Penta25 is drawn by its ten corners)
    cells = [np.asarray(el[:10] if kind == "Penta25" else el, np.int64) for el, kind in zip(mesh.elements, mesh.kinds)]
    sizes = np.fromiter((len(e) for e in cells), np.int64, count=n_cells)
    connectivity = np.concatenate(cells) if cells else np.zeros(0, np.int64)
    types = np.fromiter((_VTK_SOLID[k] for k in mesh.kinds), "u1", count=n_cells)
    if isinstance(mesh, LayeredSolidMesh):
        points = np.asarray(mesh.nodes, "<f8").reshape(-1, 3)
    else:
        level = float(mesh.z) if mesh.plane == "z" else 0.0
        points = np.column_stack([np.asarray(mesh.nodes, "<f8").reshape(-1, 2), np.full(n_points, level)])
    regions = tuple(dict.fromkeys(mesh.region))
    kinds = tuple(dict.fromkeys(mesh.region_kind))
    layers = tuple(dict.fromkeys(mesh.layer))
    meta = {"provenance": mesh.provenance(), "region": list(regions), "region_kind": list(kinds),
            "layer": list(layers)}
    if isinstance(mesh, SectionSolidMesh):
        meta["plane"] = mesh.plane
    comment = json.dumps(meta, separators=(",", ":"), default=str).replace("--", "- -")
    arrays = [
        _array("region", _codes(regions, mesh.region).astype("<i8")),
        _array("region_kind", _codes(kinds, mesh.region_kind).astype("<i8")),
        _array("layer", _codes(layers, mesh.layer).astype("<i8")),
    ]
    for name in ("e1", "e3"):
        frame = np.asarray(getattr(mesh, name), "<f8")
        if frame.shape == (n_cells, 3):
            arrays.append(_array(name, frame.reshape(-1), components=3))
    if isinstance(mesh, LayeredSolidMesh):
        arrays.append(_array("bay", np.asarray(mesh.bay, "<i8")))
        arrays.append(_array("section_element", np.asarray(mesh.section_element, "<i8")))
        point_arrays = [_array("station", np.asarray(mesh.node_station, "<i8")),
                        _array("shell_node", np.asarray(mesh.node_shell, "<i8"))]
    else:
        point_arrays = [_array(name, np.asarray(getattr(mesh, "node_" + name), "<f8"))
                        for name in ("a", "n") if len(getattr(mesh, "node_" + name)) == n_points]
    arrays.extend(_cell_field(str(name), values, n_cells, _SOLID_RESERVED)
                  for name, values in (cell_data or {}).items())
    parts = [
        '<?xml version="1.0"?>',
        f"<!-- {comment} -->",
        '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">',
        "<UnstructuredGrid>",
        f'<Piece NumberOfPoints="{n_points}" NumberOfCells="{n_cells}">',
        "<Points>",
        _array("Points", np.ascontiguousarray(points, "<f8"), components=3),
        "</Points>",
        "<Cells>",
        _array("connectivity", connectivity.astype("<i8")),
        _array("offsets", np.cumsum(sizes).astype("<i8")),
        _array("types", types),
        "</Cells>",
        "<PointData>",
        *point_arrays,
        "</PointData>",
        "<CellData>",
        *arrays,
        "</CellData>",
        "</Piece>",
        "</UnstructuredGrid>",
        "</VTKFile>",
    ]
    path.write_text("\n".join(parts) + "\n", encoding="ascii")
    return regions


def write_vtu(
    mesh: ShellMesh | QuadraticShellMesh,
    path: str | Path,
    cell_data: Mapping[str, np.ndarray] | None = None,
) -> tuple[str, ...]:
    """Write ``mesh`` to ``path`` as binary ``.vtu``; returns the partition names in id order.

    ``mesh`` is a linear :class:`ShellMesh` or a curved :class:`QuadraticShellMesh`.
    ``cell_data`` maps extra field names to one value (or one row) per element; the
    names must be words and must not be the mesh's own fields.

    Parameters
    ----------
    mesh : ShellMesh or QuadraticShellMesh
        The mesh.
    path : str or pathlib.Path
        Output ``.vtu`` file.
    cell_data : collections.abc.Mapping, optional
        Extra per-element fields.

    Returns
    -------
    tuple of str
        Partition names in id order.

    Raises
    ------
    ValueError
        If a ``cell_data`` name is not a word, clashes with a mesh field, or has the
        wrong length.
    TypeError
        If a ``cell_data`` field is not numeric or boolean.
    """
    path = Path(path)
    partitions = tuple(dict.fromkeys(mesh.partition))
    n_points, n_cells = len(mesh.nodes), len(mesh.elements)
    sizes = np.fromiter((len(e) for e in mesh.elements), np.int64, count=n_cells)
    connectivity = np.fromiter((i for e in mesh.elements for i in e), np.int64, count=int(sizes.sum()))
    offsets = np.cumsum(sizes).astype("<i8")
    if isinstance(mesh, QuadraticShellMesh):
        types = np.where(sizes == 6, _VTK_QUADRATIC_TRIANGLE, _VTK_QUADRATIC_QUAD).astype("u1")
    else:
        types = np.where(sizes == 3, _VTK_TRIANGLE, np.where(sizes == 4, _VTK_QUAD, _VTK_POLYGON)).astype("u1")
    meta = {
        "provenance": mesh.provenance(),
        "surface": list(SURFACES),
        "partition": list(partitions),
        "constructor": list(CONSTRUCTORS),
    }
    comment = json.dumps(meta, separators=(",", ":")).replace("--", "- -")
    arrays = [
        _array("thickness", np.asarray(mesh.thickness, "<f8")),
        _array("eccentricity", np.asarray(mesh.eccentricity, "<f8")),
        _array("surface", _codes(SURFACES, mesh.surface).astype("<i8")),
        _array("partition", _codes(partitions, mesh.partition).astype("<i8")),
    ]
    if len(mesh.constructor) == n_cells:
        arrays.append(_array("constructor", _codes(CONSTRUCTORS, mesh.constructor).astype("<i8")))
    arrays.extend(_cell_field(str(name), values, n_cells) for name, values in (cell_data or {}).items())
    parts = [
        '<?xml version="1.0"?>',
        f"<!-- {comment} -->",
        '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">',
        "<UnstructuredGrid>",
        f'<Piece NumberOfPoints="{n_points}" NumberOfCells="{n_cells}">',
        "<Points>",
        _array("Points", np.asarray(mesh.nodes, "<f8").reshape(-1, 3), components=3),
        "</Points>",
        "<Cells>",
        _array("connectivity", connectivity.astype("<i8")),
        _array("offsets", offsets),
        _array("types", types),
        "</Cells>",
        "<CellData>",
        *arrays,
        "</CellData>",
        "</Piece>",
        "</UnstructuredGrid>",
        "</VTKFile>",
    ]
    path.write_text("\n".join(parts) + "\n", encoding="ascii")
    return partitions


def read_vtu_arrays(path: str | Path) -> dict:
    """Read back a file from :func:`write_vtu`: ``{name: array}`` plus ``"_meta"`` (the JSON comment).

    A small reader for tests and round trips; it handles only this writer's layout.

    Parameters
    ----------
    path : str or pathlib.Path
        A file written by :func:`write_vtu`.

    Returns
    -------
    dict
        ``{name: array}`` for each data array, plus ``"_meta"``, the parsed JSON
        comment.
    """
    text = Path(path).read_text(encoding="ascii")
    out: dict = {}
    m = re.search(r"<!-- (.*?) -->", text, re.S)
    if m:
        out["_meta"] = json.loads(m.group(1).replace("- -", "--"))
    kinds = {"Float64": "<f8", "Int64": "<i8", "UInt8": "u1"}
    for kind, name, comp, payload in re.findall(
        r'<DataArray type="(\w+)" Name="(\w+)"(?: NumberOfComponents="(\d+)")? format="binary">([^<]*)</DataArray>',
        text,
    ):
        raw = base64.b64decode(payload)
        n = int(np.frombuffer(raw[:8], "<u8")[0])
        arr = np.frombuffer(raw[8:8 + n], kinds[kind])
        out[name] = arr.reshape(-1, int(comp)) if comp else arr
    return out


__all__ = ["read_vtu_arrays", "write_solid_vtu", "write_vtu"]
