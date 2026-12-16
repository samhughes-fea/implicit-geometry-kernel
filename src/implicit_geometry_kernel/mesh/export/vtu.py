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
from implicit_geometry_kernel.mesh.tables import CONSTRUCTORS

_VTK_TRIANGLE, _VTK_QUAD, _VTK_POLYGON = 5, 9, 7
_VTK_QUADRATIC_TRIANGLE, _VTK_QUADRATIC_QUAD = 22, 23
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


def _cell_field(name: str, values, n_cells: int) -> str:
    if name in _RESERVED or not re.fullmatch(r"\w+", name):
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


__all__ = ["read_vtu_arrays", "write_vtu"]
