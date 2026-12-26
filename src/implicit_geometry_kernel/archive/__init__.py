"""Save kernel results to one versioned archive and load them back (decision 0047, U8).

An archive (``.igk``) is a zip file holding

* ``manifest.json``: format name and schema version, the archive's own
  :class:`~implicit_geometry_kernel.provenance.Provenance`, the encoded contents
  (see the codec in ``archive/codec.py``) and their digests;
* ``arrays/<key>.npy``: every NumPy array, written without pickle.

What it can hold, each optional:

==========  ======================================================================
``blade``   the :class:`~implicit_geometry_kernel.blade.BladeGeometry` *recipe*: its
            definition record's arguments (decision 0054; an archive written by
            an older kernel may hold a windIO blade's document and the reader's
            arguments), so loading builds the same blade again; checked on load
            against its geometry digest at the defining stations
``field``   a :class:`~implicit_geometry_kernel.blade.field.BladeField`'s settings
            (its stations, tolerances, samples), rebuilt on the loaded blade with
            ``refine=False``, so it has the same stations
``mesh``    a :class:`~implicit_geometry_kernel.mesh.ShellMesh` or
            :class:`~implicit_geometry_kernel.mesh.QuadraticShellMesh` with every
            field and its build provenance, checked on load against its digest
``jets``    section jets as data: placement, runs, cells, topology, mid-surface and
            provenance (with the probe key); the builder cut is not stored, so a
            loaded jet answers from its arrays, and :meth:`Archive.reprobe` makes it
            again from the loaded field
``fields``  any named arrays (per node or element values computed downstream)
``notes``   free text
==========  ======================================================================

Example::

    from implicit_geometry_kernel.archive import load, save

    save("blade.igk", blade=geo, mesh=mesh, jets=[jet], fields={"curvature": k})
    arc = load("blade.igk")
    arc.mesh.digest() == mesh.digest()
"""

from __future__ import annotations

import dataclasses
import hashlib
import io
import json
import zipfile
from dataclasses import dataclass
from dataclasses import field as dc_field
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from implicit_geometry_kernel.archive.codec import ArchiveError, Decoder, Encoder
from implicit_geometry_kernel.provenance import Provenance, collect_provenance

__all__ = ["ARCHIVE_FORMAT", "ARCHIVE_SCHEMA", "Archive", "ArchiveError", "load", "recipe_digest", "save"]

ARCHIVE_FORMAT = "igk.archive"
ARCHIVE_SCHEMA = 2
"""Schema version of the archive layout; a reader refuses a newer one."""

_JET_SKIP = ("cut", "_field", "geo")
_DOORS = ("from_windio",)


@dataclass
class Archive:
    """What :func:`load` read. Entries not saved are ``None`` (or empty)."""

    blade: Any = None
    field: Any = None
    mesh: Any = None
    jets: tuple = ()
    fields: dict[str, np.ndarray] = dc_field(default_factory=dict)
    notes: str = ""
    provenance: Provenance | None = None
    manifest: dict = dc_field(default_factory=dict, repr=False)

    def reprobe(self, index: int) -> Any:
        """Make jet ``index`` again by probing the loaded field (or blade) at its saved key."""
        from implicit_geometry_kernel.blade import probe

        source = self.field if self.field is not None else self.blade
        if source is None:
            raise ArchiveError("the archive holds no blade to probe")
        jet = self.jets[index]
        return probe(source, jet.s, plane=jet.plane)


def recipe_digest(blade: Any) -> str:
    """SHA-256 of a blade's definition record (decision 0054), as the archive encodes it.

    Two blades built from the same inputs have the same digest, whatever kernel
    version reads them; it changes with any input value.
    """
    enc = Encoder()
    data = enc.encode(_blade_inputs(blade), "$blade")
    return _digest(data, enc.arrays)


def _digest(data: Any, arrays: Mapping[str, np.ndarray]) -> str:
    h = hashlib.sha256(json.dumps(data, sort_keys=True, separators=(",", ":")).encode("utf-8"))
    for key in sorted(arrays):
        a = arrays[key]
        h.update(key.encode("ascii") + str(a.dtype.descr).encode("ascii") + str(a.shape).encode("ascii"))
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def _blade_inputs(blade: Any) -> dict:
    from implicit_geometry_kernel.blade import BladeDefinition

    definition = getattr(blade, "definition", None)
    if not isinstance(definition, BladeDefinition):
        raise ArchiveError(f"a {type(blade).__qualname__} has no blade definition; only blades can be archived")
    return definition.arguments()


def _blade_geometry_digest(blade: Any) -> str:
    from implicit_geometry_kernel.blade.digest import geometry_digest

    return geometry_digest(blade, tuple(float(s.z) for s in blade.stations))


def save(path: str | Path, *, blade: Any = None, field: Any = None, mesh: Any = None,
         jets: Sequence[Any] = (), fields: Mapping[str, Any] | None = None, notes: str = "") -> Path:
    """Write an archive (see the module docstring) and return its path.

    ``field`` needs its blade: pass ``blade=field.geo`` too (it is taken from the field
    when ``blade`` is left out). A callable blade input (a function in place of a span
    table) cannot be archived and raises :class:`ArchiveError`.
    """
    path = Path(path)
    if field is not None and blade is None:
        blade = field.geo
    enc = Encoder(skip=lambda obj, name: type(obj).__name__ == "SectionJet" and name in _JET_SKIP, share=True)
    contents: dict[str, Any] = {}
    digests: dict[str, Any] = {}
    if blade is not None:
        cls = type(blade)
        contents["blade"] = {"class": f"{cls.__module__}:{cls.__qualname__}",
                             "inputs": enc.encode(_blade_inputs(blade), "$blade")}
        digests["blade_recipe"] = recipe_digest(blade)
        digests["blade_geometry"] = _blade_geometry_digest(blade)
    if field is not None:
        contents["field"] = {
            "stations": [float(z) for z in field.stations],
            "tolerances": {k: float(v) for k, v in dataclasses.asdict(field.tolerances).items()},
            "samples": int(getattr(field, "_samples", 65)),
            "report": enc.encode(field.report, "$field.report"),
        }
    if mesh is not None:
        contents["mesh"] = enc.encode(mesh, "$mesh")
        digests["mesh"] = mesh.digest()
    contents["jets"] = [enc.encode(j, f"$jets[{i}]") for i, j in enumerate(jets)]
    contents["fields"] = {str(k): enc.encode(np.asarray(v), f"$fields[{k!r}]") for k, v in (fields or {}).items()}
    contents["notes"] = str(notes)
    record = collect_provenance("archive", inputs_digest=digests.get("blade_recipe"), details={
        "contents": [k for k in ("blade", "field", "mesh") if k in contents]
        + (["jets"] if jets else []) + (["fields"] if fields else []),
        "n_jets": len(contents["jets"]), "n_arrays": len(enc.arrays)})
    manifest = {"format": ARCHIVE_FORMAT, "schema": ARCHIVE_SCHEMA, "provenance": record.to_dict(),
                "digests": digests, "contents": contents}
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("manifest.json", json.dumps(manifest, indent=1, allow_nan=False))
        for key, arr in enc.arrays.items():
            buf = io.BytesIO()
            np.save(buf, arr, allow_pickle=False)
            zf.writestr(f"arrays/{key}.npy", buf.getvalue())
    return path


def load(path: str | Path, *, verify: bool = True) -> Archive:
    """Read an archive written by :func:`save`.

    The blade is built again from its recipe; with ``verify`` (default) its geometry
    digest and the mesh's digest must match the saved ones, else
    :class:`ArchiveError` says which differs (another kernel version or dependency
    set can move the geometry; the saved provenance names what made it).
    """
    path = Path(path)
    with zipfile.ZipFile(path) as zf:
        try:
            manifest = json.loads(zf.read("manifest.json").decode("utf-8"))
        except KeyError:
            raise ArchiveError(f"{path} has no manifest.json; not a kernel archive") from None
        if manifest.get("format") != ARCHIVE_FORMAT:
            raise ArchiveError(f"{path} is not a kernel archive (format {manifest.get('format')!r})")
        if int(manifest.get("schema", 0)) > ARCHIVE_SCHEMA:
            raise ArchiveError(f"{path} uses archive schema {manifest['schema']}; this kernel reads up to "
                               f"{ARCHIVE_SCHEMA}")
        arrays = {}
        for name in zf.namelist():
            if name.startswith("arrays/") and name.endswith(".npy"):
                arrays[name[7:-4]] = np.load(io.BytesIO(zf.read(name)), allow_pickle=False)
    dec = Decoder(arrays)
    contents = manifest.get("contents", {})
    digests = manifest.get("digests", {})
    out = Archive(manifest=manifest, provenance=Provenance.from_dict(manifest["provenance"]),
                  notes=str(contents.get("notes", "")))
    if "blade" in contents:
        from implicit_geometry_kernel.archive.codec import _load_class

        cls = _load_class(contents["blade"]["class"])
        inputs = dec.decode(contents["blade"]["inputs"])
        door = inputs.get("__door__")
        if door is not None:  # an archive written before 0.9.18 kept a windIO blade's document
            if door.get("method") not in _DOORS:
                raise ArchiveError(f"unknown blade door {door.get('method')!r}")
            from implicit_geometry_kernel.blade import from_windio

            out.blade = from_windio(door["source"], **door.get("kwargs", {}))
        else:
            from implicit_geometry_kernel.blade import BladeDefinition

            out.blade = cls(BladeDefinition(**inputs))
        if verify and digests.get("blade_geometry") and _blade_geometry_digest(out.blade) != digests["blade_geometry"]:
            raise ArchiveError("the rebuilt blade's geometry digest differs from the saved one; "
                               "load with verify=False to inspect it")
    if "field" in contents:
        from implicit_geometry_kernel.blade.field import BladeField
        from implicit_geometry_kernel.tolerance import Tolerances

        spec = contents["field"]
        out.field = BladeField(out.blade, zs=spec["stations"], tolerances=Tolerances(**spec["tolerances"]),
                               refine=False, samples=spec["samples"])
    if "mesh" in contents:
        out.mesh = dec.decode(contents["mesh"])
        if verify and digests.get("mesh") and out.mesh.digest() != digests["mesh"]:
            raise ArchiveError("the loaded mesh's digest differs from the saved one")
    out.jets = tuple(dec.decode(j) for j in contents.get("jets", ()))
    out.fields = {k: dec.decode(v) for k, v in contents.get("fields", {}).items()}
    return out
