"""One provenance record for every kernel product and file (decision 0047).

A result the kernel hands out (a shell mesh, a section jet, a section result) or
writes to disk (VTU, VTK, mesh tables, windIO, OBJ/STL, STEP) carries one
:class:`Provenance`. It says what made the result, so a reader holding only the
result can tell which code, dependencies, settings and inputs produced it:

====================  ==============================================================
Key                   Meaning
====================  ==============================================================
``schema``            ``"igk.provenance/1"``: the layout of this record
``product``           what the record describes (``"shell_mesh"``, ``"section_jet"``, ...)
``kernel_version``    ``implicit_geometry_kernel.__version__``
``git_sha``           the kernel commit, from a git checkout or pip's ``direct_url.json``;
                      ``None`` for a plain wheel install (the version then names it)
``git_dirty``         ``True`` when the checkout had uncommitted changes; ``None`` if unknown
``dependencies``      Python, NumPy, SciPy, Shapely, Numba and the loaded GEOS C library
``platform``          operating system and machine
``tolerances``        the :class:`~implicit_geometry_kernel.tolerance.Tolerances` in force
``environment``       every ``IGK_*`` variable that was set
``inputs_digest``     SHA-256 of the inputs the product was built from, when known
``details``           product-specific facts (mesher, element size, probe key, ...)
``events``            :class:`ProvenanceEvent` records: where the kernel clamped,
                      snapped or chose a fallback instead of following its input
``created``           UTC time the record was made (ISO 8601)
====================  ==============================================================

Everything is plain JSON (strings, numbers, booleans, lists, objects), so a record
goes into a VTK field, a windIO ``metadata`` block or a sidecar file unchanged, and
:meth:`Provenance.from_dict` reads it back.

Events: code that departs from its input calls :func:`emit_event`. Inside
:func:`capture_events` the events are collected (and a builder puts them in its
product's record); outside, :func:`emit_event` does nothing, so it costs nothing
on the hot path.
"""

from __future__ import annotations

import contextlib
import json
import os
import platform as _platform
import subprocess
import sys
from contextvars import ContextVar
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable, Iterator, Mapping, Sequence

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES, Tolerances

__all__ = [
    "ENVIRONMENT_PREFIXES",
    "PROVENANCE_SCHEMA",
    "Provenance",
    "ProvenanceEvent",
    "capture_events",
    "collect_provenance",
    "dependency_versions",
    "emit_event",
    "EVENTS_PER_RULE",
    "blade_events",
    "environment_settings",
    "kernel_source",
    "read_provenance",
    "register_dependency",
    "register_tolerance",
    "windio_comment",
    "write_sidecar",
]

PROVENANCE_SCHEMA = "igk.provenance/1"
"""Name and version of the record layout; bumped when a key changes meaning."""

ENVIRONMENT_PREFIXES = ("IGK_",)
"""Environment variables with these prefixes can change kernel behaviour; every one set is recorded."""

_DEPENDENCIES = ("numpy", "scipy", "shapely", "numba")


@dataclass(frozen=True)
class ProvenanceEvent:
    """One place where the kernel departed from its input.

    ``kind`` names the rule (``"clamp"``, ``"snap"``, ``"fallback"``, ``"threshold"``),
    ``where`` the function or rule that fired (a dotted name), ``message`` says what
    happened in words, and ``data`` holds the numbers (requested and used value, the
    span position, ...), all plain JSON.
    """

    kind: str
    where: str
    message: str
    data: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "where": self.where, "message": self.message, "data": _jsonable(self.data)}

    @classmethod
    def from_dict(cls, raw: Mapping[str, Any]) -> "ProvenanceEvent":
        return cls(str(raw["kind"]), str(raw["where"]), str(raw.get("message", "")), dict(raw.get("data") or {}))


@dataclass(frozen=True)
class Provenance:
    """What made a kernel result (see the module docstring for each key)."""

    product: str
    kernel_version: str
    git_sha: str | None
    git_dirty: bool | None
    dependencies: Mapping[str, str | None]
    platform: Mapping[str, str]
    tolerances: Mapping[str, float]
    environment: Mapping[str, str]
    created: str
    inputs_digest: str | None = None
    details: Mapping[str, Any] = field(default_factory=dict)
    events: tuple[ProvenanceEvent, ...] = ()
    schema: str = PROVENANCE_SCHEMA

    def to_dict(self) -> dict[str, Any]:
        """The record as plain JSON types, keys in the documented order."""
        return {
            "schema": self.schema,
            "product": self.product,
            "kernel_version": self.kernel_version,
            "git_sha": self.git_sha,
            "git_dirty": self.git_dirty,
            "dependencies": dict(self.dependencies),
            "platform": dict(self.platform),
            "tolerances": dict(self.tolerances),
            "environment": dict(self.environment),
            "inputs_digest": self.inputs_digest,
            "details": _jsonable(self.details),
            "events": [e.to_dict() for e in self.events],
            "created": self.created,
        }

    def to_json(self, **kwargs: Any) -> str:
        """:meth:`to_dict` as JSON text (``kwargs`` go to ``json.dumps``)."""
        return json.dumps(self.to_dict(), **kwargs)

    @classmethod
    def from_dict(cls, raw: Mapping[str, Any]) -> "Provenance":
        """Read a record written by :meth:`to_dict`. Unknown keys are ignored."""
        schema = str(raw.get("schema", PROVENANCE_SCHEMA))
        if not schema.startswith("igk.provenance/"):
            raise ValueError(f"not a kernel provenance record (schema {schema!r})")
        return cls(
            product=str(raw.get("product", "")),
            kernel_version=str(raw.get("kernel_version", "")),
            git_sha=raw.get("git_sha"),
            git_dirty=raw.get("git_dirty"),
            dependencies=dict(raw.get("dependencies") or {}),
            platform=dict(raw.get("platform") or {}),
            tolerances=dict(raw.get("tolerances") or {}),
            environment=dict(raw.get("environment") or {}),
            created=str(raw.get("created", "")),
            inputs_digest=raw.get("inputs_digest"),
            details=dict(raw.get("details") or {}),
            events=tuple(ProvenanceEvent.from_dict(e) for e in raw.get("events") or ()),
            schema=schema,
        )

    def with_details(self, **details: Any) -> "Provenance":
        """A copy with ``details`` extended (later keys win)."""
        from dataclasses import replace

        return replace(self, details={**dict(self.details), **details})


def _jsonable(value: Any) -> Any:
    """``value`` with NumPy scalars and arrays, tuples and paths turned into JSON types."""
    if isinstance(value, Mapping):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, (str, bool, int, float)) or value is None:
        return value
    if hasattr(value, "tolist"):  # NumPy scalar or array
        return _jsonable(value.tolist())
    if isinstance(value, Path):
        return value.as_posix()
    return str(value)


# --- what is recorded ------------------------------------------------------------


@lru_cache(maxsize=1)
def kernel_source() -> tuple[str | None, bool | None]:
    """``(git_sha, dirty)`` of the kernel code that is running.

    From a git checkout holding the package (an editable install), else from the
    ``direct_url.json`` pip writes for an install from a git URL. ``(None, None)``
    for a wheel or sdist install, where ``__version__`` names the release.
    """
    here = Path(__file__).resolve().parent
    root = next((p for p in (here, *here.parents) if (p / ".git").exists()), None)
    if root is not None and (root / "pyproject.toml").exists():
        try:
            sha = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True,
                                 text=True, timeout=5, check=True).stdout.strip()
            status = subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no"],
                                    capture_output=True, text=True, timeout=5, check=True).stdout
            return (sha or None), bool(status.strip())
        except (OSError, subprocess.SubprocessError):
            pass
    try:
        from importlib.metadata import distribution

        raw = distribution("implicit-geometry-kernel").read_text("direct_url.json")
    except Exception:  # noqa: BLE001 - metadata is optional; any failure means "unknown"
        raw = None
    if raw:
        try:
            vcs = json.loads(raw).get("vcs_info") or {}
        except ValueError:
            vcs = {}
        if vcs.get("commit_id"):
            return str(vcs["commit_id"]), False
    return None, None


@lru_cache(maxsize=1)
def dependency_versions() -> dict[str, str | None]:
    """Versions of Python, NumPy, SciPy, Shapely, Numba and GEOS (``None``: not installed)."""
    from importlib.metadata import PackageNotFoundError, version

    out: dict[str, str | None] = {"python": _platform.python_version()}
    for name in _DEPENDENCIES:
        try:
            out[name] = version(name)
        except PackageNotFoundError:
            out[name] = None
    for name, read in _DEPENDENCY_READERS.items():
        try:
            out[name] = read()
        except OSError:  # the library is not loadable: record that, not an error
            out[name] = None
    return out


@lru_cache(maxsize=1)
def _platform_info() -> dict[str, str]:
    return {"system": _platform.system(), "release": _platform.release(), "machine": _platform.machine(),
            "implementation": sys.implementation.name}


_DEPENDENCY_READERS: dict[str, Callable[[], str]] = {}
_TOLERANCE_READERS: dict[str, Callable[[], float]] = {}


def register_dependency(name: str, version: Callable[[], str]) -> None:
    """Have every provenance record carry the version of a library a package loads itself.

    The packages above this module register here, so this module imports none of them
    (decision 0053: siblings have one order). ``geos`` registers ``"geos"``.

    Parameters
    ----------
    name : str
        Key in :func:`dependency_versions`.
    version : Callable[[], str]
        Called once, at the first record. ``OSError`` from it is recorded as ``None``
        (the library could not be loaded).
    """
    _DEPENDENCY_READERS[name] = version
    dependency_versions.cache_clear()


def register_tolerance(name: str, value: Callable[[], float]) -> None:
    """Have every provenance record carry a tolerance that a package holds as process state.

    Parameters
    ----------
    name : str
        Key in the record's tolerances, beside the fields of
        :class:`~implicit_geometry_kernel.tolerance.Tolerances`. ``geos`` registers
        ``"geos_grid"``.
    value : Callable[[], float]
        Called at every record, so the record has the value in force then.
    """
    _TOLERANCE_READERS[name] = value


def environment_settings() -> dict[str, str]:
    """Every environment variable named in :data:`ENVIRONMENT_PREFIXES` that is set now."""
    return {k: v for k, v in sorted(os.environ.items()) if k.startswith(ENVIRONMENT_PREFIXES)}


def _tolerances_in_force(tolerances: Tolerances) -> dict[str, float]:
    out = {k: float(v) for k, v in asdict(tolerances).items()}
    for name, read in _TOLERANCE_READERS.items():
        out[name] = float(read())  # the value in force now, e.g. the grid GEOS actually runs on
    return out


def collect_provenance(
    product: str,
    *,
    inputs_digest: str | None = None,
    details: Mapping[str, Any] | None = None,
    events: tuple[ProvenanceEvent, ...] | list[ProvenanceEvent] = (),
    tolerances: Tolerances = DEFAULT_TOLERANCES,
) -> Provenance:
    """A :class:`Provenance` for ``product`` made now, in this process.

    Version, git, dependency and platform facts are read once per process; the
    environment and the time are read at each call.
    """
    from implicit_geometry_kernel import __version__

    sha, dirty = kernel_source()
    return Provenance(
        product=str(product),
        kernel_version=__version__,
        git_sha=sha,
        git_dirty=dirty,
        dependencies=dict(dependency_versions()),
        platform=dict(_platform_info()),
        tolerances=_tolerances_in_force(tolerances),
        environment=environment_settings(),
        created=datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        inputs_digest=inputs_digest,
        details=_jsonable(dict(details or {})),
        events=_with_summary(events),
    )


def write_sidecar(path: str | Path, record: Provenance | Mapping[str, Any]) -> Path:
    """Write ``record`` as ``<path stem>.provenance.json`` beside ``path``; return the sidecar path.

    Used for formats with no room for metadata (OBJ, STL, STEP).
    """
    path = Path(path)
    data = record.to_dict() if isinstance(record, Provenance) else _jsonable(dict(record))
    out = path.with_name(path.stem + ".provenance.json")
    out.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return out


_WINDIO_TAG = "implicit-geometry-kernel provenance: "


def windio_comment(record: Provenance) -> str:
    """The windIO ``comments`` text that carries ``record`` (windIO allows no other extra key)."""
    return "Written by implicit-geometry-kernel " + record.kernel_version + ".\n" + _WINDIO_TAG + record.to_json(
        separators=(",", ":"))


def read_provenance(source: Any) -> Provenance | None:
    """The :class:`Provenance` a kernel file or document carries, or ``None`` if it has none.

    ``source`` is a windIO document (``dict``, read from its ``comments``), a
    provenance dict, or a path: a ``.vtu`` (read from its header comment), a
    ``.json`` file holding a record or a ``"provenance"`` key, or any file with a
    ``<stem>.provenance.json`` sidecar (VTK, OBJ, STL, STEP).
    """
    if isinstance(source, Mapping):
        if str(source.get("schema", "")).startswith("igk.provenance/"):
            return Provenance.from_dict(source)
        if isinstance(source.get("provenance"), Mapping):
            return Provenance.from_dict(source["provenance"])
        text = source.get("comments")
        if isinstance(text, str) and _WINDIO_TAG in text:
            return Provenance.from_dict(json.loads(text.split(_WINDIO_TAG, 1)[1].strip()))
        return None
    path = Path(source)
    sidecar = path.with_name(path.stem + ".provenance.json")
    if sidecar.is_file() and sidecar != path:
        return read_provenance(json.loads(sidecar.read_text(encoding="utf-8")))
    if path.suffix.lower() == ".vtu":
        head = path.read_bytes()[:1 << 20].decode("utf-8", "replace")
        start = head.find("<!--")
        if start >= 0:
            meta = json.loads(head[start + 4:head.index("-->", start)].strip())
            return read_provenance(meta)
        return None
    if path.suffix.lower() == ".json":
        return read_provenance(json.loads(path.read_text(encoding="utf-8")))
    return None


# --- events ----------------------------------------------------------------------

EVENTS_PER_RULE = 50
"""A capture keeps at most this many events of one ``(kind, where)``; the rest are counted."""


def _with_summary(events: Sequence[ProvenanceEvent]) -> tuple[ProvenanceEvent, ...]:
    """The captured events followed by the summary of those left out (see :data:`EVENTS_PER_RULE`)."""
    return tuple(events) + tuple(events.summary() if isinstance(events, _Sink) else ())


class _Sink(list):
    """The events of one capture, with a count of those left out past :data:`EVENTS_PER_RULE`."""

    def __init__(self) -> None:
        super().__init__()
        self.per_rule: dict[tuple[str, str], int] = {}

    def __eq__(self, other: object) -> bool:
        if isinstance(other, _Sink) and self.per_rule != other.per_rule:
            return False
        return list.__eq__(self, other)

    __hash__ = None  # type: ignore[assignment]

    def add(self, event: ProvenanceEvent) -> None:
        key = (event.kind, event.where)
        n = self.per_rule.get(key, 0) + 1
        self.per_rule[key] = n
        if n <= EVENTS_PER_RULE:
            self.append(event)

    def summary(self) -> list[ProvenanceEvent]:
        """One ``summary`` event per rule that fired more than :data:`EVENTS_PER_RULE` times."""
        return [ProvenanceEvent("summary", where, f"{n - EVENTS_PER_RULE} more {kind} events not listed",
                                {"kind": kind, "total": n})
                for (kind, where), n in self.per_rule.items() if n > EVENTS_PER_RULE]


_SINKS: ContextVar[tuple[_Sink, ...]] = ContextVar("igk_provenance_sinks", default=())


def emit_event(kind: str, where: str, message: str, **data: Any) -> None:
    """Record that the kernel departed from its input (no-op outside :func:`capture_events`)."""
    sinks = _SINKS.get()
    if not sinks:
        return
    event = ProvenanceEvent(str(kind), str(where), str(message), _jsonable(data))
    for sink in sinks:
        sink.add(event)


def events_captured() -> bool:
    """Whether :func:`capture_events` is active: ask it before measuring something only an event needs."""
    return bool(_SINKS.get())


def blade_events(blade: Any) -> tuple[ProvenanceEvent, ...]:
    """The events met while a blade was read (for example a windIO pitch axis clipped)."""
    return tuple(getattr(blade, "_events", ()) or ())


@contextlib.contextmanager
def capture_events() -> Iterator[list[ProvenanceEvent]]:
    """Collect the events emitted inside the block into the yielded list.

    Captures nest: an event reaches every enclosing capture, so a mesh built inside
    a larger job lands in both records.
    """
    sink = _Sink()
    token = _SINKS.set(_SINKS.get() + (sink,))
    try:
        yield sink
    finally:
        _SINKS.reset(token)
