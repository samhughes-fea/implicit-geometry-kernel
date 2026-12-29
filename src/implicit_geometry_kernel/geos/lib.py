"""ctypes binding to ``libgeos_c``. WKB in, WKB out.

The library is looked for in one fixed order, the same on every platform and whatever
was imported before: the file ``GEOS_LIBRARY_PATH`` names (a path that cannot be loaded
is an error, not a reason to try the next), the active conda prefix, the copy bundled
in an installed Shapely wheel, and last the system loader (``find_library("geos_c")``).
:func:`library_path` and :func:`geos_version` report what was loaded. A later C++ kernel
links the same C API.
"""

from __future__ import annotations

import atexit
import ctypes
import ctypes.util
import os
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

from implicit_geometry_kernel.provenance import register_dependency, register_tolerance
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_EMPTY_POLYGON_WKB = bytes([1, 3, 0, 0, 0, 0, 0, 0, 0])

GEOS_GEOMETRYCOLLECTION = 7
GEOSBUF_CAP_ROUND = 1
GEOSBUF_JOIN_ROUND = 1
GEOSBUF_JOIN_MITRE = 2

_GEOS_C: Any = None
_HANDLE: Any = None
#: GEOS precision grid in force (metres); 0 is floating precision (decision 0048).
_GRID: float = DEFAULT_TOLERANCES.geos_grid
_ERR: list[str] = []

_Notice = ctypes.CFUNCTYPE(None, ctypes.c_char_p)


@_Notice
def _on_notice(_msg: bytes | None) -> None:
    return


@_Notice
def _on_error(msg: bytes | None) -> None:
    _ERR.append(msg.decode("utf-8", "replace") if msg else "GEOS error")


def _candidate_paths() -> list[Path]:
    out: list[Path] = []
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        root = Path(prefix)
        out.extend(
            [
                root / "Library" / "bin" / "geos_c.dll",
                root / "bin" / "geos_c.dll",
                root / "lib" / "libgeos_c.so",
                root / "lib" / "libgeos_c.so.1",
                root / "lib" / "libgeos_c.dylib",
            ]
        )
    # the system loader comes last, in ``_load_lib``: on Linux it gives a bare name, on
    # macOS a full path, and the order must not depend on that (BG-225)
    out.extend(_shapely_wheel_paths())
    return out


def _shapely_wheel_paths() -> list[Path]:
    """``libgeos_c`` bundled in an installed Shapely wheel, if any (Shapely is not imported)."""
    import importlib.util

    try:
        spec = importlib.util.find_spec("shapely")
    except (ImportError, ValueError):
        return []
    if spec is None or not spec.submodule_search_locations:
        return []
    pkg = Path(next(iter(spec.submodule_search_locations)))
    found: list[Path] = []
    for folder, pattern in (
        (pkg.parent / "shapely.libs", "libgeos_c*"),  # Linux (auditwheel)
        (pkg / ".dylibs", "libgeos_c*"),  # macOS (delocate)
        (pkg.parent / "shapely.libs", "geos_c*.dll"),  # Windows (delvewheel)
        (pkg.parent / "Shapely.libs", "geos_c*.dll"),
    ):
        if folder.is_dir():
            found.extend(sorted(folder.glob(pattern)))
    return found


def _load_lib():
    last: Exception | None = None
    named = os.environ.get("GEOS_LIBRARY_PATH")
    if named:
        try:
            if sys.platform == "win32" and Path(named).parent.is_dir():
                os.add_dll_directory(str(Path(named).parent))
            return ctypes.CDLL(named)
        except OSError as exc:
            raise OSError(f"GEOS_LIBRARY_PATH names {named!r}, which could not be loaded as libgeos_c: {exc}") from exc
    for path in _candidate_paths():
        if not path.exists():
            continue
        try:
            if sys.platform == "win32" and path.parent.is_dir():
                os.add_dll_directory(str(path.parent))
            return ctypes.CDLL(str(path))
        except OSError as exc:
            last = exc
            continue
    found = ctypes.util.find_library("geos_c")
    if found:
        try:
            return ctypes.CDLL(found)
        except OSError as exc:
            last = exc
    raise OSError(
        "Could not load libgeos_c. Install GEOS (conda-forge geos, or libgeos-dev), "
        f"pip install shapely (its wheel bundles one), or set GEOS_LIBRARY_PATH to geos_c.dll / libgeos_c.so. Last error: {last}"
    )


def _bind(lib) -> None:
    p = ctypes.c_void_p
    lib.GEOS_init_r.restype = p
    lib.GEOS_finish_r.argtypes = [p]
    lib.GEOSContext_setNoticeHandler_r.argtypes = [p, _Notice]
    lib.GEOSContext_setErrorHandler_r.argtypes = [p, _Notice]
    lib.GEOSGeomFromWKB_buf_r.argtypes = [p, ctypes.c_char_p, ctypes.c_size_t]
    lib.GEOSGeomFromWKB_buf_r.restype = p
    lib.GEOSGeomToWKB_buf_r.argtypes = [p, p, ctypes.POINTER(ctypes.c_size_t)]
    lib.GEOSGeomToWKB_buf_r.restype = ctypes.POINTER(ctypes.c_ubyte)
    lib.GEOSFree_r.argtypes = [p, p]
    lib.GEOSGeom_destroy_r.argtypes = [p, p]
    lib.GEOSBufferParams_create_r.argtypes = [p]
    lib.GEOSBufferParams_create_r.restype = p
    lib.GEOSBufferParams_destroy_r.argtypes = [p, p]
    lib.GEOSBufferParams_setEndCapStyle_r.argtypes = [p, p, ctypes.c_int]
    lib.GEOSBufferParams_setJoinStyle_r.argtypes = [p, p, ctypes.c_int]
    lib.GEOSBufferParams_setMitreLimit_r.argtypes = [p, p, ctypes.c_double]
    lib.GEOSBufferParams_setQuadrantSegments_r.argtypes = [p, p, ctypes.c_int]
    lib.GEOSBufferWithParams_r.argtypes = [p, p, p, ctypes.c_double]
    lib.GEOSBufferWithParams_r.restype = p
    lib.GEOSIntersection_r.argtypes = [p, p, p]
    lib.GEOSIntersection_r.restype = p
    lib.GEOSDifference_r.argtypes = [p, p, p]
    lib.GEOSDifference_r.restype = p
    lib.GEOSUnaryUnion_r.argtypes = [p, p]
    lib.GEOSUnaryUnion_r.restype = p
    lib.GEOSIntersectionPrec_r.argtypes = [p, p, p, ctypes.c_double]
    lib.GEOSIntersectionPrec_r.restype = p
    lib.GEOSDifferencePrec_r.argtypes = [p, p, p, ctypes.c_double]
    lib.GEOSDifferencePrec_r.restype = p
    lib.GEOSUnaryUnionPrec_r.argtypes = [p, p, ctypes.c_double]
    lib.GEOSUnaryUnionPrec_r.restype = p
    lib.GEOSGeom_setPrecision_r.argtypes = [p, p, ctypes.c_double, ctypes.c_int]
    lib.GEOSGeom_setPrecision_r.restype = p
    lib.GEOSMakeValid_r.argtypes = [p, p]
    lib.GEOSMakeValid_r.restype = p
    if hasattr(lib, "GEOSMakeValidWithParams_r"):
        lib.GEOSMakeValidParams_create_r.argtypes = [p]
        lib.GEOSMakeValidParams_create_r.restype = p
        lib.GEOSMakeValidParams_destroy_r.argtypes = [p, p]
        lib.GEOSMakeValidParams_destroy_r.restype = None
        lib.GEOSMakeValidParams_setMethod_r.argtypes = [p, p, ctypes.c_int]
        lib.GEOSMakeValidParams_setMethod_r.restype = ctypes.c_int
        lib.GEOSMakeValidWithParams_r.argtypes = [p, p, p]
        lib.GEOSMakeValidWithParams_r.restype = p
    lib.GEOSGeom_createCollection_r.argtypes = [p, ctypes.c_int, ctypes.POINTER(p), ctypes.c_uint]
    lib.GEOSGeom_createCollection_r.restype = p
    lib.GEOSisValidReason_r.argtypes = [p, p]
    lib.GEOSisValidReason_r.restype = ctypes.c_void_p
    lib.GEOSisValid_r.argtypes = [p, p]
    lib.GEOSisValid_r.restype = ctypes.c_char
    lib.GEOSDistance_r.argtypes = [p, p, p, ctypes.POINTER(ctypes.c_double)]
    lib.GEOSDistance_r.restype = ctypes.c_int
    lib.GEOSGeomTypeId_r.argtypes = [p, p]
    lib.GEOSGeomTypeId_r.restype = ctypes.c_int
    for end in ("XMin", "XMax", "YMin", "YMax"):
        bound = getattr(lib, f"GEOSGeom_get{end}_r")
        bound.argtypes = [p, p, ctypes.POINTER(ctypes.c_double)]
        bound.restype = ctypes.c_int
    lib.GEOSPrepare_r.argtypes = [p, p]
    lib.GEOSPrepare_r.restype = p
    lib.GEOSPreparedGeom_destroy_r.argtypes = [p, p]
    lib.GEOSPreparedCovers_r.argtypes = [p, p, p]
    lib.GEOSPreparedCovers_r.restype = ctypes.c_char
    lib.GEOSMaximumInscribedCircle_r.argtypes = [p, p, ctypes.c_double]
    lib.GEOSMaximumInscribedCircle_r.restype = p
    lib.GEOSGeomGetStartPoint_r.argtypes = [p, p]
    lib.GEOSGeomGetStartPoint_r.restype = p
    lib.GEOSPointOnSurface_r.argtypes = [p, p]
    lib.GEOSPointOnSurface_r.restype = p
    lib.GEOSGetNumGeometries_r.argtypes = [p, p]
    lib.GEOSGetNumGeometries_r.restype = ctypes.c_int
    lib.GEOSGetGeometryN_r.argtypes = [p, p, ctypes.c_int]
    lib.GEOSGetGeometryN_r.restype = p
    lib.GEOSBoundary_r.argtypes = [p, p]
    lib.GEOSBoundary_r.restype = p
    lib.GEOSCovers_r.argtypes = [p, p, p]
    lib.GEOSCovers_r.restype = ctypes.c_char
    for name in ("GEOSArea_r", "GEOSLength_r"):
        getattr(lib, name).argtypes = [p, p, ctypes.POINTER(ctypes.c_double)]
        getattr(lib, name).restype = ctypes.c_int
    lib.GEOSversion.argtypes = []
    lib.GEOSversion.restype = ctypes.c_char_p


def _handle():
    global _GEOS_C, _HANDLE
    if _HANDLE is not None:
        return _HANDLE
    lib = _load_lib()
    _bind(lib)
    _GEOS_C = lib
    h = lib.GEOS_init_r()
    if not h:
        raise OSError("GEOS_init_r failed")
    lib.GEOSContext_setNoticeHandler_r(h, _on_notice)
    lib.GEOSContext_setErrorHandler_r(h, _on_error)
    _HANDLE = h
    atexit.register(_finish)
    return h


def geos_version() -> str:
    """Version of the ``libgeos_c`` the kernel loaded, as GEOS reports it.

    Returns
    -------
    str
        For example ``"3.13.1-CAPI-1.19.2"``: the GEOS release, then the C API
        version. Overlay and offset results can differ between GEOS builds, so a
        result that must be reproduced records this string with the kernel version.
    """
    _handle()
    raw = _GEOS_C.GEOSversion()
    return raw.decode("ascii", "replace") if raw else "unknown"


def library_path() -> str:
    """File path of the loaded ``libgeos_c`` (``""`` when the system loader chose it)."""
    _handle()
    return str(getattr(_GEOS_C, "_name", "") or "")


def precision_grid() -> float:
    """The GEOS precision grid in force, in metres; ``0.0`` is floating precision.

    Returns
    -------
    float
        The grid every offset and overlay result is snapped to (decision 0048).
    """
    return _GRID


def set_precision_grid(grid: float) -> float:
    """Set the GEOS precision grid for this process; return the previous one.

    Parameters
    ----------
    grid : float
        Grid size in metres. ``0`` is GEOS's floating precision model (the default,
        :attr:`Tolerances.geos_grid <implicit_geometry_kernel.tolerance.Tolerances>`);
        a positive value makes every overlay run with snap rounding on that grid and
        snaps every offset result to it. Every provenance record carries the value.

    Returns
    -------
    float
        The grid that was in force.

    Raises
    ------
    ValueError
        If ``grid`` is negative or not finite.
    """
    global _GRID
    value = float(grid)
    if not (value >= 0.0 and value < float("inf")):
        raise ValueError(f"the GEOS precision grid must be zero or a positive length, got {grid!r}")
    previous, _GRID = _GRID, value
    return previous


def _snap(h, geom):
    """``geom`` snapped to the grid in force (a new geometry), or ``geom`` when floating."""
    if _GRID <= 0.0 or not geom:
        return geom
    out = _GEOS_C.GEOSGeom_setPrecision_r(h, geom, _GRID, 0)
    _destroy(h, geom)
    if not out:
        raise RuntimeError(_ERR[-1] if _ERR else "GEOSGeom_setPrecision_r failed")
    return out


def _finish() -> None:
    global _HANDLE
    if _HANDLE is None or _GEOS_C is None:
        return
    _GEOS_C.GEOS_finish_r(_HANDLE)
    _HANDLE = None


def _from_wkb(h, wkb: bytes):
    if not wkb:
        wkb = _EMPTY_POLYGON_WKB
    g = _GEOS_C.GEOSGeomFromWKB_buf_r(h, wkb, len(wkb))
    if not g:
        raise RuntimeError(_ERR[-1] if _ERR else "GEOSGeomFromWKB_buf_r failed")
    return g


def _to_wkb(h, geom) -> bytes:
    if not geom:
        return _EMPTY_POLYGON_WKB
    size = ctypes.c_size_t()
    buf = _GEOS_C.GEOSGeomToWKB_buf_r(h, geom, ctypes.byref(size))
    if not buf:
        return _EMPTY_POLYGON_WKB
    try:
        return ctypes.string_at(buf, size.value)
    finally:
        _GEOS_C.GEOSFree_r(h, buf)


def _destroy(h, geom) -> None:
    if geom:
        _GEOS_C.GEOSGeom_destroy_r(h, geom)


def buffer(
    wkb: bytes,
    distance: float,
    *,
    quad_segs: int = 8,
    cap_style: int = GEOSBUF_CAP_ROUND,
    join_style: int = GEOSBUF_JOIN_ROUND,
    mitre_limit: float = 5.0,
) -> bytes:
    """WKB of the geometry ``wkb`` offset by ``distance`` (negative shrinks), with GEOS cap and join styles."""
    h = _handle()
    geom = _from_wkb(h, wkb)
    params = _GEOS_C.GEOSBufferParams_create_r(h)
    out = None
    try:
        _GEOS_C.GEOSBufferParams_setEndCapStyle_r(h, params, int(cap_style))
        _GEOS_C.GEOSBufferParams_setJoinStyle_r(h, params, int(join_style))
        _GEOS_C.GEOSBufferParams_setMitreLimit_r(h, params, float(mitre_limit))
        _GEOS_C.GEOSBufferParams_setQuadrantSegments_r(h, params, int(quad_segs))
        out = _snap(h, _GEOS_C.GEOSBufferWithParams_r(h, geom, params, float(distance)))
        return _to_wkb(h, out)
    finally:
        if params:
            _GEOS_C.GEOSBufferParams_destroy_r(h, params)
        _destroy(h, geom)
        _destroy(h, out)


#: An overlay is checked by its area identity, ``area(a - b) + area(a & b) = area(a)``: the
#: two results may differ from it by this fraction of ``area(a)``. It is the coincidence
#: tolerance: a right overlay misses the identity by round-off (1e-13 of the area and less),
#: a wrong one by a whole piece (BG-225).
OVERLAY_AREA_RTOL: float = DEFAULT_TOLERANCES.coincident
#: The precision grid an overlay that fails the identity is redone on, as a fraction of the
#: first operand's boundary length: far above round-off in the coordinates (1e-16 of them)
#: and far below the coincidence tolerance (1e-9).
OVERLAY_REDO_GRID: float = 1.0e-12
#: A polygon no wider than this part of its largest coordinate is round-off (256 units in the last place).
_ROUND_OFF_WIDTH = 256.0 * sys.float_info.epsilon
_PAIR = {"GEOSDifference_r": "GEOSIntersection_r", "GEOSIntersection_r": "GEOSDifference_r"}


def _measure(h, geom, name: str) -> float:
    value = ctypes.c_double()
    if not geom or not getattr(_GEOS_C, name)(h, geom, ctypes.byref(value)):
        return 0.0
    return float(value.value)


def _overlay(h, op_name: str, ga, gb, grid: float):
    if grid > 0.0:
        return getattr(_GEOS_C, op_name.replace("_r", "Prec_r"))(h, ga, gb, grid)
    return getattr(_GEOS_C, op_name)(h, ga, gb)


def _tested_area(h, part, floor: float) -> float:
    """The area of ``part``, or 0 where it is ``floor`` or less or the part is no wider than round-off.

    A part whose width is a few units in the last place of its own coordinates has no point
    that is inside it for certain, and no test of one means anything.
    """
    area = _measure(h, part, "GEOSArea_r")
    if area <= floor:
        return 0.0
    size = max(abs(_measure(h, part, f"GEOSGeom_get{end}_r")) for end in ("XMin", "XMax", "YMin", "YMax"))
    return area if 2.0 * area > _ROUND_OFF_WIDTH * size * _measure(h, part, "GEOSLength_r") else 0.0


def _inner_point(h, part, holds: Callable[[Any], bool]) -> bool:
    """True where ``holds`` is true of a point inside ``part``.

    The point is GEOS's point on the surface, which can lie on the part's own edge to
    round-off, where covering says nothing. A true answer is therefore asked again of the
    centre of the part's largest circle, which is as far inside as a point can be.
    """
    point = _GEOS_C.GEOSPointOnSurface_r(h, part)
    try:
        if point and not holds(point):
            return False
    finally:
        _destroy(h, point)
    half = _measure(h, part, "GEOSArea_r") / _measure(h, part, "GEOSLength_r")
    circle = _GEOS_C.GEOSMaximumInscribedCircle_r(h, part, half / 8.0)
    centre = _GEOS_C.GEOSGeomGetStartPoint_r(h, circle) if circle else None
    try:
        return not centre or holds(centre)
    finally:
        _destroy(h, centre)
        _destroy(h, circle)


def _misplaced(h, result, ga, gb, in_b: bool, floor: float) -> float:
    """Area of the parts of ``result`` whose inner point is not where the overlay says.

    A part of an intersection lies in both operands, and a part of a difference in the
    first and not in the second. The point is GEOS's point on the part's surface and the
    test is GEOS's point location, neither of which is the overlay's own code. Parts of
    ``floor`` or less are within the area identity's tolerance and are not tested.
    """
    wrong = 0.0
    for k in range(max(_GEOS_C.GEOSGetNumGeometries_r(h, result), 0) if result else 0):
        part = _GEOS_C.GEOSGetGeometryN_r(h, result, k)  # owned by ``result``
        area = _tested_area(h, part, floor)
        if not area:
            continue
        if _inner_point(h, part, lambda q: _GEOS_C.GEOSCovers_r(h, ga, q) != b"\x01"
                        or (_GEOS_C.GEOSCovers_r(h, gb, q) == b"\x01") != in_b):
            wrong += area
    return wrong


def _well_inside(h, geom, point) -> bool:
    """True where ``geom`` covers ``point`` and its edge is further off than round-off."""
    if _GEOS_C.GEOSCovers_r(h, geom, point) != b"\x01":
        return False
    edge = _GEOS_C.GEOSBoundary_r(h, geom)
    gap = ctypes.c_double()
    try:
        size = max(abs(_measure(h, geom, f"GEOSGeom_get{end}_r")) for end in ("XMin", "XMax", "YMin", "YMax"))
        return bool(_GEOS_C.GEOSDistance_r(h, edge, point, ctypes.byref(gap))) and gap.value > _ROUND_OFF_WIDTH * size
    finally:
        _destroy(h, edge)


def _left_out(h, common, ga, gb, floor: float) -> float:
    """Area of the parts of the second operand whose inner point is in the first and not in ``common``.

    ``common`` is the intersection. Where the intersection leaves such a part out and the
    difference keeps it, the areas add up, and an inner point of the difference need not
    lie in the part (BG-261). A point on the first operand's own edge says nothing: a web
    whose centre stands on a cap's face is in the intersection to round-off only.
    """
    wrong = 0.0
    for k in range(max(_GEOS_C.GEOSGetNumGeometries_r(h, gb), 0)):
        part = _GEOS_C.GEOSGetGeometryN_r(h, gb, k)  # owned by ``gb``
        area = _tested_area(h, part, floor)
        if not area:
            continue
        if _inner_point(h, part, lambda q: (not common or _GEOS_C.GEOSCovers_r(h, common, q) != b"\x01")
                        and _well_inside(h, ga, q)):
            wrong += area
    return wrong


def _binary(op_name: str, a: bytes, b: bytes) -> bytes:
    """One overlay, checked in three ways and redone on a fine grid if a check fails.

    GEOS can return a valid, wrong result for two polygons that touch along an edge, with
    no error (BG-225): 3.12.1 gives an empty difference for one pair, and 3.12.1 and
    3.14.1 alike give the whole first operand as the intersection of another pair that
    shares one edge and nothing else. Three checks stand on every overlay. The difference
    and the intersection of the same operands must add up to the first operand's area
    (:data:`OVERLAY_AREA_RTOL`). And an inner point of every part of the intersection
    must lie in both operands, and of every part of the difference in the first alone,
    which catches a difference and an intersection that are wrong together. An inner point of
    every part of the second operand that lies in the first must lie in the intersection,
    which catches a piece that both leave out (BG-261). Where a check
    fails, both overlays are redone with snap rounding on a grid of
    :data:`OVERLAY_REDO_GRID` times the first operand's boundary length, the redo is
    recorded as a ``clamp`` event, and a result that still fails raises.
    """
    h = _handle()
    ga = _from_wkb(h, a)
    gb = _from_wkb(h, b)
    made: list[Any] = []
    cut = op_name == "GEOSIntersection_r"

    def run(name: str, grid: float):
        made.append(_overlay(h, name, ga, gb, grid))
        return made[-1]

    def missed(out, other, grid: float) -> float:
        whole = _measure(h, ga, "GEOSArea_r")
        slack = OVERLAY_AREA_RTOL * whole + 4.0 * grid * _measure(h, ga, "GEOSLength_r")
        gap = abs(_measure(h, out, "GEOSArea_r") + _measure(h, other, "GEOSArea_r") - whole)
        if gap > slack:
            return gap
        return (_misplaced(h, out, ga, gb, cut, slack) + _misplaced(h, other, ga, gb, not cut, slack)
                + _left_out(h, out if cut else other, ga, gb, slack))

    try:
        out = run(op_name, _GRID)
        if _measure(h, ga, "GEOSArea_r") <= 0.0:
            return _to_wkb(h, out)
        gap = missed(out, run(_PAIR[op_name], _GRID), _GRID)
        if gap > 0.0:
            grid = max(_GRID, OVERLAY_REDO_GRID * _measure(h, ga, "GEOSLength_r"))
            out = run(op_name, grid)
            again = missed(out, run(_PAIR[op_name], grid), grid)
            if again > 0.0:
                raise RuntimeError(
                    f"GEOS {geos_version()} returned an overlay whose difference and intersection misplace "
                    f"{again:.3e} m2 of the first operand, also on a precision grid of {grid:.1e} m (BG-225)")
            _overlay_redone(op_name, gap, grid)
        return _to_wkb(h, out)
    finally:
        _destroy(h, ga)
        _destroy(h, gb)
        for geom in made:
            _destroy(h, geom)


def _overlay_redone(op_name: str, gap: float, grid: float) -> None:
    from implicit_geometry_kernel.provenance import emit_event

    emit_event("clamp", "geos.lib", "overlay redone on a precision grid: it left out or misplaced "
               "part of its operands", operation=op_name.replace("GEOS", "").replace("_r", "").lower(),
               area_missed_m2=gap, grid_m=grid, geos=geos_version())


def intersection(a: bytes, b: bytes) -> bytes:
    """WKB of the intersection of two WKB geometries (on the precision grid in force)."""
    return _binary("GEOSIntersection_r", a, b)


def distance(a: bytes, b: bytes) -> float:
    """Minimum distance between two WKB geometries."""
    h = _handle()
    ga = _from_wkb(h, a)
    gb = _from_wkb(h, b)
    dist = ctypes.c_double()
    try:
        ok = _GEOS_C.GEOSDistance_r(h, ga, gb, ctypes.byref(dist))
        if not ok:
            raise RuntimeError(_ERR[-1] if _ERR else "GEOSDistance_r failed")
        return float(dist.value)
    finally:
        _destroy(h, ga)
        _destroy(h, gb)


def difference(a: bytes, b: bytes) -> bytes:
    """WKB of ``a`` minus ``b`` (on the precision grid in force)."""
    return _binary("GEOSDifference_r", a, b)


def _union(h, geom):
    """The union, tested at an inner point of every polygon of ``geom`` and redone on a fine grid if one is outside.

    GEOS 3.14.1 leaves a whole polygon out of the union of twelve that share edges, with no
    error (BG-261).
    """
    out = _GEOS_C.GEOSUnaryUnionPrec_r(h, geom, _GRID) if _GRID > 0.0 else _GEOS_C.GEOSUnaryUnion_r(h, geom)
    gap = _uncovered(h, out, geom)
    if gap > 0.0:
        grid = max(_GRID, OVERLAY_REDO_GRID * _measure(h, geom, "GEOSLength_r"))
        _destroy(h, out)
        out = _GEOS_C.GEOSUnaryUnionPrec_r(h, geom, grid)
        again = _uncovered(h, out, geom)
        if again > 0.0:
            _destroy(h, out)
            raise RuntimeError(f"GEOS {geos_version()} returned a union that leaves out {again:.3e} m2 of its "
                               f"polygons, also on a precision grid of {grid:.1e} m (BG-261)")
        _overlay_redone("union", gap, grid)
    return out


def _uncovered(h, out, geom) -> float:
    """Area of the polygons of ``geom`` whose inner point the union ``out`` does not hold."""
    if not out:
        return 0.0
    floor = OVERLAY_AREA_RTOL * _measure(h, geom, "GEOSArea_r")
    prepared = _GEOS_C.GEOSPrepare_r(h, out)

    def left_out(g) -> float:
        if _GEOS_C.GEOSGeomTypeId_r(h, g) > 3:  # a collection: its members are owned by it
            return sum(left_out(_GEOS_C.GEOSGetGeometryN_r(h, g, k))
                       for k in range(_GEOS_C.GEOSGetNumGeometries_r(h, g)))
        area = _tested_area(h, g, floor)
        if not area:
            return 0.0
        return area if _inner_point(h, g, lambda q: _GEOS_C.GEOSPreparedCovers_r(h, prepared, q) != b"\x01") else 0.0

    try:
        return left_out(geom)
    finally:
        if prepared:
            _GEOS_C.GEOSPreparedGeom_destroy_r(h, prepared)


def unary_union(wkbs: bytes | list[bytes]) -> bytes:
    """WKB of the union of one WKB geometry or a list of them."""
    h = _handle()
    if isinstance(wkbs, (bytes, bytearray)):
        geom = _from_wkb(h, bytes(wkbs))
        out = None
        try:
            out = _union(h, geom)
            return _to_wkb(h, out)
        finally:
            _destroy(h, geom)
            _destroy(h, out)
    items = [bytes(w) for w in wkbs]
    if not items:
        return _EMPTY_POLYGON_WKB
    geoms = [_from_wkb(h, w) for w in items]
    arr = (ctypes.c_void_p * len(geoms))(*geoms)
    coll = _GEOS_C.GEOSGeom_createCollection_r(h, GEOS_GEOMETRYCOLLECTION, arr, len(geoms))
    out = None
    try:
        if not coll:
            raise RuntimeError(_ERR[-1] if _ERR else "GEOSGeom_createCollection_r failed")
        out = _union(h, coll)
        return _to_wkb(h, out)
    finally:
        _destroy(h, coll)
        _destroy(h, out)


#: ``GEOSMakeValidMethods``: the repair that keeps each ring's own inside (GEOS 3.10).
_MAKE_VALID_STRUCTURE = 1


def make_valid(wkb: bytes) -> bytes:
    """WKB of a valid geometry covering the same points as ``wkb`` (GEOS ``MakeValid``).

    GEOS's default repair rebuilds the polygons from the noded linework. Where a ring
    pinches shut on itself and crosses by round-off (a C-shaped region whose mouth
    closes), that repair fills the enclosed pocket, so the result gains the pocket's
    area (BG-225). A repair whose area leaves the input's by more than
    :data:`OVERLAY_AREA_RTOL` is therefore done again by the method that keeps each
    ring's own inside; if that one keeps the area it is returned, and the choice is
    recorded as a ``clamp`` event. A ring that truly crosses itself has no area to
    keep, and keeps the default repair.
    """
    h = _handle()
    geom = _from_wkb(h, wkb)
    out = alt = params = None
    try:
        out = _GEOS_C.GEOSMakeValid_r(h, geom)
        whole = _measure(h, geom, "GEOSArea_r")
        gained = _measure(h, out, "GEOSArea_r") - whole
        if abs(gained) > OVERLAY_AREA_RTOL * whole and hasattr(_GEOS_C, "GEOSMakeValidWithParams_r"):
            params = _GEOS_C.GEOSMakeValidParams_create_r(h)
            _GEOS_C.GEOSMakeValidParams_setMethod_r(h, params, _MAKE_VALID_STRUCTURE)
            alt = _GEOS_C.GEOSMakeValidWithParams_r(h, geom, params)
            if alt and abs(_measure(h, alt, "GEOSArea_r") - whole) <= OVERLAY_AREA_RTOL * whole:
                _repair_redone(gained)
                return _to_wkb(h, alt)
        return _to_wkb(h, out)
    finally:
        if params:
            _GEOS_C.GEOSMakeValidParams_destroy_r(h, params)
        _destroy(h, geom)
        _destroy(h, out)
        _destroy(h, alt)


def _repair_redone(gained: float) -> None:
    from implicit_geometry_kernel.provenance import emit_event

    emit_event("clamp", "geos.lib", "polygon repaired ring by ring: the repair from the linework changed its area",
               area_changed_m2=gained, geos=geos_version())


def is_valid(wkb: bytes) -> bool:
    """Whether the WKB geometry is valid by the OGC rules."""
    h = _handle()
    geom = _from_wkb(h, wkb)
    try:
        # restype is c_char, so the call returns one byte: b"\x01" valid, b"\x00"
        # invalid, b"\x02" an exception. bool() of any one-byte string is True (SG-045).
        flag = _GEOS_C.GEOSisValid_r(h, geom)
        return (ord(flag) if isinstance(flag, bytes) else int(flag)) == 1
    finally:
        _destroy(h, geom)


def is_valid_reason(wkb: bytes) -> str:
    """GEOS's reason a WKB geometry is invalid, or ``"Valid Geometry"``."""
    h = _handle()
    geom = _from_wkb(h, wkb)
    try:
        ptr = _GEOS_C.GEOSisValidReason_r(h, geom)
        if not ptr:
            return "Unknown"
        try:
            raw = ctypes.cast(ptr, ctypes.c_char_p).value
            return (raw or b"Unknown").decode("utf-8", "replace")
        finally:
            _GEOS_C.GEOSFree_r(h, ptr)
    finally:
        _destroy(h, geom)


__all__ = [
    "GEOSBUF_CAP_ROUND",
    "GEOSBUF_JOIN_MITRE",
    "GEOSBUF_JOIN_ROUND",
    "buffer",
    "difference",
    "distance",
    "geos_version",
    "intersection",
    "is_valid",
    "is_valid_reason",
    "make_valid",
    "precision_grid",
    "set_precision_grid",
    "unary_union",
]

# Every provenance record carries the GEOS build and the grid in force (decision 0047).
register_dependency("geos", geos_version)
register_tolerance("geos_grid", precision_grid)
