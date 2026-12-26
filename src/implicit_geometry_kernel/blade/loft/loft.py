"""Spanwise blade geometry: the implicit section geometry lofted between stations.

``BladeGeometry`` takes the ``Station`` list a ``BladeBuilder`` takes (chord, twist,
pitch axis, offset and airfoil at each span position) and a structural layout from
``section`` (one of its 40 system types, such as ``"2D-F-LC-0R"``: two webs and a
box spar cap between them). ``interpolate(z)`` is the only interpolator: airfoils morph with
``Airfoil.blend`` / ``cylinder_to_airfoil`` (circle roots) or
``interpolate_by_thickness`` (foil to foil). Chord, twist, pitch axis and offset
come from the stations or optional span tables. ``section_at`` and ``oml_polyline``
both call it. Scalars interpolate linearly; airfoils are not 3-D-morphed.

``section_at(z)`` returns the wall midlines with their thickness, region labels and the
closed cell-wall loops, placed in the blade frame. ``oml_polyline(z)`` is the closed
outer mould line in the same frame.

Blade frame (the ``BladeBuilder`` axes): z along the span, x along the chord from the
pitch axis towards the trailing edge, y through the thickness (suction side positive).
Positive twist is nose up: the leading edge moves to +y. Required
``pitch_axis`` is the S-frame origin — the chord fraction the spanwise axis
pierces. ``offset`` then shifts that point (prebend, sweep). The section geometry is built at the station's twist, so
a layout's flapwise webs (``"-F"``) stay normal to the rotor plane (along y) while its
chord-normal webs (``"-CN"``) turn with the chord; the two are the same untwisted.

Wall thicknesses are geometry, not material: they set where each wall's midline lies
(skins grow inward from the outer mould line, caps sit inside the skin, webs end on the
skin midline). Give each as a number or as a function of z. Laminates are bound to the
walls by label downstream (``mid_surface`` / ``shell_graph`` ``layers``; the
thin-wall consumer is not in this package).

Web positions are hard-coded in each mode's native unit (see
``blade.concepts.web_anchoring``). ``LC`` is authored chord fractions at every
station. ``LE`` is authored metres from the leading edge (catalogue fractions
times root chord). ``PA`` is authored blade-x from the pitch axis: up to three
primary slots are uniform interiors of the root ``[x_LE, x_TE]`` band; extra
slots continue that lattice (first extra at root TE). Give
``web_positions`` (chord fractions) or ``web_offsets`` (metres from the leading
edge) to override. Webs that do not intercept a station are omitted (same
index may seed later) rather than slid, and ``SectionCut.dropped_webs`` lists
them. ``SectionCut.layout`` stays the authored concept; ``station_webs`` /
``station_family`` are the realised W/X slice. Loft identity follows the same
metre laws (not catalogue LC fractions),
so a PA web walks with the pitch axis until that intercept fails.
"""

from __future__ import annotations


import dataclasses
import warnings
from collections import OrderedDict
from typing import TYPE_CHECKING, Any, Mapping, Optional, Sequence, Union

import numpy as np

from implicit_geometry_kernel.blade.concepts.concept import catalogue_ribs
from implicit_geometry_kernel.blade.cut import SectionCut
from implicit_geometry_kernel.blade.definition import BladeDefinition
from implicit_geometry_kernel.blade.stations import PlyDrop, Station, Stringer, TipClosure, TransverseMember
from implicit_geometry_kernel.blade.loft.loft_tables import (
    SpanTable,
    Thickness,
    _as_function,
    _gauge_law,
    _as_pitch_axis,
    _as_span_table,
    _is_frac_sequence,
    _metres_law,
    _with_web_fractions,
)
from implicit_geometry_kernel.blade.loft.loft_cut import LoftCutMixin
from implicit_geometry_kernel.blade.loft.loft_fields import LoftFieldsMixin
from implicit_geometry_kernel.blade.loft.loft_layout import LoftLayoutMixin

if TYPE_CHECKING:
    from implicit_geometry_kernel.blade.loft.section_callable import SectionSample
    from implicit_geometry_kernel.catalogue import SystemLayoutSpec
    from implicit_geometry_kernel.section.layout.section_layout import SectionLayout


class BladeGeometry(LoftCutMixin, LoftFieldsMixin, LoftLayoutMixin):
    """A blade or wing lofted from stations, cut into thin-walled sections on demand.

    This class stores interpolants and layout, not a snapshot of every wall along
    the span. Public attributes after construction: ``stations``, ``spec``,
    ``layout``, ``web_offsets``, ``transverse``, ``stringers``, ``ply_drops``,
    ``region_graph``, ``n_airfoil_points``, ``merge_cap_and_skin``.
    ``section_at(z)`` returns a frozen ``SectionCut`` (``walls``, ``cells``);
    ``cut.shell_graph()`` derives the loftable graph. That is not
    ``SectionGeometryResult`` (the gated station product). Object graph:
    ``docs/u/U7_packages/blade.md`` (In-memory objects; Loft cut versus station result).

    Parameters
    ----------
    stations:
        Two or more ``Station`` objects in increasing ``z``; or a
        :class:`~implicit_geometry_kernel.blade.BladeDefinition` given alone, which
        holds every argument below (decision 0054). The keyword form compiles its
        arguments to that record first, so both build the same way, and
        ``definition`` gives it back.
    layout:
        Required with stations. A catalogue key (``"2D-F-LC-0R"``, …), a ``SystemLayoutSpec``, or a parametric
        ``SectionLayout`` (web fractions and cap rule, as for published blades).
    skin_thickness, spar_cap_thickness, shear_web_thickness:
        Wall thicknesses in metres, as numbers or functions of z
        (``skin_thickness`` is required with stations).
        ``spar_cap_thickness`` may be ``(suction, pressure)``.
        ``shear_web_thickness`` may be one value per web, leading edge to trailing edge.
    web_positions:
        Web chord fractions, LE to TE (default: the layout's). A callable ``f(z)``
        or ``(z, values)`` table with shape ``(n, n_webs)`` varies stations along
        the span.
    cap_windows:
        Optional chord windows ``((lo, hi), …)`` or a span table of the same
        (fractions from the LE). Applied at each ``z`` as that interval, not a
        pitch-centred pad, even when webs are present.
    web_offsets:
        Web positions in metres from the leading edge, fixed along the span. Exclusive
        with ``web_positions`` and ``web_x_from_pitch``.
    web_x_from_pitch:
        Web positions in metres from the pitch axis, toward the trailing edge.
        A float per web, nested ``(suction, pressure)`` pairs, or a callable of
        ``z``. Converted with this station's chord and pivot, so the fraction is
        of that station's own chord. Exclusive with ``web_positions`` and
        ``web_offsets``.
    cap_x_from_pitch:
        Cap windows in the same metres. A ``(x0, x1)`` pair, a sequence of
        pairs, or a callable of ``z``. Exclusive with ``cap_windows``.
    twist_sense:
        ``"nose_up"`` (default) places a positive station twist with the leading
        edge toward +y. ``"nose_down"`` uses the other sense for the same number.
        The default is the one the golden sections were built with.
    cap_edge_reference:
        ``"midplane"`` (default) reads a cap window as a chord fraction on the
        cap mid-plane. ``"outer"`` reads it on the outer mould line and places
        the mid-plane edge on the inward normal, ``skin + half the cap`` in.
    web_tilt_deg:
        Tilt of a chord-fraction web from the thickness direction, in degrees.
        A positive tilt puts the pressure foot aft of the suction foot (the
        suction foot moves toward the leading edge). One number, one per web, or
        a callable of ``z``. Two-foot webs already carry their line and reject a
        tilt. Zero leaves the web chord-normal.
    web_tilt_anchor:
        Where a tilted web pivots. ``"chord"`` (default) turns it about its
        chord fraction on the chord line. ``"suction"`` or ``"pressure"`` keeps
        that foot at the chord fraction on that surface and finds the other foot
        along the tilted line (junction mode B: one foot and an angle).
    span_interp:
        How station scalars (chord, twist, offset, pivot fraction) and
        ``(z, values)`` span tables are interpolated along the span.
        ``"auto"`` (default since 0.9.6, decision 0014) uses a shape-preserving
        cubic (PCHIP, C1) for each law whose knots pass the leave-one-out test
        (:func:`~implicit_geometry_kernel.structure.check_pchip_sampling`) and
        linear for the others, so sparse knots never invent curvature;
        :attr:`span_law_interp` records the choice per law. The two offsets
        (the reference axis) that pass take a C2 cubic spline instead
        (``"cubic"``, decision 0034), so the axis curvature is continuous. ``"pchip"`` uses
        PCHIP for every law and applies ``span_sampling`` to the ones that fail.
        ``"linear"`` is the loft before 0.9.6; pass it for tabulated inputs
        (windIO, CSV, station lists read from a file), which stay linear.
        :meth:`from_section` defaults to it. Callables and the airfoil blend are
        unchanged.
    span_law_kinds:
        A mapping of law name to ``"linear"``, ``"pchip"`` or ``"cubic"``, as
        :attr:`span_law_interp` records it. It fixes each named law's kind
        without running the leave-one-out test again (a law it does not name
        follows ``span_interp``); a smooth law whose knots fail is built and
        its report kept in ``span_sampling_reports``.
        :func:`~implicit_geometry_kernel.blade.with_parameter` passes the
        nominal blade's choices this way, so a design step never changes a
        law's kind (BG-117).
    airfoil_morph:
        How the aerofoil changes between stations (R3, Section 3.9).
        ``"auto"`` (default) picks per bay: smoothstep between a near-circle and
        an aerofoil, linear between two near-circles, thickness-preserving
        between two aerofoils. ``"smoothstep"``, ``"thickness"`` and ``"linear"``
        force one bay rule everywhere; each is only C0 in ``z`` at a station.
        ``"pchip"`` interpolates the surfaces through all the stations at once
        with a shape-preserving cubic at each chord sample, so the surface is C1
        in ``z`` and never passes the stations' own values (R3.20); the station
        ``t/c`` peaks and TE gaps must pass the leave-one-out check, under
        ``span_sampling`` and ``span_rtol``.
    span_sampling:
        With ``span_interp="pchip"`` or ``airfoil_morph="pchip"``: ``"raise"`` (default) refuses knots too
        sparse for PCHIP with :class:`~implicit_geometry_kernel.structure.UnderSampledSpanLaw`
        naming the quantity and station; ``"flag"`` builds the blade and
        :meth:`validate` lists the failures.
    span_rtol:
        Leave-one-out tolerance as a fraction of each quantity's range over
        the span (default 0.5 %).
    trailing_edge:
        ``"medial"`` (decision 0030; the default from 0.9.15, also when
        ``None`` is passed) adds the trailing-edge measures to
        each cut and, on ``shell_graph()``, a ``trailing_edge_closure`` partition
        on an aft-facing face or a ``trailing_edge_bond`` branch along the
        mid-line to the trailing edge, and the available depth of the skin
        nodes behind the thickest point; the partition mesher meshes it (plan
        TE3). ``"pinch"`` (opt in) keeps the skin mid ring ending where it
        pinches, the default before 0.9.15. See MIGRATING.
    trailing_edge_depth:
        Depth of each side's stack at the trailing edge for the measures, in
        metres: ``None`` (the skin gauges), a float for both sides, a pair
        ``(suction, pressure)``, or a callable of ``z`` returning the pair.
    trailing_edge_ply_thickness:
        Ply thickness ``t_ply`` in metres (default 1 mm; decision 0030,
        amendment 1). With ``trailing_edge="medial"`` no structure thinner than
        ``2 t_ply`` is resolved: a face lower than that is no closure, and the
        bond stops where the section thickness falls to it, so a sharp or
        thin trailing edge keeps its OML but its structure ends on a flat edge
        of height ``2 t_ply``. 0 resolves the bond to the point.
    wall_reference:
        ``"mid"`` (default) puts shell nodes on the laminate mid-surface.
        ``"oml"`` moves skin runs out along the surface normal by half the
        skin thickness, onto the outer mould line. Webs stay on their midline.
    n_airfoil_points:
        Points per surface used to hand the interpolated airfoil to the section
        geometry.
    chord, twist, offset:
        Optional span tables that override the station scalars at ``z`` (callable or
        ``(z, values)``; ``offset`` values are shape ``(n, 2)``). Airfoil graphs morph
        between the bounding ``Station`` foils (circle roots use a smoothstep blend).
    pitch_axis:
        Required pitch-axis chord fraction from the LE (S-frame origin and XY
        stacking point). A float is constant along the span; a callable or
        ``(z, values)`` table varies it. There is no 0.25 / 0.333 fallback.
    transverse:
        Ribs, bulkheads and frames at fixed ``z``. A member appears as a closed
        rib face on ``section_at(z).shell_graph().faces`` at that station only.
        A layout's ``nR`` fills this with ``nR`` interior ribs when it is empty.
    stringers:
        Partial-span or free-end branches. Present on ``shell_graph().branches``
        inside ``extent``; ends are topology events.
    ply_drops:
        Geometry-only extra thickness windows in ``(z, s)`` with linear tapers.
    merge_cap_and_skin:
        If True, ``section_at`` walls follow ``shell_graph`` runs (caps as
        partitions, combined thickness). Default False keeps stacked cap solids
        (golden numbers).
    tip_closure:
        The face that closes the skin at the tip station. Every blade has one
        (default ``TipClosure()``: skin partition, skin thickness at the tip). It
        is not a rib and not in ``transverse``.
    region_graph:
        Authored wall regions and web span windows (``WallRegionGraph``). Default
        ``None`` builds it from the layout, with the web laws anchored.
    """

    def __init__(
        self,
        stations: Sequence[Station] | BladeDefinition,
        layout: str | SystemLayoutSpec | SectionLayout | None = None,
        skin_thickness: Thickness | None = None,
        spar_cap_thickness: Thickness | Sequence[float] = 0.0,
        shear_web_thickness: Thickness | Sequence[float] = 0.0,
        web_positions: Optional[SpanTable] = None,
        web_offsets: Optional[Sequence[float]] = None,
        n_airfoil_points: int = 161,
        chord: Optional[SpanTable] = None,
        twist: Optional[SpanTable] = None,
        pitch_axis: Optional[Union[float, SpanTable]] = None,
        offset: Optional[SpanTable] = None,
        cap_windows: Optional[SpanTable] = None,
        transverse: Sequence[TransverseMember] = (),
        stringers: Sequence[Stringer] = (),
        ply_drops: Sequence[PlyDrop] = (),
        merge_cap_and_skin: bool = False,
        region_graph=None,
        tip_closure: Optional[TipClosure] = None,
        airfoil_morph: str = "auto",
        web_x_from_pitch: Optional[SpanTable] = None,
        cap_x_from_pitch: Optional[SpanTable] = None,
        twist_sense: str = "nose_up",
        cap_edge_reference: str = "midplane",
        web_tilt_deg: Optional[SpanTable] = None,
        web_tilt_anchor: str = "chord",
        wall_reference: str = "mid",
        span_interp: str = "auto",
        span_sampling: str = "raise",
        span_rtol: float = 5e-3,
        trailing_edge: str | None = None,
        trailing_edge_depth: Any = None,
        trailing_edge_ply_thickness: float = 1.0e-3,
        span_law_kinds: Mapping[str, str] | None = None,
    ):
        self._build(_definition_of_call({k: v for k, v in locals().items() if k != "self"}))

    def _build(self, definition: BladeDefinition) -> None:
        """The one constructor body: build the blade from its definition record (decision 0054)."""
        from implicit_geometry_kernel.catalogue import resolve_system_type

        self._definition = definition
        (stations, layout, skin_thickness, spar_cap_thickness, shear_web_thickness, web_positions,
         web_offsets, n_airfoil_points, chord, twist, pitch_axis, offset, cap_windows, transverse,
         stringers, ply_drops, merge_cap_and_skin, region_graph, tip_closure, airfoil_morph,
         web_x_from_pitch, cap_x_from_pitch, twist_sense, cap_edge_reference, web_tilt_deg,
         web_tilt_anchor, wall_reference, span_interp, span_sampling, span_rtol, trailing_edge,
         trailing_edge_depth, trailing_edge_ply_thickness,
         span_law_kinds) = (getattr(definition, name) for name in BladeDefinition.field_names())
        self.stations = tuple(sorted(stations, key=lambda s: s.z))
        if len(self.stations) < 2:
            raise ValueError("a blade needs at least two stations")
        if np.any(np.diff([s.z for s in self.stations]) <= 0.0):
            raise ValueError("stations need distinct z")
        spec: Union["SystemLayoutSpec", "SectionLayout"]
        if isinstance(layout, str):
            spec = resolve_system_type(layout)
        else:
            spec = layout
        if sum(v is not None for v in (web_positions, web_offsets, web_x_from_pitch)) > 1:
            raise ValueError("give only one of web_positions, web_offsets, web_x_from_pitch")
        if cap_windows is not None and cap_x_from_pitch is not None:
            raise ValueError("give cap_windows or cap_x_from_pitch, not both")
        self._web_positions_fn = None
        if web_positions is not None and callable(web_positions):
            self._web_positions_fn = web_positions
        elif web_positions is not None and isinstance(web_positions, (tuple, list)) and len(web_positions) == 2 and not _is_frac_sequence(web_positions):
            n_cols = int(np.asarray(web_positions[1], float).reshape(len(web_positions[0]), -1).shape[1])
            self._web_positions_fn = _as_span_table(web_positions, "web_positions", cols=n_cols)
        elif web_positions is not None:
            fr = tuple(float(f) for f in web_positions)
            if len(fr) != spec.n_webs:
                raise ValueError(f"layout has {spec.n_webs} webs; got {len(fr)} positions")
            if any(not 0.0 < f < 1.0 for f in fr) or np.any(np.diff(fr) <= 0.0):
                raise ValueError("web_positions must be increasing chord fractions inside (0, 1)")
            spec = _with_web_fractions(spec, fr)
        self.spec = spec
        self.layout = getattr(spec, "key", None) or getattr(spec, "catalogue_key", None)
        self.web_offsets = None if web_offsets is None else tuple(float(v) for v in web_offsets)
        self._web_x_from_pitch = None
        n_webs = int(getattr(spec, "n_webs", 0) or 0)
        anchoring = getattr(spec, "web_anchoring", "local_chord")
        src = pitch_axis
        if src is None:
            raise TypeError("pitch_axis is required (a chord fraction or span table)")
        self._span_law_choice: dict[str, str] = {}
        if span_law_kinds:
            self._span_law_choice = {str(k): str(v) for k, v in span_law_kinds.items()}
            bad = sorted(k for k, v in self._span_law_choice.items() if v not in ("linear", "pchip", "cubic"))
            if bad:
                raise ValueError(f"span_law_kinds names {bad[0]!r} as {self._span_law_choice[bad[0]]!r}; "
                                 "a law is 'linear', 'pchip' or 'cubic'")
        if span_interp not in ("auto", "linear", "pchip"):
            raise ValueError("span_interp must be 'auto', 'linear' or 'pchip'")
        if span_sampling not in ("raise", "flag"):
            raise ValueError("span_sampling must be 'raise' or 'flag'")
        self.span_interp_requested = str(span_interp)
        self.span_interp = str(span_interp)
        self.span_sampling = str(span_sampling)
        self.span_sampling_reports: list = []
        self.span_law_interp: dict[str, str] = {}
        interp = self._pchip_factory(float(span_rtol)) if span_interp != "linear" else None
        self._pitch = _as_pitch_axis(src, interp=interp)
        if self.web_offsets is None and web_positions is None and web_x_from_pitch is None and n_webs > 0:
            from implicit_geometry_kernel.blade.concepts.web_anchoring import (
                lc_web_fractions,
                le_web_offsets_m,
                pa_web_x_from_pitch,
            )

            c0 = float(self.stations[0].chord)
            fracs = lc_web_fractions(spec.web_chord_fracs)
            if anchoring == "leading_edge":
                self.web_offsets = le_web_offsets_m(fracs, c0)
            elif anchoring == "pitch_axis":
                self._web_x_from_pitch = pa_web_x_from_pitch(
                    self.stations, self._pitch, n_webs
                )
        if self.web_offsets is not None and len(self.web_offsets) != spec.n_webs:
            raise ValueError(f"layout has {spec.n_webs} webs; got {len(self.web_offsets)} offsets")
        if self._web_x_from_pitch is not None and len(self._web_x_from_pitch) != spec.n_webs:
            raise ValueError(f"layout has {spec.n_webs} webs; got {len(self._web_x_from_pitch)} pitch offsets")
        self._web_x_from_pitch_fn = _metres_law(web_x_from_pitch, "web_x_from_pitch")
        self._cap_x_from_pitch_fn = _metres_law(cap_x_from_pitch, "cap_x_from_pitch", pairs=True)
        if self._web_x_from_pitch_fn is not None:
            sample = self._pitch_metres_at(float(self.stations[0].z))
            if sample is not None and len(sample) != n_webs:
                raise ValueError(
                    f"layout has {n_webs} webs; got {len(sample)} pitch-axis positions"
                )
        self._cap_windows_fn = None
        if cap_windows is not None:
            if callable(cap_windows):
                self._cap_windows_fn = cap_windows
            elif isinstance(cap_windows, (tuple, list)) and cap_windows and isinstance(cap_windows[0], (tuple, list)):
                frozen = tuple((float(a), float(b)) for a, b in cap_windows)
                self._cap_windows_fn = lambda z, _w=frozen: _w
            else:
                self._cap_windows_fn = _as_span_table(cap_windows, "cap_windows", cols=2)
        self._skin = _as_function(skin_thickness, "skin_thickness")
        self._cap = _gauge_law(spar_cap_thickness, "spar_cap_thickness")
        self._web = _gauge_law(shear_web_thickness, "shear_web_thickness")
        self._chord = _as_span_table(chord, "chord", interp=interp)
        self._twist = _as_span_table(twist, "twist", interp=interp)
        self._offset = _as_span_table(offset, "offset", cols=2, interp=interp)
        if interp is not None:
            station_z = [s.z for s in self.stations]
            if self._chord is None:
                self._chord = _as_span_table((station_z, [s.chord for s in self.stations]), "chord", interp=interp)
            if self._twist is None:
                self._twist = _as_span_table((station_z, [s.twist for s in self.stations]), "twist", interp=interp)
            if self._offset is None:
                offsets = [tuple(s.offset) for s in self.stations]
                if any(o != offsets[0] for o in offsets):
                    self._offset = _as_span_table((station_z, offsets), "offset", cols=2, interp=interp)
        if span_interp == "auto":
            # The patch and mesh follow the blade: smooth where any law is smooth.
            smooth = {"pchip", "cubic"} & set(self.span_law_interp.values())
            self.span_interp = "pchip" if smooth else "linear"
        self.n_airfoil_points = int(n_airfoil_points)
        self.transverse, self.tip_closure = _split_tip_closure(
            tuple(transverse), tip_closure, float(self.stations[-1].z)
        )
        n_ribs = int(getattr(spec, "n_ribs", 0) or 0)
        if n_ribs > 0 and not self.transverse:
            self.transverse = catalogue_ribs(self.stations, n_ribs)
        self.stringers = tuple(stringers)
        self.ply_drops = tuple(ply_drops)
        self.merge_cap_and_skin = bool(merge_cap_and_skin)
        from implicit_geometry_kernel.blade.loft.loft_tables import _MORPH_RULES

        if airfoil_morph not in _MORPH_RULES:
            raise ValueError(
                f"airfoil_morph must be one of {', '.join(_MORPH_RULES)}; got {airfoil_morph!r}"
            )
        self.airfoil_morph = str(airfoil_morph)
        if twist_sense not in ("nose_up", "nose_down"):
            raise ValueError("twist_sense must be 'nose_up' or 'nose_down'")
        self.twist_sense = str(twist_sense)
        if cap_edge_reference not in ("midplane", "outer"):
            raise ValueError("cap_edge_reference must be 'midplane' or 'outer'")
        self.cap_edge_reference = str(cap_edge_reference)
        if web_tilt_deg is None:
            self._web_tilt_fn = None
        elif callable(web_tilt_deg):
            self._web_tilt_fn = web_tilt_deg
        elif isinstance(web_tilt_deg, (int, float)) and not isinstance(web_tilt_deg, bool):
            _tilt = float(web_tilt_deg)
            self._web_tilt_fn = lambda z, _v=_tilt: _v
        else:
            _tilts = tuple(float(v) for v in web_tilt_deg)
            self._web_tilt_fn = lambda z, _w=_tilts: _w
        if web_tilt_anchor not in ("chord", "suction", "pressure"):
            raise ValueError("web_tilt_anchor must be 'chord', 'suction' or 'pressure'")
        self.web_tilt_anchor = str(web_tilt_anchor)
        if wall_reference not in ("mid", "oml"):
            raise ValueError("wall_reference must be 'mid' or 'oml'")
        self.wall_reference = str(wall_reference)
        if trailing_edge is None:
            trailing_edge = "medial"
        if trailing_edge not in ("pinch", "medial"):
            raise ValueError("trailing_edge must be 'pinch' or 'medial'")
        self.trailing_edge = str(trailing_edge)
        self.trailing_edge_depth = trailing_edge_depth
        t_ply = float(trailing_edge_ply_thickness)
        if not np.isfinite(t_ply) or t_ply < 0.0:
            raise ValueError("trailing_edge_ply_thickness must be >= 0 metres")
        self.trailing_edge_ply_thickness = t_ply
        if region_graph is None:
            from implicit_geometry_kernel.blade.topology import WallRegionGraph
            self.region_graph = self._with_anchored_web_laws(
                WallRegionGraph.from_section_layout(self.spec)
            )
        else:
            self.region_graph = region_graph
        # Live fields (wall_meta / stack T) key stations by round(z, 9). Cache the
        # cut itself so those fields do not rebuild geometry on a second hit.
        self._section_cache: OrderedDict[float, SectionCut] = OrderedDict()
        self._section_cache_size = 256
        # Set by from_section: already-blended samples, parallel to self.stations.
        # interpolate lerps these and does not call _morph_surfaces.
        self._section_samples: tuple[SectionSample, ...] | None = None
        self._span_rtol = float(span_rtol)
        if self.airfoil_morph == "pchip":
            from implicit_geometry_kernel.structure import UnderSampledSpanLaw

            morph = self._pchip_morph()
            failed = [r for r in morph.sampling if not r.ok]
            if failed and self.span_sampling == "raise":
                raise UnderSampledSpanLaw(failed[0].message(), failed[0])
            self.span_sampling_reports.extend(morph.sampling)
            self.span_law_interp["airfoil"] = "pchip"
        # interpolate / section_at / query / write / validate live on mixins

    def _pchip_factory(self, rtol: float):
        """Build PCHIP laws for span tables, keeping each sampling report.

        With ``span_interp="auto"`` a law whose knots fail the leave-one-out
        check is built linear instead (a :class:`TableLaw`), and the choice is
        kept in :attr:`span_law_interp`; nothing is raised or flagged.
        """
        from implicit_geometry_kernel.structure import CubicSplineLaw, PchipLaw, TableLaw

        auto = self.span_interp_requested == "auto"

        def make(z, values, name):
            # The offsets are the reference axis, whose curvature is their second
            # derivative: a C2 spline there, PCHIP for the rest (decision 0034).
            cls, kind = (CubicSplineLaw, "cubic") if name.startswith("offset[") else (PchipLaw, "pchip")
            fixed = self._span_law_choice.get(name)
            if fixed == "linear":
                self.span_law_interp[name] = "linear"
                return TableLaw(z, values)
            law = cls(z, values, name=name, rtol=rtol, sampling="flag" if auto else self.span_sampling)
            if fixed is not None:  # a smooth law kept as the nominal blade built it (BG-117)
                self.span_law_interp[name] = kind
                self.span_sampling_reports.append(law.sampling)
                return law
            if auto and not law.sampling.ok:
                self.span_law_interp[name] = "linear"
                return TableLaw(z, values)
            self.span_law_interp[name] = kind
            self.span_sampling_reports.append(law.sampling)
            return law

        return make

    @classmethod
    def from_section(
        cls,
        section,
        z,
        tolerance: float,
        layout: str | SystemLayoutSpec | SectionLayout,
        skin_thickness: Thickness,
        *,
        knots: Sequence[float] = (),
        n_airfoil_points: int = 161,
        **kwargs,
    ):
        """Loft ``section(z)`` until the linear loft is within ``tolerance`` metres.

        ``section(z)`` is the consumer's blend at that span: a
        :class:`~implicit_geometry_kernel.blade.loft.section_callable.SectionSample`,
        a mapping, or ``(chord, twist, pitch_axis, offset, airfoil)``. Stations
        are added, including ``knots``, until a straight loft between neighbours lies
        within ``tolerance`` of ``section(z)`` on the placed outer mould line. The
        60 % smoothstep morph is not applied on this path; it stays the rule for
        blades built from a station table.

        ``z`` is ``(z_root, z_tip)`` or a longer list of spans that must be stations.
        Chord, twist, pitch axis and offset come from the callable. ``pitch_axis``
        is still required by the constructor: pass it, or it is taken from the first
        sample (a varying pitch axis is then carried by the samples, not the table).
        """
        from implicit_geometry_kernel.blade.loft.section_callable import (
            airfoil_from_surfaces,
            cosine_x,
            refine_section_samples,
        )

        grid = cosine_x(n_airfoil_points)
        samples = refine_section_samples(section, z, tolerance, grid, knots=knots)
        stations = tuple(
            Station(
                s.z,
                s.chord,
                airfoil_from_surfaces(s.x, s.upper, s.lower, name=f"section-z{s.z:g}"),
                twist=s.twist,
                pitch_axis=s.pitch_axis,
                offset=s.offset,
            )
            for s in samples
        )
        if "pitch_axis" not in kwargs:
            kwargs["pitch_axis"] = float(samples[0].pitch_axis)
        kwargs["n_airfoil_points"] = n_airfoil_points
        kwargs.setdefault("span_interp", "linear")  # tabulated samples: linear between them (0014)
        geo = cls(stations, layout, skin_thickness, **kwargs)
        by_z = {s.z: s for s in samples}
        geo._section_samples = tuple(by_z[st.z] for st in geo.stations)
        geo._section_cache.clear()
        return geo

    @classmethod
    def from_concept(cls, concept, stations: Sequence[Station], skin_thickness: Thickness, **kwargs):
        """Build from a :class:`~implicit_geometry_kernel.blade.concepts.BladeConcept`.

        Extra kwargs overlay the compiled scheme (thicknesses, web positions, …).
        ``pitch_axis`` is required.

        .. deprecated:: 0.9.19
            Use ``BladeGeometry(concept.definition(stations, skin_thickness, **kwargs))``
            (decision 0054); this alias goes in 0.9.20.
        """
        warnings.warn("BladeGeometry.from_concept is deprecated; use "
                      "BladeGeometry(concept.definition(stations, skin_thickness, ...)) "
                      "(decision 0054). It goes in 0.9.20", DeprecationWarning, stacklevel=2)
        return cls(concept.definition(stations, skin_thickness, **kwargs))

    @classmethod
    def from_windio(cls, source, *, concept=None, arc_convention: str = "auto",
                    **kwargs) -> "BladeGeometry":
        """Build a blade from a windIO 2.x file or loaded document (decision 0027).

        .. deprecated:: 0.9.19
            Use ``blade.from_windio(source, ...)``, or
            ``BladeGeometry(blade.read_windio(source, ...))`` (decision 0054); this alias
            goes in 0.9.20.

        The outer shape (stations, chord, twist, pitch axis, prebend and sweep) is the
        file's, read by
        :func:`~implicit_geometry_kernel.blade.read_windio_outer_shape`,
        with windIO's twist taken as the kernel's theta (``twist_sense="nose_down"``).

        With no ``concept`` the structure is the file's too: layout, web feet and cap
        windows placed on the blade's own sections, wall regions, transverse members
        and the skin, cap and web gauges. With a
        :class:`~implicit_geometry_kernel.blade.concepts.BladeConcept` the concept's
        layout and spanwise scheme go inside the file's outer mould line, keeping the
        file's gauges. ``kwargs`` override any ``BladeGeometry`` argument.

        Parameters
        ----------
        source
            Path to a windIO YAML file (needs the ``[reference]`` extra), or the
            loaded document as a mapping.
        concept
            Optional ``BladeConcept`` to use instead of the file's structure.
        arc_convention
            How the file measures ``nd_arc`` on a blunt trailing edge (decision 0033):
            ``"auto"`` (default) detects it from the file's anchor widths in metres,
            ``"surface"`` (along the two surfaces only) or ``"with_base"`` (windIO 2:
            the base is part of the arc) force it. ``blade.windio_import_report``
            says which was used and why.
        **kwargs
            ``BladeGeometry`` arguments that replace the ones read from the file.

        Returns
        -------
        BladeGeometry
            The lofted blade.

        Raises
        ------
        ValueError
            For a windIO 1.x file or an aerofoil named without coordinates.

        """
        from implicit_geometry_kernel.blade.windio_blade import blade_from_windio

        warnings.warn("BladeGeometry.from_windio is deprecated; use blade.from_windio(source, ...) "
                      "or BladeGeometry(blade.read_windio(source, ...)) (decision 0054). "
                      "It goes in 0.9.20", DeprecationWarning, stacklevel=2)

        if cls is not BladeGeometry:  # pragma: no cover - subclasses build their own
            raise TypeError("from_windio builds a BladeGeometry")
        return blade_from_windio(source, concept=concept, arc_convention=arc_convention, **kwargs)

    @property
    def concept(self):
        """Layout plus the spanwise extras already stored on this geometry."""
        from implicit_geometry_kernel.blade.concepts import BladeConcept, SpanwiseScheme

        layout = self.layout if self.layout is not None else self.spec
        return BladeConcept(
            layout,
            SpanwiseScheme(
                transverse=self.transverse,
                stringers=self.stringers,
                ply_drops=self.ply_drops,
                tip_closure=self.tip_closure,
            ),
        )

    @property
    def region_graph(self):
        """Authored wall regions and web span windows (``WallRegionGraph``).

        A web whose window does not cover ``z`` is left out of ``section_at(z)``,
        so every mesher follows it (BG-066). Setting a new graph clears the
        cached sections.
        """
        return self._region_graph

    @region_graph.setter
    def region_graph(self, graph) -> None:
        self._region_graph = graph
        cache = getattr(self, "_section_cache", None)
        if cache is not None:
            cache.clear()
        for key in ("_mesh_anchor_z", "_mesh_event_z", "_mesh_web_events", "_mesh_closure_contacts",
                    "_mesh_anchor_z_crossings", "_mesh_event_z_crossings",
                    "_mesh_site_pack", "_mesh_bands", "_mesh_shape_sites",
                    "_mesh_site_cuts", "_mesh_site_list", "_mesh_z_cuts"):
            self.__dict__.pop(key, None)

    #: Per-process caches that hold section cuts (closures over SDF fields): not
    #: pickled, rebuilt on demand in the process that unpickles the blade.
    _UNPICKLED_CACHES = ("_section_cache", "_shell_graph_prefetch", "_parallel_cuts", "_mesh_anchor_z",
                         "_mesh_event_z", "_mesh_web_events", "_mesh_closure_contacts", "_mesh_site_pack",
                         "_mesh_anchor_z_crossings", "_mesh_event_z_crossings",
                         "_mesh_bands", "_mesh_shape_sites", "_mesh_site_cuts", "_mesh_site_list",
                         "_mesh_z_cuts")

    def __getstate__(self) -> dict[str, Any]:
        """The blade's inputs and derived tables, without its cut caches (worker processes)."""
        state = dict(self.__dict__)
        for key in self._UNPICKLED_CACHES:
            state.pop(key, None)
        state["_section_cache"] = OrderedDict()
        return state

    def __setstate__(self, state: dict[str, Any]) -> None:
        if "_definition" not in state and isinstance(state.get("_inputs"), dict):
            state = dict(state)  # a blade pickled before the definition record (0.9.17 and older)
            state["_definition"] = BladeDefinition(**state.pop("_inputs"))
        self.__dict__.update(state)

    @property
    def definition(self) -> BladeDefinition:
        """The record this blade was built from (decision 0054).

        ``BladeGeometry(blade.definition)`` builds the same blade, and two blades are
        built from the same inputs when their definitions are equal.
        """
        return self._definition

    @property
    def inputs(self) -> dict[str, Any]:
        """The arguments this blade was built from, by name (a copy).

        The same as ``blade.definition.arguments()``.
        """
        return self._definition.arguments()

    def with_inputs(self, **changes: Any) -> "BladeGeometry":
        """A new blade built from this one's arguments with ``changes`` applied.

        Parameters
        ----------
        **changes
            Constructor arguments to replace, by name.

        Returns
        -------
        BladeGeometry
            A new blade; this one is unchanged.

        Raises
        ------
        TypeError
            If a name is not a constructor argument.
        """
        unknown = set(changes) - set(BladeDefinition.field_names())
        if unknown:
            raise TypeError(f"unknown BladeGeometry arguments: {sorted(unknown)}")
        return type(self)(self._definition.replace(**changes))

    @property
    def tip_closure_z(self) -> float:
        """Span position of the tip closure: the last station."""
        return float(self.stations[-1].z)

    def tip_closure_thickness(self) -> float:
        """The tip closure's thickness: its own, or the skin thickness law at the tip.

        Returns
        -------
        float
            Thickness in metres.
        """
        if self.tip_closure.thickness is not None:
            return float(self.tip_closure.thickness)
        return float(self._skin(self.tip_closure_z))

    def forced_stations(self) -> tuple[float, ...]:
        """Sorted unique member stations (ribs, stringer ends, ply drops and the ends of
        partial-span webs; mesh hint).

        Returns
        -------
        tuple of float
            Span positions in metres, increasing.
        """
        by_key: dict[float, float] = {}
        z_lo, z_hi = float(self.stations[0].z), float(self.stations[-1].z)
        for web in getattr(self.region_graph, "webs", ()) or ():
            for z in (web.z0, web.z1):
                if z is not None and z_lo < float(z) < z_hi:
                    by_key[round(float(z), 9)] = float(z)
        for member in self.transverse:
            by_key[round(float(member.z), 9)] = float(member.z)
        for stringer in self.stringers:
            if stringer.extent is None:
                continue
            for z in stringer.extent:
                by_key[round(float(z), 9)] = float(z)
        for drop in self.ply_drops:
            for z in (drop.z0, drop.z1):
                by_key[round(float(z), 9)] = float(z)
        return tuple(by_key[key] for key in sorted(by_key))

    def __repr__(self) -> str:
        return f"BladeGeometry({self.layout!r}, z = {self.stations[0].z:g} to {self.stations[-1].z:g})"



def _definition_of_call(given: dict[str, Any]) -> BladeDefinition:
    """The record of one constructor call: the definition given alone, or the keywords compiled."""
    first = given["stations"]
    if isinstance(first, BladeDefinition):
        extra = [f.name for f in dataclasses.fields(BladeDefinition)
                 if f.name != "stations" and not _is_default(given[f.name], f.default)]
        if extra:
            raise TypeError(f"BladeGeometry(definition) takes no other arguments; got {extra}: "
                            "use definition.replace(...) to change one")
        return first
    if given["layout"] is None or given["skin_thickness"] is None:
        raise TypeError("BladeGeometry needs stations, layout and skin_thickness, or one BladeDefinition")
    return BladeDefinition(**given)


def _is_default(value: Any, default: Any) -> bool:
    if default is dataclasses.MISSING:  # layout and skin_thickness: None in the constructor
        default = None
    return value is default or (type(value) is type(default) and value == default)


def _split_tip_closure(
    transverse: tuple[TransverseMember, ...], tip_closure: Optional[TipClosure], z_tip: float
) -> tuple[tuple[TransverseMember, ...], TipClosure]:
    """Return the ribs and the tip closure, refusing a member named ``tip_closure``.

    Before 0.9.2 the tip closure was a transverse member; that form was deprecated
    in 0.9.2 and removed in 0.9.8. Pass ``tip_closure=TipClosure(thickness=...)``.
    """
    if any(str(m.name) == "tip_closure" for m in transverse):
        raise ValueError(
            "a transverse member named 'tip_closure' is no longer accepted (removed in 0.9.8); "
            "pass BladeGeometry(tip_closure=TipClosure(thickness=...)) instead"
        )
    return transverse, tip_closure if tip_closure is not None else TipClosure()


for _mixin in (LoftCutMixin, LoftFieldsMixin):
    for _name, _val in vars(_mixin).items():
        if _name.startswith("_"):
            continue
        if callable(_val) or isinstance(_val, (property, classmethod, staticmethod)):
            setattr(BladeGeometry, _name, _val)


def section_at(stations: Sequence[Station], z: float, layout, skin_thickness: Thickness, **options) -> SectionCut:
    """One-off cut: ``BladeGeometry(stations, layout, skin_thickness, **options).section_at(z)``.

    ``pitch_axis`` is required on ``options``.

    Parameters
    ----------
    stations : collections.abc.Sequence of Station
        Defining stations, root to tip.
    z : float
        Span position in metres.
    layout : str or SystemLayoutSpec or SectionLayout
        Section layout, as for :class:`~implicit_geometry_kernel.blade.BladeGeometry`.
    skin_thickness : Thickness
        Skin thickness law.
    **options
        Other :class:`~implicit_geometry_kernel.blade.BladeGeometry` arguments; ``pitch_axis`` is required.

    Returns
    -------
    SectionCut
        The cut at ``z``.
    """
    return BladeGeometry(stations, layout, skin_thickness, **options).section_at(z)




__all__ = ["BladeGeometry", "SpanTable", "Thickness", "section_at"]
