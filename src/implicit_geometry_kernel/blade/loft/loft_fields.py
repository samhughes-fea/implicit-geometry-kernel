"""SDF oracles, query and size fields for BladeGeometry."""
from __future__ import annotations


import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel._numeric import segment_param

from implicit_geometry_kernel.blade.loft.loft_protocol import LoftGeometry

from implicit_geometry_kernel.blade.cut import _twist_offset
from implicit_geometry_kernel.blade.shell_graph import PartitionEdge


class LoftFieldsMixin:
    """The three-dimensional fields of :class:`LoftGeometry`: outer mould line, cavity and wall mid-surface SDFs."""
    def oml_sdf(self: LoftGeometry, meta: int = 0):
        """Exact 2-D polygon SDF of ``oml_polyline(z)`` at each point's own ``z``.

        Parameters
        ----------
        meta : int, optional
            Feature id carried by the field's samples (default 0).

        Returns
        -------
        LoftedPolygonSDF
            SDF node over 3-D points.
        """
        from implicit_geometry_kernel.sdf import LoftedPolygonSDF

        return LoftedPolygonSDF(lambda z: self.oml_polyline(float(z))[:, :2], meta=meta)

    def cavity_sdf(self: LoftGeometry, meta: int = 0):
        """Inner mould line: ``oml + T``. ``T`` ramps across cap edges (skin, plus cap inside footprints).

        Parameters
        ----------
        meta : int, optional
            Feature id carried by the field's samples (default 0).

        Returns
        -------
        implicit_geometry_kernel.sdf.SDFNode
            SDF node over 3-D points.
        """
        from implicit_geometry_kernel.blade.topology.fields import StackThickness
        from implicit_geometry_kernel.sdf import FieldOffsetNode

        return FieldOffsetNode(self.oml_sdf(meta), StackThickness(self), scale=1.0)

    def wall_mid_sdf(self: LoftGeometry, meta: int = 0):
        """Signed polygon SDF of the ``shell_graph`` skin loop at each point's ``z``.

        The graph loop is the spec (run interiors and partition vertices on
        ``phi = 0``). Webs are branches, not this contour. Colour is ``wall_meta``.

        Parameters
        ----------
        meta : int, optional
            Feature id carried by the field's samples (default 0).

        Returns
        -------
        LoftedPolygonSDF
            SDF node over 3-D points.
        """
        from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
        from implicit_geometry_kernel.sdf import LoftedPolygonSDF

        def provider(z: float):
            try:
                return self.section_at(float(z)).shell_graph().loop_polygon()
            except InfeasibleSectionGeometry:
                return self.oml_polyline(float(z))[:, :2]

        return LoftedPolygonSDF(provider, meta=meta)

    def wall_meta(self: LoftGeometry, table=None):
        """Tagged wall-strip DAG: ``evaluate((x,y,z)).meta`` is the region at that ``z``.

        Parameters
        ----------
        table : FeatureTable, optional
            Table that receives the region ids; a new one by default.

        Returns
        -------
        implicit_geometry_kernel.sdf.SDFNode
            Tagged field whose samples carry the region id in ``meta``.
        """
        from implicit_geometry_kernel.blade.topology.fields import CutWallMetaSDF
        from implicit_geometry_kernel.sdf import FeatureTable

        return CutWallMetaSDF(self, table if table is not None else FeatureTable())

    def thickness_law(self: LoftGeometry):
        """:class:`~implicit_geometry_kernel.structure.laws.ThicknessLaw` over ``(z, s)``."""
        from implicit_geometry_kernel.structure import ThicknessLaw

        geo = self

        class _BladeThickness(ThicknessLaw):
            def __call__(self, z, s) -> np.ndarray:
                return geo.thickness_at(z, s)

        return _BladeThickness()

    def named_edges(self: LoftGeometry, z: float):
        """Partition edges and ply-drop ``s`` bounds at ``z`` (mesher feature curves).

        Parameters
        ----------
        z : float
            Span position in metres.

        Returns
        -------
        tuple of PartitionEdge
            Partition edges of the shell graph, then the ``s0``/``s1`` edges of each ply
            drop active at ``z``.
        """

        z = float(z)
        edges = list(self.section_at(z).shell_graph().partition_edges())
        chord, _, pitch, offset, (x, upper, lower) = self.interpolate(z)
        for drop in self.ply_drops:
            if not (float(drop.z0) - _TOL.coincident <= z <= float(drop.z1) + _TOL.coincident):
                continue
            for s_frac, tag in ((drop.s0, "s0"), (drop.s1, "s1")):
                s_frac = float(np.clip(s_frac, 0.0, 1.0))
                i = int(np.clip(round(s_frac * (len(x) - 1)), 0, len(x) - 1))
                local = np.array([[x[i] - pitch * chord, 0.5 * (upper[i] + lower[i])]], float)
                xy = _twist_offset(local, self._placement_twist(self.interpolate(z)[1]), offset)[0]
                pt = np.array([xy[0], xy[1], z], float)
                name = f"{drop.name}:{tag}"
                edges.append(PartitionEdge(z, name, name, pt))
        return tuple(edges)

    def size_fields(self: LoftGeometry, points) -> dict[str, np.ndarray]:
        """Distance, thickness and a polyline curvature estimate at 3-D points.

        Parameters
        ----------
        points : array_like
            Points in the blade frame, each in its own ``z`` plane.

        Returns
        -------
        dict
            The :meth:`~implicit_geometry_kernel.blade.BladeGeometry.query` keys plus ``curvature`` (1/m, three-point estimate on the
            OML polyline).
        """
        pts = np.asarray(points, float).reshape(-1, 3)
        out = self.query(pts)
        curv = np.zeros(len(pts))
        for i, p in enumerate(pts):
            poly = self.oml_polyline(float(p[2]))[:, :2]
            j = int(np.argmin(np.linalg.norm(poly - p[:2], axis=1)))
            a = poly[(j - 1) % len(poly)]
            b = poly[j]
            c = poly[(j + 1) % len(poly)]
            ab, bc = b - a, c - b
            lab = float(np.linalg.norm(ab))
            lbc = float(np.linalg.norm(bc))
            if lab < 1e-15 or lbc < 1e-15:
                continue
            cross = ab[0] * bc[1] - ab[1] * bc[0]
            curv[i] = abs(cross) / max(lab * lbc * 0.5 * (lab + lbc), 1e-15)
        out["curvature"] = curv
        return out

    def thickness_at(self: LoftGeometry, z, s) -> np.ndarray:
        """Skin thickness at span ``z`` and chord fraction ``s``, plus ply-drop ramps.

        Skin gauge is evaluated once per unique ``round(z, 9)`` (same key as the
        section cache). Ply-drop windows are applied with vectorised ramps.

        Parameters
        ----------
        z, s : array_like
            Span positions in metres and chord fractions, broadcast together.

        Returns
        -------
        ndarray
            Thickness in metres, broadcast shape of ``z`` and ``s``.
        """
        z = np.asarray(z, float)
        s = np.asarray(s, float)
        z, s = np.broadcast_arrays(z, s)
        flat_z = np.ravel(z)
        flat_s = np.ravel(s)
        keys = np.round(flat_z, 9)
        uniq, inv = np.unique(keys, return_inverse=True)
        skin = np.array([float(self._skin(float(u))) for u in uniq], dtype=np.float64)
        out = skin[inv].copy()
        for drop in self.ply_drops:
            out += np.ravel(drop.extra_many(flat_z, flat_s))
        return out.reshape(z.shape)

    def shell_graph(self: LoftGeometry, z: float, include_solids: bool = True):
        """Loftable shell graph at ``z``. Sandwich cores sit on ``solids`` by default.

        Parameters
        ----------
        z : float
            Span position in metres.
        include_solids : bool, optional
            Keep sandwich cores on ``solids`` (default True).

        Returns
        -------
        ShellGraph
            As ``section_at(z).shell_graph()``.
        """
        return self.section_at(z).shell_graph(include_solids=include_solids)

    def key_points(self: LoftGeometry, z: float) -> dict[str, np.ndarray]:
        """Named points at ``z``: LE, TE, cap edges, web feet.

        Parameters
        ----------
        z : float
            Span position in metres.

        Returns
        -------
        dict
            Point name to ``(x, y)`` in the section plane.
        """
        return self.section_at(z).key_points()

    def query(self: LoftGeometry, points) -> dict[str, np.ndarray]:
        """Batched thickness, owning member, local frame and OML distance at 3-D points.

        ``interpolate`` runs once per unique ``round(z, 9)``. Thickness is the
        skin+ply field (:meth:`thickness_at`), not :class:`~implicit_geometry_kernel.blade.topology.fields.StackThickness`.

        Parameters
        ----------
        points : array_like
            Points in the blade frame, each in its own ``z`` plane.

        Returns
        -------
        dict
            ``thickness`` (n,), ``member`` and ``kind`` (n,) names of the owning region
            (empty outside any), ``distance`` (n,) signed OML distance, ``frame`` (n, 3,
            3) twist rotation.
        """
        from implicit_geometry_kernel.sdf import NO_FEATURE

        pts = np.asarray(points, float).reshape(-1, 3)
        n = int(pts.shape[0])
        if n == 0:
            return {
                "thickness": np.zeros(0, float),
                "member": np.array([], dtype=object),
                "kind": np.array([], dtype=object),
                "distance": np.zeros(0, float),
                "frame": np.zeros((0, 3, 3), float),
            }
        oml = self.oml_sdf().evaluate(pts)
        field = self.wall_meta()
        sample = field.evaluate(pts)
        table = field.table
        meta = np.asarray(sample.meta, dtype=np.int32)
        name_lut = np.empty(len(table), dtype=object)
        kind_lut = np.empty(len(table), dtype=object)
        for spec in table:
            name_lut[spec.id] = spec.name
            kind_lut[spec.id] = spec.kind
        names = np.full(n, "", dtype=object)
        kinds = np.full(n, "", dtype=object)
        valid = (meta >= 0) & (meta < len(table)) & (meta != NO_FEATURE)
        names[valid] = name_lut[meta[valid]]
        kinds[valid] = kind_lut[meta[valid]]

        keys = np.round(pts[:, 2], 9)
        uniq, first, inv = np.unique(keys, return_index=True, return_inverse=True)
        chord = np.empty(len(uniq), float)
        twist = np.empty(len(uniq), float)
        pitch = np.empty(len(uniq), float)
        for i, iz in enumerate(first):
            c, tw, p, _, _ = self.interpolate(float(pts[int(iz), 2]))
            chord[i], twist[i], pitch[i] = float(c), float(tw), float(p)
        chord_p = chord[inv]
        twist_p = twist[inv]
        pitch_p = pitch[inv]
        s = segment_param(pts[:, 0] + pitch_p * chord_p, chord_p)
        T = self.thickness_at(pts[:, 2], s)
        rad = np.radians(twist_p)
        c, si = np.cos(rad), np.sin(rad)
        frames = np.zeros((n, 3, 3), float)
        frames[:, 0, 0] = c
        frames[:, 0, 1] = -si
        frames[:, 1, 0] = si
        frames[:, 1, 1] = c
        frames[:, 2, 2] = 1.0
        return {
            "thickness": np.asarray(T, float),
            "member": names,
            "kind": kinds,
            "distance": oml.phi,
            "frame": frames,
        }

    def write_oml(self: LoftGeometry, path, n_span: int = 41, n_chord: int = 81) -> str:
        """Watertight OML as STL or OBJ from a quad grid of span rings.

        Parameters
        ----------
        path : str or pathlib.Path
            Output file; ``.stl`` or ``.obj``.
        n_span : int, optional
            Span rings (default 41).
        n_chord : int, optional
            Points per ring (default 81).

        Returns
        -------
        str
            The path written.
        """
        from implicit_geometry_kernel.blade.oml import write_oml as _write_oml

        return _write_oml(self, path, n_span=n_span, n_chord=n_chord)

    def validate(self: LoftGeometry) -> list[str]:
        """Named station/member checks: span order, thin walls, members outside the OML.

        Returns
        -------
        list of str
            One message per failed check; empty when the blade passes.
        """
        issues = []
        zs = [s.z for s in self.stations]
        if any(b <= a for a, b in zip(zs, zs[1:])):
            issues.append("stations must increase in z")
        for report in getattr(self, "span_sampling_reports", ()):
            if not report.ok:
                issues.append(report.message())
        for i, st in enumerate(self.stations):
            if st.chord <= 0:
                issues.append(f"station {i} at z={st.z:g}: non-positive chord")
        for member in self.transverse:
            if member.z < zs[0] or member.z > zs[-1]:
                issues.append(f"transverse {member.name!r} at z={member.z:g} leaves the blade")
            if member.thickness < 1e-6:
                issues.append(f"transverse {member.name!r}: too thin")
        if self.tip_closure_thickness() < 1e-6:
            issues.append(f"tip closure {self.tip_closure.name!r}: too thin")
        for stringer in self.stringers:
            if stringer.extent is not None:
                if stringer.extent[0] < zs[0] - 1e-9 or stringer.extent[1] > zs[-1] + 1e-9:
                    issues.append(f"stringer {stringer.name!r} extent leaves the blade")
            if stringer.thickness < 1e-6:
                issues.append(f"stringer {stringer.name!r}: too thin")
        for z in (zs[0], 0.5 * (zs[0] + zs[-1]), zs[-1]):
            try:
                cut = self.section_at(z)
            except Exception as exc:
                issues.append(f"station z={z:g}: {exc}")
                continue
            oml = self.oml_polyline(z)
            if not np.allclose(oml[0], oml[-1]):
                issues.append(f"station z={z:g}: OML is not closed")
            for wall in cut.walls:
                if wall.thickness < 1e-6:
                    issues.append(f"station z={z:g} member {wall.label}: too thin")
            try:
                from implicit_geometry_kernel.blade.skeleton import phi_issues

                issues.extend(phi_issues(cut.shell_graph().skeleton()))
            except ValueError as exc:
                issues.append(f"station z={z:g}: skeleton: {exc}")
        return issues

    def snap_oml(self: LoftGeometry, points, solver=None):
        """Project points onto the OML in each point's own ``z``-plane.

        Parameters
        ----------
        points : array_like
            Points in the blade frame, each in its own ``z`` plane.
        solver : GeometrySolver, optional
            Projection solver; default tolerance 1e-8 m, maximum step 0.05 m.

        Returns
        -------
        SolveResult
            Projected points, residual ``|phi|`` and a converged flag per point.
        """
        from implicit_geometry_kernel.sdf import GeometrySolver

        solver = solver or GeometrySolver(tolerance=1e-8, max_step=0.05)
        return _reported(solver.project(self.oml_sdf(), np.asarray(points, float), plane=True), "outer mould line")

    def snap_wall_mid(self: LoftGeometry, points, solver=None):
        """Project onto the ``shell_graph`` loop field in each point's ``z``-plane.

        Parameters
        ----------
        points : array_like
            Points in the blade frame, each in its own ``z`` plane.
        solver : GeometrySolver, optional
            Projection solver; default tolerance 1e-8 m, maximum step 0.05 m.

        Returns
        -------
        SolveResult
            Projected points, residual ``|phi|`` and a converged flag per point.
        """
        from implicit_geometry_kernel.sdf import GeometrySolver

        solver = solver or GeometrySolver(tolerance=1e-8, max_step=0.05)
        return _reported(solver.project(self.wall_mid_sdf(), np.asarray(points, float), plane=True), "wall mid-line")


def _reported(result, what: str):
    """Emit a ``"stall"`` event when a projection stopped off the zero set (decision 0056)."""
    from implicit_geometry_kernel.provenance import emit_event
    from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

    stalled = int(np.count_nonzero(result.residual > DEFAULT_TOLERANCES.solve))
    if stalled:
        emit_event("stall", "blade.loft.snap", f"{stalled} of {len(result.residual)} point(s) stopped off the {what}",
                   residual=float(result.residual.max()))
    return result
