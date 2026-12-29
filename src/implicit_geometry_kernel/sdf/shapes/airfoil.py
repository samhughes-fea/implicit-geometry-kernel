"""
Convert a discrete airfoil polyline into a robust SDF callable.

Approach
--------
1.  Accept (x, y) point arrays that trace the airfoil contour.
2.  Build an exact polyhedral SDF via ``sdf_polygon`` (winding-number sign).
3.  Expose convenience methods for chord normalisation, camber-line extraction,
    thickness distribution, and NACA 4/5/6-digit generation.
"""


import numpy as np

from implicit_geometry_kernel._numeric import parse_number
from implicit_geometry_kernel.sdf.kernels import sdf_polygon

#: chordwise sampling of an aerofoil outline: ``"uniform"`` in x, or ``"cosine"``,
#: ``x = (1 - cos(pi u)) / 2``, which clusters points at both ends (R2, Section 3.7)
SPACINGS = ("uniform", "cosine")
#: the sampling used when none is passed (``"cosine"`` since 0.9.9, ``"uniform"`` before)
DEFAULT_SPACING = "cosine"
#: release in which the default became ``"cosine"``
SPACING_FLIP_RELEASE = "0.9.9"


def resolve_spacing(spacing, where, stacklevel=3):
    """Check ``spacing``; None gives ``DEFAULT_SPACING`` (``where`` names the caller in errors)."""
    if spacing is None:
        return DEFAULT_SPACING
    if spacing not in SPACINGS:
        raise ValueError(f"{where}: spacing must be one of {SPACINGS}; got {spacing!r}")
    return spacing


def chord_stations(n, spacing):
    """``n`` chord fractions from 0 to 1, uniform or cosine-clustered (both ends exact)."""
    n = int(n)
    if n < 2:
        raise ValueError(f"need at least 2 chord stations; got {n}")
    if resolve_spacing(spacing, "chord_stations") == "cosine":
        x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n)))
    else:
        x = np.linspace(0.0, 1.0, n)
    x[0], x[-1] = 0.0, 1.0
    return x


class AirfoilSDF:
    """Implicit SDF adapter for an airfoil contour.

    Prefer ``Airfoil.naca4(...).to_sdf(chord=...)`` (or ``from_airfoil``).
    ``from_naca`` uses the same ``naca_four_digit_vertices`` generator as
    ``Airfoil.naca4`` (this module must not import ``blade``).

    Parameters
    ----------
    vertices : ndarray, shape (N, 2)
        Ordered (x, y) coordinates tracing the airfoil contour.
    chord : float, optional
        Reference chord length. If None, inferred as max(x) - min(x).
    """

    def __init__(self, vertices, chord=None):
        verts = np.asarray(vertices, dtype=float)
        if verts.ndim != 2 or verts.shape[1] != 2:
            raise ValueError(
                f"vertices must have shape (N, 2); got array with shape {verts.shape}."
            )
        if len(verts) < 3:
            raise ValueError(
                f"At least 3 vertices are required; got {len(verts)}."
            )
        #: whether the two sides end apart (an open trailing edge, its base the gap between
        #: the first and last vertex) rather than at one repeated closing point
        self.open_trailing_edge = not np.allclose(verts[0], verts[-1])
        if not self.open_trailing_edge:
            verts = verts[:-1]
        if len(verts) < 3:
            raise ValueError(
                "Airfoil polygon has fewer than 3 unique vertices after removing duplicated closing point."
            )
        self._verts = verts
        self.chord = float(chord) if chord is not None else float(verts[:, 0].max() - verts[:, 0].min())
        if not np.isfinite(self.chord) or self.chord <= 0.0:
            raise ValueError(f"chord must be a positive finite value; got {self.chord!r}.")
        self._le_idx = int(np.argmin(verts[:, 0]))

    def __call__(self, x, y):
        """Evaluate the SDF at arbitrary coordinates (phi < 0 inside)."""
        return sdf_polygon(x, y, self._verts)

    @classmethod
    def from_dat(cls, filepath, chord=None):
        """Load from a Selig-format .dat file."""
        pts = []
        with open(filepath, "r") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split()
                if len(parts) == 2:
                    x, y = parse_number(parts[0]), parse_number(parts[1])
                    if x is not None and y is not None:
                        pts.append([x, y])
        if not pts:
            raise ValueError(f"No valid airfoil coordinate rows found in DAT file: {filepath}")
        return cls(np.array(pts), chord=chord)

    @classmethod
    def from_array(cls, xy, chord=None):
        """Construct from an (N, 2) NumPy array."""
        return cls(xy, chord=chord)

    @classmethod
    def from_airfoil(cls, airfoil, chord=None, n=161, spacing=None):
        """Build from a chord-normalised :class:`~implicit_geometry_kernel.blade.airfoil.Airfoil`.

        ``n`` points per side at chord fractions spaced by ``spacing`` (``"uniform"``
        or ``"cosine"``; see :meth:`Airfoil.contour_points`). Leaving ``spacing`` out
        gives ``"cosine"`` (the default since 0.9.9).
        """
        spacing = resolve_spacing(spacing, "AirfoilSDF.from_airfoil")
        c = 1.0 if chord is None else float(chord)
        verts = np.asarray(airfoil.contour_points(int(n), spacing=spacing), dtype=float) * c
        return cls(verts, chord=c)

    @classmethod
    def from_surface_graphs(cls, x, upper, lower, chord):
        """Build from interpolated upper/lower graphs at chordwise ``x`` in [0, 1]."""
        return cls.from_side_curves(x, upper, x, lower, chord)

    @classmethod
    def from_side_curves(cls, x_upper, upper, x_lower, lower, chord):
        """Build from each side's own samples, leading edge to trailing edge, chord units.

        Unlike :meth:`from_surface_graphs`, each side has its own x, so a side that
        turns back in x round a blunt nose keeps its shape.
        """
        yu = np.asarray(upper, dtype=float)
        yl = np.asarray(lower, dtype=float)
        xu = np.asarray(x_upper, dtype=float)
        xl = np.asarray(x_lower, dtype=float)
        verts = np.vstack(
            [
                np.column_stack([xu[::-1], yu[::-1]]),
                np.column_stack([xl[1:], yl[1:]]),
            ]
        ) * float(chord)
        return cls(verts, chord=float(chord))

    @classmethod
    def from_naca(cls, naca_code, n_points=200, chord=1.0, closed_te=True):
        """Generate a NACA 4-digit airfoil.

        The returned contour polygon *is* the section geometry for this package:
        downstream offsets and junctions are exact w.r.t. these
        vertices. Default ``n_points=200`` is ~62 µm from the analytic LE on
        NACA 2412 at 1 m chord — discretisation of the generator, not an error
        to close in the junction path.
        """
        from implicit_geometry_kernel.sdf.shapes.naca import naca_four_digit_vertices

        code = str(naca_code).strip().zfill(4)
        if len(code) != 4 or not code.isdigit():
            raise ValueError(f"Expected 4-digit NACA code, got '{naca_code}'.")
        m = int(code[0]) / 100.0
        p = int(code[1]) / 10.0
        tt = int(code[2:]) / 100.0
        verts = naca_four_digit_vertices(
            m, p, tt, int(n_points), float(chord), closed_te=closed_te
        )
        return cls(verts, chord=chord)

    @classmethod
    def from_naca_series(
        cls,
        series: int,
        m: float,
        p: float,
        xx: float,
        n_points: int = 200,
        chord: float = 1.0,
        closed_te: bool = True,
    ):
        """Build from precompute spanwise convention (4-, 5-, or 6-series)."""
        from implicit_geometry_kernel.sdf.shapes.naca import airfoil_vertices_from_spanwise
        verts = airfoil_vertices_from_spanwise(
            int(series), float(m), float(p), float(xx), int(n_points), float(chord), closed_te=closed_te
        )
        return cls(verts, chord=float(chord))

    @property
    def vertices(self):
        """Airfoil contour vertices, shape (N, 2)."""
        return self._verts.copy()

    @property
    def leading_edge(self):
        """Approximate leading-edge point (min x)."""
        return self._verts[self._le_idx].copy()

    @property
    def trailing_edge(self):
        """Approximate trailing-edge point (mean of first and last vertex)."""
        return 0.5 * (self._verts[0] + self._verts[-1])

    def upper_surface(self):
        return self._verts[:self._le_idx + 1]

    def lower_surface(self):
        return self._verts[self._le_idx:]

    def camber_line(self, n_points=100):
        """Estimate the camber line as the midpoint between upper/lower surfaces.

        Parameters
        ----------
        n_points : int, optional
            Chordwise samples (default 100).

        Returns
        -------
        tuple of numpy.ndarray
            ``(x, value)`` over the chord range both surfaces cover.
        """
        upper = self.upper_surface()
        lower = self.lower_surface()
        upper = upper[np.argsort(upper[:, 0])]
        lower = lower[np.argsort(lower[:, 0])]
        x_min = max(upper[:, 0].min(), lower[:, 0].min())
        x_max = min(upper[:, 0].max(), lower[:, 0].max())
        xc = np.linspace(x_min, x_max, n_points)
        yu = np.interp(xc, upper[:, 0], upper[:, 1])
        yl = np.interp(xc, lower[:, 0], lower[:, 1])
        return xc, 0.5 * (yu + yl)

    def thickness_distribution(self, n_points=100):
        """Chord-normal thickness as a function of chordwise position.

        Parameters
        ----------
        n_points : int, optional
            Chordwise samples (default 100).

        Returns
        -------
        tuple of numpy.ndarray
            ``(x, value)`` over the chord range both surfaces cover.
        """
        upper = self.upper_surface()
        lower = self.lower_surface()
        upper = upper[np.argsort(upper[:, 0])]
        lower = lower[np.argsort(lower[:, 0])]
        x_min = max(upper[:, 0].min(), lower[:, 0].min())
        x_max = min(upper[:, 0].max(), lower[:, 0].max())
        xc = np.linspace(x_min, x_max, n_points)
        yu = np.interp(xc, upper[:, 0], upper[:, 1])
        yl = np.interp(xc, lower[:, 0], lower[:, 1])
        return xc, yu - yl

    def normalise(self):
        """Return a new AirfoilSDF with chord = 1, LE at origin."""
        le = self.leading_edge
        verts = (self._verts - le) / self.chord
        return AirfoilSDF(verts, chord=1.0)

    def scale(self, new_chord):
        """Return a new AirfoilSDF scaled to a different chord length.

        Parameters
        ----------
        new_chord : float
            Chord length of the copy.

        Returns
        -------
        AirfoilSDF
            The scaled copy.
        """
        return AirfoilSDF(self._verts * (new_chord / self.chord), chord=new_chord)

    def translate(self, dx, dy):
        """Return a translated copy.

        Parameters
        ----------
        dx, dy : float
            Translation.

        Returns
        -------
        AirfoilSDF
            The translated copy.
        """
        return AirfoilSDF(self._verts + np.array([dx, dy]), chord=self.chord)

    def rotate(self, angle):
        """Return a new AirfoilSDF with vertices rotated CCW by angle radians about the origin.

        Parameters
        ----------
        angle : float
            Angle in radians, counter-clockwise.

        Returns
        -------
        AirfoilSDF
            The rotated copy.
        """
        c = np.cos(float(angle))
        s = np.sin(float(angle))
        v = self._verts
        xr = c * v[:, 0] - s * v[:, 1]
        yr = s * v[:, 0] + c * v[:, 1]
        return AirfoilSDF(np.column_stack([xr, yr]), chord=self.chord)

    def __repr__(self):
        return (
            f"AirfoilSDF(n_verts={len(self._verts)}, "
            f"chord={self.chord:.4g}, "
            f"LE={self.leading_edge}, "
            f"TE={self.trailing_edge})"
        )
