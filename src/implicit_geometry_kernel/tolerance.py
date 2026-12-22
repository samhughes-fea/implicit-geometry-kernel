"""One tolerance model for the kernel (plan row TM, decision 0041).

Every comparison the kernel makes falls in one of a few classes. Each class has one
value here, and a named constant elsewhere in the library takes its value from this
module, so a tolerance has one meaning and one source.

=================  =========  ==============================================================
Class              Default    Meaning
=================  =========  ==============================================================
``coincident``     1e-9       Two lengths, points or parameters are the same (round-off), as
                              a fraction of a length scale (1 m when none is given)
``collinear``      1e-10      A cross product of unit vectors is zero
``parameter``      1e-9       Two normalised parameters (``t``, ``u``, span keys) are the same
``solve``          1e-6       A Newton or bisection solve has converged (normalised units)
``gap``            1e-4       A geometric gap is closed: chained runs, merged arc positions
                              (metres, or a fraction of the arc where named so)
``fidelity``       1e-3 m     The blade field is within this of the 2D builder on every
                              structural line between stations (decision 0041, ``eps``)
``mesh_line``      0.1        Two mesh lines of the shell mesh, or two span events, closer
                              than this fraction of the element size ``h`` are one line or
                              one row (decision 0052, ``e``). The move is at most this
                              fraction of ``h`` and is reported as a ``clamp`` event
``geos_grid``      0 m        GEOS precision model for offsets and overlays: ``0`` is
                              floating precision; a positive value snaps every overlay
                              and offset result to a grid of that size (decision 0048)
=================  =========  ==============================================================

``geos_grid`` is the one class that may be zero. The value in force is set
process-wide with ``geos.lib.set_precision_grid`` (GEOS
calls have no other way to receive it) and every provenance record carries it.

A *matching window* is not a tolerance: it decides which of two candidates is meant
(for example ``_WEB_ARC_TOL`` in the windIO layer reader, 0.02 of the arc). Windows
stay where they are used and say so.

Bare literals such as ``1e-9`` remain in older code. ``tests/test_tolerance_model.py``
counts them and fails when the count grows, so new code reads this module instead.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

__all__ = ["Tolerances", "DEFAULT_TOLERANCES"]


@dataclass(frozen=True)
class Tolerances:
    """The kernel's tolerance classes (see the module docstring)."""

    coincident: float = 1e-9
    collinear: float = 1e-10
    parameter: float = 1e-9
    solve: float = 1e-6
    gap: float = 1e-4
    fidelity: float = 1e-3
    mesh_line: float = 0.1
    geos_grid: float = 0.0

    def __post_init__(self) -> None:
        for name in ("coincident", "collinear", "parameter", "solve", "gap", "fidelity", "mesh_line"):
            value = getattr(self, name)
            if not value > 0.0:
                raise ValueError(f"tolerance {name!r} must be positive, got {value!r}")
        if not self.geos_grid >= 0.0:
            raise ValueError(f"tolerance 'geos_grid' must be zero (floating) or positive, got {self.geos_grid!r}")

    def coincident_at(self, scale: float = 1.0) -> float:
        """The coincidence tolerance for lengths of order ``scale`` (metres).

        Parameters
        ----------
        scale : float, optional
            Length scale in metres; zero is read as 1.

        Returns
        -------
        float
            ``coincident`` times ``|scale|``, in metres.
        """
        return self.coincident * (abs(float(scale)) or 1.0)

    def with_(self, **changes: float) -> "Tolerances":
        """A copy with some classes changed, e.g. ``DEFAULT_TOLERANCES.with_(fidelity=1e-4)``.

        Parameters
        ----------
        **changes : float
            New values of tolerance classes, by name.

        Returns
        -------
        Tolerances
            A copy with those classes changed.
        """
        return replace(self, **changes)


DEFAULT_TOLERANCES = Tolerances()
