"""Fibre rules: how a layer's fibre direction is laid on the surface (decision 0051).

A ply book hands a rule with a layer's extent (``LayerExtent(fibre=...)``), as it
hands the extent's thickness law. The kernel evaluates the rule as geometry and
reports the angle on every element the extent covers
(:attr:`~implicit_geometry_kernel.mesh.ShellMesh.layer_angles`) and wall segment of a cut
(:attr:`CutLayerAssignment.layer_angles <implicit_geometry_kernel.blade.CutLayerAssignment.layer_angles>`): radians,
counter-clockwise about the element normal ``e3`` from ``e1`` of the element's
laminate frame E (decision 0046). A fibre has no sense, so angles are reported in
``(-pi/2, pi/2]``.

The kernel never chooses an angle: there is no default rule, and a layer with no
rule reports none. A constant angle or a law of span stays with the ply book;
a rule is for angles that need the surface:

* :class:`AlongDirection`: the fibre at a fixed angle from a global direction
  projected onto the surface (a ply laid along a fixed edge or the chord, say).
* :class:`GeodesicFrom`: tows that leave a start station at a given angle and
  then follow geodesics of the host's surface (a tow laid with no in-plane
  steering). On a cone the angle obeys Clairaut's relation ``r sin(a) = const``.

Rules are data: this module sits in ``structure`` and imports nothing above it.
``blade.fibre_rules`` evaluates them.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Tuple

#: The kinds of fibre rule, as :attr:`FibreRule.kind` names them.
FIBRE_RULE_KINDS = ("along_direction", "geodesic_from")


@dataclass(frozen=True)
class AlongDirection:
    """The fibre at ``offset`` radians from a global ``direction`` projected onto the surface.

    Attributes
    ----------
    direction:
        A vector in the blade's ``xyz`` frame; only its direction matters. Where it is
        normal to an element the rule has no answer there and evaluation raises.
    offset:
        Radians, counter-clockwise about the element normal from the projected
        direction to the fibre.
    """

    direction: Tuple[float, float, float]
    offset: float = 0.0

    kind = "along_direction"

    def __post_init__(self) -> None:
        d = tuple(float(v) for v in self.direction)
        if len(d) != 3 or not all(math.isfinite(v) for v in d) or math.hypot(*d) == 0.0:
            raise ValueError(f"AlongDirection: direction must be a finite nonzero 3-vector, got {self.direction!r}")
        if not math.isfinite(float(self.offset)):
            raise ValueError(f"AlongDirection: offset must be finite, got {self.offset!r}")
        object.__setattr__(self, "direction", d)
        object.__setattr__(self, "offset", float(self.offset))


@dataclass(frozen=True)
class GeodesicFrom:
    """Tows that leave span ``z0`` at ``angle`` from E's ``e1`` and follow geodesics.

    Tows start across the host's whole width at ``z0`` and run both ways along the
    span. A tow that reaches the host's edge crosses into the next partition of the skin
    as on the unfolded surface, and where the host's own tows leave part of it uncovered
    the partitions beside it start tows at the same angle, which cross into it. An
    element or wall segment takes the angle of the tows either side of it at its span,
    interpolated by distance round the skin.

    A tow ends at a fold sharper than ``max_fold`` (a sharp trailing edge), at a web's
    foot, and where the partitions between it and the host change along the span. A
    place of the extent that no tow passes has no angle, and evaluation raises rather
    than guess (decision 0048): keep the extent inside the band.

    Attributes
    ----------
    angle:
        Radians from E's ``e1`` at the start station, about ``e3``. Must be below
        ``max_angle`` in size, so that every tow runs along the span.
    z0:
        Start station (m). ``None``: the start of the extent's span window, or the
        first station of the mesh (or of the blade field, on a section cut) on the host
        if the extent has none.
    n_tows:
        Tows across each partition at ``z0`` (at least 3).
    """

    angle: float
    z0: float | None = None
    n_tows: int = 33

    kind = "geodesic_from"
    #: Largest angle (rad) from ``e1`` a tow may start at: about 80 degrees.
    max_angle = math.radians(80.0)
    #: Largest angle (rad) between the normals of two partitions that a tow crosses. Partitions
    #: of one smooth skin meet within a degree; the two sides of a sharp trailing edge fold by over 90.
    max_fold = math.radians(30.0)

    def __post_init__(self) -> None:
        a = float(self.angle)
        if not math.isfinite(a) or abs(a) > self.max_angle:
            raise ValueError(f"GeodesicFrom: angle must be finite and at most {math.degrees(self.max_angle):g} "
                             f"degrees from e1, got {math.degrees(a):g}")
        if self.z0 is not None and not math.isfinite(float(self.z0)):
            raise ValueError(f"GeodesicFrom: z0 must be finite, got {self.z0!r}")
        if int(self.n_tows) < 3:
            raise ValueError(f"GeodesicFrom: n_tows must be at least 3, got {self.n_tows!r}")
        object.__setattr__(self, "angle", a)
        object.__setattr__(self, "z0", None if self.z0 is None else float(self.z0))
        object.__setattr__(self, "n_tows", int(self.n_tows))


#: Any fibre rule.
FibreRule = AlongDirection | GeodesicFrom


def check_fibre_rule(rule: Any, where: str = "") -> None:
    """Raise ``TypeError`` unless ``rule`` is ``None`` or one of the kernel's fibre rules.

    Parameters
    ----------
    rule : AlongDirection or GeodesicFrom or None
        The rule to check.
    where : str, optional
        Who holds it, for the message.
    """
    if rule is None or isinstance(rule, (AlongDirection, GeodesicFrom)):
        return
    raise TypeError(f"{where + ': ' if where else ''}fibre must be None, AlongDirection or GeodesicFrom, "
                    f"got {type(rule).__name__}")


def wrap_fibre_angle(angle: Any) -> Any:
    """``angle`` (rad) taken into ``(-pi/2, pi/2]``: a fibre and its reverse are one direction.

    Parameters
    ----------
    angle : float or numpy.ndarray
        Angles in radians.

    Returns
    -------
    float or numpy.ndarray
        The same fibre directions as angles in ``(-pi/2, pi/2]``.
    """
    import numpy as np

    a = np.asarray(angle, float)
    out = -((-a + 0.5 * np.pi) % np.pi - 0.5 * np.pi)
    return float(out) if out.ndim == 0 else out


__all__ = ["FIBRE_RULE_KINDS", "AlongDirection", "FibreRule", "GeodesicFrom", "check_fibre_rule", "wrap_fibre_angle"]
