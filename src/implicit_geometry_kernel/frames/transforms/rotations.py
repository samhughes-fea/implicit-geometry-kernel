"""Rotations and rigid placements on SO(3) and SE(3) (plan CR10, decision 0035).

A frame is a rotation ``R`` whose rows are its axes in one global basis G (``xyz`` for
``AxisFrames.frame`` and ``JetPlacement.frame``, R1.11; any right-handed basis works). Two
frames are joined by the rotation between them, not by their components: the
interpolated frame is ``R0 · exp(w · log(R0ᵀ R1))``-style on the group, so it stays
orthonormal, turns at a constant rate about one axis, and composes without an Euler
order. A rigid placement is a rotation and a point; its rate along the axis is one
screw: an angular velocity and a velocity, the form a geometrically exact beam takes.

Rows convention: ``R`` rows are the frame's axes, so a vector's frame components are
``R @ v`` and its G components ``R.T @ c`` (R12).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["Screw", "so3_exp", "so3_log", "interpolate_frames", "screw_between"]


def _hat(w: np.ndarray) -> np.ndarray:
    return np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])


def so3_exp(w: ArrayLike) -> np.ndarray:
    """The rotation matrix of rotation vector ``w`` (axis times angle, radians), Rodrigues."""
    w = np.asarray(w, float).reshape(3)
    theta = float(np.linalg.norm(w))
    K = _hat(w)
    if theta < DEFAULT_TOLERANCES.solve:
        return np.eye(3) + K + 0.5 * K @ K
    return np.eye(3) + np.sin(theta) / theta * K + (1.0 - np.cos(theta)) / theta**2 * K @ K


def so3_log(R: ArrayLike) -> np.ndarray:
    """The rotation vector of rotation matrix ``R`` (angle in [0, pi])."""
    R = np.asarray(R, float).reshape(3, 3)
    c = 0.5 * (float(np.trace(R)) - 1.0)
    v = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    # sin(theta) = |v|/2 directly from the skew part, and theta = atan2(sin, cos): an angle
    # from arccos alone is off by eps/sin(theta) near pi, and dividing v by the sine of
    # that angle turned it into a 1/(pi - theta)^2 error (CF-006, R12.2).
    s = 0.5 * float(np.linalg.norm(v))
    theta = float(np.arctan2(s, c))
    if theta < DEFAULT_TOLERANCES.solve:
        return 0.5 * v
    if c < 0.0:
        # past a quarter turn the axis comes from the symmetric part, sym(R) - c I = (1 - c) k k^T,
        # which is exact to eps; v only gives its sign. Dividing v by |v| = 2 sin(theta) loses
        # eps/(pi - theta) there, and the old branch used R + I, whose skew part is O(sin(theta)).
        S = 0.5 * (R + R.T) - c * np.eye(3)
        k = int(np.argmax(np.diag(S)))
        axis = S[:, k] / np.linalg.norm(S[:, k])
        if axis @ v < 0.0:
            axis = -axis
        return theta * axis
    return theta / (2.0 * s) * v


def interpolate_frames(F0: ArrayLike, F1: ArrayLike, w: float) -> np.ndarray:
    """The frame a fraction ``w`` of the way from frame ``F0`` to ``F1`` on SO(3).

    Frames are row matrices (rows are axes in G). ``w = 0`` gives ``F0``, ``w = 1`` gives
    ``F1``; in between the frame turns at a constant rate about one fixed axis.

    Parameters
    ----------
    F0 : numpy.ndarray
        Start frame, a 3 x 3 row matrix.
    F1 : numpy.ndarray
        End frame, a 3 x 3 row matrix.
    w : float
        Fraction of the way from ``F0`` to ``F1``.

    Returns
    -------
    numpy.ndarray
        The interpolated frame, a 3 x 3 row matrix.
    """
    F0 = np.asarray(F0, float)
    F1 = np.asarray(F1, float)
    # rows are axes, so F1 = F0 Q^T for the G rotation Q = F1^T F0 that turns F0's axes into F1's
    Q = F1.T @ F0
    return F0 @ so3_exp(float(w) * so3_log(Q)).T


@dataclass(frozen=True)
class Screw:
    """The rate of a rigid placement along the axis: angular velocity and velocity, in G (R12.5).

    For a frame ``F(s)`` and point ``r(s)``, ``omega`` is the angular velocity with
    each axis turning as ``d e/ds = omega × e`` and ``velocity`` is ``dr/ds``. ``in_frame`` gives the
    angular velocity in the frame's own components, the Darboux vector.
    """

    omega: np.ndarray
    velocity: np.ndarray

    def in_frame(self, F: ArrayLike) -> np.ndarray:
        return np.asarray(F, float) @ self.omega

    def point_velocity(self, origin: ArrayLike, points: ArrayLike) -> np.ndarray:
        """Velocity of points carried rigidly with the placement: ``v + omega × (p - origin)``."""
        p = np.atleast_2d(np.asarray(points, float)) - np.asarray(origin, float)[None, :]
        return self.velocity[None, :] + np.cross(self.omega[None, :], p)


def screw_between(F0: ArrayLike, r0: ArrayLike, F1: ArrayLike, r1: ArrayLike, ds: float) -> Screw:
    """The constant screw that carries placement ``(F0, r0)`` to ``(F1, r1)`` over ``ds``.

    The angular velocity is ``log`` of the relative rotation over ``ds``, in G (R12.7); the
    velocity is the chord ``(r1 - r0) / ds``.
    """
    F0 = np.asarray(F0, float)
    F1 = np.asarray(F1, float)
    omega = so3_log(F1.T @ F0) / float(ds)  # G rotation turning F0's axes into F1's
    return Screw(omega, (np.asarray(r1, float) - np.asarray(r0, float)) / float(ds))
