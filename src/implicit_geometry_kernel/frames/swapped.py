"""Three-dimensional vectors between the swapped order and the blade frame B.

The kernel builds its geometry in one Cartesian space: ``SectionCut`` walls,
``ShellMesh`` nodes, ``reference_frames`` and ``reference_axis_frames`` all use
``(x, y, z)`` with ``x`` along the chord towards the trailing edge, ``y`` towards
the suction side and ``z`` along the span from root to tip, right-handed. That is
B in swapped component order (R1.11): ``x = Y_B``, ``y = X_B``, ``z = Z``.

B, S and S′ are right-handed by definition, ``e_X x e_Y = e_Z`` (R1.15). Swapping
two components is a reflection, so the two orders do not carry pseudo-vectors the
same way (R1.27, R1.28):

- a vector (point, displacement, force, a shear strain) is relabelled,
  ``v_B = P3 v``;
- a pseudo-vector (moment, rotation, curvature, twist rate) is relabelled and
  changes sign, ``w_B = -P3 w``.

``P3`` swaps the first two components and keeps the third. Both maps are their own
inverse. A load or stiffness is never computed here (decision 0022): these are the
components of a given vector read in the other order.

Public API
----------
SWAPPED_TO_B_VECTOR, SWAPPED_TO_B_PSEUDO, SWAPPED_TO_B_WRENCH,
transform_vectors_swapped_to_B, transform_vectors_B_to_swapped.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

#: ``P3``: vector components from the swapped order ``(x, y, z)`` to B ``(X, Y, Z)`` (R1.27)
SWAPPED_TO_B_VECTOR: npt.NDArray[np.float64] = np.array(
    [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
)
#: ``-P3``: pseudo-vector components (moments, rotations) from the swapped order to B (R1.28)
SWAPPED_TO_B_PSEUDO: npt.NDArray[np.float64] = -SWAPPED_TO_B_VECTOR
#: block map of a force-moment 6-vector ``[F; M]`` from the swapped order to B (R1.29)
SWAPPED_TO_B_WRENCH: npt.NDArray[np.float64] = np.block(
    [[SWAPPED_TO_B_VECTOR, np.zeros((3, 3))], [np.zeros((3, 3)), SWAPPED_TO_B_PSEUDO]]
)

for _m in (SWAPPED_TO_B_VECTOR, SWAPPED_TO_B_PSEUDO, SWAPPED_TO_B_WRENCH):
    _m.setflags(write=False)


def transform_vectors_swapped_to_B(
    vectors: npt.ArrayLike, *, pseudo: bool = False
) -> npt.NDArray[np.float64]:
    """Components ``(..., 3)`` in the swapped order ``(x, y, z)`` read in B ``(X, Y, Z)``.

    Parameters
    ----------
    vectors : array_like, shape (..., 3)
        Components in the kernel's Cartesian space (``SectionCut``, ``ShellMesh``).
    pseudo : bool, optional
        True for pseudo-vectors (moments, rotations, curvatures, twist rates),
        which change sign under the reflection (R1.28). Default False (R1.27).

    Returns
    -------
    numpy.ndarray, shape (..., 3)
        The same vectors in B components.
    """
    v = np.asarray(vectors, dtype=np.float64)
    if v.shape[-1:] != (3,):
        raise ValueError(f"vectors must have shape (..., 3); got {v.shape}")
    out = v[..., [1, 0, 2]].copy()
    return -out if pseudo else out


def transform_vectors_B_to_swapped(
    vectors: npt.ArrayLike, *, pseudo: bool = False
) -> npt.NDArray[np.float64]:
    """Components ``(..., 3)`` in B read in the swapped order; the inverse of
    :func:`transform_vectors_swapped_to_B` (the map is its own inverse).

    Parameters
    ----------
    vectors : array_like, shape (..., 3)
        Components in B ``(X, Y, Z)``.
    pseudo : bool, optional
        True for pseudo-vectors (R1.28). Default False (R1.27).

    Returns
    -------
    numpy.ndarray, shape (..., 3)
        The same vectors in the swapped order ``(x, y, z)``.
    """
    return transform_vectors_swapped_to_B(vectors, pseudo=pseudo)


__all__ = [
    "SWAPPED_TO_B_PSEUDO",
    "SWAPPED_TO_B_VECTOR",
    "SWAPPED_TO_B_WRENCH",
    "transform_vectors_B_to_swapped",
    "transform_vectors_swapped_to_B",
]
