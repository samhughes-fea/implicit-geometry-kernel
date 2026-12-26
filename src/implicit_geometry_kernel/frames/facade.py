"""Thin ``CoordinateFrameTransforms`` facade over the span and tensor kernels."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, List, Optional, Tuple, Union

import numpy as np

from implicit_geometry_kernel.frames import tensors as _tensors
from implicit_geometry_kernel.frames.transforms import SpanFrameTransforms


@dataclass
class CoordinateFrameTransforms:
    """Stable API facade: R↔B span maps plus S↔B tensor transforms.

    Holds a :class:`SpanFrameTransforms` and forwards span methods via
    ``__getattr__``. S↔B second moments, moments, forces, thickness, are
    free functions in ``tensors``; this class delegates so existing
    ``CoordinateFrameTransforms().transform_*`` call sites keep working.
    """

    R: float = 0.0
    rR_grids: Optional[Union[np.ndarray, List[np.ndarray]]] = None
    _span: SpanFrameTransforms = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "_span", SpanFrameTransforms(R=self.R, rR_grids=self.rR_grids)
        )

    def __getattr__(self, name: str) -> Any:
        return getattr(object.__getattribute__(self, "_span"), name)

    def transform_second_moments_S_to_B(
        self,
        Ixx_S: Union[float, np.ndarray],
        Iyy_S: Union[float, np.ndarray],
        Ixy_S: Union[float, np.ndarray] = 0.0,
        twist_deg: Union[float, np.ndarray] = 0.0,
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
        """Second moments of area from S to B (forwards to ``frames.tensors.transform_second_moments_S_to_B``).

        Parameters
        ----------
        Ixx_S, Iyy_S : float or numpy.ndarray
            Second moments of area in S.
        Ixy_S : float or numpy.ndarray, optional
            Product moment in S (default 0).
        twist_deg : float or numpy.ndarray, optional
            Section twist in degrees (default 0).

        Returns
        -------
        tuple
            ``(Ixx_B, Iyy_B, Ixy_B)``.
        """
        return _tensors.transform_second_moments_S_to_B(
            Ixx_S, Iyy_S, Ixy_S, twist_deg
        )

    def transform_second_moments_B_to_S(
        self,
        Ixx_B: Union[float, np.ndarray],
        Iyy_B: Union[float, np.ndarray],
        Ixy_B: Union[float, np.ndarray] = 0.0,
        twist_deg: Union[float, np.ndarray] = 0.0,
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
        """Second moments of area from B to S (forwards to ``frames.tensors.transform_second_moments_B_to_S``).

        Parameters
        ----------
        Ixx_B, Iyy_B : float or numpy.ndarray
            Second moments of area in B.
        Ixy_B : float or numpy.ndarray, optional
            Product moment in B (default 0).
        twist_deg : float or numpy.ndarray, optional
            Section twist in degrees (default 0).

        Returns
        -------
        tuple
            ``(Ixx_S, Iyy_S, Ixy_S)``.
        """
        return _tensors.transform_second_moments_B_to_S(
            Ixx_B, Iyy_B, Ixy_B, twist_deg
        )

    def transform_moments_B_to_S(
        self,
        M_YB: Union[float, np.ndarray],
        M_XB: Union[float, np.ndarray] = 0.0,
        twist_deg: Union[float, np.ndarray] = 0.0,
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray]]:
        """Bending moments from B to S (forwards to ``frames.tensors.transform_moments_B_to_S``).

        Parameters
        ----------
        M_YB : float or numpy.ndarray
            Bending moment about Y_B.
        M_XB : float or numpy.ndarray, optional
            Bending moment about X_B (default 0).
        twist_deg : float or numpy.ndarray, optional
            Section twist in degrees (default 0).

        Returns
        -------
        tuple
            ``(M_YS, M_XS)``.
        """
        return _tensors.transform_moments_B_to_S(M_YB, M_XB, twist_deg)

    def transform_moments_S_to_B(
        self,
        M_YS: Union[float, np.ndarray],
        M_XS: Union[float, np.ndarray] = 0.0,
        twist_deg: Union[float, np.ndarray] = 0.0,
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray]]:
        """Bending moments from S to B (forwards to ``frames.tensors.transform_moments_S_to_B``).

        Parameters
        ----------
        M_YS : float or numpy.ndarray
            Bending moment about Y_S.
        M_XS : float or numpy.ndarray, optional
            Bending moment about X_S (default 0).
        twist_deg : float or numpy.ndarray, optional
            Section twist in degrees (default 0).

        Returns
        -------
        tuple
            ``(M_YB, M_XB)``.
        """
        return _tensors.transform_moments_S_to_B(M_YS, M_XS, twist_deg)

    def transform_thickness_B_to_Sprime(
        self,
        thickness_B: Union[float, np.ndarray],
        twist_deg: Union[float, np.ndarray],
    ) -> Union[float, np.ndarray]:
        """A thickness from B to S' (forwards to ``frames.tensors.transform_thickness_B_to_Sprime``).

        Parameters
        ----------
        thickness_B : float or numpy.ndarray
            Thickness measured in B.
        twist_deg : float or numpy.ndarray
            Section twist in degrees.

        Returns
        -------
        float or numpy.ndarray
            The thickness in S'.
        """
        return _tensors.transform_thickness_B_to_Sprime(thickness_B, twist_deg)

    def transform_thickness_Sprime_to_B(
        self,
        thickness_Sprime: Union[float, np.ndarray],
        twist_deg: Union[float, np.ndarray],
    ) -> Union[float, np.ndarray]:
        """A thickness from S' to B (forwards to ``frames.tensors.transform_thickness_Sprime_to_B``).

        Parameters
        ----------
        thickness_Sprime : float or numpy.ndarray
            Thickness measured in S'.
        twist_deg : float or numpy.ndarray
            Section twist in degrees.

        Returns
        -------
        float or numpy.ndarray
            The thickness in B.
        """
        return _tensors.transform_thickness_Sprime_to_B(thickness_Sprime, twist_deg)

    def transform_forces_B_to_S(
        self,
        V_XB: Union[float, np.ndarray],
        V_YB: Union[float, np.ndarray] = 0.0,
        twist_deg: Union[float, np.ndarray] = 0.0,
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray]]:
        """Shear forces from B to S (forwards to ``frames.tensors.transform_forces_B_to_S``).

        Parameters
        ----------
        V_XB : float or numpy.ndarray
            Shear force along X_B.
        V_YB : float or numpy.ndarray, optional
            Shear force along Y_B (default 0).
        twist_deg : float or numpy.ndarray, optional
            Section twist in degrees (default 0).

        Returns
        -------
        tuple
            ``(V_XS, V_YS)``.
        """
        return _tensors.transform_forces_B_to_S(V_XB, V_YB, twist_deg)

    def transform_forces_S_to_B(
        self,
        V_XS: Union[float, np.ndarray],
        V_YS: Union[float, np.ndarray] = 0.0,
        twist_deg: Union[float, np.ndarray] = 0.0,
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray]]:
        """Shear forces from S to B (forwards to ``frames.tensors.transform_forces_S_to_B``).

        Parameters
        ----------
        V_XS : float or numpy.ndarray
            Shear force along X_S.
        V_YS : float or numpy.ndarray, optional
            Shear force along Y_S (default 0).
        twist_deg : float or numpy.ndarray, optional
            Section twist in degrees (default 0).

        Returns
        -------
        tuple
            ``(V_XB, V_YB)``.
        """
        return _tensors.transform_forces_S_to_B(V_XS, V_YS, twist_deg)
