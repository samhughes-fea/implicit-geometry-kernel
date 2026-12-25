"""The covered share of an element that a layer edge crosses (decision 0031)."""

import numpy as np
import pytest

from implicit_geometry_kernel.mesh.shell.fields import _covered_share


class _Band:
    """A layer's window ``t`` in ``[0.2, 0.6]`` over ``z`` in ``[0, 10]``."""

    z_range = (0.0, 10.0)

    @staticmethod
    def t_window(z):
        return 0.2, 0.6


def test_a_quad_takes_the_mean_share_of_its_two_rows():
    nt = np.array([0.0, 0.4, 0.4, 0.0])
    nz = np.array([1.0, 1.0, 2.0, 2.0])
    assert _covered_share(_Band, nt, nz, 1.5) == pytest.approx(0.5)


def test_a_triangle_with_no_two_nodes_on_a_row_takes_its_own_width():
    """BG-134: a triangle that zips two lines meeting between stations has a node on
    each of three rows; it once had no share and so no layer."""
    nt = np.array([0.0, 0.4, 0.2])
    nz = np.array([1.0, 1.1, 1.9])
    assert _covered_share(_Band, nt, nz, 1.33) == pytest.approx(0.5)


def test_an_element_outside_the_span_window_has_no_share():
    nt = np.array([0.0, 0.4, 0.2])
    nz = np.array([11.0, 11.1, 11.9])
    assert _covered_share(_Band, nt, nz, 11.3) == 0.0


def test_a_held_line_between_two_neighbours_at_one_place_takes_its_fraction():
    """BG-139: two neighbours at one ``u`` have keys that do not compare (a name and a tuple)."""
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _held_u

    ref = {"held": 0.5, "cap": 0.25, ("band", 1): 0.25, "web": 0.75}
    here = {"cap": 0.2, ("band", 1): 0.2, "web": 0.6}
    assert _held_u(ref, here, "held") == pytest.approx(0.4)
