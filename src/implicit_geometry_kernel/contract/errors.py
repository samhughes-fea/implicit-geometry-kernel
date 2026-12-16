"""Shared error types for the section geometry/mesh contract.

Lives on the contract seam rather than inside either package so the mesh worker
can raise and the FE/sizing side can catch without importing geometry internals.
The geometry, mesh and FE kernels stay separate workers; this is the vocabulary
they share for "the requested section cannot be built".
"""

from __future__ import annotations


class InfeasibleSectionGeometry(ValueError):
    """The requested section cannot be realised at these thicknesses.

    Raised when the geometry is over-constrained rather than mis-specified: a
    cap deeper than the local cavity, a skin that closes the section, a web with
    no inner-skin intercept. The *request* is well-formed; the section just does
    not exist.

    Consumers that search over thicknesses (the station sizing loop) should
    catch this and score a failed trial so the search can back off, rather than
    letting it kill the worker. Subclasses ``ValueError`` so pre-existing
    ``except ValueError`` handlers keep working.

    ``web_index`` / ``web_x`` name the authored web that failed (flapwise
    re-anchor), when the caller knows it. ``limit``, ``margin_m``, ``where`` and
    ``z`` carry the signed margin of the limit that failed, in metres (decision
    0033, rule 7; ``blade.feasibility_margins``), when the raiser measured it.

    Parameters
    ----------
    *args
        Message, as for ``ValueError``.
    web_index, web_x : int or float, optional
        The authored web that failed.
    limit, where : str, optional
        Name and place of the limit that failed.
    margin_m : float, optional
        Its signed margin in metres.
    z : float, optional
        Span position of the cut.
    """

    def __init__(
        self,
        *args: object,
        web_index: int | None = None,
        web_x: float | None = None,
        limit: str | None = None,
        margin_m: float | None = None,
        where: str | None = None,
        z: float | None = None,
    ) -> None:
        super().__init__(*args)
        self.web_index = web_index
        self.web_x = web_x
        self.limit = limit
        self.margin_m = margin_m
        self.where = where
        self.z = z


__all__ = ["InfeasibleSectionGeometry"]
