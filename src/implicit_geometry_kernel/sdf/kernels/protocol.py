"""The callable form of a field: what the functional kernels of this directory take and return."""

from __future__ import annotations

from typing import Any, Protocol, runtime_checkable


@runtime_checkable
class SDFCallable(Protocol):
    """Callable signed-distance field interface: (x, y) -> ndarray."""

    def __call__(self, x: Any, y: Any) -> Any:
        """The signed distance at ``(x, y)``; arrays broadcast."""


__all__ = ["SDFCallable"]
