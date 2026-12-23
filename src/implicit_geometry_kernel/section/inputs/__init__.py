"""The records a section is described with, below every module that builds one.

In: nothing from the rest of ``section``; these modules import no other part of
the kernel. Out: the component labels (:class:`ComponentLabel`) and the protocols
a section host and its shell components satisfy (:class:`SectionMidlineHost`),
which the walls, the assembly, the boundary, the mid-lines and the properties all
read. First of the twelve directories of ``section`` (decision 0053).
"""

from __future__ import annotations

from implicit_geometry_kernel.section.inputs.host import (
    CapShellComponentLike,
    SectionMidlineHost,
    ShellComponentLike,
    SkinShellComponentLike,
    WebShellComponentLike,
    resolve_section_host,
)
from implicit_geometry_kernel.section.inputs.labels import ComponentLabel

__all__ = [
    "CapShellComponentLike",
    "ComponentLabel",
    "SectionMidlineHost",
    "ShellComponentLike",
    "SkinShellComponentLike",
    "WebShellComponentLike",
    "resolve_section_host",
]
