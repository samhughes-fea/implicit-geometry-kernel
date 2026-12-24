"""The block graph of a partition shell mesh: its topology, before any node.

Structured-grid practice fixes the topology first: the blocks, the lines
between them and the count on every side are decided and checked, and only
then are nodes placed (decision 0052, plan row SS4b). A block here is the part
of one member (the skin ring, a web, a stringer) between two neighbouring mesh
lines over one bay; its two sides along the span are those lines, its two
sides across the span are the rows of the bay's stations, each with a column
count. :class:`BlockGraph` holds every member's lines, where each line stands
at each station, whether it is really there or held, and the counts; it reads
no coordinates and makes none. :meth:`BlockGraph.check` refuses a graph the
mesher could not fill, naming the block and the row.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator

__all__ = ["BLOCK_KINDS", "BlockGraph", "BlockGraphError", "BlockMember", "PartitionMeshError", "ShellBlock"]

#: The member name of the skin ring in a :class:`BlockGraph`.
LOOP = "loop"

#: What fills a block: ``"strip"`` (the same count on both rows, quads),
#: ``"transition"`` (two counts, the mesh's transition pattern), ``"zip"`` (two
#: counts met by triangles: the trailing-edge closure, or two lines that meet)
#: and ``"shut"`` (no column on either row: the two lines share their nodes).
BLOCK_KINDS = ("strip", "transition", "zip", "shut")

#: The largest change of count in one bay, in units of the smaller count, by
#: transition: a three-to-one quad pattern or a pentagon on each narrow edge.
_STEP = {"quad": 2, "pentagon": 1}

#: Two lines closer than this in a member's own coordinate stand on one point.
_ON = 1e-9


class PartitionMeshError(ValueError):
    """The blade is outside what the partition mesher handles yet."""


class BlockGraphError(PartitionMeshError):
    """A block graph the mesher cannot fill; the message names the block and the row."""


@dataclass(frozen=True)
class ShellBlock:
    """One block: a member between two neighbouring mesh lines, over one bay.

    Attributes
    ----------
    member : str
        ``"loop"`` for the skin ring, else the web's or stringer's name.
    segment : int
        Index of the block's first line among its member's lines.
    bay : int
        Index of the bay: between stations ``bay`` and ``bay + 1``.
    lines : tuple
        Keys of its two mesh lines, as :attr:`SkeletonLine.key` has them.
    counts : tuple of int
        Column count on the root row and on the tip row.
    closure : tuple of bool
        Whether the trailing-edge closure has the segment at each of the two stations.
    kind : str
        One of :data:`BLOCK_KINDS`.
    """

    member: str
    segment: int
    bay: int
    lines: tuple
    counts: tuple[int, int]
    closure: tuple[bool, bool]
    kind: str

    def __str__(self) -> str:
        return f"block {self.member!r} segment {self.segment} ({self.lines[0]} to {self.lines[1]}), bay {self.bay}"


@dataclass(frozen=True)
class BlockMember:
    """One member's mesh lines and counts at each of its stations.

    Attributes
    ----------
    name : str
        ``"loop"`` for the skin ring, else the web's or stringer's name.
    stations : tuple of int
        Indices of the stations the member is at, one unbroken run.
    lines : tuple
        Keys of its mesh lines in order: round the ring from ``("end", 0)``
        to ``("end", 1)``, or along the web from foot to foot.
    position : tuple of tuple of float
        Per station, where each line stands: the ring's ``u`` or the web's
        run fraction, both in [0, 1].
    held : tuple of tuple of bool
        Per station, whether each line is held there (its feature is absent).
    closure : tuple of tuple of bool
        Per station, whether the trailing-edge closure has each segment.
    counts : tuple of tuple of int
        Per station, the column count of each segment (one fewer than lines).
    """

    name: str
    stations: tuple[int, ...]
    lines: tuple
    position: tuple[tuple[float, ...], ...]
    held: tuple[tuple[bool, ...], ...]
    closure: tuple[tuple[bool, ...], ...]
    counts: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class BlockGraph:
    """The blocks of a partition shell mesh, their lines and their counts.

    Built by the partition mesher before it places a node, and kept on the
    mesh as :attr:`ShellMesh.blocks`. Line keys are those of
    :attr:`ShellMesh.skeleton`, so a block's corner nodes are its two lines'
    nodes at its two stations.

    Attributes
    ----------
    stations : tuple of float
        Span position of each row.
    members : tuple of BlockMember
        The skin ring first, then each web and stringer by name.
    transitions : str
        ``"quad"`` or ``"pentagon"``: what fills a block whose two counts differ.
    zipped : tuple of int
        Skin segments whose counts are met by triangles wherever they differ
        (the trailing-edge closure's, and those of lines that meet along part
        of the span), when counts do not follow the width.
    follow : bool
        Whether counts follow the width along the span (decision 0052, rule 2).
    """

    stations: tuple[float, ...]
    members: tuple[BlockMember, ...]
    transitions: str = "quad"
    zipped: tuple[int, ...] = ()
    follow: bool = True

    def member(self, name: str) -> BlockMember:
        """The member called ``name``.

        Parameters
        ----------
        name : str
            ``"loop"`` for the skin ring, else a web's or stringer's name.

        Returns
        -------
        BlockMember
            Its lines and counts.
        """
        for m in self.members:
            if m.name == name:
                return m
        raise KeyError(f"the block graph has no member {name!r}")

    def _kind(self, m: BlockMember, k: int, counts: tuple[int, int], closure: tuple[bool, bool]) -> str:
        na, nb = counts
        if na == nb:
            return "strip" if na else "shut"
        if m.name != LOOP:
            return "transition"
        zipped = (closure[0] or closure[1]) if self.follow else k in self.zipped
        return "zip" if zipped or not (na and nb) else "transition"

    def blocks(self, member: str | None = None, bay: int | None = None) -> Iterator[ShellBlock]:
        """Every block, member by member and bay by bay.

        Parameters
        ----------
        member : str, optional
            Only this member's blocks.
        bay : int, optional
            Only the blocks of this bay.

        Returns
        -------
        iterator of ShellBlock
            The blocks, each with its lines, its two counts and its kind.
        """
        for m in self.members:
            if member is not None and m.name != member:
                continue
            for i in range(len(m.stations) - 1):
                j = m.stations[i]
                if bay is not None and j != bay:
                    continue
                for k in range(len(m.lines) - 1):
                    counts = (m.counts[i][k], m.counts[i + 1][k])
                    closure = (m.closure[i][k], m.closure[i + 1][k])
                    yield ShellBlock(m.name, k, j, (m.lines[k], m.lines[k + 1]), counts, closure,
                                     self._kind(m, k, counts, closure))

    def check(self) -> None:
        """Refuse a graph the mesher cannot fill, before any node is placed.

        Each member is at one unbroken run of stations inside the span; its
        lines stand in order at every station; a segment has columns only
        where it has width; the ring has at least three edges at every
        station; and a transition block's counts differ by what its pattern
        can take in one bay.

        Returns
        -------
        None
            Nothing if the graph is sound.

        Raises
        ------
        BlockGraphError
            Naming the block (member, segment and its two lines) and the row.
        """
        n_st = len(self.stations)
        step = _STEP.get(self.transitions)
        if step is None:
            raise BlockGraphError(f"transitions must be one of {tuple(_STEP)}, got {self.transitions!r}")
        if not self.members or self.members[0].name != LOOP:
            raise BlockGraphError("the block graph's first member must be the skin ring")
        for m in self.members:
            n_seg = len(m.lines) - 1
            js = list(m.stations)
            if len(js) < 2 or js != list(range(js[0], js[-1] + 1)) or js[0] < 0 or js[-1] >= n_st:
                raise BlockGraphError(f"member {m.name!r}: its stations {js} are not one run of at least two rows")
            if m.name == LOOP and len(js) != n_st:
                raise BlockGraphError("the skin ring must be at every row")
            for i, j in enumerate(js):
                where = f"member {m.name!r}, row {j} (z = {self.stations[j]:g})"
                if not (len(m.position[i]) == len(m.held[i]) == n_seg + 1
                        and len(m.counts[i]) == len(m.closure[i]) == n_seg):
                    raise BlockGraphError(f"{where}: its lines and counts do not match its {n_seg} segments")
                for k in range(n_seg):
                    seg = f"segment {k} ({m.lines[k]} to {m.lines[k + 1]})"
                    width = m.position[i][k + 1] - m.position[i][k]
                    if width < -_ON:
                        raise BlockGraphError(f"{where}: {seg} has its lines out of order")
                    if m.counts[i][k] < 0:
                        raise BlockGraphError(f"{where}: {seg} has a negative count")
                    if m.counts[i][k] > 0 and width <= _ON:
                        raise BlockGraphError(f"{where}: {seg} has {m.counts[i][k]} columns and no width")
                if m.name == LOOP and sum(m.counts[i]) < 3:
                    raise BlockGraphError(f"{where}: the ring has fewer than three edges")
                if m.name != LOOP and min(m.counts[i], default=1) < 1:
                    raise BlockGraphError(f"{where}: a segment of the member has no column")
        for block in self.blocks():
            if block.kind != "transition":
                continue
            lo, hi = sorted(block.counts)
            if (hi - lo) % step or hi - lo > step * lo:
                raise BlockGraphError(
                    f"{block}: counts {block.counts[0]} and {block.counts[1]} cannot be joined by "
                    f"{self.transitions} transitions in one bay"
                )
