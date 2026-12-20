"""The parts a lab already holds, as one file that travels on its own.

A **part collection** is the handoff into iterative assembly: every part's name, the position
group it fills, the block as it was synthesised, and the annotations a round reads off it. One
JSON file carries the whole of it, so a lab plans the rounds from a collection and never from
the directory a synthesis order was exported into.
`docs/adr/0029-a-part-collection-is-the-handoff-into-the-rounds.md` records what it carries,
what it leaves to the planner, and what that costs.

What a collection does **not** carry is as deliberate as what it does. The vectors are plasmid
stock a build names, not parts. The amino acids an overhang standard moved are what the
synthesis side paid, read off the proteins it started from, and a collection from any source has
neither those proteins nor that bookkeeping.
"""

import json
import os
from collections.abc import Mapping, Sequence
from dataclasses import KW_ONLY, dataclass
from pathlib import Path
from typing import Any

from mbio import jsonfile
from mbio.sequence import Segment
from synbio.igga.method import Scheme
from synbio.igga.parts import Part
from synbio.igga.standard import PartList, Standard

#: What one collection file is written as, so a reader knows what it is holding. The number is
#: the format's, and it changes when a key changes meaning rather than when one is added.
COLLECTION_FORMAT = "liulab-mbio/igga-part-collection/1"

#: What a collection file is called where nothing else names it.
COLLECTION_FILE = "parts.json"


@dataclass(frozen=True, slots=True)
class PartCollection:
    """Every part a lab holds, grouped by the position each one fills.

    Parameters
    ----------
    positions
        The position groups, in the order the rounds fill them, so the last is the terminal one.
    parts
        Every part, in position order and then the order each group is assembled in. A part
        names its own position, and `index` follows from where that position stands.
    name
        What this collection is called, for a reader. Nothing is designed on it.
    host
        The codon usage table the coding bases were written for. It is this collection's own
        provenance and not a table anything looks up: a collection's bases are never written
        again, so a name this package ships no table for is still read.

    Raises
    ------
    ValueError
        If it holds no part, if a part names no position of the collection, if a position is
        left with no part, if two parts share a name, or if a part's `index` disagrees with the
        position it names.
    """

    positions: tuple[str, ...]
    parts: tuple[Part, ...]
    _: KW_ONLY
    name: str = ""
    host: str = ""

    def __post_init__(self) -> None:
        """Normalise the two sequences, then check every part against the positions."""
        object.__setattr__(self, "positions", tuple(self.positions))
        object.__setattr__(self, "parts", tuple(self.parts))
        if not self.positions:
            raise ValueError("a part collection needs at least one position")
        if not self.parts:
            raise ValueError("a part collection holds at least one part")
        where = {one: index for index, one in enumerate(self.positions)}
        seen: set[str] = set()
        for one in self.parts:
            if one.position not in where:
                raise ValueError(
                    f"part {one.name!r} fills position {one.position!r}, which this collection "
                    f"does not group by: its positions are {', '.join(self.positions)}"
                )
            if one.index != where[one.position]:
                raise ValueError(
                    f"part {one.name!r} fills position {one.position!r}, which stands at "
                    f"{where[one.position]}, and says it stands at {one.index}"
                )
            if one.name in seen:
                raise ValueError(
                    f"{one.name!r} names two parts of this collection: every part is held under "
                    "its own name"
                )
            seen.add(one.name)
        if empty := [one for one in self.positions if not self.grouped(one)]:
            raise ValueError(
                f"no part of this collection fills position(s) {', '.join(empty)}: every "
                "position needs one"
            )

    def grouped(self, position: str) -> tuple[Part, ...]:
        """Every part filling one position, in the order they are held."""
        return tuple(one for one in self.parts if one.position == position)

    @property
    def part_lists(self) -> tuple[PartList, ...]:
        """One list a position, in the collection's order: each part and what it reads as.

        What a part reads is `synbio.igga.parts.Part.protein` — the amino acids the product
        reads there, the junctions included — and not the protein a synthesis order started
        from, which a collection does not carry.
        """
        return tuple(
            {one.name: one.protein for one in self.grouped(where)} for where in self.positions
        )

    def standard(self, scheme: Scheme) -> Standard:
        """Return the overhang standard these parts were built to, as far as this file says.

        Every position enters on the method's own entry overhang and every part's 3' end leaves
        the cloning scar, so both follow from `scheme` alone
        (`docs/adr/0024-one-entry-overhang-every-position.md`). What the standard charged the
        proteins is the synthesis side's and is not here, so this one charges nothing: a plan
        made from parts in hand changes no amino acid, because it writes no base.
        """
        return Standard(
            (scheme.entry_overhang,) * len(self.positions), scar_overhang=scheme.scar_overhang
        )


def collection_text(collection: PartCollection) -> str:
    """Return one collection as the JSON a reader anywhere on disk takes.

    A coding span is written as `mbio.sequence.Segment`'s own pair, 0-based and half-open:
    `docs/adr/0001-coordinates.md` is the package's convention and this format keeps it, so
    nothing converts at this boundary.
    """
    data = {
        "format": COLLECTION_FORMAT,
        "name": collection.name,
        "host": collection.host,
        "positions": list(collection.positions),
        "parts": [
            {
                "name": one.name,
                "position": one.position,
                "sequence": one.sequence,
                "barcode": one.barcode,
                "protein": one.protein,
                "coding": [one.coding.start, one.coding.end],
            }
            for one in collection.parts
        ],
    }
    return json.dumps(data, ensure_ascii=False, indent=2) + "\n"


def write_collection(collection: PartCollection, path: str | os.PathLike[str]) -> Path:
    """Write one collection to `path`, making the directory it sits in where it is not there."""
    file = Path(path)
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(collection_text(collection), encoding="utf-8")
    return file


def read_collection(path: str | os.PathLike[str]) -> PartCollection:
    """Read a part collection from JSON, from wherever on disk it sits.

    Nothing beside the file is read: a collection names no other file, so it is the whole of
    the handoff.

    Raises
    ------
    ValueError
        On a missing or unknown key, a value of another JSON type, a format this reader does
        not read, or any check `PartCollection` makes.

    Examples
    --------
    >>> read_collection("parts.json").positions  # doctest: +SKIP
    ('N', 'DBD', 'C')
    """
    data = jsonfile.read_object(path)
    jsonfile.refuse_keys(data, _COLLECTION_KEYS, _COLLECTION_OPTIONAL, "a part collection")
    given = dict(data)
    said = jsonfile.text(given, "format", "a part collection's")
    if said != COLLECTION_FORMAT:
        raise ValueError(
            f"a part collection's format is {said!r}, and this reads {COLLECTION_FORMAT!r}"
        )
    positions = tuple(
        jsonfile.one_text(one, f"positions[{index}]")
        for index, one in enumerate(jsonfile.listing(given, "positions", "a part collection's"))
    )
    return PartCollection(
        positions,
        tuple(
            _part(one, positions, f"part[{index}]")
            for index, one in enumerate(jsonfile.listing(given, "parts", "a part collection's"))
        ),
        name=jsonfile.text(given, "name", "a part collection's") if "name" in given else "",
        host=jsonfile.text(given, "host", "a part collection's") if "host" in given else "",
    )


def _part(entry: Any, positions: Sequence[str], where: str) -> Part:
    """Read one part of a collection, its index taken from the position it names.

    Raises
    ------
    ValueError
        If it is not an object, a key is missing, unknown or of another JSON type, the position
        is not one the collection groups by, or the span is not two whole numbers.
    """
    if not isinstance(entry, Mapping):
        raise ValueError(f"{where} holds {type(entry).__name__}, not an object")
    given = dict(entry)
    jsonfile.refuse_keys(given, _PART_KEYS, frozenset(), where)
    position = jsonfile.text(given, "position", f"{where}'s")
    if position not in positions:
        raise ValueError(
            f"{where} fills position {position!r}, which this collection does not group by: "
            f"its positions are {', '.join(positions)}"
        )
    span = jsonfile.listing(given, "coding", f"{where}'s")
    if len(span) != 2 or not all(
        isinstance(one, int) and not isinstance(one, bool) for one in span
    ):
        raise ValueError(
            f"{where}'s coding is {json.dumps(list(span))}, and a span is two whole numbers"
        )
    start, end = span
    return Part(
        jsonfile.text(given, "name", f"{where}'s"),
        position,
        index=positions.index(position),
        sequence=jsonfile.text(given, "sequence", f"{where}'s"),
        barcode=jsonfile.text(given, "barcode", f"{where}'s"),
        protein=jsonfile.text(given, "protein", f"{where}'s"),
        coding=Segment(start, end),
    )


#: The keys a part collection is written with, and the ones it may leave out.
_COLLECTION_KEYS = frozenset({"format", "positions", "parts"})
_COLLECTION_OPTIONAL = frozenset({"name", "host"})
_PART_KEYS = frozenset({"name", "position", "sequence", "barcode", "protein", "coding"})
