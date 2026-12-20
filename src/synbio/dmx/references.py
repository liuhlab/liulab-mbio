"""The reference sets DMX marks wells with, and what one run resolved of each.

Neither set's sequences ship, so what a clean installation resolves is the method's own record
of where a complete copy comes from: the document, its edition, and how many records it holds.
A run that reads a copy the user holds records that copy instead.
`docs/adr/0030-a-reference-default-is-its-provenance.md` holds the decision and its cost.
"""

from collections.abc import Sequence
from dataclasses import KW_ONLY, dataclass, replace

from mbio.checks import counted
from mbio.protocol.model import Source
from synbio.dmx.kit import GROUP_SIZE, GROUPS, Kit
from synbio.dmx.method import INDEX_WELLS, ROUTE_LIGATION, SOURCES, Validation

#: Said of a document, an edition or a count nobody has established. Never a likely stand-in.
UNKNOWN = "Unknown"

#: Said of a set this run holds no record of at all.
UNAVAILABLE = "Unavailable"

#: What a set's origin reads as where nothing overrode the method's own record.
METHOD_DEFAULT = "Method default"

#: What it reads as where a run read a copy the user holds. The copy is named by its digest and
#: never by its path, so a page a lab circulates carries no filename of theirs.
USER_FILE = "User file"


@dataclass(frozen=True, slots=True)
class Reference:
    """One reference set, as one run resolved it.

    Parameters
    ----------
    name
        What a page calls the set.
    scope
        What a complete copy holds, in the method's own words.
    expected
        How many records that is, so a partial copy can be counted against it.
    absent
        What `coverage` reads as where no record resolved. Never a count and never a name
        standing for the whole, so an absent set cannot be read as a set of none.
    source
        The document establishing the set, or ``None`` where no authoritative document has been
        confirmed. A set without one reports `UNKNOWN` rather than a likely document.
    records
        How many records this run resolved.
    origin
        Where this run's copy came from: `METHOD_DEFAULT` or `USER_FILE`.
    digest
        The SHA-256 of the file that copy was read from, empty where this run read none.
    """

    name: str
    _: KW_ONLY
    scope: str
    expected: int
    absent: str
    source: Source | None = None
    records: int = 0
    origin: str = METHOD_DEFAULT
    digest: str = ""

    @property
    def document(self) -> str:
        """What the set rests on, or `UNKNOWN` where no document establishes it."""
        return self.source.document if self.source else UNKNOWN

    @property
    def version(self) -> str:
        """The edition that document carries, or `UNKNOWN` where it states none."""
        return self.source.edition if self.source and self.source.edition else UNKNOWN

    @property
    def coverage(self) -> str:
        """How much of the set this run holds, counted against a complete copy."""
        if not self.records:
            return self.absent
        if self.records < self.expected:
            return f"{counted(self.records, 'record')} of {self.expected}, incomplete"
        return f"{counted(self.records, 'record')}, complete"

    def facts(self) -> dict[str, str]:
        """Return the rows a plan prints for this set, its coverage under its own name."""
        return {
            self.name: self.coverage,
            f"{self.name} source": self.document,
            f"{self.name} version": self.version,
            f"{self.name} scope": self.scope,
            f"{self.name} origin": self.origin,
            **({f"{self.name} SHA-256": self.digest} if self.digest else {}),
        }


#: The 96 barcode plasmids the barcode ligation route marks with. Published and open, so a
#: complete copy is re-readable, and still not shipped: `synbio.dmx.kit` reads the user's own.
BARCODE_KIT = Reference(
    "Barcode kit",
    scope=f"{GROUPS * GROUP_SIZE} barcodes in {GROUPS} groups of {GROUP_SIZE}",
    expected=GROUPS * GROUP_SIZE,
    absent="Stock names only",
    source=SOURCES["Qian SI"],
)

#: The barcoded primer pairs the index PCR route marks with. No document has been confirmed as
#: the set a lab draws its 192 marks from, so this one carries no source at all:
#: `docs/research/route-b-index-primers.md` section 7 leaves the choice to the bench.
INDEX_PRIMERS = Reference(
    "Index primers",
    scope=f"{INDEX_WELLS} forward and {INDEX_WELLS} reverse marks, {2 * INDEX_WELLS} primers",
    expected=2 * INDEX_WELLS,
    absent=UNAVAILABLE,
)


def resolve(validations: Sequence[Validation], kit: Kit | None = None) -> tuple[Reference, ...]:
    """Return the set each requested route rests on, as this run resolved it.

    A route that marks no well with a set leaves that set out, so overriding one set changes
    nothing about the other.
    """
    found: list[Reference] = []
    for one in validations:
        if one.route is ROUTE_LIGATION:
            found.append(
                replace(BARCODE_KIT, records=len(kit.barcodes), origin=USER_FILE, digest=kit.sha256)
                if kit
                else BARCODE_KIT
            )
        else:
            found.append(
                replace(INDEX_PRIMERS, absent="Plate name only")
                if one.index_plate
                else INDEX_PRIMERS
            )
    return tuple(found)


def facts(resolved: Sequence[Reference]) -> dict[str, str]:
    """Return every resolved set's rows as one mapping, which is what a plan exports."""
    rows: dict[str, str] = {}
    for one in resolved:
        rows.update(one.facts())
    return rows
