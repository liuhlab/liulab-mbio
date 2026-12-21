"""Build each part's synthesis sequence, and the sheet a vendor is given.

One part is one synthesised block: the overhang it enters on, the coding sequence, the internal
stuffer for its position, the barcode naming it, and the cloning scar. That is the whole of what
is ordered. The external stuffers the external enzyme reads its sites in are the DMX entry
vector's own bases, so a block is already the fragment a round frees and carries no site to free
it by. The internal enzyme excises the stuffer the part carries, which is what the next round
opens it on.

The overhangs written into a block are the standard's: the one entry overhang every position
admits a part on, and the cloning scar every part's 3' end leaves. Both are the method's own, so
a block fits any position, and nothing else in a stuffer moves.

A block's coding bases stop where the overhang either side of it spells the rest: an overhang
finishes the upstream part's last codon and spells whole codons of its own, so a part's own bases
are its amino acids less the ones charged to a junction. `synbio.igga.standard` decides
which those are, and this writes them.
"""

from collections.abc import Mapping, Sequence
from dataclasses import KW_ONLY, dataclass
from typing import NoReturn

from mbio.barcodes import (
    GC_BAND,
    MAX_HOMOPOLYMER,
    METRIC,
    MIN_DISTANCE,
    SEED,
    BarcodeRules,
    Metric,
    design_barcodes,
)
from mbio.codons import CodonUsage, codon_usage
from mbio.enzymes import Enzyme, get_enzyme
from mbio.sequence import Feature, Segment, SequenceRecord, Strand
from mbio.sites import CutSite, Domestication, domesticate, find_sites
from mbio.translate import SiteNotRemovableError, reverse_translate, translate
from synbio.igga.method import Scheme
from synbio.igga.standard import End, PartList, Standard, Terminus, junction_residues

#: The columns of the synthesis order sheet.
SHEET_COLUMNS = ("name", "sequence", "length", "position", "barcode")

#: The columns of the amino-acid change table, wild type beside synthesised.
CHANGE_COLUMNS = ("part", "position", "end", "wild_type", "synthesised")

#: The columns of the barcode table, which is what decodes the sequencing afterwards.
BARCODE_COLUMNS = ("part", "position", "round", "slot", "barcode")


@dataclass(frozen=True, slots=True)
class Part:
    """One synthesised block, as it is ordered and as it reads.

    Parameters
    ----------
    name
        The member of the part list, as it is named and ordered.
    position
        The position this part fills.
    index
        Which position that is, counting from zero, so a round knows when this part goes in.
    sequence
        The whole block, 5' to 3', as a vendor synthesises it.
    barcode
        The bases naming this part in the finished barcode block.
    protein
        The amino acids the product reads here, the junctions included: what the part now is,
        rather than what it was.
    coding
        Where the part's own coding bases lie in `sequence`. The bases the junctions spell lie
        outside it, in the stuffers either side.
    changes
        Each synonymous codon change that took a forbidden site out of the coding bases.
    """

    name: str
    position: str
    _: KW_ONLY
    index: int
    sequence: str
    barcode: str
    protein: str
    coding: Segment
    changes: tuple[Domestication, ...] = ()

    @property
    def length(self) -> int:
        """How many bases are ordered."""
        return len(self.sequence)

    @property
    def coding_sequence(self) -> str:
        """The part's own coding bases, short of a whole codon where a junction takes the rest."""
        return self.sequence[self.coding.start : self.coding.end]


def barcode_phase(scheme: Scheme) -> int:
    """How many bases into a codon the finished barcode block begins.

    The terminal position's internal stuffer is never excised, and everything ahead of it is whole
    codons, so the block opens that stuffer's length into a codon. Every barcode of the block sits
    at this phase, a barcode and its scar being whole codons together.
    """
    return len(scheme.internal_stuffer) % 3


def barcode_frames(scheme: Scheme) -> tuple[int, ...]:
    """Every frame a barcode is read in, on the two molecules that carry it.

    The assembled library reads the block at `barcode_phase`. The DMX entry vector reads the
    same barcode at phase 0: a cargo goes in on whole codons, so a block's own bases open a
    codon there. A barcode clean in one frame can spell a stop in the other, and on the default
    entry vector that stop stands between the start codon and the vector's own tag, so both
    frames are held to the stop-codon rule.
    """
    return tuple(sorted({0, barcode_phase(scheme)}))


def block_enzymes(scheme: Scheme, reserved: Sequence[str] = ()) -> tuple[Enzyme, ...]:
    """Every enzyme a block is held clear of: the method's three roles, and what is reserved.

    The first three are allowed in a block's stuffers and nowhere else; a reserved enzyme is
    allowed nowhere at all, which the method checks of its own stuffers when it is built. A
    build adds to the reserved list and never replaces it.
    """
    held = dict.fromkeys((*scheme.reserved, *reserved))
    return (
        scheme.internal,
        scheme.external,
        *scheme.blunt,
        *(get_enzyme(name) for name in held),
    )


def barcode_rules(
    scheme: Scheme,
    length: int,
    *,
    distance: int = MIN_DISTANCE,
    reserved: Sequence[str] = (),
    max_homopolymer: int | None = MAX_HOMOPOLYMER,
    gc_band: tuple[float, float] | None = GC_BAND,
    metric: Metric = METRIC,
) -> BarcodeRules:
    """Return the rules a barcode of `length` holds to, its frames read off the method's geometry.

    The dials are `mbio.barcodes`' own; the scar, the frames and the forbidden enzymes are
    the method's and are not for a caller to restate. `reserved` names the further enzymes a
    build keeps a block clear of.
    """
    return BarcodeRules(
        length,
        scar=scheme.cloning_scar,
        phase=barcode_frames(scheme),
        forbidden=block_enzymes(scheme, reserved),
        distance=distance,
        max_homopolymer=max_homopolymer,
        gc_band=gc_band,
        metric=metric,
    )


def design_parts(
    scheme: Scheme,
    positions: Sequence[str],
    part_lists: Sequence[PartList],
    standard: Standard,
    *,
    host: str,
    rules: BarcodeRules,
    coding: Sequence[Mapping[str, str]] | None = None,
    seed: int = SEED,
    reserved: Sequence[str] = (),
) -> tuple[Part, ...]:
    """Build every part's synthesis sequence, in position order and then list order.

    Each part is written into the method's stuffers with the standard's overhangs, given a barcode
    of its own, and checked to carry the method's sites and no others. The same inputs return the
    same bases: the barcodes are drawn from `seed`, and nothing else here is random.

    Parameters
    ----------
    scheme
        The method the parts are built into.
    positions
        The positions, in the order the rounds fill them.
    part_lists
        One per position, in that order: each member's name and the protein it codes for.
    standard
        The overhang standard the build works to, and what it charges each part.
        `synbio.igga.standard.cost_standard` costs it over these same part lists.
    host
        The name of the codon usage table the coding bases are written for.
    rules
        What every barcode holds to; `barcode_rules` builds them.
    coding
        One mapping per position, naming the coding sequence a member is already coded in. Those
        codons are kept rather than written again, and only a forbidden site moves one. A member
        with no entry is written for `host`.
    seed
        The seed the barcodes are drawn with, offset by the position, so one seed settles a build.
    reserved
        Further enzymes a block is kept clear of, beyond the method's own.

    Raises
    ------
    ValueError
        If the part lists do not match the positions, the standard was not designed for them, a
        junction leaves a part no coding bases of its own, a given coding sequence does not spell
        its part, or a block spells a site the method does not expect.
        `mbio.translate.SiteNotRemovableError` where that site lies in a part's coding
        bases, naming the part and the site.
    KeyError
        If no shipped codon usage table is called `host`, or an enzyme named is not one this
        package ships.
    mbio.barcodes.SpaceExhaustedError
        If a part list is larger than the barcodes its rules allow.
    """
    _check_lists(positions, part_lists)
    _check_standard(scheme, positions, standard)
    design = _Design(
        scheme,
        standard,
        positions=tuple(positions),
        table=codon_usage(host),
        host=host,
        enzymes=block_enzymes(scheme, reserved),
        charged={(one.position, one.part, one.end): one for one in standard.termini},
        coding=_given(positions, coding),
    )
    made: list[Part] = []
    for index, parts in enumerate(part_lists):
        codes = design_barcodes(len(parts), rules, seed=seed + index)
        made.extend(
            _built(design, index, name, protein, barcode)
            for (name, protein), barcode in zip(parts.items(), codes, strict=True)
        )
    return tuple(made)


def synthesis_sheet(parts: Sequence[Part]) -> str:
    """Return these parts as a tab-separated sheet, one row each, in the order given.

    The columns are `SHEET_COLUMNS`: the name to order it under, the whole block 5' to 3', its
    length, the position it fills and its barcode. The barcode stands on the same row, so the
    sheet ordered from is what decodes the sequencing afterwards.
    """
    rows = ["\t".join(SHEET_COLUMNS)]
    rows.extend(
        "\t".join((part.name, part.sequence, str(part.length), part.position, part.barcode))
        for part in parts
    )
    return "\n".join(rows) + "\n"


def change_table(standard: Standard) -> str:
    """Return every amino acid the overhang standard moved, wild type beside synthesised.

    The columns are `CHANGE_COLUMNS`. A standard that changed nothing returns the header alone.
    """
    rows = ["\t".join(CHANGE_COLUMNS)]
    rows.extend(
        "\t".join((one.part, one.position, one.end, one.wild_type, one.synthesised))
        for one in standard.changes
    )
    return "\n".join(rows) + "\n"


def barcode_table(parts: Sequence[Part], positions: int) -> str:
    """Return which barcode names which part, and where it sits in the finished block.

    The columns are `BARCODE_COLUMNS`. Every round inserts its barcode ahead of the ones already
    there, so the block reads in the reverse of the order the rounds ran: a part joined at round
    `r` of `n` sits at slot ``n - r + 1``, counting 5' to 3'. That is what turns a read of the
    block back into the members it carries.
    """
    rows = ["\t".join(BARCODE_COLUMNS)]
    rows.extend(
        "\t".join(
            (
                part.name,
                part.position,
                str(part.index + 1),
                str(positions - part.index),
                part.barcode,
            )
        )
        for part in parts
    )
    return "\n".join(rows) + "\n"


@dataclass(frozen=True, slots=True)
class _Design:
    """What every part of one build is written from."""

    scheme: Scheme
    standard: Standard
    _: KW_ONLY
    positions: tuple[str, ...]
    table: CodonUsage
    host: str
    enzymes: tuple[Enzyme, ...]
    charged: Mapping[tuple[str, str, End], Terminus]
    coding: tuple[Mapping[str, str], ...]


def _check_lists(positions: Sequence[str], part_lists: Sequence[PartList]) -> None:
    """Refuse part lists that are not one per position, or a position with nothing to fill it."""
    names = list(positions)
    if len(part_lists) != len(names):
        raise ValueError(
            f"this build has {len(names)} position(s) — {', '.join(names)} — and "
            f"{len(part_lists)} part list(s) were given"
        )
    for name, parts in zip(names, part_lists, strict=True):
        if not parts:
            raise ValueError(f"the part list for position {name!r} holds no part")


def _given(
    positions: Sequence[str], coding: Sequence[Mapping[str, str]] | None
) -> tuple[Mapping[str, str], ...]:
    """Return one coding-sequence mapping a position, empty where the caller gave none.

    Raises
    ------
    ValueError
        If there is not one mapping a position.
    """
    if coding is None:
        return tuple({} for _ in positions)
    given = tuple(coding)
    if len(given) != len(positions):
        raise ValueError(
            f"this build has {len(positions)} position(s) and {len(given)} coding "
            "mapping(s) were given, one a position"
        )
    return given


def _check_standard(scheme: Scheme, positions: Sequence[str], standard: Standard) -> None:
    """Refuse a standard that was not designed for these positions."""
    if len(standard.entry_overhangs) != len(positions):
        raise ValueError(
            f"this build has {len(positions)} position(s) and the standard holds "
            f"{len(standard.entry_overhangs)} entry overhang(s)"
        )
    if standard.scar_overhang != scheme.cloning_scar:
        raise ValueError(
            f"the standard's cloning scar {standard.scar_overhang!r} is not this method's "
            f"{scheme.cloning_scar!r}: every part's 3' end leaves the method's own"
        )


def _built(design: _Design, index: int, name: str, protein: str, barcode: str) -> Part:
    """Write one part's block, take any forbidden site out of its coding bases, and check it."""
    scheme, standard = design.scheme, design.standard
    position = design.positions[index]
    entry = standard.entry_overhangs[index]
    following = standard.entry_overhangs[(index + 1) % len(design.positions)]
    donated = junction_residues(len(entry))[0]
    head = design.charged.get((position, name, "5'"))
    tail = design.charged.get((position, name, "3'"))
    _check_charged(design, index, name, position, tail, donated)
    protein = protein.upper()
    synthesised = _synthesised(protein, head, tail)
    coding = _coding(
        design,
        name,
        position,
        synthesised,
        head,
        tail,
        following,
        donated,
        design.coding[index].get(name),
    )
    stuffer = scheme.internal_stuffer_prefix[: -len(following)] + following
    # The external stuffers are the DMX entry vector's own bases, so a block begins and ends on
    # the overhangs they would have left.
    regions = (
        entry,
        coding,
        stuffer + scheme.internal_stuffer_core,
        barcode,
        standard.scar_overhang,
    )
    at = _offsets(regions)
    span = Segment(at[1], at[2])
    record = _record(name, "".join(regions), span, 3 * _residues(synthesised, head, tail))
    cleaned, report = domesticate(record, design.enzymes, usage=design.table)
    _check_sites(design, cleaned, name, position, regions, at)
    return Part(
        name,
        position,
        index=index,
        sequence=cleaned.sequence,
        barcode=barcode,
        protein=synthesised,
        coding=span,
        changes=report.changes,
    )


def _offsets(regions: Sequence[str]) -> tuple[int, ...]:
    """Where each region begins in the block, and where the last one ends."""
    at = [0]
    for bases in regions:
        at.append(at[-1] + len(bases))
    return tuple(at)


def _residues(synthesised: str, head: Terminus | None, tail: Terminus | None) -> int:
    """How many of a part's amino acids its own coding bases spell whole codons for."""
    first = len(head.wild_type) if head is not None else 0
    last = len(synthesised) - (len(tail.wild_type) if tail is not None else 0)
    return max(0, last - first)


def _synthesised(protein: str, head: Terminus | None, tail: Terminus | None) -> str:
    """Return the protein as the standard spells it, its charged ends replaced."""
    first = len(head.wild_type) if head is not None else 0
    last = len(protein) - (len(tail.wild_type) if tail is not None else 0)
    lead = head.synthesised if head is not None else ""
    trail = tail.synthesised if tail is not None else ""
    return lead + protein[first:last] + trail


def _coding(
    design: _Design,
    name: str,
    position: str,
    synthesised: str,
    head: Terminus | None,
    tail: Terminus | None,
    following: str,
    donated: int,
    given: str | None,
) -> str:
    """Return the coding bases a block carries: whole codons, then what the next junction takes.

    The amino acids a junction spells live in the stuffers either side, so they are not written
    here. The last one the part still owns keeps only the bases the overhang does not supply. A
    part already coded keeps its own codons; only the one the next junction takes is written.
    """
    whole = _residues(synthesised, head, tail)
    first = len(head.wild_type) if head is not None else 0
    wanted = synthesised[first : first + whole]
    if given is not None:
        bases = _kept(name, position, given, first, wanted)
    else:
        bases = reverse_translate(wanted, host=design.host) if whole else ""
    if tail is not None and donated:
        codon = _junction_codon(
            design, name, position, synthesised[first + whole], following[: (3 - donated) % 3]
        )
        bases += codon[:donated]
    if not bases:
        raise ValueError(
            f"part {name!r} at position {position!r} keeps no coding bases of its own: the "
            f"junctions either side spell all {len(synthesised)} of its amino acids"
        )
    return bases


def _kept(name: str, position: str, given: str, first: int, wanted: str) -> str:
    """Return a part's own codons out of the coding sequence it came coded in, checked against it.

    Raises
    ------
    ValueError
        If those codons do not spell what the standard spells there.
    """
    bases = given[3 * first : 3 * (first + len(wanted))]
    spelled = translate(bases) if bases else ""
    if spelled != wanted:
        raise ValueError(
            f"part {name!r} at position {position!r} came coded as {spelled!r} where the standard "
            f"spells {wanted!r}: the coding sequence and the part list disagree"
        )
    return bases


def _junction_codon(design: _Design, name: str, position: str, residue: str, suffix: str) -> str:
    """Return the codon this host spells `residue` with most often, of those ending in `suffix`."""
    every = design.table.synonymous(reverse_translate(residue, host=design.host))
    found = next((codon for codon in every if codon.endswith(suffix)), None)
    if found is None:
        raise ValueError(
            f"part {name!r} at position {position!r} ends on {residue}, which no codon spells "
            f"ending in {suffix!r}: design the standard over these same part lists"
        )
    return found


def _check_charged(
    design: _Design,
    index: int,
    name: str,
    position: str,
    tail: Terminus | None,
    donated: int,
) -> None:
    """Refuse a standard that charges this part no residue where its junction must take one."""
    terminal = index == len(design.positions) - 1
    if donated and not terminal and tail is None:
        raise ValueError(
            f"the standard charges part {name!r} at position {position!r} nothing at its 3' end, "
            "where this method's junction takes a residue: design it over these same part lists"
        )


def _record(name: str, block: str, span: Segment, whole: int) -> SequenceRecord:
    """Return the block, the codons a synonymous change may move annotated as a coding sequence.

    The bases a junction takes are left outside it, so domestication cannot move an overhang.
    """
    features = (
        (Feature(name, "CDS", (Segment(span.start, span.start + whole),), strand=Strand.FORWARD),)
        if whole
        else ()
    )
    return SequenceRecord(block, name=name, features=features)


def _check_sites(
    design: _Design,
    record: SequenceRecord,
    name: str,
    position: str,
    regions: Sequence[str],
    at: Sequence[int],
) -> None:
    """Refuse a block spelling a site anywhere but where the method's stuffers put one.

    The stuffers are searched on their own and their hits moved to where the block puts them, so
    a site the coding bases, the barcode or a junction between regions spells is the difference.
    """
    expected = {
        (site.enzyme.name, at[which] + site.start, int(site.strand))
        for which in (0, 2, 4)
        for site in find_sites(SequenceRecord(regions[which]), design.enzymes)
    }
    found = {
        (site.enzyme.name, site.start, int(site.strand)): site
        for site in find_sites(record, design.enzymes)
    }
    if strange := sorted(set(found) - expected):
        _refuse(name, position, found[strange[0]], at)
    if missing := sorted(expected - set(found)):
        enzyme, start, _ = missing[0]
        raise ValueError(
            f"part {name!r} at position {position!r} lost the {enzyme} site its stuffer puts at "
            f"{start}: the block cannot be cut as the method says"
        )


def _refuse(name: str, position: str, site: CutSite, at: Sequence[int]) -> NoReturn:
    """Name the part, the site and the region it fell in, and say which kind of refusal it is."""
    coding = at[1] <= site.start and site.end <= at[2]
    where = (
        "its coding sequence"
        if coding
        else "its barcode"
        if at[3] <= site.start and site.end <= at[4]
        else "a junction between the regions of its block"
    )
    strand = "forward" if site.strand == Strand.FORWARD else "reverse"
    message = (
        f"part {name!r} at position {position!r}: {site.enzyme.name} reads a site at "
        f"{site.start} on the {strand} strand, in {where}, where the method expects none"
    )
    raise SiteNotRemovableError(message) if coding else ValueError(message)
