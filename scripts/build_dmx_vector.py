#!/usr/bin/env python3
"""Build the iGGA destination vector, the default DMX entry vector and its orderable region.

    pixi run python scripts/build_dmx_vector.py [--from PATH] [--marker-from PATH] [--out PATH]
        [--entry-out PATH] [--region-out PATH]

Three records, one parent. A round's **destination vector** is the stuffer-carrying rebuild of
DMX0001, which `rebuild` makes in five steps. A validated part is held on a **DMX entry
vector**, which is a shape and not one molecule: `entry_vector` writes the default by putting two
blunt sites into the same parent and changing nothing else, and `entry_region` cuts out the span
that makes any plasmid one, which is what a lab orders. The lab builds both by the steps
`docs/research/synthesis-and-assembly.md` lists under *Lab resources*. Those steps are this
script, so each record ships as a measurement of the parent rather than as a sequence someone
typed: `docs/research/dmx-destination.md` records what each one does and why, and every number
the script prints is reproduced from the parent on each run.

The parent and the plasmid the marker comes out of ship as GenBank in `tests/data/`, converted
from the depositors' own SnapGene maps: a file a shipped record is built from is an input, not
a reference document. The script never reaches the network.

A DNA sequence carries no licence. The parent is deposited and the rebuild is the lab's own
molecule, which is why it ships: #287 settled the same question for the ccdB cassette.
"""

from __future__ import annotations

import argparse
import dataclasses
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from mbio.edits import insert, replace
from mbio.enzymes import Enzyme, get_enzyme
from mbio.io import read_record
from mbio.primers.placement import find_binding_sites
from mbio.sequence import Feature, Segment, SequenceRecord, Strand, reverse_complement
from mbio.sites import CutSite, domesticate, find_sites
from synbio.igga.gate import WELL_PRIMERS
from synbio.igga.method import IGGA
from synbio.igga.vector import destination_vector, released_cargo, round_cassette

REPO = Path(__file__).resolve().parents[1]

#: DMX0001, Addgene 247434, the depositor's own map. 5,839 bp circular.
PARENT = REPO / "tests/data/dmx0001.gb"

#: pCR-Blunt II-TOPO, the Zero Blunt TOPO carrier, where the marker that goes in comes from.
MARKER_SOURCE = REPO / "tests/data/pcr-blunt-ii-topo.gb"

#: The marker the rebuild takes out, the coding sequence the source map draws it in place of,
#: and what the result calls that one. `mbio.bench.phenotype.SELECTION` reads the last
#: and names kanamycin for it, which is what a round then plates on.
MARKER_OUT = "AmpR"
MARKER_SOURCE_FEATURE = "NeoR/KanR"
MARKER_IN = "KanR"

#: Where the rebuilt record goes: the destination the worked example is planned against.
OUT = REPO / "docs/examples/ap1-library/vector.gb"

#: Where the entry vector goes: the backbone a validated part is held on.
ENTRY_OUT = REPO / "docs/examples/ap1-library/entry-vector.gb"

#: Where the orderable entry region goes: the span that makes a plasmid a DMX entry vector.
REGION_OUT = REPO / "docs/examples/ap1-library/entry-region.gb"

NAME = "DMX-iGGA"
DESCRIPTION = (
    "iGGA destination rebuilt from DMX0001 (Addgene 247434): the method's internal stuffer "
    "where the parent's cassette was, PmeI outboard of each BsaI site, KanR where the parent's "
    "AmpR was, and no BbsI left in the backbone. Built by scripts/build_dmx_vector.py"
)

ENTRY_NAME = "DMX-entry"
ENTRY_DESCRIPTION = (
    "DMX entry vector, one instance of the specification and not the only molecule the method "
    "takes: the DMX entry region of DMX0001 (Addgene 247434), with one PmeI site ahead of the "
    "ribosome binding site and one past the 6xHis tag, on a BbsI-free KanR backbone. The marker is free "
    "and this one shares the destination's. Built by scripts/build_dmx_vector.py"
)

REGION_NAME = "DMX-entry-region"

#: What the two overhangs are called where the region draws them, so a map names the pair a
#: cargo arrives and leaves on rather than leaving a reader to count bases.
ENTRY_OVERHANG_NAME = "entry overhang"
SCAR_OVERHANG_NAME = "cloning scar"

REGION_DESCRIPTION = (
    "The DMX entry region: the span that makes a plasmid a DMX entry vector, as a lab orders it. "
    "Everything both well primers read, whole, and so wider than the two blunt sites: it carries "
    "the promoter that transcribes the counter-selection, both blunt sites, and the two windows "
    "the primers that read a well anneal to. A backbone supplies none of those, and a region "
    "ordered without them builds a vector whose ccdB is never transcribed and whose blunt sites "
    "nothing can judge. Order this span, not a shorter reading of it: between the blunt cuts it "
    "is 8 bases shorter and between the blunt sites 16, and a plasmid built from either carries "
    "no blunt site at all. The entry vector uses a "
    "BbsI-free backbone. This region is not the 378-base entry cassette "
    "synbio.igga.vector.entry_cassette composes, which carries no leader, start codon, ribosome "
    "binding site or tag and is not a thing to order. Two overlaps make it fragile to edit: the "
    "stop codon's last base is the first base of the 3' PmeI site, and the 3' BsaI site covers "
    "the 6xHis tag's first base. The start codon reads in frame into ccdB; it does not read in "
    "frame into the 6xHis tag, which the length of whatever cargo goes in decides. Built by "
    "scripts/build_dmx_vector.py"
)

#: Every enzyme the method names. No step may spell a new site of one of these.
#:
#: The marker swap removes the parent's third BsaI site. The release check can accept that site
#: in an AmpR vector if the BsaI digest still frees the cargo intact.
METHOD = tuple(get_enzyme(name) for name in ("BsaI", "BsmBI", "BbsI", "PaqCI", "PmeI", "SrfI"))

#: What else an inserted blunt site could spell: SmaI reads the inner six bases of SrfI's site,
#: so a step that leaves SrfI alone can still hand a lab a blunt cutter it did not ask for.
SHADOWED = get_enzyme("SmaI")

#: How far upstream of the ribosome binding site the entry vector's 5' blunt site goes: the
#: middle of the 14-base spacer the parent leaves between its lac operator and that site. It is
#: not an offset from the cassette, because the start codon ahead of the cassette reads ccdB in
#: frame and must keep the binding site's own spacing.
BLUNT_BEFORE = 7

#: Where the destination's 5' blunt site goes, as an offset from the cassette it gives up. That
#: record keeps no ccdB, so nothing downstream of its start codon is read.
CASSETTE_BLUNT_BEFORE = 12

#: Where either record's 3' blunt site goes, as an offset from the cassette: past the 6xHis tag
#: and over the stop codon, which the insertion respells rather than removing. iGGA asks for
#: one PmeI site between each BsaI cut and the primer that reads a well, and no more — DMX cuts
#: none of them, and this script is the one place a DMX plasmid is built to another method's ask.
#: `gate.check_entry_vector` computes those windows off the entry vector and judges the result,
#: which is what holds these offsets honest; section 3 of the research note says why these.
BLUNT_AFTER = 33

#: What a blunt chopper's site is spelled as when one is put in.
PMEI_SITE = "GTTTAAAC"

#: How many blunt sites either record carries, and so what the entry region runs between: the
#: method asks for one outboard of each of the two cuts that release a part.
BLUNT_SITES = 2


@dataclass(frozen=True)
class Change:
    """One base this script changed outside a coding sequence, and what it took away."""

    position: int
    before: str
    after: str
    enzyme: str


def rebuild(
    parent: SequenceRecord, marker_source: SequenceRecord
) -> tuple[SequenceRecord, list[Change]]:
    """Return the rebuilt destination, and every base changed outside a coding sequence.

    Five steps, in order. The parent's cassette is read off a digest and replaced by the method's
    internal stuffer, so a round opens the result on the overhangs its parts carry. A blunt site
    then goes outboard of each releasing cut. The marker is swapped for `marker_source`'s. What
    is left of the method's enzymes in the backbone goes last, synonymously where a coding
    sequence spells it and by one stated base where none does.
    """
    span = released_cargo(parent)
    if span is None:
        raise ValueError(
            f"{parent.name or 'the parent'} gives up no piece on {IGGA.entry_overhang} and "
            f"{IGGA.scar_overhang}: this is not the DMX parent the rebuild starts from"
        )
    record, _ = replace(parent, span.start, span.end, round_cassette().bases)
    stuffer = _cassette(record)
    record, _ = insert(record, stuffer.start - CASSETTE_BLUNT_BEFORE, PMEI_SITE)
    stuffer = _cassette(record)
    record, _ = insert(record, stuffer.end + BLUNT_AFTER, PMEI_SITE)
    record = _marked(record, marker_source)
    record, changes = _domesticated(record, (get_enzyme("BbsI"), get_enzyme("BsaI")))
    return _annotated(record), changes


def entry_vector(parent: SequenceRecord, marker_source: SequenceRecord) -> SequenceRecord:
    """Return a DMX entry vector: the method's entry cassette on a kanamycin backbone.

    A validated part is held here, and a round releases it with the external enzyme and this
    record's two blunt sites. The parent already spells the cassette's inner three quarters —
    the releasing pair outboard of an entry pair facing inward around ccdB — so the build is the
    marker and the two blunt sites: one in the spacer ahead of the ribosome binding site, one
    past the 6xHis tag. The stock uses the same BbsI-free backbone as the destination.

    This is the default instance and not the only molecule that passes. What the method requires
    is checked by `synbio.igga.gate.check_entry_vector`. A lab can choose its backbone, marker
    and length. The marker swap removes the third BsaI site along with the parent's `AmpR`.

    Raises
    ------
    ValueError
        If the parent is not one a cargo can enter, or if the result does not carry the shape.
    """
    _check_parent(parent)
    record = _marked(parent, marker_source)
    binding = _one_binding_site(record)
    record, _ = insert(record, binding.segments[0].start - BLUNT_BEFORE, PMEI_SITE)
    record, _ = insert(record, _cassette(record).end + BLUNT_AFTER, PMEI_SITE)
    record, _ = _domesticated(record, (get_enzyme("BbsI"),))
    _check_entry(record)
    return _annotated_entry(record)


def _check_parent(parent: SequenceRecord) -> None:
    """Refuse a parent that is not one the entry cassette can be read off.

    Three things the build takes rather than makes: a cassette the external enzyme gives up,
    no blunt site outside it, and the marker the swap replaces.

    Raises
    ------
    ValueError
        Naming the first of the three that does not hold.
    """
    named = parent.name or "the parent"
    cassette = released_cargo(parent)
    if cassette is None:
        raise ValueError(
            f"{named} gives up no piece on {IGGA.entry_overhang} and {IGGA.scar_overhang}: this "
            "is not the DMX parent a cargo enters"
        )
    blunt = find_sites(parent, (*IGGA.blunt_for_the_destination, get_enzyme("PmeI"), SHADOWED))
    outside = [one for one in blunt if not parent.covers(cassette, one.span)]
    if outside:
        where = ", ".join(f"{one.enzyme.name} at {one.start}" for one in outside)
        raise ValueError(
            f"{named} already reads a blunt site outside the cassette it gives up: {where}. The "
            "entry vector puts PmeI in and takes nothing out"
        )
    _one_cds(parent, MARKER_OUT)


def _one_binding_site(record: SequenceRecord) -> Feature:
    """Return the record's one ribosome binding site, which the 5' blunt site goes ahead of."""
    found = [one for one in record.features if one.type == "RBS"]
    if len(found) != 1:
        raise ValueError(
            f"{record.name or 'the record'} annotates {len(found)} ribosome binding sites, and "
            "the entry vector's 5' blunt site goes in the spacer ahead of exactly one"
        )
    return found[0]


def _check_entry(record: SequenceRecord) -> None:
    """Refuse a result the method would not take as an entry vector, on shape and not on bases.

    The principles `gate.check_entry_vector` holds a record to, read here so the script
    never writes one the pipeline would turn away, and one more the gate has no reason to make: no
    blunt chopper may read the backbone this record keeps, because a round throws that backbone
    away and the chopper is what stops it ligating back.

    Raises
    ------
    ValueError
        Naming the principle that failed, in `check_entry_vector`'s own words.
    """
    from synbio.igga.gate import check_entry_vector

    failed = [
        one.check
        for one in check_entry_vector(record, scheme=IGGA, where=ENTRY_NAME)
        if one.status == "fail"
    ]
    if failed:
        raise ValueError("; ".join(one.detail for one in failed))
    chopper = find_sites(record, (*IGGA.blunt_for_the_destination, SHADOWED))
    cassette = _cassette(record)
    stray = [one for one in chopper if not record.covers(cassette, one.span)]
    if stray:
        where = ", ".join(f"{one.enzyme.name} at {one.start}" for one in stray)
        raise ValueError(
            f"{ENTRY_NAME} reads a blunt chopper outside the cassette it gives up: {where}. The "
            "backbone a round throws away must carry none"
        )


def entry_region(vector: SequenceRecord) -> SequenceRecord:
    """Return the span that makes a plasmid a DMX entry vector, as a lab orders it.

    One blunt site's first base through the other's last, both whole. A vendor returns what it is
    sent, and a digest fragment is cut inside each site, so the span between the cuts would build
    a plasmid with no blunt site in it at all -- which is the one principle a backbone cannot
    supply. The two shorter readings are in the description, named so nobody orders one by
    mistake.

    Every element inside is drawn, the vector having drawn it: both blunt sites, the releasing
    and the entry pairs, the two overhangs their cuts leave, the binding site, the start codon,
    the leader the parent left unannotated, the counter-selection and its own blunt site, the tag
    and the stop. The region is linear, being DNA to order rather than a molecule.

    Raises
    ------
    ValueError
        If `vector` does not read exactly two blunt sites, which is what the span runs between.
    """
    start, end = _region_span(vector)
    drawn: list[Feature] = []
    for one in vector.features:
        held = [
            Segment(segment.start - start, segment.end - start)
            for segment in one.segments
            if start <= segment.start and segment.end <= end
        ]
        if len(held) == len(one.segments) and held:
            drawn.append(dataclasses.replace(one, segments=tuple(held)))
    return SequenceRecord(
        vector.bases(start, end),
        topology="linear",
        name=REGION_NAME,
        features=tuple(drawn),
        notes={"Description": REGION_DESCRIPTION},
    )


def _region_span(
    vector: SequenceRecord, annealing: Sequence[str] = WELL_PRIMERS
) -> tuple[int, int]:
    """Return the entry region's span on `vector`: everything both well primers read, whole.

    Not the two blunt sites, which is what this ran between until issue #709. Three things the
    method needs sit outside that narrower reading and no backbone has to supply them: the
    promoter that transcribes the counter-selection, and the two windows the primers that read
    a well anneal to. A region ordered without them builds a vector whose ccdB is never
    transcribed and whose blunt sites `gate.check_entry_vector` cannot judge.

    A boundary that falls inside a drawn feature moves out to that feature's own end, so the
    span never hands a vendor half of one. That is what carries the terminator past the reverse
    primer's footprint.

    Raises
    ------
    ValueError
        If either primer does not bind exactly once, if the span would cross the record's
        origin, or if the two blunt sites do not both fall inside it.
    """
    edges: list[tuple[int, int]] = []
    for region in annealing:
        sites = find_binding_sites(region, vector)
        if len(sites) != 1:
            raise ValueError(
                f"a primer that reads a well binds {vector.name or 'this vector'} in "
                f"{len(sites)} place(s), where the entry region runs between one binding of each"
            )
        edges.append((sites[0].start, sites[0].end))
    start, end = min(one[0] for one in edges), max(one[1] for one in edges)
    if start >= end:
        raise ValueError(
            f"the well primers read {vector.name or 'this vector'} across its origin, which the "
            "entry region is not written to span"
        )
    for one in vector.features:
        for segment in one.segments:
            if segment.start < start < segment.end:
                start = segment.start
            if segment.start < end < segment.end:
                end = segment.end
    blunt = find_sites(vector, get_enzyme("PmeI"))
    inside = [one for one in blunt if start <= one.start and one.end <= end]
    if len(inside) != BLUNT_SITES:
        raise ValueError(
            f"{vector.name or 'this vector'} reads {len(inside)} PmeI site(s) inside the entry "
            f"region and {len(blunt)} in all, where the region carries {BLUNT_SITES}"
        )
    return start, end


def _elements(vector: SequenceRecord, start: int, end: int) -> tuple[Feature, ...]:
    """Draw what the parent's own map leaves undrawn inside the region, in `vector`'s coordinates.

    The sites of every enzyme that acts on the molecule, each overhang their cuts leave, the
    start codon reading into the counter-selection, the leader between the entry site and it,
    and the stop past the tag. A site is drawn whole even where it overlaps a coding sequence, so
    the two overlaps the description names are visible on a map rather than only written down.
    """
    made: list[Feature] = []
    for enzyme in (get_enzyme("BsaI"), get_enzyme("BsmBI"), get_enzyme("SrfI")):
        for site in find_sites(vector, enzyme):
            if start <= site.start and site.end <= end:
                made.append(
                    Feature(
                        enzyme.name,
                        "protein_bind",
                        (Segment(site.start, site.end),),
                        strand=site.strand,
                    )
                )
    cassette = released_cargo(vector)
    if cassette is None:
        raise ValueError(f"{vector.name or 'this vector'} frees no cargo span to draw")
    for name, at in (
        (ENTRY_OVERHANG_NAME, cassette.start),
        (SCAR_OVERHANG_NAME, cassette.end),
    ):
        made.append(
            Feature(
                name,
                "misc_feature",
                (Segment(at, at + len(IGGA.entry_overhang)),),
            )
        )
    opening = vector.sequence.index("ATG", _one_binding_site(vector).segments[0].end)
    ccdb = _one_cds(vector, "ccdB").segments[0]
    inside = [one for one in find_sites(vector, get_enzyme("PmeI")) if start <= one.start < end]
    closing = max(one.start for one in inside)
    made.extend(
        (
            Feature(
                "start codon",
                "misc_feature",
                (Segment(opening, opening + 3),),
            ),
            Feature(
                "ccdB leader",
                "misc_feature",
                (Segment(_first_entry_site(vector).end, ccdb.start),),
            ),
            Feature(
                "stop codon",
                "misc_feature",
                # Anchored to the 3' blunt site, whose first base is the stop's last, and not to
                # the region's own end: the region runs past that site rather than ending on it.
                (Segment(closing - 2, closing + 1),),
            ),
        )
    )
    return tuple(made)


def _first_entry_site(vector: SequenceRecord) -> CutSite:
    """Return the 5' of the two sites a cargo enters by, which the leader runs from."""
    return min(find_sites(vector, IGGA.entry), key=lambda one: one.start)


def _annotated_entry(record: SequenceRecord) -> SequenceRecord:
    """Name the entry vector and draw the two blunt sites and every element between them.

    What the parent's own map draws stays. On top of it go the blunt sites the build put in and
    the elements `_elements` reads off the region: the releasing and entry pairs, the two
    overhangs their cuts leave, the start codon, the leader into the counter-selection and the
    stop. `entry_region` then carries all of it into the span a lab orders, so a map of the
    plasmid and a map of the region name the same things.
    """
    sites = tuple(
        Feature("PmeI", "protein_bind", (one.span,))
        for one in find_sites(record, get_enzyme("PmeI"))
    )
    return SequenceRecord(
        record.sequence,
        topology=record.topology,
        name=ENTRY_NAME,
        features=(*record.features, *sites, *_elements(record, *_region_span(record))),
        primers=record.primers,
        notes={"Description": ENTRY_DESCRIPTION},
    )


def _marked(record: SequenceRecord, source: SequenceRecord) -> SequenceRecord:
    """Put `source`'s kanamycin marker where the parent's own marker was.

    The coding sequence alone moves. The promoter driving it and the ribosome binding site
    inside it stay where the parent put them, so both ends of the swap are a boundary one of
    the two maps already draws and the new start codon keeps the old one's spacing. Departure
    D11 forces the swap: the final transfer moves cargo into an AmpR or CarbR working vector,
    and the two must not share a marker.
    """
    out = _one_cds(record, MARKER_OUT)
    into = _one_cds(source, MARKER_SOURCE_FEATURE)
    coding = source.extract(into)
    if out.strand == Strand.REVERSE:
        coding = reverse_complement(coding)
    start = min(segment.start for segment in out.segments)
    swapped, _ = replace(record, start, max(segment.end for segment in out.segments), coding)
    marker = Feature(MARKER_IN, "CDS", (Segment(start, start + len(coding)),), strand=out.strand)
    return dataclasses.replace(
        swapped, features=(*(_renamed(one) for one in swapped.features), marker)
    )


def _one_cds(record: SequenceRecord, name: str) -> Feature:
    """Return the record's one coding sequence of this name, refusing any other count."""
    found = [one for one in record.features if one.name == name and one.type == "CDS"]
    if len(found) != 1:
        raise ValueError(
            f"{record.name or 'the record'} annotates {len(found)} coding sequences named "
            f"{name}, and the swap needs exactly one"
        )
    return found[0]


def _renamed(feature: Feature) -> Feature:
    """Rename what drove the marker that left, because it now drives the one that arrived."""
    if feature.name != f"{MARKER_OUT} promoter":
        return feature
    return dataclasses.replace(feature, name=f"{MARKER_IN} promoter")


def _cassette(record: SequenceRecord) -> Segment:
    """Where the piece the external enzyme releases lies now, read off a digest after each edit.

    That is the cargo site, which the blunt sites go outboard of. It is four bases longer than
    the stuffer a round gives up, the cloning scar being released with it and excised without.
    """
    found = released_cargo(record)
    if found is None:  # pragma: no cover - the step before this one put it there
        raise ValueError("the rebuilt record gives up no cassette, so nothing locates the edits")
    return found


def _excised(record: SequenceRecord) -> Segment:
    """Where the piece a round gives up lies: what the internal enzyme takes out, and no more."""
    return destination_vector(record, IGGA).stuffer


def _domesticated(
    record: SequenceRecord, enzymes: tuple[Enzyme, ...]
) -> tuple[SequenceRecord, list[Change]]:
    """Take the given enzymes out of the backbone, leaving the cassette's own sites alone.

    A site inside a coding sequence goes by a synonymous codon, which is `mbio.sites`'
    own rule. A site in no coding sequence is one that rule leaves, because changing it changes
    what the record spells; here it is in backbone nothing annotates, so this script changes one
    base and says which.
    """
    changes: list[Change] = []
    for enzyme in enzymes:
        record, _ = domesticate(record, (enzyme,), avoid=METHOD)
        for site in _strayed(record, enzyme):
            record, change = _one_base(record, site)
            changes.append(change)
    return record, changes


def _strayed(record: SequenceRecord, enzyme: Enzyme) -> tuple[CutSite, ...]:
    """Return the sites of `enzyme` the cassette is not read from: the ones cutting the backbone.

    A site that excises the cassette reads from within the piece, as the internal enzyme's two
    do, or from just outboard of it, as the releasing enzyme's two do. Either way it lies no
    further off than the enzyme's own cut reaches, which is what tells it from a stray.
    """
    cassette = _cassette(record)
    reach = enzyme.bottom_cut + len(enzyme.site)
    return tuple(
        site
        for site in find_sites(record, enzyme)
        if not cassette.start - reach <= site.span.start <= cassette.end + reach
    )


def _one_base(record: SequenceRecord, site: CutSite) -> tuple[SequenceRecord, Change]:
    """Change the first base of `site` that takes it away and spells no new method site.

    Read left to right over the site and A, C, G, T in turn, so the same parent gives the same
    record. A change is refused rather than guessed at where none of the twenty-odd candidates
    leaves the record free.
    """
    before = len(find_sites(record, METHOD))
    at = site.span.start % len(record)
    for offset in range(len(site.enzyme.site)):
        position = (at + offset) % len(record)
        was = record.sequence[position]
        for base in "ACGT":
            if base == was:
                continue
            tried, _ = replace(record, position, position + 1, base)
            if len(find_sites(tried, METHOD)) == before - 1:
                return tried, Change(position, was, base, site.enzyme.name)
    raise ValueError(
        f"no single base takes the {site.enzyme.name} site at {site.start} away without "
        "spelling another of this method's sites: this one needs a decision, not a script"
    )


def _annotated(record: SequenceRecord) -> SequenceRecord:
    """Name the record and annotate what the rebuild put in: the cassette and the blunt sites.

    The stuffer is drawn over what the internal enzyme excises, which is the convention
    `synbio.igga.rounds` draws every later one by: a round then leaves none of it behind.
    """
    features = [
        *record.features,
        Feature("internal stuffer", "misc_feature", (_excised(record),)),
        *(
            Feature("PmeI", "protein_bind", (site.span,))
            for site in find_sites(record, get_enzyme("PmeI"))
        ),
    ]
    return SequenceRecord(
        record.sequence,
        topology=record.topology,
        name=NAME,
        features=tuple(features),
        primers=record.primers,
        notes={"Description": DESCRIPTION},
    )


def write_genbank(record: SequenceRecord, path: Path) -> None:
    """Write `record` as GenBank, carrying its features, their colours and its topology.

    A feature's colour goes out as SnapGene's own one-line ``color:`` note, which `mbio.io`
    reads back. A segment's name is dropped, and each one is named on stderr as it goes: GenBank
    spells a segment name only in the note whose meaning is in its line breaks, and Biopython's
    writer wraps a qualifier at a fixed width instead of honouring them. A trailing full stop is
    taken off the description, because Biopython terminates the ``DEFINITION`` line with its own.

    Imported here and not at module scope so that importing this script costs nothing.
    """
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    length = len(record)
    made: list[SeqFeature] = []
    for feature in record.features:
        for segment in feature.segments:
            if segment.name:
                print(
                    f"{path}: {feature.name} loses the name of its segment "
                    f"{segment.start}-{segment.end}, {segment.name!r}",
                    file=sys.stderr,
                )
        strand = int(feature.strand) or None
        parts = [
            SimpleLocation(start, end, strand=strand)
            for segment in feature.segments
            for start, end in _wrapped(segment, length)
        ]
        # Biopython lists a join's parts in the order the feature reads, which the reader undoes.
        if strand == -1:
            parts.reverse()
        location = parts[0] if len(parts) == 1 else CompoundLocation(parts)
        qualifiers: dict[str, list[str]] = {"label": [feature.name]}
        if feature.color:
            qualifiers["note"] = [f"color: {feature.color}"]
        made.append(SeqFeature(location, type=feature.type, qualifiers=qualifiers))
    written = SeqRecord(
        Seq(record.sequence),
        id=record.name,
        name=record.name,
        description=record.notes.get("Description", "").removesuffix("."),
        features=made,
        annotations={"molecule_type": "DNA", "topology": record.topology},
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        from Bio import SeqIO

        SeqIO.write(written, handle, "genbank")


def _wrapped(segment: Segment, length: int) -> list[tuple[int, int]]:
    """Cut a span running past the origin into the one or two GenBank can spell."""
    start, end = segment.start % length, segment.end
    if end - start <= length - start:
        return [(start, start + (end - segment.start))]
    return [(start, length), (0, end - length)]


def _check_written(record: SequenceRecord, path: Path) -> None:
    """Refuse to leave behind a file that reads back as a different record.

    The rebuild is only worth what the file carries, and a feature's segments and colour survive
    a GenBank round trip only where they were written as the reader expects. The strand is not
    compared: GenBank cannot spell a feature belonging to neither strand, so one reads back
    forward.

    Raises
    ------
    ValueError
        Naming the first thing that came back differently.
    """
    again = read_record(path)

    def spelled(
        one: SequenceRecord,
    ) -> list[tuple[str, str, str | None, tuple[tuple[int, int], ...]]]:
        return [
            (
                held.name,
                held.type,
                held.color,
                tuple((int(s.start), int(s.end)) for s in held.segments),
            )
            for held in one.features
        ]

    was, now = spelled(record), spelled(again)
    for left, right in zip(was, now, strict=False):
        if left != right:
            raise ValueError(f"{path} reads back {right} where the rebuild made {left}")
    if (again.sequence, again.topology, len(was)) != (record.sequence, record.topology, len(now)):
        raise ValueError(f"{path} does not read back as the record the rebuild made")


def main(argv: list[str] | None = None) -> int:
    """Build both records and write them, printing what each result measures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from", dest="source", type=Path, default=PARENT, help="the parent")
    parser.add_argument(
        "--marker-from", type=Path, default=MARKER_SOURCE, help="where the marker comes from"
    )
    parser.add_argument("--out", type=Path, default=OUT, help="where the destination goes")
    parser.add_argument(
        "--entry-out", type=Path, default=ENTRY_OUT, help="where the entry vector goes"
    )
    parser.add_argument(
        "--region-out", type=Path, default=REGION_OUT, help="where the entry region goes"
    )
    args = parser.parse_args(argv)
    missing = [path for path in (args.source, args.marker_from) if not path.exists()]
    if missing:
        for path in missing:
            print(
                f"{path} is not here. The parent and the marker's source ship in tests/data/; "
                "docs/research/synthesis-and-assembly.md says where each one came from.",
                file=sys.stderr,
            )
        return 1
    parent = read_record(args.source)
    record, changes = rebuild(parent, read_record(args.marker_from))
    write_genbank(record, args.out)
    _check_written(record, args.out)
    _report(record, args.out)
    marker = _one_cds(record, MARKER_IN)
    at = marker.segments[0]
    print(f"  marker {marker.name} {at.start}-{at.end} {marker.strand.name.lower()}")
    for change in changes:
        print(f"  {change.enzyme} at {change.position}: {change.before} -> {change.after}")
    entry = entry_vector(parent, read_record(args.marker_from))
    write_genbank(entry, args.entry_out)
    _check_written(entry, args.entry_out)
    _report(entry, args.entry_out)
    region = entry_region(entry)
    write_genbank(region, args.region_out)
    _check_written(region, args.region_out)
    _report(region, args.region_out)
    return 0


def _report(record: SequenceRecord, path: Path) -> None:
    """Print what one finished record measures: its length, its sites and its cassette."""
    print(f"{path}: {record.name}, {len(record)} bp {record.topology}")
    for enzyme in METHOD:
        found = find_sites(record, enzyme)
        where = ", ".join(f"{one.start} {one.strand.name[0]}" for one in found)
        print(f"  {enzyme.name:6} {len(found)}  {where}")
    print(f"  cassette {_cassette(record)}")


if __name__ == "__main__":
    raise SystemExit(main())
