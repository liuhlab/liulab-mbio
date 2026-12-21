"""The method's gate: which predicate, with which parameters, on which molecule.

Every rule here is one of `mbio`'s predicates called with this method's own parameters,
and every message is in the method's words. The gate reads a reaction -- the molecules in one
tube, each in its role, and the enzymes acting there -- so it is blind to how a design was
reached and says which tube a failure belongs to. A design an agent composed and one
`plan_igga` wrote are judged the same way.

A `Judgement` carries the `mbio.checks.Check` and the findings behind it, each a domain
object mbio already returns, so a failure can be drawn on the record it occurred in. A failing
check names what is wrong and need not name a remedy.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from mbio.barcodes import check_barcodes, separation
from mbio.bench.pools import Oligo, gc_check
from mbio.bench.pools import Pool as OligoPool
from mbio.bench.steps import listed
from mbio.checks import STATUSES, Check, Status, counted, worst_of
from mbio.enzymes import Enzyme
from mbio.ligase import LigaseProfile
from mbio.overhangs import fidelity, on_target
from mbio.primers.placement import find_binding_sites
from mbio.primers.specificity import Amplicon, Specificity, check_specificity, pair_amplicons
from mbio.reaction import Pool, Reaction, Role
from mbio.sequence import (
    Segment,
    SequenceRecord,
    Strand,
    position_text,
    reverse_complement,
    span_text,
)
from mbio.sites import CutSite, Fragment, find_sites, released
from mbio.translate import stop_codons
from synbio import dmx
from synbio.igga.bench import choppers
from synbio.igga.cargo import Batch
from synbio.igga.method import IGGA, Scheme
from synbio.igga.parts import barcode_rules
from synbio.igga.project import Build
from synbio.igga.stages import LIGASE, LIGASE_BUFFER
from synbio.igga.vector import destination_vector, entry_cassette, released_cargo

#: What stands behind a check: a domain object `mbio` already returns, so `plot` can draw
#: a failure on the record it occurred in. No finding type of its own.
type Finding = CutSite | Segment

#: In how many places a molecule whose backbone the round keeps is cut: a destination gives up
#: its stuffer and keeps everything else, so a third cut splits what has to receive the part. A
#: donor's backbone is the piece its tube throws away, so a count says nothing about one and
#: `_cutting` reads what the digest frees instead.
CUTS = 2

#: What a measured fidelity score does not say on its own. Every matrix the package ships was
#: read on T4 ligase, cycled with the Type IIS enzyme present, where this round ligates with
#: another ligase and does not cycle. `docs/research/ligation-fidelity.md` holds the comparison.
ANOTHER_LIGASE = (
    f", a T4 ligase measurement cycled with the enzyme present; this round ligates with "
    f"{LIGASE.name} in {LIGASE_BUFFER.name}"
)

#: What the primers that read a well anneal to, 5' to 3'. LevSeq publishes them and they bind
#: the DMX vector unchanged, so a design holds them rather than choosing them:
#: ``docs/research/route-b-index-primers.md``.
WELL_PRIMERS: tuple[str, ...] = (
    "ATCTCGATCCCGCGAAATTAATACGACTCAC",
    "GCCCCAAGGGGTTATGCTAGTTATTGCTC",
)

#: What one read-back reaction is judged on: the product it must make and the ones it must not.
#: One name for both routes and for both halves of the judgement, because a read-back tube is
#: there for one product, and a tube making none and a tube making two fail the same question:
#: ``docs/adr/0035-a-read-back-product-is-predicted-on-the-molecule-the-well-holds.md``. The
#: reactions are DMX's, so the name is read off DMX rather than restated here.
READBACK = dmx.READBACK


@dataclass(frozen=True, slots=True)
class Judgement:
    """One check, the molecule it judged, and the findings behind it.

    Parameters
    ----------
    check
        The verdict and the value it judged.
    where
        What was judged, in the method's words: a cargo, a destination, one tube.
    findings
        What mbio returned where the gate looked, empty where a check found nothing to point at.
    """

    check: Check
    where: str
    findings: tuple[Finding, ...] = ()

    @property
    def name(self) -> str:
        """What was measured."""
        return self.check.name

    @property
    def status(self) -> Status | None:
        """The verdict, or ``None`` where no threshold judges it."""
        return self.check.status


@dataclass(frozen=True, slots=True)
class Verdict:
    """What the gate hands back: its judgements, and the worst verdict among them.

    Parameters
    ----------
    judgements
        One per check made, in the order the gate made them.
    """

    judgements: Sequence[Judgement]

    def __post_init__(self) -> None:
        """Fix the order the judgements were made in."""
        object.__setattr__(self, "judgements", tuple(self.judgements))

    @property
    def checks(self) -> tuple[Check, ...]:
        """Every check, for a protocol to print."""
        return tuple(one.check for one in self.judgements)

    @property
    def findings(self) -> tuple[Finding, ...]:
        """Every finding behind those checks, for a map to draw."""
        return tuple(finding for one in self.judgements for finding in one.findings)

    @property
    def status(self) -> Status:
        """The worst verdict any check carries."""
        return worst_of(self.checks)

    @property
    def failures(self) -> tuple[Judgement, ...]:
        """The judgements that failed, which is what a report leads with."""
        return tuple(one for one in self.judgements if one.status == "fail")

    @property
    def summary(self) -> tuple[Check, ...]:
        """One check a name, carrying the worst judgement of that name and how many there were.

        A design is judged once a molecule and read once, so a page that prints a badge a check
        prints this rather than `checks`.
        """
        grouped: dict[str, list[Check]] = {}
        for one in self.judgements:
            grouped.setdefault(one.name, []).append(one.check)
        return tuple(_worst(name, group) for name, group in grouped.items())

    def __getitem__(self, name: str) -> Judgement:
        """Return the first judgement of that check name.

        Raises
        ------
        KeyError
            If no check has it.
        """
        for one in self.judgements:
            if one.name == name:
                return one
        raise KeyError(name)

    def __len__(self) -> int:
        """How many checks were made."""
        return len(self.judgements)


def check_cargo(
    cargo: SequenceRecord,
    *,
    build: Build,
    where: str = "cargo",
    ends_chain: bool = False,
    annealing: Sequence[str] = WELL_PRIMERS,
) -> tuple[Judgement, ...]:
    """Judge one cargo: the sites it must not carry, the frame it keeps, and what it must not read.

    A cargo is what the external enzyme releases from a synthesised block, counted from the
    first base of the overhang a part enters on. Every enzyme the build reserves is one no
    block spells anywhere, its stuffers included, because the step that reserved it cuts the
    cargo in a tube of its own. A cargo another part follows is whole codons; the one that ends
    the chain is one base past them, which is the method's capping block.

    A cargo also gives the primers that read a well nowhere to bind. One that carries an
    annealing region hands its well a second priming site, and that well's read is no longer one
    anybody can call: ``docs/research/route-b-index-primers.md`` §2.7.

    Parameters
    ----------
    cargo
        The released molecule, its entry overhang first.
    build
        What the build chose, which carries the method and the reserved enzymes.
    where
        What to call this cargo in a message.
    ends_chain
        Whether no further part follows this one.
    annealing
        What each primer that reads a well anneals to, 5' to 3'.
    """
    held = build.reserved_enzymes
    found = find_sites(cargo, held)
    named = ", ".join(sorted({site.enzyme.name for site in found}))
    sites = Judgement(
        Check(
            "cargo sites",
            "pass" if not found else "fail",
            len(found),
            f"{where} carries no site of {', '.join(one.name for one in held)}"
            if not found
            else f"{where} carries {counted(len(found), 'site')} it must not, of {named}",
        ),
        where,
        tuple(found),
    )
    wanted = 1 if ends_chain else 0
    over = len(cargo) % 3
    kind = "the block that ends the chain" if ends_chain else "a cargo another part follows"
    frame = Judgement(
        Check(
            "cargo frame",
            "pass" if over == wanted else "fail",
            over,
            f"{where} is {len(cargo)} bases from its entry overhang, {over} past a whole number "
            f"of codons, which is what {kind} is",
        ),
        where,
    )
    bound = tuple(
        Segment(site.start, site.end)
        for region in annealing
        for site in find_binding_sites(region, cargo)
    )
    primed = Judgement(
        Check(
            "well primers",
            "pass" if not bound else "fail",
            len(bound),
            f"no primer that reads a well binds {where}"
            if not bound
            else f"a primer that reads a well binds {where} in {counted(len(bound), 'place')}, "
            "which leaves that well a second priming site and no read anyone can call",
        ),
        where,
        bound,
    )
    return (sites, frame, primed)


def check_barcode_set(
    codes: Sequence[str], *, build: Build, where: str = "this part list"
) -> tuple[Judgement, ...]:
    """Judge one part list's barcodes: how far apart they stand, and what each one reads as.

    The rules are the build's length and distance with the method's cloning scar, the frames
    the finished block and the DMX entry vector read the barcode in, and the enzymes a block is
    kept clear of.
    `mbio.barcodes` holds all of them; this names them for this method.
    """
    rules = barcode_rules(
        build.scheme,
        build.barcode.length,
        distance=build.barcode.min_distance,
        reserved=build.reserved_extra,
    )
    apart = separation(codes, metric=rules.metric) if len(codes) > 1 else rules.distance
    spacing = Judgement(
        Check(
            "barcode spacing",
            "pass" if apart >= rules.distance else "fail",
            apart,
            f"the closest two barcodes of {where} stand {apart} apart, "
            f"{'at' if apart == rules.distance else 'over' if apart > rules.distance else 'under'}"
            f" the {rules.distance} two parts of one list need to be told apart",
        ),
        where,
    )
    broken = check_barcodes(codes, rules)
    reading = Judgement(
        Check(
            "barcode reading",
            "pass" if not broken else "fail",
            len(broken),
            f"every barcode of {where} reads as the method needs it to"
            if not broken
            else f"{counted(len(broken), 'barcode rule')} broken in {where}: {'; '.join(broken[:3])}",
        ),
        where,
    )
    return (spacing, reading)


def check_product(
    product: SequenceRecord,
    *,
    build: Build,
    barcodes: Mapping[str, Sequence[str]],
    where: str = "the library product",
) -> tuple[Judgement, ...]:
    """Judge the finished product: whether it opens, its barcode block, and what it keeps.

    The last round's product is the one molecule no round opens, so the chain of reactions never
    judges it as a destination; it is judged here instead, on the same rule. The block is read off
    the record rather than stated: the terminal stuffer is found, then one barcode a round follows
    it joined by the cloning scar, in the reverse of the order the rounds ran. What the product
    keeps past its last part -- that stuffer and that block -- is then read as codons, because
    every library member translates through it.
    """
    opened = _opening(product, build, where)
    bases = str(product.sequence)
    circular = product.topology == "circular"
    haystack = bases * 2 if circular else bases
    core = build.scheme.internal_stuffer_core
    at = haystack.find(core)
    opens = at - len(build.scheme.internal_stuffer_prefix)
    if at < 0 or opens < 0:
        return (
            opened,
            Judgement(
                Check(
                    "barcode block",
                    "fail",
                    0,
                    f"{where} carries no terminal stuffer, so the next round could not open it "
                    "and nothing says where its barcode block begins",
                ),
                where,
            ),
        )
    read, missing, ends = _block(haystack, at + len(core), build, barcodes)
    block = Judgement(
        Check(
            "barcode block",
            "pass" if not missing else "fail",
            len(read),
            f"{where} keeps one barcode a round, {' then '.join(read)}, "
            "in the reverse of the order the rounds ran"
            if not missing
            else f"{where} keeps {len(read)} of the {build.position_count} barcodes a round "
            f"leaves: {missing}",
        ),
        where,
    )
    start = opens % len(product) if circular else opens
    span = Segment(start, start + ends - opens)
    over = (span.end - span.start) % 3
    terminal = Judgement(
        Check(
            "terminal block",
            "pass" if over == 0 else "fail",
            over,
            f"the {span.end - span.start} bases {where} keeps past its last part are "
            f"{'whole codons' if over == 0 else f'{over} past a whole number of codons'}",
        ),
        where,
    )
    stops = stop_codons(product, span) if over == 0 else ()
    reading = Judgement(
        Check(
            "terminal stop",
            "pass" if not stops else "fail",
            len(stops),
            f"{where} reads through what it keeps without a stop"
            if not stops
            else f"{counted(len(stops), 'stop codon')} in what {where} keeps past its last part",
        ),
        where,
        tuple(stops),
    )
    return (opened, block, terminal, reading)


def check_dmx_vector(
    vector: SequenceRecord,
    *,
    build: Build,
    where: str = "the DMX vector",
) -> tuple[Judgement, ...]:
    """Judge a round's destination on where its blunt sites sit, which is all a DMX backbone owes.

    A round opens this molecule with the internal enzyme and shreds what it gives up with the
    chopper that reads that stuffer's core, so those two are the enzymes the rule is stated
    against: one blunt site inside the piece the round gives up, and none outside it. Inside, it
    re-cuts a core that re-forms, which is the only thing holding the excised stuffer out of the
    backbone the ligation closes; outside, that same digest would cut what the round keeps. It is
    the geometry `vector.round_cassette` builds, and the bases are read off a digest rather than
    stated.

    The releasing enzyme acts on the donor, in the donor's tube, and a destination carries its
    sites outboard of the cassette for the release the rounds end in, so nothing here reads them.
    A blunt site beside one of those cuts is what `check_entry_vector` asks, of the molecule that
    digest runs on.

    What barcode ligation can mark is not asked here either. The design the kit's chain shuts its
    circle on is what the external enzyme frees from a **loaded DMX entry vector**, which is the
    molecule a read-back well holds. A destination gives its own stuffer up on the same pair and
    would answer for a molecule the read-back never sees.

    Parameters
    ----------
    vector
        The rebuilt DMX vector a round opens, as it is held.
    build
        What the build chose, which carries the method's enzymes.
    where
        What to call this vector in a message.
    """
    return (_shredded_stuffer(vector, build.scheme, where),)


def check_entry_vector(
    vector: SequenceRecord,
    *,
    scheme: Scheme = IGGA,
    annealing: Sequence[str] = WELL_PRIMERS,
    where: str = "the DMX entry vector",
) -> tuple[Judgement, ...]:
    """Judge a DMX entry vector against the principles, which are what the method asks of one.

    "The DMX entry vector" is a specification and not a molecule, which
    `docs/adr/0026-the-dmx-entry-vector-is-a-specification.md` records. A lab makes many, on whatever
    marker and whatever backbone it has. The stock must be BbsI-free for downstream Golden Gate
    designs. The other checks read the digest or the windows left clear by the well primers.

    Five principles:

    1. **A cargo enters by the entry enzyme**, whose two sites face inward around the
       counter-selection they leave with, so a loaded vector cannot be opened that way again.
    2. **The external enzyme frees that same piece**, which is what makes a loaded vector a donor
       a round releases a part from, rather than a plasmid with a cargo in it.
    3. **The pair it frees on is the pair the kit's barcode chain closes on**, or the read-back
       can put no barcode on the design.
    4. **The empty vector has no BbsI recognition site**, including across the origin.
    5. **A blunt site sits outboard of each releasing cut**, where it strips the discarded
       backbone of the overhangs that would let it recapture its own cargo.

    Entry, barcode ligation and BbsI-free stock belong to DMX. Cargo release and the outboard
    blunt sites are iGGA's requirements on the same plasmid.

    A donor may share the destination's marker. The blunt sites help suppress donor background
    when selection cannot tell them apart. BbsI-free stock is a separate compatibility rule
    even though BbsI acts only in the destination's digest during an iGGA round.

    Principle 5 is judged on every record, and a backbone neither primer reads leaves it **not
    judged** rather than absent. The window a blunt site has to sit in is read off those
    primers, so such a backbone gives nothing to measure against; omitting the check there let
    a vector with no promoter and no read-back report four passes out of four. Requiring the
    primers instead would narrow the specification to one lab's, which ADR 0026 says it is not:
    `docs/adr/0038-an-unreadable-backbone-leaves-the-blunt-sites-unjudged.md`.

    Parameters
    ----------
    vector
        The empty entry vector before a cargo is inserted. A loaded donor is judged in its
        release reaction, where the cargo can carry its own BbsI sites.
    scheme
        The method, which names the enzymes and the two overhangs a cargo carries. A vector is
        judged against the method and not against a build: no choice of one bears on its shape.
    annealing
        What each primer that reads a well anneals to, 5' to 3'.
    where
        What to call this vector in a message.
    """
    return (
        _admits_a_cargo(vector, scheme, where),
        _releases_a_cargo(vector, scheme, where),
        _barcode_chain(vector, scheme, where),
        _bbsi_free_stock(vector, where),
        _blunt_sites(vector, scheme, scheme.external, annealing, where),
    )


def _bbsi_free_stock(vector: SequenceRecord, where: str) -> Judgement:
    """Check the empty vector independently of the downstream assembly scheme."""
    sites = find_sites(vector, "BbsI")
    positions = listed([_printed(vector, site.span) for site in sites])
    detail = (
        f"{where} reads BbsI at {positions}; entry stock must be BbsI-free"
        if sites
        else f"{where} carries no BbsI recognition sites"
    )
    return Judgement(
        Check("BbsI sites", "fail" if sites else "pass", len(sites), detail), where, sites
    )


def _shredded_stuffer(vector: SequenceRecord, scheme: Scheme, where: str) -> Judgement:
    """Whether a chopper cuts the piece a round gives up, and nothing the round keeps.

    One has to be inside it: the excised stuffer leaves on the two overhangs the ligation closes,
    so being cut again is all that keeps it out of the product. One outside it would cut the
    backbone that has to receive the part. `check_dmx_vector` states the rule.
    """
    choppers = scheme.blunt_for_the_destination
    given = _freed(vector, (scheme.internal,), scheme)
    if len(given) != 1:
        return Judgement(
            Check(
                "blunt sites",
                "fail",
                0,
                f"{scheme.internal.name} frees {counted(len(given), 'piece')} of {where} on "
                f"{scheme.entry_overhang} and {scheme.scar_overhang}, so nothing says which piece "
                "a round gives up, or where a blunt site belongs in it",
            ),
            where,
        )
    stuffer = Segment(given[0].start, given[0].end)
    inside: list[CutSite] = []
    stray: list[CutSite] = []
    for site in find_sites(vector, choppers):
        (inside if vector.covers(stuffer, site.span) else stray).append(site)
    named = listed([one.name for one in choppers])
    spans = ", ".join(_printed(vector, one.span) for one in stray)
    if not inside:
        detail = (
            f"{where} carries no blunt site inside {_printed(vector, stuffer)}, the piece a round "
            "gives up, so nothing re-cuts the excised stuffer and it drops back in"
        )
    elif stray:
        detail = (
            f"{where} reads {named} in {counted(len(stray), 'place')} outside "
            f"{_printed(vector, stuffer)}, the piece a round gives up: at {spans}, where the digest "
            "that opens it would cut what the round keeps"
        )
    else:
        detail = (
            f"{counted(len(inside), 'blunt site')} inside {_printed(vector, stuffer)}, the piece "
            f"{where} gives up, where {named} re-cuts a stuffer core that re-forms"
        )
    return Judgement(
        Check("blunt sites", "pass" if inside and not stray else "fail", len(inside), detail),
        where,
        tuple(stray),
    )


def _admits_a_cargo(vector: SequenceRecord, scheme: Scheme, where: str) -> Judgement:
    """Whether the entry enzyme opens this vector on the two overhangs a cargo carries."""
    entry = scheme.entry
    try:
        admitted = destination_vector(vector, scheme, cassette=entry_cassette(scheme))
    except ValueError as refused:
        return Judgement(
            Check("entry cassette", "fail", 0, f"{where}: {refused}"),
            where,
        )
    return Judgement(
        Check(
            "entry cassette",
            "pass",
            admitted.stuffer.end - admitted.stuffer.start,
            f"{entry.name} gives up {_printed(vector, admitted.stuffer)} of {where} on "
            f"{scheme.entry_overhang} and {scheme.scar_overhang}, the pair a cargo carries",
        ),
        where,
        (admitted.stuffer,),
    )


def _releases_a_cargo(vector: SequenceRecord, scheme: Scheme, where: str) -> Judgement:
    """Whether the external enzyme frees the same piece, so a loaded vector is a donor."""
    freed = released_cargo(vector, scheme)
    return Judgement(
        Check(
            "donor release",
            "pass" if freed is not None else "fail",
            0 if freed is None else freed.end - freed.start,
            f"{scheme.external.name} frees {_printed(vector, freed)} of {where} on the same "
            "pair, so a loaded one is a donor a round releases a part from"
            if freed is not None
            else f"{scheme.external.name} frees no piece of {where} on "
            f"{scheme.entry_overhang} and {scheme.scar_overhang}: a cargo could enter it and "
            "never come out",
        ),
        where,
        () if freed is None else (freed,),
    )


def _blunt_sites(
    vector: SequenceRecord,
    scheme: Scheme,
    enzyme: Enzyme,
    annealing: Sequence[str],
    where: str,
) -> Judgement:
    """Whether a blunt site sits beside each cut `enzyme` releases on, where a well is still read.

    One has to be there: the backbone that digest discards is held off the plate by nothing else,
    since a donor may share the destination's marker. `check_entry_vector` states the rule and
    what bounds the bases such a site may take.

    A record neither primer reads carries **no verdict**, and says so. The window that bounds a
    blunt site is read off those primers, so there is nothing to measure against -- but the
    absence is reported rather than omitted, because a check that can pass by not running
    reported four passes on a vector carrying no promoter and no read-back at all.
    `docs/adr/0038-an-unreadable-backbone-leaves-the-blunt-sites-unjudged.md` says why this is
    not a refusal.
    """
    if not _read_by_a_well_primer(vector, annealing):
        return Judgement(
            Check(
                "blunt sites",
                None,
                0,
                f"neither primer that reads a well binds {where}, so nothing bounds the bases a "
                "blunt site may take and none of them is judged here",
            ),
            where,
        )
    flanks, missing = _flanks(vector, enzyme, annealing)
    if missing:
        return Judgement(
            Check(
                "blunt sites",
                "fail",
                0,
                f"nothing in {where} says where a blunt site may sit: {missing}",
            ),
            where,
        )
    judged: list[CutSite] = []
    stray: list[tuple[CutSite, Segment]] = []
    bare = {index for index, _ in enumerate(flanks)}
    for site in find_sites(vector, scheme.blunt):
        for index, (flank, clear) in enumerate(flanks):
            if not _meets(vector, flank, site.span):
                continue
            judged.append(site)
            bare.discard(index)
            if not vector.covers(clear, site.span):
                stray.append((site, clear))
            break
    spans = " or ".join(_printed(vector, clear) for _, clear in flanks)
    named = ", ".join(
        f"{one.enzyme.name} at {_printed(vector, one.span)}, outside {_printed(vector, clear)}"
        for one, clear in stray
    )
    if bare:
        detail = (
            f"{where} has no blunt site between a {enzyme.name} site and the primer that reads "
            f"a well in {counted(len(bare), 'place')} of {len(flanks)}, where the backbone a "
            "round discards is cut by nothing else"
        )
    elif stray:
        detail = (
            f"{where} has {counted(len(stray), 'blunt site')} outside the bases a "
            f"{enzyme.name} site and the primer that reads a well leave clear: {named}"
        )
    else:
        detail = (
            f"{counted(len(judged), 'blunt site')} beside {where}'s cassette, each between a "
            f"{enzyme.name} site and the primer that reads a well, in {spans}"
        )
    return Judgement(
        Check(
            "blunt sites",
            "pass" if not (bare or stray) else "fail",
            len(judged),
            detail,
        ),
        where,
        tuple(one for one, _ in stray),
    )


def _barcode_chain(vector: SequenceRecord, scheme: Scheme, where: str) -> Judgement:
    """Whether what this vector releases is a design the kit's barcode chain can close on.

    The kit chains its four barcodes between two fixed overhangs and the design is the fifth
    piece shutting the circle, so a design entering on anything but the chain's head cannot be
    marked by barcode ligation at all: no amplicon, and no verdict on the well either. DMX
    cannot say so, taking a design as a name and a fragment count, so it is said here.

    A read-back well holds a loaded entry vector, so this is asked of that molecule. The design is
    the released piece ending where the chain closes, as `cargo_of` takes one from a donor: the
    backbone cut from around it carries the same two overhangs the other way round, and that end
    is what tells the two apart.

    The two constants this joins are independent. A scheme fixes the pair a cargo carries and a
    kit fixes the pair its chain closes on, and nothing but this makes them agree.
    """
    head, tail = dmx.CHAIN[0], dmx.CHAIN[-1]
    external = scheme.external
    pieces = [one for one in released(vector, external) if one.right_overhang == tail]
    if len(pieces) != 1:
        return Judgement(
            Check(
                "barcode chain",
                "fail",
                0,
                f"{external.name} frees {counted(len(pieces), 'piece')} of {where} ending on "
                f"{tail}, where the kit's barcode chain closes, so barcode ligation can mark "
                f"no design in it",
            ),
            where,
        )
    design = pieces[0]
    marked = design.left_overhang == head
    return Judgement(
        Check(
            "barcode chain",
            "pass" if marked else "fail",
            design.end - design.start,
            f"{external.name} frees the design of {where} on {head} and {tail}, the pair the "
            "kit's barcode chain closes on"
            if marked
            else f"{external.name} frees the design of {where} on {design.left_overhang} and "
            f"{tail}, where the kit's barcode chain closes on {head}, so barcode ligation can "
            "mark no design in it",
        ),
        where,
        () if marked else (Segment(design.start, design.end),),
    )


def check_readback(
    donors: Mapping[str, SequenceRecord],
    *,
    build: Build,
    kit: dmx.Kit | None = None,
    annealing: Sequence[str] = WELL_PRIMERS,
    mismatches: int = 0,
) -> tuple[Judgement, ...]:
    """Judge every read-back PCR a design is read by, on the molecule the well actually holds.

    Four reactions a design, one a route. Index PCR runs on the **whole loaded plasmid**, the
    backbone included, because the primers that read a well bind the backbone and nothing else;
    the three barcode-ligation reads run on the **closed** barcoded molecule, which
    `synbio.dmx.method.barcoded_template` assembles from the user's kit and the design.

    These are DMX's requirements, judged here because DMX cannot describe the molecules: it
    takes a design as a name and a fragment count, which is what lets it read back any stock a
    lab holds. `_barcode_chain` sets that precedent, and `synbio.dmx.readback_coverage` keeps
    the half of this that needs no sequence.

    **`check_library` does not call this, and the stage that plans a read-back does.** The
    read-back's pages and both of its order sheets are fragment synthesis', so that is the gate
    the sheets are written behind, which is the rule
    `docs/adr/0031-pool-specificity-by-amplicon.md` already states for the oligo pool. Running
    it in the library gate too searches the same molecules a second time for an answer one
    stage has, and `_barcode_chain` is what the library gate asks of the same vector.

    One product, named by the pair that makes it and the template it was predicted on. The
    intended one is the product that reads **across the design**, which is what a read is for;
    a tube making none of those, more than one, or a second product the bases prove, fails and
    blocks the order export. A product needing a mismatch is plausible and not proven, so it
    warns. A binding site with nothing facing it on the same molecule establishes neither,
    which is what tells a design merely carrying an annealing region from one that yields a
    second amplicon.

    A reaction whose template cannot be built **carries no verdict** and says which input it
    lacked. With no barcode kit that is the three barcode-ligation reads; the index read needs
    no file beyond the loaded plasmid itself, since the marks a lab buys are 5' tails that move
    no binding site (`docs/research/route-b-index-primers.md` section 3).

    Parameters
    ----------
    donors
        Each loaded DMX entry vector, keyed by the design it carries. A read-back well holds
        this molecule, and `synbio.igga.vector.loaded_donor` builds one.
    build
        What the build chose, which carries the method and so the enzyme that frees a design.
    kit
        The 96 barcodes a user holds, where this run read a copy. Without one the barcode
        ligation route's reads carry no verdict.
    annealing
        What each primer that reads a well anneals to, 5' to 3'.
    mismatches
        How many bases a binding site may leave unpaired. Zero, the default, proves what it
        finds from the bases alone; above zero a plausible product is predicted and warns.

    Raises
    ------
    ValueError
        If `annealing` is not the two regions one index PCR anneals to, or if the external
        enzyme frees anything but one cargo from a donor, which is what `cargo_of` asks of one.
    """
    if len(annealing) != 2:
        raise ValueError(
            f"an index PCR anneals to one region a primer and {counted(len(annealing), 'region')}"
            " were given: a read-back is one pair a tube"
        )
    made: list[Judgement] = []
    for name, donor in donors.items():
        made.append(_indexed(donor, build, name, annealing, mismatches))
        made.extend(_barcoded(donor, build, name, kit, mismatches))
    return tuple(made)


def _indexed(
    donor: SequenceRecord,
    build: Build,
    name: str,
    annealing: Sequence[str],
    mismatches: int,
) -> Judgement:
    """Judge the index PCR of one well, on the loaded plasmid the well holds.

    The backbone is in the tube and carries both binding sites, so the template is the whole
    molecule and not the insert. What the read has to cross is the cargo, which is read off the
    digest that frees it rather than stated.

    A backbone no well primer reads at all carries no verdict, the way `check_entry_vector` asks it
    for no blunt site: there is no index read on such a vector to predict a product for. Where
    one primer binds and the other does not there is a read and no product, which fails.
    """
    where = f"the index PCR of {name}"
    if not _read_by_a_well_primer(donor, annealing):
        return _unevaluated(
            where,
            f"neither primer that reads a well binds {name}, so the index PCR route marks no "
            "well in this backbone and has no product to predict",
        )
    cargo = released_cargo(donor, build.scheme)
    if cargo is None:
        return _unevaluated(
            where,
            f"{build.scheme.external.name} frees no cargo from {name}, so nothing says which "
            "bases the read has to cross",
        )
    forward, reverse = annealing[0], annealing[1]
    return _amplified(
        (("the forward well primer", forward), ("the reverse well primer", reverse)),
        donor,
        cargo,
        where=where,
        mismatches=mismatches,
    )


def _barcoded(
    donor: SequenceRecord,
    build: Build,
    name: str,
    kit: dmx.Kit | None,
    mismatches: int,
) -> tuple[Judgement, ...]:
    """Judge the three barcode-ligation reads of one well, on the closed barcoded molecule.

    Built closed, because every one of the six primers binds a barcode facing outward: the same
    pieces in a line predict no product at all, and each product here runs the long way round
    and past the record's length as `docs/adr/0001-coordinates.md` has a span do.
    """
    named = tuple(
        f"the barcode-ligation read-back pair {number} of {name}"
        for number in range(1, len(dmx.READBACK_PAIRS) + 1)
    )
    if kit is None:
        return tuple(
            _unevaluated(
                one,
                "no barcode kit file was supplied, so the four barcodes the design shuts the "
                f"circle on are unknown: name one, or set {dmx.KIT_ENV}",
            )
            for one in named
        )
    cargo = cargo_of(donor, build).sequence
    try:
        template = dmx.barcoded_template(kit, cargo, name=name)
    except ValueError as refused:
        return tuple(
            _unevaluated(one, f"no barcoded template could be built: {refused}") for one in named
        )
    design = Segment(0, len(cargo))
    return tuple(
        _amplified(pair, template, design, where=one, mismatches=mismatches)
        for pair, one in zip(dmx.READBACK_PAIRS, named, strict=True)
    )


def _unevaluated(where: str, reason: str) -> Judgement:
    """Return the verdict a reaction gets when it lacks an input: none at all, and the reason."""
    return Judgement(Check(READBACK, None, 0, reason), where)


def _amplified(
    pair: tuple[tuple[str, str], tuple[str, str]],
    template: SequenceRecord,
    design: Segment,
    *,
    where: str,
    mismatches: int,
) -> Judgement:
    """Judge what one pair makes on one template, against the one product that reads the design.

    The intended product is identified by what it crosses and not by a length a gel would read,
    so a second product the size of the first is still a second product.
    """
    (forward_name, forward), (reverse_name, reverse) = pair
    by = f"{forward_name} with {reverse_name}"
    length = len(template.sequence)
    products = pair_amplicons(forward, reverse, (template,), mismatches=mismatches)
    across = tuple(one for one in products if one.proven and template.covers(one.span, design))
    found = Specificity(products, across)
    unwanted = (*found.proven, *found.predicted)
    listing = "; ".join(_placed(one, {template.name: length}) for one in unwanted)
    if len(across) != 1:
        detail = (
            f"{by} makes {counted(len(across), 'product')} reading across the design of "
            f"{template.name}, and a read is called on one"
            + (f"; it also makes {listing}" if unwanted else "")
        )
    elif unwanted:
        detail = (
            f"{by} reads across the design of {template.name} in "
            f"{_placed(across[0], {template.name: length})}, and also makes {listing}"
        )
    else:
        detail = (
            f"{by} makes one product on {template.name}, "
            f"{_placed(across[0], {template.name: length})}, which reads across the design"
        )
    status: Status = (
        "fail" if len(across) != 1 or found.proven else "warn" if found.predicted else "pass"
    )
    return Judgement(
        Check(READBACK, status, len(found.found), detail),
        where,
        tuple(one.span for one in (unwanted if status != "pass" else ())),
    )


def check_reaction(
    reaction: Reaction, *, build: Build, profile: LigaseProfile | None = None
) -> tuple[Judgement, ...]:
    """Judge one tube: whether every molecule in it is cut as its role in that tube asks.

    In a digest, a destination carries the acting enzymes' sites exactly where it is meant to be
    cut and nowhere else, because it keeps everything outside the piece it gives up. A donor keeps
    nothing: its backbone is what the tube discards, so it is judged on the cargo coming out
    whole and not on a count of cuts, and a further site in the backbone is free. In a ligation,
    the ends meeting in the tube are mutually distinguishable, which for this method is the entry
    overhang and the cloning scar and nothing else.

    A `profile` the user holds adds one check and moves none: how often the ligase it measured
    joins each of those overhangs. With no profile a ligation carries its two checks alone.
    """
    if reaction.kind == "ligation":
        return _ligation(reaction, build=build, profile=profile)
    return tuple(_cutting(reaction, pool, build.scheme) for pool in reaction.pools)


def library_reactions(
    build: Build,
    *,
    destination: SequenceRecord,
    blocks: Mapping[str, Sequence[SequenceRecord]],
    products: Sequence[SequenceRecord],
) -> tuple[Reaction, ...]:
    """Compose this method's reactions for one build: two digests and a ligation a round.

    A round opens the library built so far in one tube and releases its parts from their blocks
    in another, then joins the two in a third. Each digest names every enzyme that runs in it,
    the blunt chopper beside the junction-forming enzyme included: which ends the tube offers the
    ligation is the pair's answer. One round's product is the next one's destination, and the
    chain records that order and nothing else.

    Raises
    ------
    ValueError
        If there is not one product and one part list a position.
    """
    if len(products) != build.position_count:
        raise ValueError(
            f"this build fills {build.position_count} position(s) and {len(products)} "
            "product(s) were given, one a round"
        )
    made: list[Reaction] = []
    standing = destination
    releasing = (build.scheme.external, *choppers(build.scheme)[1])
    for number, position in enumerate(build.positions, start=1):
        if position not in blocks:
            raise ValueError(f"no block was given for position {position!r}")
        donors = tuple(blocks[position])
        opened = Pool("destination", (standing,), enzymes=(build.scheme.internal,))
        donated = Pool("donor", donors, enzymes=releasing)
        made.extend(
            (
                Reaction(
                    f"round {number} opening",
                    "digest",
                    pools=(opened,),
                    enzymes=(build.scheme.internal,),
                ),
                Reaction(
                    f"round {number} release",
                    "digest",
                    pools=(donated,),
                    enzymes=releasing,
                ),
                Reaction(f"round {number} ligation", "ligation", pools=(opened, donated)),
            )
        )
        standing = products[number - 1]
    return tuple(made)


def final_assembly_reactions(
    build: Build, *, library: SequenceRecord, working: SequenceRecord, cargo: Enzyme
) -> tuple[Reaction, ...]:
    """Compose the final assembly: two digests and the ligation that joins what they leave.

    One tube, staged. The external enzyme frees the cargo from the backbone the rounds ran in and
    is killed; the working vector then gives its ccdB cassette up to `cargo`, and the ligase joins
    the two. The gate reads it as three reactions because the ends meeting at the end were made by
    two different enzymes, which is the one thing a round never does.
    """
    freed = Pool("donor", (library,), enzymes=(build.scheme.external, *choppers(build.scheme)[1]))
    opened = Pool("destination", (working,), enzymes=(cargo,))
    return (
        Reaction(
            "final assembly release", "digest", pools=(freed,), enzymes=(build.scheme.external,)
        ),
        Reaction("final assembly opening", "digest", pools=(opened,), enzymes=(cargo,)),
        Reaction("final assembly ligation", "ligation", pools=(opened, freed)),
    )


def check_pool(
    pool: OligoPool, batches: Sequence[Batch], *, mismatches: int = 0
) -> tuple[Judgement, ...]:
    """Judge every amplification the pool is pulled apart by: one PCR1 a batch, one PCR2 a block.

    Two stages, two sets of templates. PCR1 runs on the whole ordered pool, because every oligo
    of every batch is in the tube, and it is there to pull its own batch out whole. PCR2 runs on
    what PCR1 left -- its own batch and nothing else -- and is there to pull one block out of it.
    So an inner primer serving a block in each batch is no fault: the batches never share a tube.

    An amplicon is its template and both its endpoints. A pair that amplifies a block it was not
    allotted fails, however long that amplicon is, and a pair that amplifies nothing on a block
    it is there for fails as well. A binding site with nothing facing it is neither.

    Parameters
    ----------
    pool
        Every oligo as it is ordered, and the primers the pool is amplified by.
    batches
        Which blocks share one PCR1 and the pair that pulls them out, as
        `synbio.igga.cargo.PoolPlan.batches` reads them back off the oligos.
    mismatches
        How many bases a binding site may leave unpaired. Zero, the default, proves what it
        finds from the bases alone; above zero a plausible amplicon is predicted and warns.

    Raises
    ------
    KeyError
        If an oligo names a primer the pool does not carry.
    ValueError
        If an oligo of a batch carries no inner primer, or more than one, beside that batch's
        own pair: one block is pulled out by exactly one.
    """
    bases = {one.name: one.sequence for one in pool.primers}
    lengths = {one.name: len(one.sequence) for one in pool.oligos}
    # Every oligo of every batch is in the PCR1 tube, so the templates are the pool itself.
    carried = tuple(_template(one) for one in pool.oligos)
    made: list[Judgement] = []
    for batch in batches:
        mine = tuple(one for one in pool.oligos if one.source in batch.blocks)
        made.extend(
            _specific(
                check_specificity(
                    bases[batch.forward],
                    bases[batch.outer],
                    carried,
                    [_reaches(one, bases, batch.outer) for one in mine],
                    mismatches=mismatches,
                ),
                where=f"PCR1 of batch {batch.number}",
                pair=(batch.forward, batch.outer),
                templates=len(carried),
                lengths=lengths,
                mismatches=mismatches,
            )
        )
        staged = tuple(_template(one) for one in mine)
        for source in batch.blocks:
            held = tuple(one for one in mine if one.source == source)
            inner = _inner(held[0], batch)
            made.extend(
                _specific(
                    check_specificity(
                        bases[batch.forward],
                        bases[inner],
                        staged,
                        [_reaches(one, bases, inner) for one in held],
                        mismatches=mismatches,
                    ),
                    where=f"PCR2 of block {source} in batch {batch.number}",
                    pair=(batch.forward, inner),
                    templates=len(staged),
                    lengths=lengths,
                    mismatches=mismatches,
                )
            )
    return tuple(made)


def check_pool_composition(pool: OligoPool) -> Judgement:
    """Judge what the ordered pool's own bases come to, which no amplification of it can change.

    Composition is read on the whole molecule and belongs to `mbio.bench.pools`; this method
    only says that its pool is judged on it. The verdict is the one `mbio.bench.pools.gc_check`
    reaches, placed on the pool as ordered rather than on any tube it is poured into.
    """
    return Judgement(gc_check(pool), where="the ordered pool")


def _template(oligo: Oligo) -> SequenceRecord:
    """One oligo as the molecule a PCR reads, named as the order sheet names it."""
    return SequenceRecord(oligo.sequence, name=oligo.name)


def _reaches(oligo: Oligo, bases: Mapping[str, str], upto: str) -> Amplicon:
    """Return the amplicon a pair reading from the oligo's first primer to `upto` makes on it.

    Read off the oligo's own primer list rather than from the layout: a stage stops at the
    primer it ends on, so every primer the oligo spells after that one lies outboard of the
    amplicon and every base before it lies in it.
    """
    after = oligo.primers[oligo.primers.index(upto) + 1 :]
    return Amplicon(oligo.name, 0, len(oligo.sequence) - sum(len(bases[one]) for one in after))


def _inner(oligo: Oligo, batch: Batch) -> str:
    """Which primer of an oligo is the one PCR2 pulls its block out by.

    The one that is neither of the batch's own pair, which is what makes it the block's.
    """
    named = [one for one in oligo.primers if one not in (batch.forward, batch.outer)]
    if len(named) != 1:
        raise ValueError(
            f"oligo {oligo.name!r} carries {counted(len(named), 'primer')} beside the pair of "
            f"batch {batch.number}, and one block takes exactly one"
        )
    return named[0]


def _specific(
    found: Specificity,
    *,
    where: str,
    pair: tuple[str, str],
    templates: int,
    lengths: Mapping[str, int],
    mismatches: int,
) -> tuple[Judgement, ...]:
    """Judge one amplification: what it made that it must not, and what it must make and did not."""
    by = f"{pair[0]} with {pair[1]}"
    unwanted = (*found.proven, *found.predicted)
    listing = "; ".join(_placed(one, lengths) for one in unwanted)
    note = (
        "every site matched exactly, so a near match was not looked for"
        if not mismatches
        else f"a site may leave up to {counted(mismatches, 'base')} unpaired"
    )
    unasked = Judgement(
        Check(
            "unintended amplicons",
            "fail" if found.proven else "warn" if found.predicted else "pass",
            len(unwanted),
            f"{by} amplifies nothing on the {counted(templates, 'template')} of {where} but the "
            f"{counted(len(found.expected), 'amplicon')} it is there for, where {note}"
            if not unwanted
            else f"{by} also makes {listing} in {where}",
        ),
        where,
        tuple(one.span for one in unwanted),
    )
    absent = found.missing
    return (
        unasked,
        Judgement(
            Check(
                "intended amplicons",
                "pass" if not absent else "fail",
                len(found.expected) - len(absent),
                f"{by} makes every one of the {counted(len(found.expected), 'amplicon')} "
                f"{where} is there for"
                if not absent
                else f"{by} amplifies nothing on {listed([one.template for one in absent])}, "
                f"which {where} is there to amplify",
            ),
            where,
            tuple(one.span for one in absent),
        ),
    )


def _placed(amplicon: Amplicon, lengths: Mapping[str, int]) -> str:
    """Return one amplicon as a reader places it: how long, on which oligo, and where on it."""
    length = lengths.get(amplicon.template, amplicon.end)
    where = span_text(amplicon.start, amplicon.end, length)
    kind = "" if amplicon.proven else ", on a near match"
    return f"{amplicon.length} bp on {amplicon.template} at {where}{kind}"


def check_library(
    build: Build,
    *,
    destination: SequenceRecord,
    blocks: Mapping[str, Sequence[SequenceRecord]],
    products: Sequence[SequenceRecord],
    barcodes: Mapping[str, Sequence[str]],
    entry: SequenceRecord | None = None,
    working: SequenceRecord | None = None,
    cargo: Enzyme | None = None,
    profile: LigaseProfile | None = None,
    pool: OligoPool | None = None,
    batches: Sequence[Batch] = (),
) -> Verdict:
    """Judge a whole build: both vectors, every tube, every cargo, every barcode set, the product.

    Nothing here is read off a plan. The molecules are finished records, the barcodes are the
    table that decodes the sequencing, and the reactions are composed from the chain's own order,
    so a design an agent wrote is judged exactly as one `plan_igga` wrote is.

    Two vectors, judged apart because they are two molecules. The rounds run in the DMX vector, so
    every destination answers for the geometry a round opens, which `check_dmx_vector` judges here.
    A part is released from the DMX entry vector, which `check_entry_vector` holds to the
    principles.

    Parameters
    ----------
    build
        What the build chose.
    destination
        The vector the first round opens, judged as the DMX vector the rounds run in.
    entry
        The DMX entry vector the parts are released from, unloaded, as the lab holds it. Given,
        it is judged against the principles; a design that names none is judged without it.
    blocks
        The synthesised blocks of each position, keyed by position name.
    products
        One record a round, in the order the rounds ran. The last is the library product.
    barcodes
        Each position's barcodes, keyed by position name.
    working, cargo
        The working vector the library is moved into and the enzyme that admits it, where the
        build names one. Both or neither: the final assembly is judged only where there is a
        vector to judge it in.
    profile
        A ligase's own matrix the user holds, read by `mbio.ligase.read_profile`. Every
        ligation then carries how often that ligase joins its overhangs, beside the fidelity
        score, which this does not move. Nothing is judged on it without one.
    pool, batches
        The oligos a design is synthesised from and the batches they are pulled out in, where
        the blocks are ordered as a pool. Both or neither: `check_pool` judges an amplification
        only where there are templates and a tube to judge it in. Blocks a lab already holds are
        amplified from nothing and are judged without them.

    Raises
    ------
    ValueError
        If there is not one product, one part list and one barcode list a position, or if one of
        `working` and `cargo`, or one of `pool` and `batches`, is given without the other.
    """
    if (working is None) != (cargo is None):
        raise ValueError(
            "a final assembly is judged on a working vector and the enzyme that admits cargo to "
            "it: name both, or neither"
        )
    if (pool is None) != (not batches):
        raise ValueError(
            "an amplification is judged on the oligos in the tube and the batches they are "
            "pulled out in: name both, or neither"
        )
    made: list[Judgement] = list(check_dmx_vector(destination, build=build))
    if entry is not None:
        made.extend(check_entry_vector(entry, scheme=build.scheme))
    reactions = library_reactions(build, destination=destination, blocks=blocks, products=products)
    if working is not None and cargo is not None:
        reactions += final_assembly_reactions(
            build, library=products[-1], working=working, cargo=cargo
        )
    for reaction in reactions:
        made.extend(check_reaction(reaction, build=build, profile=profile))
    last = build.positions[-1]
    for position in build.positions:
        if position not in barcodes:
            raise ValueError(f"no barcode list was given for position {position!r}")
        made.extend(check_barcode_set(barcodes[position], build=build, where=position))
        for index, block in enumerate(blocks[position]):
            made.extend(
                check_cargo(
                    cargo_of(block, build),
                    build=build,
                    where=f"the {position} cargo {index + 1}",
                    ends_chain=position == last,
                )
            )
    made.extend(check_product(products[-1], build=build, barcodes=barcodes))
    if pool is not None:
        made.append(check_pool_composition(pool))
        made.extend(check_pool(pool, batches))
    return Verdict(made)


def _opening(product: SequenceRecord, build: Build, where: str) -> Judgement:
    """Whether the internal enzyme still cuts the finished product where a further round opens it.

    The method leaves the library openable after its last round, which is what a further round or
    a transfer into a working vector reads.
    """
    enzyme = build.scheme.internal
    found = find_sites(product, (enzyme,))
    opens = len(found) == CUTS
    return Judgement(
        Check(
            "product opens",
            "pass" if opens else "fail",
            len(found),
            f"{enzyme.name} cuts {where} in the {CUTS} places a further round opens it on"
            if opens
            else f"{enzyme.name} reads {counted(len(found), 'site')} in {where}, where a "
            f"further round opens it on {CUTS}",
        ),
        where,
        () if opens else tuple(found),
    )


def _read_by_a_well_primer(record: SequenceRecord, annealing: Sequence[str]) -> bool:
    """Whether a primer that reads a well binds this record at all.

    Asked where a read-back product is predicted, which a backbone neither primer reads has
    none of. `check_entry_vector` does not ask it: a vector no well primer reads fails
    principle 5 rather than skipping it.
    """
    return any(find_binding_sites(region, record) for region in annealing)


def _worst(name: str, group: Sequence[Check]) -> Check:
    """Return the worst check of one name, saying how many carried it where more than one did.

    A group no threshold judges is counted and not ranked: the badge opens with `no verdict`,
    so a detail saying how many were judged, and which was worst, reads as a contradiction
    before the explanation arrives.

    A group only part of which was judged says so, against the whole. One read-back reaction a
    run holds the molecules for and another it does not are one check here, and a count of the
    group would report the ones nothing judged as judged.
    """
    kept = max(group, key=lambda one: STATUSES.index(one.status) if one.status else -1)
    ranked = [one for one in group if one.status is not None]
    if len(group) == 1:
        detail = kept.detail
    elif kept.status is not None and len(ranked) != len(group):
        detail = f"{len(ranked)} of {len(group)} judged, worst: {kept.detail}"
    elif kept.status is None:
        detail = f"{len(group)} measured, including: {kept.detail}"
    else:
        detail = f"{len(group)} judged, worst: {kept.detail}"
    return Check(name, kept.status, kept.value, detail)


def cargo_of(block: SequenceRecord, build: Build) -> SequenceRecord:
    """Return what the external enzyme releases from one block, its entry overhang first.

    The piece is taken by the end it leaves on and not by being the only one: a block held in a
    circular donor backbone gives up two pieces with an overhang at each end, and the backbone is
    the other. Every part leaves on the method's cloning scar whatever position it fills, and the
    backbone cut from around it leaves on the overhang the part entered by, so the scar is what
    tells the two apart.

    Raises
    ------
    ValueError
        If no piece ends on the scar, or more than one does.
    """
    scar = build.scheme.cloning_scar
    pieces = [
        piece for piece in released(block, build.scheme.external) if piece.right_overhang == scar
    ]
    if len(pieces) != 1:
        raise ValueError(
            f"{build.scheme.external.name} releases {len(pieces)} piece(s) of this block "
            f"ending on the cloning scar {scar}, and a donor carries one cargo"
        )
    return SequenceRecord(block.bases(pieces[0].start, pieces[0].end))


def _cutting(reaction: Reaction, pool: Pool, scheme: Scheme) -> Judgement:
    """Whether every molecule of one pool is cut as its own role in the tube asks.

    Two rules, because the two roles keep different halves. A destination keeps everything
    outside the piece it gives up, so it is held to `CUTS`: a third cut falls in the backbone
    that has to receive the part. A donor's backbone is what its tube discards, so it is held to
    what the digest frees — one piece carrying the entry overhang at one end and the cloning scar
    at the other, which is the cargo the ligation takes.
    """
    acting = reaction.acting
    opened = pool.role == "destination"
    offenders: list[SequenceRecord] = []
    findings: list[Finding] = []
    for record in pool:
        found = find_sites(record, acting)
        kept = len(found) == CUTS if opened else len(_freed(record, acting, scheme)) == 1
        if not kept:
            offenders.append(record)
            findings.extend(found)
    named = listed([one.name for one in acting])
    frees = "frees" if len(acting) == 1 else "free"
    if opened:
        passed = (
            f"{named} cuts {counted(len(pool), pool.role)} of {reaction.name}, each in "
            f"{CUTS} places"
        )
        failed = (
            f"{named} leaves {len(offenders)} of {counted(len(pool), pool.role)} of "
            f"{reaction.name} uncut in the {CUTS} places this method cuts them"
        )
    else:
        pair = f"{scheme.entry_overhang} and {scheme.scar_overhang}"
        passed = (
            f"{named} {frees} the cargo whole from {counted(len(pool), pool.role)} of "
            f"{reaction.name}, on {pair}"
        )
        failed = (
            f"{named} {frees} no whole cargo from {len(offenders)} of "
            f"{counted(len(pool), pool.role)} of {reaction.name}, on {pair}"
        )
    return Judgement(
        Check(
            f"{pool.role} {'opens' if opened else 'releases'}",
            "pass" if not offenders else "fail",
            len(offenders),
            passed if not offenders else failed,
        ),
        reaction.name,
        tuple(findings),
    )


def _freed(
    record: SequenceRecord, enzymes: Sequence[Enzyme], scheme: Scheme
) -> tuple[Fragment, ...]:
    """Return every piece `enzymes` free from `record` on the pair a cargo carries.

    One such piece is what a round ligates. None means the cargo was cut in two, and the halves
    re-ligate on whatever they share only to be cut again; more than one means the tube holds two
    cargoes it cannot tell apart.
    """
    return tuple(
        one
        for one in released(record, enzymes)
        if (one.left_overhang, one.right_overhang) == (scheme.entry_overhang, scheme.scar_overhang)
    )


def _ligation(
    reaction: Reaction, *, build: Build, profile: LigaseProfile | None = None
) -> tuple[Judgement, ...]:
    """Whether the ends meeting in one tube can be told apart, and how well they ligate.

    The method's own pair, and nothing besides. Every piece the ligation puts into the product
    ends on the entry overhang or the cloning scar, and each digest runs its blunt chopper beside
    the enzyme that cut those: the backbone around a cargo is left with no overhang to offer and
    drops out of the tube this reads. So a third end belongs to a molecule the round keeps, and
    the destination that has to receive the part is the only one left for it to belong to.

    A further end would also have the ligase pair two junctions one way, which is what the
    annealing half refuses: no end may anneal to another, itself included.
    """
    ends = sorted(_ends(reaction, build))
    joins = {build.scheme.entry_overhang, build.scheme.scar_overhang}
    distinguishable = set(ends) == joins and not any(
        one == reverse_complement(other) for one in ends for other in ends
    )
    told = Judgement(
        Check(
            "ends distinguishable",
            "pass" if distinguishable else "fail",
            len(ends),
            f"the ends meeting in {reaction.name} read as {', '.join(ends)}, which a ligation "
            "pairs one way"
            if distinguishable
            else f"the ends meeting in {reaction.name} read as "
            f"{', '.join(ends) or 'nothing at all'}, where this method joins on "
            f"{' and '.join(sorted(joins))}, the {len(joins)} overhangs every piece of "
            "the product ends on, and no end may anneal to another",
        ),
        reaction.name,
    )
    if not ends:
        return (told,)
    report = fidelity(ends, build.scheme.internal)
    scored = Judgement(
        Check(
            "ligation fidelity",
            None,
            report.value,
            f"{reaction.name} scores {report.value:.3f} on {report.source}"
            f"{ANOTHER_LIGASE if report.measured else ''}",
        ),
        reaction.name,
    )
    if profile is None:
        return (told, scored)
    return (told, scored, _on_target(reaction, ends, profile))


def _on_target(reaction: Reaction, ends: Sequence[str], profile: LigaseProfile) -> Judgement:
    """How often the ligase the user measured joins each of this tube's overhangs.

    A second measurement beside the fidelity score, which it leaves alone. A round's own ligase
    can make a correct join far more rarely than the matrix that scored the set, which costs
    colonies rather than product, so this warns and ranks nothing.
    """
    report = on_target(ends, profile)
    joined = ", ".join(f"{one.overhang} at {one.rate:.1f}" for one in report.rates)
    short = ", ".join(report.weak)
    return Judgement(
        Check(
            "ligation on-target rate",
            "warn" if report.weak else "pass",
            min(one.rate for one in report.rates),
            f"the ends meeting in {reaction.name} join at {joined} correct pairs per 100,000 "
            f"events, {report.label}"
            + (
                f"; {short} below the {report.floor:g} a strong pair is called at, which costs "
                "colonies and not product"
                if short
                else ""
            ),
        ),
        reaction.name,
    )


def _ends(reaction: Reaction, build: Build) -> set[str]:
    """Every overhang the molecules of a ligation present, read off the digest that made it.

    A pool naming its own cutters is read off those. The method's round is what the rest fall
    back to, where the internal enzyme opens the destination and the external releases everything
    else; a final assembly does not follow it, because the working vector gives its cassette up to
    the cargo enzyme instead.

    A digest's blunt chopper counts here as much as the enzyme that formed the junction. It is
    what leaves the backbone around a cargo with no overhang to offer, and `mbio.sites.released`
    drops a fragment blunt at either end, so naming the pair is what keeps a discarded end out of
    the tube the gate reads.
    """
    cutters: dict[Role, tuple[Enzyme, ...]] = {
        "destination": (build.scheme.internal,),
        "donor": (build.scheme.external,),
        "insert": (build.scheme.external,),
        "carrier": (build.scheme.external,),
    }
    found: set[str] = set()
    for pool in reaction.pools:
        enzymes = pool.cutters or cutters[pool.role]
        for record in pool:
            for piece in released(record, enzymes):
                found.update((piece.left_overhang, piece.right_overhang))
    return found


def _block(
    bases: str, at: int, build: Build, barcodes: Mapping[str, Sequence[str]]
) -> tuple[tuple[str, ...], str, int]:
    """Walk the barcode block from `at`, one barcode a round joined by the cloning scar.

    Returns what was read, a phrase saying where the walk stopped -- empty where it read one
    barcode for every position -- and where it stopped.
    """
    scar = build.scheme.cloning_scar
    length = build.barcode.length
    read: list[str] = []
    for position in reversed(build.positions):
        code = bases[at : at + length]
        if code not in barcodes.get(position, ()):
            return tuple(read), f"{code!r} names no part of position {position}", at
        read.append(code)
        at += length
        if len(read) < build.position_count:
            if bases[at : at + len(scar)] != scar:
                return tuple(read), f"no cloning scar follows the {position} barcode", at
            at += len(scar)
    return tuple(read), "", at


def _flanks(
    record: SequenceRecord, external: Enzyme, annealing: Sequence[str]
) -> tuple[tuple[tuple[Segment, Segment], ...], str]:
    """Where a blunt site may sit beside the cassette, read off the record: one pair a primer.

    The first span of a pair runs from the primer's footprint to the nearest releasing cut it
    faces, so a blunt site there is one placed against that cut; the second is what the first
    leaves clear of the footprint itself. A footprint is the whole annealing region, counted
    back from where its 3' end binds, so bases a site already broke are inside it. The phrase
    says what stopped the reading, empty where nothing did.
    """
    opened = find_sites(record, external)
    found: list[tuple[Segment, Segment]] = []
    for region in annealing:
        sites = find_binding_sites(region, record)
        if len(sites) != 1:
            return (), (
                f"a primer that reads a well binds it in {counted(len(sites), 'place')}, where "
                "one amplification binds it in 1"
            )
        site = sites[0]
        forward = site.strand is Strand.FORWARD
        best: tuple[Segment, Segment] | None = None
        for cut in opened:
            clear = _reach(record, *((site.end, cut.start) if forward else (cut.end, site.start)))
            if clear is None or (best and clear.end - clear.start >= best[1].end - best[1].start):
                continue
            flank = (
                _reach(record, site.end - len(region), clear.end)
                if forward
                else _reach(record, clear.start, site.start + len(region))
            )
            if flank is not None:
                best = (flank, clear)
        if best is None:
            return (), (
                f"no {external.name} site faces the primer binding at "
                f"{position_text(site.start, len(record))}"
            )
        found.append(best)
    return tuple(found), ""


def _reach(record: SequenceRecord, start: int, end: int) -> Segment | None:
    """Return the bases from `start` forward to `end` as the top strand reads them, or ``None``.

    There are none where the two meet. The reach is counted forward, so a span across the origin
    ends past the record's length. This is not `SequenceRecord.span`, which is handed a width
    rather than the far end.
    """
    length = len(record)
    if record.topology == "circular":
        start %= length
        reach = (end - start) % length
    else:
        start = max(start, 0)
        reach = end - start
    return Segment(start, start + reach) if reach > 0 else None


def _meets(record: SequenceRecord, span: Segment, other: Segment) -> bool:
    """Whether two spans of one record share a base, across the origin too."""
    return record.covers(span, other.start) or record.covers(other, span.start)


def _printed(record: SequenceRecord, span: Segment) -> str:
    """One span as a person reads it, in the one form `sequence.span_text` gives."""
    return span_text(span.start, span.end, len(record))
