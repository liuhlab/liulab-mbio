"""How a well is marked, how deeply it is read, and what reading a plate back takes.

Two routes mark a well and one judgement reads them, and `synbio.dmx` says what each
one is. The picking, the pass rule and the reformat are shared; the marking step, the plate and
the depth floor are the route's own. The two floors are not a strict and a lenient setting of
one scale: one is where consensus calling starts, the other where a reader stops trusting a
well, over different amplification and different read filters.
`docs/research/route-choice.md` section 4 compares them.

Every number a read-back prints is here, with the document it was read from beside it.
`synbio.dmx.steps` writes them up as steps.
"""

from collections.abc import Iterator, Sequence
from dataclasses import KW_ONLY, dataclass, replace

from mbio.bench import plates
from mbio.bench.materials import material
from mbio.bench.readback import WellVerdict, clean_colony_chance
from mbio.checks import Check, Status, counted
from mbio.protocol.model import (
    AmountToVolume,
    Citation,
    Component,
    Hole,
    Incubation,
    Item,
    Material,
    Move,
    Oligo,
    Plate,
    ReactionTable,
    Source,
    Stage,
    ThermocyclerProgram,
    Topic,
    Transfer,
    Well,
)
from mbio.sequence import Feature, Segment, SequenceRecord, reverse_complement
from mbio.sites import released
from mbio.verification.judge import verify
from mbio.verification.result import SequencingResult
from synbio.dmx.kit import CHAIN, GROUP_SIZE, GROUPS, Kit, KitBarcode

#: Colonies picked per design. Four is Lund's only measured anchor, and it is a build's input
#: rather than a constant of the method.
COLONIES_PER_DESIGN = 4

#: The plate each stage uses. Colonies are picked into 384-well plates and four of those are
#: compressed into one 1536-well plate, which is why the format parameter has to reach 1536.
#: Qian SI Day 3 and Day 4.1. Index PCR amplifies in the half-skirted 96-well PCR plate its
#: barcodes address, LevSeq SI step 2.
PICKED_WELLS = 384
COMPRESSED_WELLS = 1536
INDEX_WELLS = 96
PICKED_CATALOG = "Beckman Coulter #c74290"
COMPRESSED_CATALOG = "Greiner #782270"
INDEX_CATALOG = "USA Scientific #1402-9700"

#: How many picked plates one compressed plate holds.
PLATES_COMPRESSED = COMPRESSED_WELLS // PICKED_WELLS

#: Medium in a picked well, µL, and what grows in it. Qian SI Day 3.
CULTURE_UL = 60.0

#: Reaction components and target mass for Qian SI Day 4.1.
LYSATE_UL = 2.0
BARCODE_WATER_UL = 1.0
BARCODE_NG = 2.0
LIGATION_BUFFER_UL = 0.35
BSAI_UL = 0.06
SALT_T4_UL = 0.10
MASTERMIX_UL = LIGATION_BUFFER_UL + BSAI_UL + SALT_T4_UL
WELL_UL = LYSATE_UL + BARCODE_WATER_UL + MASTERMIX_UL

#: How long the picked plates stand inverted before they are compressed. Qian SI Day 4.1.
INVERT_SECONDS = 1800

#: What the compressed plate is sealed with, and the water bath that lyses it: the bath's
#: temperature and how long it holds, in seconds as the inversion is. The source's protocol text
#: and its figure disagree here, and the text is what this takes, so every DMX number comes from
#: one document. Qian SI Day 4.1; ``docs/research/figure-sources.md`` holds the disagreement.
SEAL_CATALOG = "Fisher #PCR-AS-600"
LYSIS_C = 98.0
LYSIS_SECONDS = 1800

#: What moves the liquid, and what the colonies are picked with, both Qian's. The handler is
#: cited on the move it makes; the picker is equipment, which carries no citation, so the page
#: reaches it through the Qian reference alone.
ACOUSTIC = "ECHO 525 acoustic liquid handler"
PICKER = "QPix XE Microbial Colony Picker"

#: What a quarter of a picked plate is sampled into an index plate with, and how much of
#: each well goes. LevSeq SI step 4. An acoustic handler does the same move where one is booked.
SAMPLE_UL = 1.0
MULTICHANNEL = "multichannel pipette"

#: The index PCR itself: a colony PCR straight from overnight culture, cycled with a touchdown.
#: The master mix is one well's share of the mix LevSeq states per plate, and the cycling is its
#: thermal-cycler table with the two loop lines spelled out: ten touchdown cycles and 25 more,
#: 35 in all. ``docs/research/route-b-index-pcr.md`` section 2.
INDEX_PCR_UL = 10.0
INDEX_MIX_UL = 7.0
INDEX_PRIMER_UL = 2.0
INDEX_TAQ_UL = 0.05
INDEX_DENATURE_C = 95.0
INDEX_TOUCHDOWN_C = (68.0, 63.5)
INDEX_TOUCHDOWN_STEP_C = 0.5
INDEX_PLATEAU_CYCLES = 25

#: The cycles the touchdown takes, which is every step from one end of it to the other.
INDEX_TOUCHDOWN_CYCLES = (
    round((INDEX_TOUCHDOWN_C[0] - INDEX_TOUCHDOWN_C[1]) / INDEX_TOUCHDOWN_STEP_C) + 1
)

#: The mix is made 1.5 times what a full plate takes, which is what LevSeq's per-plate table
#: spells out. Nothing published says what the surplus is for, or how to scale a part plate.
INDEX_OVERAGE = 0.5

#: Extension at the top of the touchdown, seconds: what the authors ran for a gene below 1 kb.
#: The rule is minimally one minute a kilobase, so a longer design wants it raised. SI note 5b.
INDEX_EXTENSION_SECONDS = 120

#: What the index PCR is pipetted from, LevSeq SI step 1. A catalogue number is ordered as
#: written, so each is the SI's own.
THERMOPOL_CATALOG = "NEB #B9004"
DNTP_CATALOG = "NEB #N0447"
TAQ_CATALOG = "NEB #M0267"
DMSO_CATALOG = "MP Biomedicals #194819"

#: What the Taq stock is worth, which LevSeq never states and NEB's own specification for M0267
#: does. ``docs/research/route-b-index-pcr.md`` section 9.
TAQ_STOCK_UNITS_UL = 5.0
TAQ_SOURCE_KEY = "PS-M0267"

#: Colonies a 25 cm BioAssay plate carries before picking gets hard. Qian SI Day 2.
BIOASSAY_COLONIES = 2500
BIOASSAY_CATALOG = "Corning #431111"

#: Columns a pooled 1536-well plate takes, because one saturates. Qian SI Day 4.1.
POOL_COLUMNS = 2

#: The documents these numbers were read from.
SOURCES: dict[str, Source] = {
    "Qian SI": Source(
        "Qian et al. 2026, Supplementary Information",
        edition="Nat. Commun. 10.1038/s41467-026-76740-9",
        url="https://doi.org/10.1038/s41467-026-76740-9",
        read_as="held under reference_docs/",
        date="2026-10-06",
    ),
    "LevSeq": Source(
        "Long, Y. et al. 2025, LevSeq, Supporting Information",
        url="https://doi.org/10.1021/acssynbio.4c00625",
        read_as="held under reference_docs/",
        date="2026-10-06",
    ),
    "lund-2024": Source(
        "Lund, S. et al. (2024) Highly parallelized construction of DNA from low-cost "
        "oligonucleotide mixtures using Data-optimized Assembly Design and Golden Gate. ACS "
        "Synth. Biol. 13, 745-751",
        url="https://doi.org/10.1021/acssynbio.3c00694",
        note="docs/research/synthesis-and-assembly.md",
    ),
    TAQ_SOURCE_KEY: Source(
        "New England Biolabs, Product Specification: Taq DNA Polymerase with ThermoPol Buffer",
        edition="PS-M0267S/L/X/E v2.0, effective 12 Feb 2020",
        url="https://www.neb.com/en/-/media/catalog/specifications/m/0/m0267s_l_x_e_v2.pdf",
        read_as="plain curl",
        date="2026-10-08",
        note="docs/research/route-b-index-pcr.md",
    ),
    "DMX notebook": Source(
        "Baker lab, SAPP_DMX wetlab notebook",
        url="https://github.com/bwicky/SAPP_DMX/blob/main/DMX/DMX_notebook.ipynb",
    ),
    "NEB BsaI": Source(
        "New England Biolabs, BsaI-HFv2",
        url="https://www.neb.com/en-us/products/r3733-bsai-hfv2",
    ),
    "NEB Salt-T4": Source(
        "New England Biolabs, Salt-T4 DNA Ligase",
        url="https://www.neb.com/en-us/products/m0467-salt-t4-dna-ligase",
    ),
}


@dataclass(frozen=True, slots=True)
class Route:
    """One way of marking a well, and how deep its read has to be before anyone calls it.

    The two routes differ in their marking step, their plate and their floor; the picking, the
    pass rule and the reformat are shared. Which one a build runs is the build's choice.

    Parameters
    ----------
    name
        What the marking step does: ``"barcode ligation"`` or ``"index PCR"``. It is both the
        name the page prints and the key a build names a route by.
    marking
        What the step does, in a few words.
    well_axes
        How many marks each axis addressing the well carries, in chain order. The well's address
        factorises across them.
    plate_axis
        How many marks the one axis carrying the plate carries.
    wanted_reads
        A well is called **above** this mark. Qian publishes a consensus depth above 150 and
        LevSeq's SI checklist an alignment count above 20, so neither route calls a well landing
        exactly on it. A build may raise it.
    tolerable_reads
        The mark at or above which a well still carries a verdict; `None` where the route
        publishes one number and has no warn band. LevSeq's SI routes a well at ``<=20`` into a
        proceed-with-validation branch and its Figure S1E puts the floor of detection at 10
        reads, so a well at exactly 10 warns rather than going unjudged.
    source
        The key of the `SOURCES` entry the depths were read from.
    """

    name: str
    _: KW_ONLY
    marking: str
    well_axes: tuple[int, ...]
    plate_axis: int
    wanted_reads: int
    tolerable_reads: int | None
    source: str

    @property
    def wells_per_plate(self) -> int:
        """How many wells the axes addressing a well can tell apart."""
        total = 1
        for axis in self.well_axes:
            total *= axis
        return total

    @property
    def capacity(self) -> int:
        """How many wells the route addresses in all, over every plate it tells apart."""
        return self.wells_per_plate * self.plate_axis


#: Four DMX barcodes a well, three groups addressing the well and the fourth the plate, one
#: barcode across a whole plate from a reservoir. 24 x 24 x 24 is 13,824 against the 1,536 a
#: compressed plate needs. Depth from Qian SI, "Generation of consensus sequences".
ROUTE_LIGATION = Route(
    "barcode ligation",
    marking="ligate one barcode from each of the four kit groups into the construct, in lysate",
    well_axes=(GROUP_SIZE, GROUP_SIZE, GROUP_SIZE),
    plate_axis=GROUP_SIZE,
    wanted_reads=150,
    tolerable_reads=None,
    source="Qian SI",
)

#: One barcoded primer pair a well, 96 forward marks addressing the well and 96 reverse the
#: plate: 9,216 wells on the 192 primers already held. Twenty reads wanted, ten tolerable,
#: twenty to exceed and ten to reach, so a well at exactly twenty is called and warns, where the
#: SI's suboptimal branch puts it. LevSeq pairs the floor with a second criterion, a mean error
#: below 10%, which nothing here judges — a named hole: it is a mean over per-position base
#: counts, and a well reaches this package as a read count and a consensus call.
ROUTE_INDEX_PCR = Route(
    "index PCR",
    marking="amplify each well with one barcoded primer pair",
    well_axes=(INDEX_WELLS,),
    plate_axis=INDEX_WELLS,
    wanted_reads=20,
    tolerable_reads=10,
    source="LevSeq",
)

#: Both routes, by the name a build names one with.
ROUTES: dict[str, Route] = {
    ROUTE_LIGATION.name: ROUTE_LIGATION,
    ROUTE_INDEX_PCR.name: ROUTE_INDEX_PCR,
}

#: The title shared by the standalone and library validation protocols.
VALIDATION_TITLE = "DMX validation"

#: The job both routes are a way of doing, in the words a bench reader uses for it. A run
#: offering both titles its guidance with this, which is what puts each way's page one link
#: from what to weigh. Written to sit inside a sentence, so `READ_BACK_TITLE` opens a heading.
READ_BACK = f"run {VALIDATION_TITLE}"

#: The same job where it opens a line: the guidance topic's own heading.
READ_BACK_TITLE = READ_BACK[:1].upper() + READ_BACK[1:]


def route_choice() -> Topic:
    """Return what to weigh before doing one of the two routes, for a run offering both.

    Every figure is `docs/research/route-choice.md`'s, which is also what says which comparisons
    no source carries. Those are written as cautions and never as figures: there is no published
    cost for index PCR, no cost for either route per well, and no library size at which one
    overtakes the other.
    """
    return Topic(
        READ_BACK_TITLE,
        (
            "Both routes mark every well so that sequencing says which well a read came from, "
            "and both end with a pass or a fail for each well. Do one of them, never both.",
            "How many wells each reaches is not what picks between them, and it does not rank "
            "them the way the bench's rule of thumb does. Barcode ligation addresses more than "
            "330,000 wells from one plate of barcodes; index PCR addresses 9,216. Most runs sit "
            "well below either.",
            "Barcode ligation carries a fixed cost and a fixed delay, paid once whatever the "
            "library's size: $695 of sequencing, and five days. Because they are paid once, "
            "the whole route costs less for each design the more designs there are, falling "
            "from $19.52 a design over 100 designs to $3.38 over 2,000. Nobody has published "
            "the same table for index PCR, so no price for it, and no price per well for "
            "either route, is stated anywhere here.",
            "Index PCR runs one thermocycled reaction in every well. Qian holds the whole "
            "barcoding plate at 37 °C, then amplifies each pooled plate in three reactions.",
            "Doing neither is also a choice. Every well is then enriched for the design it was "
            "built from, and nothing firmer than that can be said: the one published purity "
            "figure, 89.3% of 929 wells at 90% clonal purity or better, was measured on short "
            "arrayed fragments under 314 bases rather than on cargo from an oligo pool, and the "
            "same work found that polyclonality grows with length. Nothing measured says the "
            "material is even. To know what a well holds, read it back.",
        ),
    )


@dataclass(frozen=True, slots=True)
class Address:
    """Which marks name one well, worked out from where the well is rather than looked up.

    Parameters
    ----------
    route
        The route whose axes this was worked out on.
    plate, well
        Which plate and which well of it, both counting from zero.
    well_marks
        One mark an axis addressing the well, each counting from one, in chain order.
    plate_mark
        The mark the whole plate carries, counting from one.
    """

    route: Route
    _: KW_ONLY
    plate: int
    well: int
    well_marks: tuple[int, ...]
    plate_mark: int

    @property
    def marks(self) -> tuple[int, ...]:
        """Every mark this well carries, the well's axes first and the plate's last."""
        return (*self.well_marks, self.plate_mark)


def address(route: Route, *, plate: int, well: int) -> Address:
    """Return the marks naming one well, factorising its address across the route's axes.

    The combination is arithmetic and no file records it, which is what keeps two plates apart
    on one flow cell and lets a demultiplexer check an address rather than trust one.

    Raises
    ------
    ValueError
        If either index is negative, or runs past what the route addresses.

    Examples
    --------
    >>> address(ROUTE_LIGATION, plate=0, well=25).marks
    (2, 2, 1, 1)
    >>> address(ROUTE_INDEX_PCR, plate=2, well=0).marks
    (1, 3)
    """
    if plate < 0 or well < 0:
        raise ValueError(f"a well's address counts from zero, got plate {plate} and well {well}")
    if well >= route.wells_per_plate:
        raise ValueError(
            f"the {route.name} route tells {route.wells_per_plate} wells of a plate apart, and "
            f"well "
            f"{well} is past the last of them"
        )
    if plate >= route.plate_axis:
        raise ValueError(
            f"the {route.name} route tells {route.plate_axis} plates apart, and plate {plate} is "
            "past the last of them"
        )
    marks: list[int] = []
    left = well
    for axis in route.well_axes:
        marks.append(left % axis + 1)
        left //= axis
    return Address(route, plate=plate, well=well, well_marks=tuple(marks), plate_mark=plate + 1)


def barcodes_for(kit: Kit, one: Address) -> tuple[KitBarcode, ...]:
    """Return the four kit barcodes an address names, in chain order.

    Raises
    ------
    ValueError
        If the address was not worked out on the barcode ligation route, which the kit marks.
    """
    if one.route is not ROUTE_LIGATION:
        raise ValueError(
            f"the DMX barcode kit marks a well on the {ROUTE_LIGATION.name} route, and this "
            f"address was worked out on the {one.route.name} route"
        )
    return tuple(kit.at(group, mark) for group, mark in enumerate(one.marks, start=1))


def depth_check(route: Route, reads: int, *, wanted: int | None = None) -> Check:
    """Return the verdict on whether a well was read deeply enough to call.

    A well below the route's tolerable depth carries **no verdict**, not a failure: it is read
    again or picked again, and reformatting does not compact it out. From the tolerable mark up
    to the wanted one it warns; above the wanted one it passes. A route with no tolerable mark
    has no warn band. `wanted` raises the route's own mark, which a build may do and may not
    lower.

    Raises
    ------
    ValueError
        If `reads` is negative, or `wanted` is below the route's own mark.

    Examples
    --------
    >>> depth_check(ROUTE_INDEX_PCR, 12).status, depth_check(ROUTE_INDEX_PCR, 4).status
    ('warn', None)
    >>> depth_check(ROUTE_INDEX_PCR, 10).status
    'warn'
    """
    if reads < 0:
        raise ValueError(f"a well cannot carry {reads} reads")
    mark = route.wanted_reads if wanted is None else wanted
    if mark < route.wanted_reads:
        raise ValueError(
            f"the {route.name} route wants {route.wanted_reads} reads a well, and that mark "
            f"may be raised, not lowered to {mark}"
        )
    status: Status | None = None
    if reads > mark:
        status = "pass"
    elif route.tolerable_reads is not None and reads >= route.tolerable_reads:
        status = "warn"
    tolerated = "" if route.tolerable_reads is None else f" and tolerates {route.tolerable_reads}"
    return Check(
        "reads_per_well",
        status,
        float(reads),
        f"the {route.name} route wants more than {mark} reads a well{tolerated}; below that no "
        "well is deep enough to call",
    )


def judge_well(
    well: Well,
    *,
    route: Route,
    reads: int,
    called: Sequence[str],
    designed: str,
    wanted: int | None = None,
) -> WellVerdict:
    """Judge one well: deep enough to call, and then a verification of its designed region.

    The two questions run in that order, which is why a shallow well is never a failure. The
    first consensus is the well's result and any further one makes it mixed; the whole designed
    region is the one region, so any disagreement in it fails the well, and bases a consensus
    carries beyond it fail nothing. A consensus that leaves a designed base unread fails too,
    where a general verification gives such a base no verdict: the call spans the well's whole
    amplicon, so a base it does not read is missing rather than out of reach, whether the call
    stops short of it or holds an ``N`` there. No consensus at all carries no verdict.

    Raises
    ------
    ValueError
        For any reason `depth_check`, `mbio.verification.judge.verify` or a result refuses,
        such as an empty designed region.
    """
    depth = depth_check(route, reads, wanted=wanted)
    if depth.status is None:
        return WellVerdict(well, (depth,))
    if not designed:
        raise ValueError("a well is judged against a designed region, and this one is empty")
    record = SequenceRecord(designed, name="designed region")
    region = Feature("designed region", "misc_feature", (Segment(0, len(record)),))
    results: tuple[SequencingResult, ...] = ()
    if called:
        first, *others = called
        name = f"{well.plate} {well.well}"
        results = (SequencingResult(name, first, reads=reads, others=tuple(others)),)
    verification = verify(record, results, (region,))
    checks = verification.checks
    if results and verification.placements[0].span is not None:
        checks = tuple(
            _left_unread(one, len(record)) if one.status is None else one for one in checks
        )
    return WellVerdict(well, (depth, *checks, *verification.result_checks))


def _left_unread(check: Check, length: int) -> Check:
    """Return a designed region a called consensus left bases of unread, failed.

    `verify` names the unread bases after ``unread:`` in the detail, and its check's value is
    how many bases were read.
    """
    where = check.detail.partition(" unread: ")[2].split("; ")[0]
    missing = counted(length - int(check.value), "designed base")
    return replace(check, status="fail", detail=f"the consensus leaves {missing} unread: {where}")


@dataclass(frozen=True, slots=True)
class Design:
    """One design a well may be read back for, and how many pieces it was assembled from.

    Parameters
    ----------
    name
        What the design is called.
    fragments
        How many pieces were joined to build it, which is what its chance of a clean colony
        falls with.
    """

    name: str
    fragments: int

    def __post_init__(self) -> None:
        """Refuse a design built from no piece at all."""
        if self.fragments < 1:
            raise ValueError(
                f"{self.name} is built from at least one fragment, got {self.fragments}"
            )

    @property
    def chance(self) -> float:
        """The chance one picked colony carries a clean copy, by `clean_colony_chance`."""
        return clean_colony_chance(self.fragments)


def validated(designs: Sequence[Design], floor: int | None) -> tuple[Design, ...]:
    """Return the designs a fragment-count floor reads back, in the order they were given.

    No floor reads nothing, because validation is optional and a library headed for a pooled
    screen takes its identity from that screen. A floor of zero reads every design. Nothing here
    supplies a default: `clean_colony_chance` gives a design's chance of a clean colony, not the
    chance worth paying to check, and that is the build's own call.

    Raises
    ------
    ValueError
        If the floor is negative.

    Examples
    --------
    >>> some = (Design("short", 2), Design("long", 8))
    >>> [one.name for one in validated(some, 5)], validated(some, None)
    (['long'], ())
    """
    if floor is None:
        return ()
    if floor < 0:
        raise ValueError(f"a fragment-count floor counts fragments, and {floor} is below none")
    return tuple(one for one in designs if one.fragments >= floor)


def plate_groups(
    designs: Sequence[Design],
    *,
    colonies: int = COLONIES_PER_DESIGN,
    by_fragments: bool = False,
) -> tuple[tuple[Design, ...], ...]:
    """Return the designs one barcoding plate holds, a plate at a time, in picking order.

    A barcoding plate is pooled whole and the pool is amplified in one reaction, so every well
    on it competes with every other. `by_fragments` gives each fragment count its own plates,
    the lowest count first, so a design built from two pieces never competes with one built from
    seven; without it a plate is filled in the order the designs were given. Either way a design
    keeps its colonies on one plate, and a count that overruns a plate takes a second.

    Raises
    ------
    ValueError
        If fewer than one colony a design is picked, or one design's colonies fill no plate.

    Examples
    --------
    >>> some = (Design("a", 2), Design("b", 7), Design("c", 2))
    >>> [[one.name for one in group] for group in plate_groups(some, by_fragments=True)]
    [['a', 'c'], ['b']]
    >>> [[one.name for one in group] for group in plate_groups(some)]
    [['a', 'b', 'c']]
    """
    if colonies < 1:
        raise ValueError(f"{colonies} colonies a design reads nothing back")
    fits = COMPRESSED_WELLS // colonies
    if fits < 1:
        raise ValueError(
            f"{colonies} colonies a design do not fit a {COMPRESSED_WELLS}-well barcoding plate"
        )
    counts = (
        [
            [one for one in designs if one.fragments == pieces]
            for pieces in sorted({one.fragments for one in designs})
        ]
        if by_fragments
        else [list(designs)]
    )
    return tuple(
        tuple(count[at : at + fits]) for count in counts for at in range(0, len(count), fits)
    )


def refuse_unclonal(cargo: str, *, clonal: bool) -> None:
    """Refuse to read back cargo nobody can pick a colony from.

    DMX takes any cargo and a design's name does not say which kind it is, so the caller names
    its cargo and says whether it arrives as colonies.

    Raises
    ------
    ValueError
        If the cargo is not clonal.
    """
    if clonal:
        return
    raise ValueError(
        "DMX reads clonal material: it spots each design from its archive plate, picks colonies "
        "off it and grows every pick under the destination's own selection. There is no colony "
        f"to pick and no marker to select on in {cargo}"
    )


def selected_on(selection: str) -> str:
    """Return what a plate of this read's transformants carries, named or left to the record.

    The drug is the vector's, read off its marker by the caller: this method's own DMX vector is
    not the one the published protocol was written for, and naming that one sends a reader to an
    empty plate.
    """
    return selection or "the vector's own antibiotic"


def picked_plate(name: str, colonies: int, selection: str = "") -> Plate:
    """Return one plate of picked colonies: `colonies` wells of selective medium.

    Picking fills one quarter of the plate at a time, in the order a head built for the index
    format covers it. A part-filled plate then gives full index plates rather than part-filled
    ones, no reverse mark is spent on a plate that is mostly empty, and a design's colonies stay
    together.

    Raises
    ------
    ValueError
        If more colonies are picked than the format holds.

    Examples
    --------
    >>> picked = picked_plate("picked 1", 288)
    >>> picked.wells, len(picked.labels), picked.labels["B1"]
    (384, 288, 'quarter 3')
    """
    if colonies > PICKED_WELLS:
        raise ValueError(f"{colonies} colonies do not fit a {PICKED_WELLS}-well plate")
    labels: dict[str, str] = {}
    left = colonies
    for number, quarter in enumerate(plates.interleave(PICKED_WELLS, INDEX_WELLS), start=1):
        labels |= dict.fromkeys(quarter[: max(left, 0)], f"quarter {number}")
        left -= len(quarter)
    return plates.plate(
        name,
        PICKED_WELLS,
        catalog=PICKED_CATALOG,
        holds=f"one picked colony each in {CULTURE_UL:g} µL low-salt LB with "
        f"{selected_on(selection)}",
        labels=labels,
        note=f"{colonies} of {PICKED_WELLS} wells picked, a quarter at a time",
    )


def _picked_sizes(wells: int) -> list[int]:
    """How many colonies each picked plate takes to hold `wells`, the last one part-filled."""
    full, rest = divmod(wells, PICKED_WELLS)
    return [PICKED_WELLS] * full + ([rest] if rest else [])


def compressed_plate(name: str, fragments: int = 0) -> Plate:
    """Return the plate four picked plates are compressed into, where the barcoding runs.

    `fragments` is the one fragment count this plate holds, where a read groups its designs by
    that count; zero leaves the note silent, as a plate holding whatever was picked into it is.
    """
    note = f"{PLATES_COMPRESSED} picked plates to one"
    if fragments:
        note = f"designs in {counted(fragments, 'fragment')}; up to {note}"
    return plates.plate(
        name,
        COMPRESSED_WELLS,
        catalog=COMPRESSED_CATALOG,
        holds=f"{WELL_UL:g} µL: {LYSATE_UL:g} µL lysate, barcodes, water and mastermix",
        note=note,
    )


def index_plate(name: str, samples: int, *, plate: int = 0) -> Plate:
    """Return one index plate: each well amplified with the pair its address names.

    Raises
    ------
    ValueError
        If more samples are given than the plate holds, or `plate` is past the last the route
        tells apart.

    Examples
    --------
    >>> index_plate("index 1", 3, plate=1).labels["A2"]
    'forward 2, reverse 2'
    """
    if samples > INDEX_WELLS:
        raise ValueError(f"{samples} samples do not fit a {INDEX_WELLS}-well plate")
    labels = {}
    names = plates.plate(name, INDEX_WELLS).well_names
    for well in range(samples):
        one = address(ROUTE_INDEX_PCR, plate=plate, well=well)
        labels[names[well]] = f"forward {one.well_marks[0]}, reverse {one.plate_mark}"
    return plates.plate(
        name,
        INDEX_WELLS,
        catalog=INDEX_CATALOG,
        holds="one barcoded PCR each, the pair its own address names",
        labels=labels,
        note=f"plate mark {plate + 1}; {samples} of {INDEX_WELLS} wells used",
    )


def compression(picked: Sequence[Plate], compressed: Plate) -> Transfer:
    """Return the acoustic move of every picked well into the compressed plate.

    A well that failed is simply left out of `picked`'s seating, so the destination is dense:
    compaction and a plain acoustic transfer are one shape.

    Raises
    ------
    ValueError
        If the picked wells do not fit the compressed plate.

    Examples
    --------
    >>> one = compression([picked_plate("picked 1", 2)], compressed_plate("lysate"))
    >>> one.moves[0].volume_ul, one.instrument
    (2.0, 'ECHO 525 acoustic liquid handler')
    """
    wells = [
        Well(plate.name, name)
        for plate in picked
        for name in (plate.labels or dict.fromkeys(plate.well_names))
    ]
    return plates.compact(
        wells,
        compressed,
        LYSATE_UL,
        title=f"Compress {len(picked)} picked plates into {compressed.name}",
        instrument=ACOUSTIC,
        note=(
            f"Invert the picked plates for {INVERT_SECONDS // 60} minutes first, so the cells "
            "gather at the meniscus"
        ),
        citation=Citation("Qian SI", "Day 4.1"),
    )


def sampling(picked: Plate, index: Sequence[Plate]) -> tuple[Transfer, ...]:
    """Return the index PCR move out of one picked plate: a quarter of it into each index plate.

    A 384-well plate's wells sit at half a 96-well plate's spacing, so one well in four lines up
    under a standard multichannel head and the plate is covered in four passes. A quarter nobody
    picked into is no index plate and no move, which is what keeps a part-filled picked plate
    giving full index plates.

    Raises
    ------
    ValueError
        If the picked plate holds no colony, or `index` is not one plate per filled quarter.

    Examples
    --------
    >>> moves = sampling(picked_plate("picked 1", 288), [index_plate("index 1", 96)] * 3)
    >>> len(moves), len(moves[0].moves), moves[0].instrument
    (3, 96, 'multichannel pipette')
    """
    filled = picked.labels or dict.fromkeys(picked.well_names)
    quarters = [
        tuple(name for name in quarter if name in filled)
        for quarter in plates.interleave(picked.wells, INDEX_WELLS)
    ]
    taken = [one for one in quarters if one]
    if not taken:
        raise ValueError(f"{picked.name} holds no picked colony to sample")
    if len(taken) != len(index):
        raise ValueError(
            f"{picked.name} was picked into {len(taken)} quarter(s) and {len(index)} index "
            "plate(s) were given; one index plate covers one quarter"
        )
    return tuple(
        plates.compact(
            [Well(picked.name, name) for name in quarter],
            plate,
            SAMPLE_UL,
            title=f"Sample a quarter of {picked.name} into {plate.name}",
            instrument=MULTICHANNEL,
            note="one well in four, which is the spacing a head built for the index format reads",
            citation=Citation("LevSeq", "step 4"),
        )
        for quarter, plate in zip(taken, index, strict=True)
    )


@dataclass(frozen=True, slots=True)
class _Layout:
    """How one read's wells fall into plates: what each plate holds and what it pools.

    Parameters
    ----------
    sizes
        Colonies each picked plate takes, in picking order.
    pooled
        Picked plates each barcoding plate pools, in pouring order.
    fragments
        The one fragment count each barcoding plate holds, zero where it holds whatever was
        picked into it.
    """

    sizes: tuple[int, ...]
    pooled: tuple[int, ...]
    fragments: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class Validation:
    """Which designs are read back, on which route, and the plates that takes.

    Picking is shared and sized once, because the picking format no longer differs by route: one
    well a colony a design, filled a quarter of a plate at a time. Each route's own plates follow
    from those wells.

    Parameters
    ----------
    route
        The route the build named.
    designs
        The designs read back, which `validated` chose from the build's floor.
    floor
        That floor, carried so the protocol can print it beside each design's chance.
    colonies
        Colonies picked per design.
    selection
        What to plate on, read off the vector's own marker by the caller. Empty where the record
        annotates none, and every plate then says so rather than naming a drug.
    index_plate
        What the lab calls the prepared plate of barcoded primer pairs the index PCR route takes
        one pair of per well. Empty, the step says no more than that a prepared plate is wanted,
        and `INDEX_MARKS` stands.
    by_fragments
        Whether each fragment count takes its own plates, which `plate_groups` works out. It
        changes what the barcode ligation route pours, that being the route whose plate is
        pooled and amplified whole; the index PCR route amplifies a well at a time and groups
        nothing, so the flag is safe to pass whichever route a run names.
    """

    route: Route
    designs: tuple[Design, ...]
    _: KW_ONLY
    floor: int
    colonies: int = COLONIES_PER_DESIGN
    selection: str = ""
    index_plate: str = ""
    by_fragments: bool = False

    def __post_init__(self) -> None:
        """Refuse a read of no design, or of no colony per design."""
        if not self.designs:
            raise ValueError("a validation reads at least one design; a floor reading none is None")
        if self.colonies < 1:
            raise ValueError(f"{self.colonies} colonies a design reads nothing back")

    def check_barcode_capacity(self) -> None:
        """Refuse a barcode ligation run that exhausts its plate marks."""
        if self.route is ROUTE_LIGATION:
            plates_needed = len(self.pooled)
            if plates_needed > self.route.plate_axis:
                raise ValueError(
                    f"barcode ligation needs {plates_needed} barcoding plates; one run can mark "
                    f"at most {self.route.plate_axis}. Split the designs into separate runs."
                )

    @property
    def wells(self) -> int:
        """How many wells the read takes: one a colony a design."""
        return len(self.designs) * self.colonies

    @property
    def grouped(self) -> bool:
        """Whether this read groups its plates: only the route pooling a plate whole does."""
        return self.by_fragments and self.route is ROUTE_LIGATION

    @property
    def groups(self) -> tuple[tuple[Design, ...], ...]:
        """The designs each barcoding plate holds, a plate at a time, by `plate_groups`."""
        return plate_groups(self.designs, colonies=self.colonies, by_fragments=self.grouped)

    @property
    def _layout(self) -> _Layout:
        """Where this read's wells fall, which is the one place the grouping is decided.

        Grouped, each group is picked into plates of its own and pooled into one barcoding plate,
        so no plate holds two fragment counts and a plate pools fewer picked plates where its
        count fills fewer. Ungrouped, picking is sized across the read whole and every
        `PLATES_COMPRESSED` picked plates make one barcoding plate.
        """
        if not self.grouped:
            across = _picked_sizes(self.wells)
            whole = [
                min(PLATES_COMPRESSED, len(across) - at)
                for at in range(0, len(across), PLATES_COMPRESSED)
            ]
            return _Layout(tuple(across), tuple(whole), (0,) * len(whole))
        sizes: list[int] = []
        pooled: list[int] = []
        fragments: list[int] = []
        for group in self.groups:
            each = _picked_sizes(len(group) * self.colonies)
            sizes += each
            pooled.append(len(each))
            fragments.append(group[0].fragments)
        return _Layout(tuple(sizes), tuple(pooled), tuple(fragments))

    @property
    def picked(self) -> tuple[Plate, ...]:
        """The picked plates, each filled a quarter at a time and the last one part-filled."""
        return tuple(
            picked_plate(f"picked {number}", size, self.selection)
            for number, size in enumerate(self._layout.sizes, start=1)
        )

    @property
    def compressed(self) -> tuple[Plate, ...]:
        """The barcode ligation plates, one for every pool `_layout` lays the picked plates in."""
        self._only(ROUTE_LIGATION)
        return tuple(
            compressed_plate(f"lysate {number}", fragments)
            for number, fragments in enumerate(self._layout.fragments, start=1)
        )

    @property
    def compressions(self) -> tuple[Transfer, ...]:
        """The acoustic move into each barcoding plate: the picked plates that plate pools."""
        self._only(ROUTE_LIGATION)
        picked = self.picked
        made: list[Transfer] = []
        at = 0
        for taken, plate in zip(self.pooled, self.compressed, strict=True):
            made.append(compression(picked[at : at + taken], plate))
            at += taken
        return tuple(made)

    @property
    def pooled(self) -> tuple[int, ...]:
        """How many picked plates each barcoding plate pools, in the order they are poured."""
        return self._layout.pooled

    @property
    def index(self) -> tuple[Plate, ...]:
        """The index plates, one a filled quarter, marked in one run across the run."""
        self._only(ROUTE_INDEX_PCR)
        made: list[Plate] = []
        for one in self.picked:
            left = len(one.labels)
            while left > 0:
                made.append(
                    index_plate(f"index {len(made) + 1}", min(left, INDEX_WELLS), plate=len(made))
                )
                left -= INDEX_WELLS
        return tuple(made)

    @property
    def plates(self) -> tuple[Plate, ...]:
        """Every plate this read pours, so each well a transfer names has one drawn for it."""
        rest = self.index if self.route is ROUTE_INDEX_PCR else self.compressed
        return (*self.picked, *rest)

    def _only(self, route: Route) -> None:
        """Refuse a plate the other route never pours.

        Raises
        ------
        ValueError
            If this validation runs the other route.
        """
        if self.route is not route:
            raise ValueError(
                f"only the {route.name} route pours this plate, and this read runs the "
                f"{self.route.name} route"
            )


def validation(
    route: Route,
    designs: Sequence[Design],
    floor: int | None,
    *,
    colonies: int = COLONIES_PER_DESIGN,
    selection: str = "",
    index_plate: str = "",
    by_fragments: bool = False,
) -> Validation | None:
    """Return what reading `designs` back on `route` takes, or `None` where the floor reads none.

    `None` is the answer for a build that states no floor and for one whose floor is above
    every design: either way nothing is read, and a protocol then carries no validation at all.

    `selection` is what the caller read off the vector's marker. Left empty, every plate says
    the vector's own antibiotic rather than naming one this read cannot know.

    `index_plate` is what the lab calls its prepared plate of barcoded primer pairs, which only
    the index PCR route takes.

    `by_fragments` gives each fragment count its own barcoding plates, so a pooled plate holds
    one count. Left off, a plate is filled in the order the designs were given.

    Raises
    ------
    ValueError
        If the floor is negative, or fewer than one colony a design is picked.

    Examples
    --------
    >>> validation(ROUTE_INDEX_PCR, (Design("one", 4),), 2).wells
    4
    >>> validation(ROUTE_INDEX_PCR, (Design("one", 4),), None) is None
    True
    """
    if floor is None:
        return None
    read = validated(designs, floor)
    if not read:
        return None
    return Validation(
        route,
        read,
        floor=floor,
        colonies=colonies,
        selection=selection,
        index_plate=index_plate,
        by_fragments=by_fragments,
    )


#: What a read-back hands on, under the names a chain matches by. They are this method's and not
#: one caller's: every run that reads a plate back leaves one clone a well and a verdict a well.
PICKED_PLATE = Item("clonal picked plate", "one well a picked colony, each well one clone")
WELL_CALLS = Item("well calls", "a pass or a fail a well, and which design each well holds")


def marking_stock(one: Validation | None) -> Item | None:
    """Return the lab stock the chosen route marks with, which no protocol of a run makes.

    `None` where nothing is read back and no well is marked at all. Both routes take stock the
    lab prepares once and a run calls for, so it is a run's input wherever a read-back stands.
    The index plate a build named is said beside it; the item keeps its own name, which is what
    a chain hands it over by.
    """
    if one is None:
        return None
    if one.route is ROUTE_LIGATION:
        return Item(
            "DMX barcode kit",
            "the lab's own barcoding plasmids, one group a picked plate",
            storage="-20 °C",
        )
    named = f"{one.index_plate}, " if one.index_plate else "the lab's own index primers, "
    return Item(
        "Barcoded index primer plate",
        f"{named}prepared once and called for by a run",
        spec=("1 µM each",),
        storage="-20 °C",
    )


#: The index PCR marks, which the package holds none of. The published annealing regions bind the
#: DMX vector verbatim; which 192 index sequences sit on their 5' ends is a plate the lab holds,
#: as the barcode ligation kit is. ``docs/research/route-b-index-primers.md`` §7.
INDEX_MARKS = Hole(
    "IDX1",
    "no index mark set is named for the barcoded primer pairs",
    "lab",
    where="index PCR, the pair marking one well",
    filled_by="the prepared primer plate the lab holds",
)


def index_pcr_reaction(reactions: int = 1) -> ReactionTable:
    """Return LevSeq's index PCR, one `INDEX_PCR_UL` µL reaction a well.

    The first five lines are the master mix, each one well's share of the mix LevSeq states per
    plate; at `INDEX_OVERAGE` they scale back to that table. The pair and the culture go in a
    well at a time, because each well takes its own pair. LevSeq never gives the Taq stock, so
    the unit count comes from the supplier's own specification.

    Examples
    --------
    >>> round(sum(one.volume_ul for one in index_pcr_reaction().components), 2)
    10.0
    >>> index_pcr_reaction().mix_volumes(96)[:4]
    (144.0, 28.8, 7.2, 57.6)
    """
    mix = Citation("LevSeq", "step 1")
    return ReactionTable(
        (
            Component("ThermoPol Reaction Buffer", 1.0, stock="10X", final="1X", citation=mix),
            Component("dNTP mix", 0.2, stock="10 mM each", final="0.2 mM each", citation=mix),
            Component(
                "Taq DNA Polymerase",
                INDEX_TAQ_UL,
                stock=f"{TAQ_STOCK_UNITS_UL:g} U/µL",
                final=f"{INDEX_TAQ_UL * TAQ_STOCK_UNITS_UL:g} units",
                citation=mix,
            ),
            Component("DMSO", 0.4, stock="100%", final="4% (v/v)", citation=mix),
            Component("Nuclease-free water", 5.35, citation=mix),
            Component(
                "Barcoded primer mix",
                INDEX_PRIMER_UL,
                stock="1 µM each",
                final="0.2 µM each",
                master_mix=False,
                citation=Citation("LevSeq", "step 3"),
            ),
            Component(
                "Overnight culture",
                SAMPLE_UL,
                master_mix=False,
                citation=Citation("LevSeq", "step 4"),
            ),
        ),
        title="Index PCR, one well a sample",
        reactions=reactions,
        overage=INDEX_OVERAGE,
    )


def index_pcr_program() -> ThermocyclerProgram:
    """Return LevSeq's touchdown program, the SI's two loop lines as two stages.

    The touchdown is one stage of `INDEX_TOUCHDOWN_CYCLES` cycles whose annealing step drops
    `INDEX_TOUCHDOWN_STEP_C` a cycle, across `INDEX_TOUCHDOWN_C`; `INDEX_PLATEAU_CYCLES` more
    anneal and extend together at the top of it.

    Examples
    --------
    >>> touchdown = index_pcr_program().stages[1]
    >>> anneal = touchdown.incubations[1]
    >>> anneal.temperature_c, anneal.delta_c, anneal.last_c(touchdown.cycles)
    (68.0, -0.5, 63.5)
    """
    cite = Citation("LevSeq", "thermal cycler table")
    top = INDEX_TOUCHDOWN_C[0]
    denature = Incubation("Denature", INDEX_DENATURE_C, 20, citation=cite)
    return ThermocyclerProgram(
        (
            Stage((Incubation("Initial denaturation", INDEX_DENATURE_C, 300, citation=cite),)),
            Stage(
                (
                    denature,
                    Incubation("Anneal", top, 20, delta_c=-INDEX_TOUCHDOWN_STEP_C, citation=cite),
                    Incubation("Extend", top, INDEX_EXTENSION_SECONDS, citation=cite),
                ),
                cycles=INDEX_TOUCHDOWN_CYCLES,
            ),
            Stage(
                (
                    denature,
                    Incubation("Anneal and extend", top, INDEX_EXTENSION_SECONDS, citation=cite),
                ),
                cycles=INDEX_PLATEAU_CYCLES,
            ),
            Stage((Incubation("Final extension", top, 300, citation=cite),)),
            Stage((Incubation("Hold", 4.0, None, citation=cite),)),
        ),
        title="Index PCR",
    )


#: The enzyme the barcode ligation runs: the kit's barcodes and the entry vector's own BsaI pair
#: both carry it, and that pair is what the chain closes the circle on. The pair is this method's,
#: not iGGA's — the vector carried it before iGGA asked for anything, and releasing the cargo into
#: the working vector is the same pair's other job. iGGA added the PmeI sites and nothing else,
#: so no read-back depends on it. ``docs/research/synthesis-and-assembly-barcode-kit.md``, and
#: ``docs/adr/0025-dmx-entry-vector-carries-the-external-stuffers.md`` for what iGGA did add.
LIGATION_ENZYME = "BsaI"


def barcode_ligation_pieces() -> int:
    """Return the pieces one barcode ligation joins: one barcode a kit group, and the design.

    A well holds one colony's lysate, so its design is a single closed plasmid however many
    fragments built it, and that plasmid is the piece shutting the circle the kit's barcodes
    chain across. Every well of every plate joins the same count, which is the kit's.

    Examples
    --------
    >>> barcode_ligation_pieces()
    5
    """
    return GROUPS + 1


def barcode_ligation_program() -> ThermocyclerProgram:
    """Return Qian's incubations for ligating barcodes in lysate."""
    day = Citation("Qian SI", "Day 4.1")
    return ThermocyclerProgram(
        (
            Stage(
                (
                    Incubation("Ligate", 37, 3600),
                    Incubation("Heat", 60, 300),
                    Incubation("Hold", 4, None),
                ),
                citation=day,
            ),
        ),
        title="Barcode ligation",
    )


BARCODE_ASSIGNMENTS_FILE = "dmx-barcode-assignments.tsv"
READBACK_PRIMERS_FILE = "dmx-readback-primers.tsv"
BARCODE_FILES = (BARCODE_ASSIGNMENTS_FILE, READBACK_PRIMERS_FILE)


def _barcode_wells(one: Validation) -> Iterator[tuple[str, tuple[int, int, Move]]]:
    """Pair picked designs with their lysate transfers in picking order."""
    ordered_designs = (
        (design.name for group in one.groups for design in group for _ in range(one.colonies))
        if one.grouped
        else (design.name for design in one.designs for _ in range(one.colonies))
    )
    locations = (
        (number, well, move)
        for number, transfer in enumerate(one.compressions)
        for well, move in enumerate(transfer.moves)
    )
    return zip(ordered_designs, locations, strict=True)


def passing_representatives(one: Validation, verdicts: Sequence[WellVerdict]) -> dict[str, Well]:
    """Select each design's first passing original live well, from lysate-well calls."""
    passing = {entry.well for entry in verdicts if entry.status == "pass"}
    selected: dict[str, Well] = {}
    for design, (_, _, move) in _barcode_wells(one):
        if move.destination in passing:
            selected.setdefault(design, move.source)
    return selected


def barcode_assignments(one: Validation, kit: Kit | None = None) -> str:
    """Return one row per sampled lysate well, linking labels to the original live wells."""
    header = (
        "design",
        "live_plate",
        "live_well",
        "lysate_plate",
        "lysate_well",
        "barcode_1",
        "barcode_2",
        "barcode_3",
        "barcode_4",
    )
    if kit is not None:
        header += tuple(f"umi_{group}_5to3" for group in range(1, GROUPS + 1))
    rows = ["\t".join(header)]
    for design, (number, well, move) in _barcode_wells(one):
        selected = address(one.route, plate=number, well=well)
        if kit is None:
            labels = tuple(f"DMX_{group}_{mark}" for group, mark in enumerate(selected.marks, 1))
        else:
            barcodes = barcodes_for(kit, selected)
            labels = (
                *(barcode.name for barcode in barcodes),
                *(barcode.umi for barcode in barcodes),
            )
        source, dest = move.source, move.destination
        rows.append("\t".join((design, source.plate, source.well, dest.plate, dest.well, *labels)))
    return "\n".join(rows) + "\n"


def barcode_master_mix(one: Validation) -> ReactionTable:
    """Return the shared mix each ligation well takes."""
    return ReactionTable(
        (
            Component(
                "T4 DNA Ligase Buffer",
                LIGATION_BUFFER_UL,
                stock="10×",
                citation=Citation("DMX notebook", "GGA master mix"),
            ),
            Component(
                "BsaI-HFv2",
                BSAI_UL,
                stock="20 U/µL",
                final="1.2 U",
                citation=Citation("NEB BsaI", "Stock concentration"),
            ),
            Component(
                "Salt-T4 DNA Ligase",
                SALT_T4_UL,
                stock="400 U/µL",
                final="40 U",
                citation=Citation("NEB Salt-T4", "Stock concentration"),
            ),
        ),
        title="Barcode ligation master mix",
        reactions=one.wells,
    )


#: The three pairs that read a barcoded well back, each as ``((forward name, bases), (reverse
#: name, bases))``. Qian SI Supplementary Table 4 lists each reverse primer before its forward
#: partner. Every one of the six binds a constant region of the kit's own barcodes, facing
#: outward across the design, so a pair amplifies only round a closed circle:
#: ``docs/adr/0035-a-read-back-product-is-predicted-on-the-molecule-the-well-holds.md``.
READBACK_PAIRS: tuple[tuple[tuple[str, str], tuple[str, str]], ...] = (
    (("DMX 2_fw", "CTGGTTGGGATCAGTCGCTTAGTGC"), ("DMX 1_rv", "TCATGCCGCGACGCATACTTTAGAC")),
    (("DMX 4_fw", "CGACACCGAACGTGCGACAAAACTA"), ("DMX 3_rv", "CTGGGTACTGTCCCAAGGACCACTC")),
    (("DMX 6_fw", "TTTATTCAGGGCACTACCCGGAGCT"), ("DMX 5_rv", "CTCTGCGACCTAGCCGGTTTATCCA")),
)

#: What a read-back reaction is judged on, named once for both halves of the judgement: the
#: product a run holding the molecules predicts, and the reason a run holding none reports.
#: The reactions are this method's, so the name is too.
READBACK = "read-back products"


def readback_coverage(one: Validation, kit: Kit | None = None) -> Check:
    """Return how many of this route's read-back PCRs this run judged, and what it lacked.

    None of them, on this path, and the verdict is therefore **none at all** with the reason
    rather than a pass. A read-back takes a design as a name and a count of its fragments,
    which is what lets any clonal stock a lab holds be read back, so a run planned from a sheet
    alone holds no template to predict a product on. A run that does hold the loaded plasmids
    judges the same reactions on the molecules themselves.

    The kit is read too, because the barcode ligation route's template is chained from it. A
    run holding the kit and no design still lacks a template, so naming both is what keeps the
    reason from reading as the kit's fault alone.

    Examples
    --------
    >>> readback_coverage(validation(ROUTE_INDEX_PCR, [Design("one", 3)], 1)).status is None
    True
    """
    reads = len(READBACK_PAIRS) if one.route is ROUTE_LIGATION else 1
    lacking = ["bases for any design, which a read-back is never given"]
    if one.route is ROUTE_LIGATION and kit is None:
        lacking.append("barcode kit to chain a template from")
    return Check(
        READBACK,
        None,
        0,
        f"0 of {counted(reads, 'read-back PCR')} on the {one.route.name} route was predicted on "
        f"its own template: this run holds no {', and no '.join(lacking)}",
    )


def barcoded_template(kit: Kit, design: str, *, name: str = "") -> SequenceRecord:
    """Return the molecule barcode ligation makes of one design: the four barcodes and it, closed.

    The kit chains its four barcodes between two fixed overhangs and the design is the fifth
    piece shutting the circle, so the product is **circular**. Every read-back pair binds two
    adjacent barcodes facing outward, so each amplifies the long way round, through the
    remaining barcodes and across the design; the same five pieces concatenated in a line
    predict no product at all. A span across the origin is what
    `docs/adr/0001-coordinates.md` has it be.

    `design` is the piece a loaded entry vector gives up: its entry overhang first, and the
    overhang the chain closes on counted with the piece that follows it, as
    `mbio.sites.released` reads any fragment. One barcode a group goes in, because a pair
    binds the constant region every member of a group shares.

    The kit spells its barcodes on the other strand, so each goes in reverse complemented and
    the four read back towards the design. Each is taken as `LIGATION_ENZYME` frees it, on its
    own two overhangs, rather than by cutting its stated overhangs out of its stated sequence.

    Parameters
    ----------
    kit
        The barcodes a user holds, as `synbio.dmx.kit.read_kit` reads them.
    design
        The design's bases, beginning on the overhang the chain's head leaves.
    name
        What to call the result.

    Raises
    ------
    ValueError
        If the design does not begin on the chain's head, if a group holds no barcode, if the
        kit spells its chain on the cargo's own strand rather than the barcodes', or if the
        ligation enzyme does not free one of them on the two overhangs it states.
    """
    head = CHAIN[0]
    if not design.startswith(head):
        raise ValueError(
            f"this design begins {design[: len(head)]!r} where the kit's barcode chain closes "
            f"on {head!r}: barcode ligation can mark no design in it"
        )
    pieces = [design]
    for group in range(GROUPS, 0, -1):
        members = kit.group(group)
        if not members:
            raise ValueError(f"the kit holds no barcode of group {group}")
        pieces.append(_chained(members[0]))
    shuts = reverse_complement(kit.group(1)[0].overhang5)
    if shuts != head:
        raise ValueError(
            f"the kit's first group begins on {kit.group(1)[0].overhang5}, which reads {shuts} "
            f"where the design begins on {head}: a kit spelling its chain on the cargo's own "
            "strand closes no circle round one"
        )
    return SequenceRecord("".join(pieces), name=name, topology="circular")


def _chained(barcode: KitBarcode) -> str:
    """Return one barcode as the closed template spells it: reverse complemented, overhang first.

    Taken off a digest rather than off the row: the bases between the two cuts are what the
    ligation carries, and a row whose stated overhangs the enzyme does not leave would
    otherwise be spliced in by a substring search that cannot see the cut.

    Raises
    ------
    ValueError
        If the ligation enzyme frees anything but one piece on the two overhangs it states.
    """
    record = SequenceRecord(barcode.sequence)
    freed = [
        one
        for one in released(record, LIGATION_ENZYME)
        if (one.left_overhang, one.right_overhang) == (barcode.overhang5, barcode.overhang3)
    ]
    if len(freed) != 1:
        raise ValueError(
            f"{LIGATION_ENZYME} frees {counted(len(freed), 'piece')} of barcode "
            f"{barcode.name} on {barcode.overhang5} and {barcode.overhang3}, the pair its row "
            "states, and the chain takes one"
        )
    body = record.bases(freed[0].start + len(barcode.overhang5), freed[0].end)
    return reverse_complement(barcode.overhang3) + reverse_complement(body)


def readback_oligos(one: Validation) -> tuple[Oligo, ...]:
    """Return the three published barcode-ligation read-back primer pairs."""
    if one.route is not ROUTE_LIGATION:
        return ()
    return tuple(
        Oligo(name, sequence, purpose=f"Read-back PCR pair {number}, {direction}", stock="10 µM")
        for number, pair in enumerate(READBACK_PAIRS, 1)
        for (name, sequence), direction in zip(pair, ("forward", "reverse"), strict=True)
    )


def readback_primer_order(one: Validation) -> str:
    """Return the six read-back oligos in the same order as the protocol."""
    header = "name\tsequence_5to3\tuse\tworking_stock"
    rows = ("\t".join((p.name, p.sequence, p.purpose, p.stock)) for p in readback_oligos(one))
    return "\n".join((header, *rows)) + "\n"


def readback_reactions(one: Validation) -> tuple[ReactionTable, ...]:
    """Return one PCR recipe per barcode-ligation primer pair."""
    day = Citation("Qian SI", "Day 4.1")
    return tuple(
        ReactionTable(
            (
                Component("KAPA HiFi HotStart ReadyMix", 12.5, stock="2×", citation=day),
                Component(forward[0], 1.25, stock="10 µM", citation=day),
                Component(reverse[0], 1.25, stock="10 µM", citation=day),
                Component(
                    "Purified pooled DNA",
                    1.0,
                    master_mix=False,
                    citation=day,
                    calculator=AmountToVolume(
                        20,
                        made_up_by="Water",
                        too_dilute="Concentrate the purified pool before setting up the PCR.",
                    ),
                ),
                Component("Water", 9.0, master_mix=False, citation=day),
            ),
            title=f"{forward[0]} and {reverse[0]}",
            reactions=len(one.compressed),
        )
        for forward, reverse in READBACK_PAIRS
    )


def readback_pcr_program() -> ThermocyclerProgram:
    """Return the shared program for the three barcode-ligation pool PCRs."""
    day = Citation("Qian SI", "Day 4.1")
    return ThermocyclerProgram(
        (
            Stage((Incubation("Initial denature", 95, 180),), citation=day),
            Stage(
                (
                    Incubation("Denature", 98, 20),
                    Incubation("Anneal", 65, 15),
                    Incubation("Extend", 72, 40),
                ),
                cycles=10,
                citation=day,
            ),
            Stage(
                (Incubation("Final extension", 72, 60), Incubation("Hold", 4, None)), citation=day
            ),
        ),
        title="DMX read-back PCR",
    )


def plates_pooled(one: Validation) -> str:
    """Return how many picked plates one barcoding plate of this read pools, as a page says it.

    Read off the run rather than off `PLATES_COMPRESSED`: grouped, a barcoding plate pools only
    the picked plates of its own fragment count, which can be a single plate.
    """
    most = max(one.pooled)
    return "one picked plate each" if most == 1 else f"up to {counted(most, 'picked plate')} to one"


def validation_materials(one: Validation) -> tuple[Material, ...]:
    """Return what reading these designs back consumes, beyond the designs themselves."""
    made = [
        Material(
            "25 cm BioAssay plate",
            supplier="Corning",
            catalog=BIOASSAY_CATALOG.split("#")[-1],
            amount="one spot a design",
            note=f"{selected_on(one.selection)}; about {BIOASSAY_COLONIES:,} colonies a plate",
            citation=Citation("Qian SI", "Day 2"),
        ),
        Material(
            f"{PICKED_WELLS}-well culture plate",
            supplier="Beckman Coulter",
            catalog=PICKED_CATALOG.split("#")[-1],
            amount=f"{len(one.picked)}, one a {PICKED_WELLS} wells",
            note=f"{CULTURE_UL:g} µL low-salt LB with {selected_on(one.selection)} a well",
            citation=Citation("Qian SI", "Day 3"),
        ),
    ]
    if one.route is ROUTE_LIGATION:
        made += [
            Material(
                f"{COMPRESSED_WELLS}-well barcoding plate",
                supplier="Greiner",
                catalog=COMPRESSED_CATALOG.split("#")[-1],
                amount=f"{len(one.compressed)}, {plates_pooled(one)}",
                citation=Citation("Qian SI", "Day 4.1"),
            ),
            Material(
                "Axygen aluminium sealing foil",
                supplier="Fisher Scientific",
                catalog=SEAL_CATALOG.split("#")[-1],
                amount="two a barcoding plate: one for the lysis bath, one for the ligation",
                note="the plate is vacuum-sealed in a bag over this foil for the lysis bath",
                citation=Citation("Qian SI", "Day 4.1"),
            ),
            Material(
                "DMX barcode kit",
                storage="-20 °C",
                amount=f"{GROUPS * GROUP_SIZE} plasmids, {GROUPS} groups of {GROUP_SIZE}",
                note="the lab's own stock; its sequences are read from the copy you hold",
            ),
            Material("Breathe-Easier sealing membrane", citation=Citation("Qian SI", "Day 3")),
            Material(
                "T4 DNA Ligase Buffer",
                amount="10×",
                citation=Citation("DMX notebook", "GGA master mix"),
            ),
            Material("BsaI-HFv2", supplier="NEB", catalog="R3733", citation=Citation("NEB BsaI")),
            Material(
                "Salt-T4 DNA Ligase",
                supplier="NEB",
                catalog="M0467",
                citation=Citation("NEB Salt-T4"),
            ),
            Material(
                "Zyppy Plasmid Miniprep Kit",
                supplier="Zymo Research",
                catalog="D4036",
                citation=Citation("Qian SI", "Day 4.1"),
            ),
            Material("KAPA HiFi HotStart ReadyMix", citation=Citation("Qian SI", "Day 4.1")),
            Material(
                "Zymoclean Gel DNA Recovery Kit",
                supplier="Zymo Research",
                catalog="D4007/D4008",
                citation=Citation("Qian SI", "Day 4.1"),
            ),
            Material("Qubit dsDNA HS", catalog="Q32851", citation=Citation("Qian SI", "Day 4.1")),
            Material(
                "Ligation Sequencing Kit V14",
                supplier="Oxford Nanopore Technologies",
                catalog="SQK-LSK114",
                citation=Citation("Qian SI", "Day 4.2"),
            ),
            Material(
                "Barcoding master mix",
                storage="-20 °C",
                amount=f"{MASTERMIX_UL:g} µL a well",
                note="combine the buffer and both enzymes according to the reaction table",
                citation=Citation("Qian SI", "Day 4.1"),
            ),
        ]
    else:
        made += [
            Material(
                f"{INDEX_WELLS}-well half-skirted PCR plate",
                supplier="USA Scientific",
                catalog=INDEX_CATALOG.split("#")[-1],
                amount=f"{len(one.index)}, one a quarter of a picked plate",
                citation=Citation("LevSeq", "step 2"),
            ),
            Material(
                "Barcoded index primer plate",
                storage="-20 °C",
                amount=f"{INDEX_PRIMER_UL:g} µL a well at 1 µM each, {INDEX_WELLS} forward and "
                f"{INDEX_WELLS} reverse",
                note="prepared once as lab stock, by its own protocol; a run calls for it. The "
                "SI's plate preparation ends at 0.1 µM, where its own protocol and the article "
                "both stamp 1 µM, which is what this takes",
                citation=Citation("LevSeq", "step 3"),
            ),
            Material(
                "ThermoPol Reaction Buffer",
                supplier="NEB",
                catalog=THERMOPOL_CATALOG.split("#")[-1],
                storage="-20 °C",
                amount="1 µL a reaction, 10X",
                citation=Citation("LevSeq", "step 1"),
            ),
            Material(
                "dNTP mix",
                supplier="NEB",
                catalog=DNTP_CATALOG.split("#")[-1],
                storage="-20 °C",
                amount="0.2 µL a reaction, 10 mM each",
                citation=Citation("LevSeq", "step 1"),
            ),
            material(
                "Taq DNA Polymerase",
                supplier="NEB",
                catalog=TAQ_CATALOG.split("#")[-1],
                storage="-20 °C",
                amount=f"{INDEX_TAQ_UL:g} µL a reaction",
                note=f"{TAQ_STOCK_UNITS_UL:g} U/µL, so one reaction takes "
                f"{INDEX_TAQ_UL * TAQ_STOCK_UNITS_UL:g} units",
                citation=Citation(TAQ_SOURCE_KEY, "Concentration"),
            ),
            Material(
                "DMSO, molecular biology grade",
                supplier="MP Biomedicals",
                catalog=DMSO_CATALOG.split("#")[-1],
                amount="0.4 µL a reaction, 4% (v/v) in the well",
                citation=Citation("LevSeq", "step 1"),
            ),
        ]
    return tuple(made)


def validation_equipment(one: Validation) -> tuple[str, ...]:
    """Return the hardware reading these designs back needs and no reagent table covers."""
    route = (
        (
            ACOUSTIC,
            "Vacuum sealer taking a plate",
            f"Water bath at {LYSIS_C:g} °C",
            "60 °C incubator",
            "Thermocycler for pooled read-back PCR",
        )
        if one.route is ROUTE_LIGATION
        else (
            f"{MULTICHANNEL} on {INDEX_WELLS}-well spacing",
            f"Thermocycler taking a {INDEX_WELLS}-well plate",
        )
    )
    return (
        PICKER,
        *route,
        "Incubator at 37 °C",
        "A sequencer, and a demultiplexer that can check an address",
    )
