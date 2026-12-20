"""One library build, as every protocol of its chain reads it.

`Run` carries what a build settled — the scheme, the design, the files it wrote and the lab's
own choices — so a protocol module takes one argument instead of the twenty-five a chain of
dispatches used to thread. What more than one protocol shares also sits here: the items one
hands the next by name, the reagents the rounds buy, and the hardware they need.
"""

from collections.abc import Sequence
from dataclasses import KW_ONLY, dataclass, replace

from mbio import checks as judged
from mbio.bench.amounts import SOURCES as AMOUNT_SOURCES
from mbio.bench.amounts import Amount
from mbio.bench.coverage import (
    MARKS_CITATION,
    REPRESENTATION_MARKS,
    RepresentationMarks,
    reads_for_representation,
)
from mbio.bench.coverage import SOURCES as COVERAGE_SOURCES
from mbio.bench.materials import material
from mbio.bench.phenotype import selection_marker
from mbio.bench.prices import PriceRecord
from mbio.bench.steps import QUANTIFY_EQUIPMENT, enzyme_material, listed
from mbio.enzymes import Enzyme
from mbio.protocol.model import Citation, Expectation, Material, Source
from mbio.protocol.model import Item as Handed
from mbio.sequence import SequenceRecord
from synbio import dmx
from synbio.dmx.carrier import CARRIER, CARRIER_MARKER, ENZYME, SeatedParts
from synbio.igga import stages
from synbio.igga.bench import (
    CUTSMART,
    DIGEST_CELSIUS,
    ENZYME_UL,
    GROWTH_CELSIUS,
    SPRI_AFTER_DIGEST,
    SPRI_AFTER_LIGATION,
    SPRI_BEADS,
    STRAIN,
    STRAIN_CATALOG,
    STRAIN_SUPPLIER,
    RoundBench,
    choppers,
    pulse,
)
from synbio.igga.bench import SOURCES as BENCH_SOURCES
from synbio.igga.cargo import PoolPlan
from synbio.igga.figures import OLIGO_FILE
from synbio.igga.method import Scheme
from synbio.igga.parts import Part
from synbio.igga.project import FinalAssembly, PrimerPlates
from synbio.igga.reads import Platform, ReadPair, ReadPairs
from synbio.igga.rounds import Round
from synbio.igga.standard import PartList, Standard
from synbio.igga.vector import Destination, Working

#: What the method this build was planned by is keyed as, where the scheme names one.
SCHEME_SOURCE_KEY = "method"

#: Where the records a figure draws sit, relative to the pages that draw them:
#: `mbio.protocol.render.PROTOCOL_DIR` puts the pages one directory below the records.
RECORDS_AT = "../"

#: The consumables the rounds share, named here so a protocol claims its own by the same name.
RECOVERY = "Recovery medium"
SELECTIVE = "Selective broth and plates"
FINAL_SELECTIVE = "Selective plates for the final transfer"
PREP_KIT = "Plasmid prep kit"
CUVETTES = "Electroporation cuvettes"

#: The hardware a round needs whatever it reads back, which no reagent table covers. What it
#: sequences on is not here: that follows from the reads themselves, through `round_equipment`.
ROUND_EQUIPMENT: tuple[str, ...] = (
    f"Incubator or heat block at {DIGEST_CELSIUS:g} °C",
    "Magnetic rack for the bead clean-ups",
    "Electroporator and cuvettes",
    f"Shaking incubator at {GROWTH_CELSIUS:g} °C",
    QUANTIFY_EQUIPMENT,
)

#: What one protocol hands the next, by name. The name is the contract, so the protocol that
#: produces it and the one that consumes it spell it alike.
POOL_ITEM = "oligo pool"
BLOCKS_ITEM = "synthesised blocks"
SEATING_ITEM = "parts to seat"
CARRIER_ITEM = "part carrier plate"
ARCHIVE_ITEM = "cargo archive plate"
PREP_ITEM = "library prep, round {number}"
LIBRARY_ITEM = "the library in its working vector"
ENTRY_VECTOR_ITEM = "DMX entry vector"
DESTINATION_ITEM = "destination vector"
WORKING_ITEM = "working vector"

#: The documents a round's own sentences rest on, beside the ones a material or a reaction
#: brings with it. Each is cited where its claim is made; `mbio.protocol.citing` drops the rest.
ROUND_SOURCES: dict[str, Source] = {
    **BENCH_SOURCES,
    **COVERAGE_SOURCES,
    **AMOUNT_SOURCES,
    "twist-fragments": Source(
        "Twist Bioscience, How should Multiplexed Gene Fragments be resuspended?",
        url="https://www.twistbioscience.com/faq/multiplexed-gene-fragments/how-should-multiplexed-gene-fragments-be-resuspended",
        note="docs/research/bench-numbers.md",
    ),
    "idt-gblocks": Source(
        "Integrated DNA Technologies, gBlocks Gene Fragments resuspension",
        url="https://www.idtdna.com/page/?p=890",
        note="docs/research/bench-numbers.md",
    ),
    "van-nieuwerburgh-2011": Source(
        "Van Nieuwerburgh, F. et al. (2011) Quantitative bias in Illumina TruSeq and a novel "
        "post amplification barcoding strategy for multiplexed DNA and small RNA deep "
        "sequencing. PLoS ONE 6, e26969",
        url="https://doi.org/10.1371/journal.pone.0026969",
        note="docs/research/barcode-design.md",
    ),
    "alon-2011": Source(
        "Alon, S. et al. (2011) Barcoding bias in high-throughput multiplex sequencing of "
        "miRNA. Genome Res. 21, 1506-1511",
        url="https://doi.org/10.1101/gr.121715.111",
        note="docs/research/barcode-design.md",
    ),
}

#: Where a block's resuspension buffer and its warming step are read.
RESUSPENSION_BUFFER_CITATION = Citation("twist-fragments", "resuspension")
RESUSPENSION_WARMING_CITATION = Citation("idt-gblocks", "resuspension")

#: Where the two rules for reading a barcode back are read: carry the index on a primer, and
#: keep a barcode away from where one anneals.
INDEX_ON_PRIMER_CITATION = Citation("alon-2011", "ligated against amplified barcodes")
BARCODE_DISTANCE_CITATION = Citation("van-nieuwerburgh-2011", "barcode position")


@dataclass(frozen=True)
class Run:
    """What one library build settled, which every protocol of its chain is written against.

    Each field is the `synbio.igga.plan.LibraryPlan` field or property of that name;
    `sheet`, `barcodes`, `changes`, `pool_sheet`, `primer_sheet` and `read_sheet` are what the
    plan calls the sheets its pages point at, and `files` gathers them, with the two vectors'
    own records, as the pages link them.

    `validations` is empty for a build that states no fragment-count floor, and no read-back
    protocol is written: the library stays polyclonal, which is the default. A build naming more
    than one route gets one read-back protocol per route, and they are the ways of one job: the
    bench does one of them.

    `working` is the vector the finished library is moved into, and `None` for a build naming
    none. `working_file` is the record the plan wrote it to, cassette and all, which the bench
    opens rather than the backbone the build named. Without one the final protocol's steps still run, because it is a stage of the method,
    and what the vector would have fixed is a hole instead.

    `pool` is the oligo pool the blocks are built from, and `None` for a build that writes
    none. With one, the blocks are not ordered: they are amplified out of the pool and
    assembled, so ordering and making the cargo are two protocols instead of one step.

    `destination` is the vector round 1 opens, and `None` for a run that opens none: the
    fragment-synthesis stage orders the blocks and loads them into the entry vector, and no
    round of its own runs, so it has no destination to retrofit.

    `entry` is the DMX entry vector a cargo closes into and a round releases it from, and
    `entry_named` is what it is called and the file the plan wrote it to. `destination_file` is
    where the plan wrote the vector round 1 opens. `records_at` says where those records sit
    relative to the pages, which is what every figure's path is written against.

    `primer_plates` is how this lab lays the pool's primers out, and `None` for a build
    stating none.

    `seated` is every part in its own well of the carrier, and `None` for a build naming no
    carrier, whose parts are already in hand.

    `supplied` says the parts came in as a collection a lab already holds. The run then orders
    nothing and makes no cargo, so neither protocol is in the chain and neither sheet is linked.

    `final_assembly`, `pcr1_cycles` and `pcr2_cycles` are what this build measured where the
    method leaves the number open, and `None` where it measured none. Stated, the step prints
    the number and says it is this run's own; left out, the hole stands as it does today.
    """

    _: KW_ONLY
    scheme: Scheme
    positions: Sequence[str]
    barcode_length: int
    vector: SequenceRecord
    destination: Destination | None = None
    part_lists: Sequence[PartList]
    standard: Standard
    parts: Sequence[Part]
    rounds: Sequence[Round]
    bench: Sequence[RoundBench]
    constructs: int
    checks: Sequence[judged.Check]
    host: str
    sheet: str
    barcodes: str
    changes: str = ""
    read_sheet: str = ""
    validations: tuple[dmx.Validation, ...] = ()
    prices: PriceRecord | None = None
    pool: PoolPlan | None = None
    pool_sheet: str = ""
    primer_sheet: str = ""
    working: Working | None = None
    working_file: str = ""
    reads: ReadPairs | None = None
    marks: RepresentationMarks = REPRESENTATION_MARKS
    linkage_fidelity: float | None = None
    final_assembly: FinalAssembly | None = None
    pcr1_cycles: int | None = None
    pcr2_cycles: int | None = None
    entry_named: tuple[str, str] = ("", "")
    entry: Destination | None = None
    destination_file: str = ""
    primer_plates: PrimerPlates | None = None
    seated: SeatedParts | None = None
    supplied: bool = False
    records_at: str = RECORDS_AT

    @property
    def files(self) -> tuple[str, ...]:
        """Every sheet this run writes, as a path from a page, for the pages that name one.

        The run states them once and each page links whichever of them its own text says, so
        no page carries a filename its reader cannot open. A run without a pool writes neither
        pool sheet, so neither is here to be linked.
        """
        pooled = (self.pool_sheet, self.primer_sheet) if self.pool is not None else ()
        return tuple(
            self.records_at + name
            for name in (
                self.sheet,
                self.barcodes,
                self.changes,
                *pooled,
                self.read_sheet,
                self.destination_file,
                self.entry_named[1],
                self.working_file,
            )
            if name
        )

    @property
    def inside(self) -> tuple[Enzyme, ...]:
        """The blunt enzymes that cut the stuffer the internal digest excises."""
        return choppers(self.scheme)[0]

    @property
    def outside(self) -> tuple[Enzyme, ...]:
        """The blunt enzymes that cut the external stuffers the donor digest leaves behind."""
        return choppers(self.scheme)[1]

    @property
    def pulses(self) -> int:
        """How many electroporations the run does: one a round, and the final transfer."""
        return len(self.part_lists) + (1 if self.working is not None else 0)

    @property
    def selection(self) -> str:
        """What a round's transformants are plated on, read off the destination's own marker."""
        return stages.selection_for(self.vector)

    @property
    def entry_selection(self) -> str:
        """What a cargo assembly's transformants are plated on: the entry vector's own marker."""
        found = self.entry_vector
        return "" if found is None else stages.selection_for(found[0].record)

    @property
    def plated(self) -> bool:
        """Whether this lab lays the pool's primers out as plates of its own."""
        return self.pool is not None and self.primer_plates is not None

    @property
    def oligo(self) -> str:
        """Where the oligo record a pool figure is drawn over sits, from a page."""
        return self.records_at + OLIGO_FILE

    @property
    def entry_vector(self) -> tuple[Destination, str, str] | None:
        """The DMX entry vector, what it is called and where its record sits, or nothing.

        Nothing for a run assembled without one, whose pages then draw no figure over it.
        """
        name, file = self.entry_named
        if self.entry is None or not file:
            return None
        return self.entry, name, self.records_at + file

    @property
    def entry_opened(self) -> tuple[str, int]:
        """What a cargo assembly goes into, and how long it is: the opened entry vector.

        The cassette is gone by then, so the backbone is what the reaction weighs.
        """
        found = self.entry_vector
        if found is None:
            return ENTRY_VECTOR_ITEM, 0
        vector = found[0]
        cassette = vector.stuffer.end - vector.stuffer.start
        return f"{found[1]}, opened", len(vector.record) - cassette

    @property
    def opened(self) -> Amount:
        """What the first round's ligation opens: the destination, and nothing else."""
        return self.bench[0].ligation[0]

    @property
    def ordered(self) -> Handed:
        """What the ordering protocol leaves behind: a pool, or the blocks themselves."""
        if self.pool:
            return Handed(POOL_ITEM, "the pool resuspended", storage="-20 °C")
        return Handed(BLOCKS_ITEM, "every block as the vendor shipped it", storage="-20 °C")

    @property
    def to_seat(self) -> Handed:
        """The parts the bench holds before the first protocol, ready for their carrier."""
        return Handed(
            SEATING_ITEM,
            f"one part a tube, blunt and flanked so {ENZYME} releases it from its carrier",
            storage="-20 °C",
        )

    @property
    def carrier_plate(self) -> Handed:
        """One carrier plasmid a part, which is what seating leaves for the rounds."""
        return Handed(
            CARRIER_ITEM,
            f"one {CARRIER} a part, one part a well, selected on {CARRIER_MARKER}",
            storage="-80 °C glycerol stock",
        )

    @property
    def blocks(self) -> tuple[Handed, ...]:
        """The DMX entry vector, ready for the digest that admits a cargo to it."""
        found = self.entry_vector
        said = f"{found[1]}, ready to open" if found else "ready to open"
        return (Handed(ENTRY_VECTOR_ITEM, said),)

    @property
    def destination_handed(self) -> Handed:
        """The vector round 1 opens, which is the only vector the rounds themselves take."""
        return Handed(
            DESTINATION_ITEM, f"{self.vector.name or 'the destination'}, which round 1 opens"
        )

    @property
    def archive(self) -> Handed:
        """One well a design, which is what making the cargo leaves."""
        return Handed(
            ARCHIVE_ITEM,
            "one well per design with pooled independent transformants, sealed and frozen",
            storage="-80 °C glycerol stock",
        )

    @property
    def candidates(self) -> Handed:
        """The original isolated colonies available to DMX validation."""
        return Handed(
            "original selective plates",
            "isolated colonies from each design's transformation, labeled by design",
        )

    @property
    def picked(self) -> Handed:
        """One well a picked colony, which the read-back takes the archive to."""
        return dmx.PICKED_PLATE

    @property
    def calls(self) -> Handed:
        """A pass or a fail a well, which is the read-back's other product."""
        return dmx.WELL_CALLS

    @property
    def prep(self) -> Handed:
        """The pooled library after the last round, as a plasmid prep."""
        return Handed(
            PREP_ITEM.format(number=len(self.rounds)),
            f"the pooled library after round {len(self.rounds)}, as a plasmid prep",
            storage="-20 °C",
        )

    @property
    def assembled(self) -> str:
        """What the library the rounds built is called, before any move into a working vector.

        A build naming a working vector has two libraries to tell apart: this one, and the one
        the final protocol hands on. Without one there is only the one, and it is finished.
        """
        return (
            "the library the rounds built" if self.working is not None else "the finished library"
        )

    @property
    def library(self) -> Handed:
        """The finished library in its working vector, which is what the run is for."""
        return Handed(
            LIBRARY_ITEM,
            f"{len(self.part_lists)} part lists joined, pooled and ready for the screen",
            storage="-20 °C",
        )

    @property
    def read_back_is_a_choice(self) -> bool:
        """Whether the bench picks a route, which it does where the build named more than one."""
        return len(self.validations) > 1

    @property
    def marking_stocks(self) -> tuple[Handed, ...]:
        """The lab stock each offered marking route takes, which no protocol of this run makes.

        Where the bench picks a route, each stock says which route takes it, so nobody stocks
        up for a way they will not do.
        """
        found: list[Handed] = []
        for one in self.validations:
            stock = dmx.marking_stock(one)
            if stock is None:
                continue
            if self.read_back_is_a_choice:
                stock = replace(stock, what=f"{stock.what}, for the {one.route.name} way only")
            found.append(stock)
        return tuple(found)

    @property
    def round_sources(self) -> dict[str, Source]:
        """Every document a round's own sentences could cite, the scheme's own among them.

        No NEBridge kit is among them: a round runs the method's own chemistry, and a page
        citing a kit the run never buys sends its reader to the wrong document. A protocol
        borrowing the kit module's cycling takes that cycling's own source instead.
        """
        found = dict(ROUND_SOURCES)
        if self.scheme.source:
            found[SCHEME_SOURCE_KEY] = Source(self.scheme.source, url=self.scheme.source_url)
        return found

    @property
    def destination_reagent(self) -> str:
        """What the vector a round opens is called in the reagent list."""
        return f"{self.vector.name or 'destination'} vector"

    @property
    def entry_reagent(self) -> str:
        """What the vector a part is released from is called in the reagent list."""
        found = self.entry_vector
        return f"{found[1]} vector" if found else f"{ENTRY_VECTOR_ITEM} vector"

    @property
    def working_reagent(self) -> str:
        """What the working vector is called in the reagent list, or nothing where none."""
        return "" if self.working is None else f"{self.working.record.name or 'Working'} vector"

    @property
    def round_materials(self) -> tuple[Material, ...]:
        """Every reagent and consumable the rounds ask for.

        Where there is a pool the blocks are not bought, so the part lists say what they are
        built from; what the pool itself buys is the ordering protocol's.

        A run with no round of its own still closes each cargo into the entry vector, so it
        counts its outgrowths by design and selects on that vector rather than on the
        destination a round would have opened.
        """
        came_from = (
            f"assembled from the oligo pool; {self.pool_sheet} says which oligos"
            if self.pool
            else f"synthesised blocks, ordered from {self.sheet}"
        )
        made = [
            Material(
                f"{position} part list",
                storage="-20 °C",
                amount=f"{len(one)} members, pooled",
                note=came_from,
            )
            for position, one in zip(self.positions, self.part_lists, strict=True)
        ]
        made.append(
            Material(
                self.destination_reagent,
                storage="-20 °C",
                note="opened by the internal digest in round 1",
            )
        )
        made.append(
            Material(
                self.entry_reagent,
                storage="-20 °C",
                note="what each part sits on, and what the donor digest releases it from",
            )
        )
        if self.working is not None:
            made.append(
                Material(
                    self.working_reagent,
                    storage="-20 °C",
                    note=f"the library's final home; {self.working.enzyme.name} releases its ccdB "
                    "cassette to admit the cargo",
                )
            )
            made.append(
                enzyme_amount(
                    self.working.enzyme, "admits the finished cargo to the working vector"
                )
            )
        made.append(enzyme_amount(self.scheme.internal, "opens the library, excising its stuffer"))
        made.append(enzyme_amount(self.scheme.external, "releases a part from its donor"))
        made.append(enzyme_amount(self.scheme.entry, "admits a cargo to the DMX entry vector"))
        inside, outside = self.inside, self.outside
        for one in self.scheme.blunt:
            jobs = [
                what
                for what, named in (
                    ("the excised stuffer", inside),
                    ("the donor backbone", outside),
                )
                if one in named
            ]
            made.append(enzyme_amount(one, f"cuts {listed(jobs)}, so it cannot ligate back"))
        made.append(Material(CUTSMART, storage="-20 °C", note="both digests run in it"))
        # Both carry their own rules, so neither can appear in a protocol that does not show them.
        made += list(stages.method_materials())
        made.append(
            Material(
                SPRI_BEADS,
                amount=f"{SPRI_AFTER_DIGEST:g} volumes after a digest, "
                f"{SPRI_AFTER_LIGATION:g} after a ligation",
                note="the two ratios differ; both elute in water",
            )
        )
        shot = pulse()
        made.append(
            material(
                STRAIN,
                supplier=STRAIN_SUPPLIER,
                catalog=STRAIN_CATALOG,
                storage="-80 °C",
                amount=f"{self.pulses} aliquots, one a pulse, {shot.cells_ul:g} µL each",
                note=f"pulsed at {shot.volts:g} V, {shot.ohms:g} Ω and {shot.microfarads:g} µF "
                f"in a {shot.cuvette_mm:g} mm cuvette",
                citation=shot.citation,
            )
        )
        if self.rounds:
            outgrowths = "one outgrowth per round"
            selected = _selection_note(self.vector, "destination")
        else:
            found = self.entry_vector
            outgrowths = "one outgrowth per design"
            selected = _selection_note(found[0].record if found else None, "entry")
        made.append(Material(RECOVERY, amount=outgrowths))
        made.append(Material(SELECTIVE, note=selected))
        if self.working is not None:
            made.append(
                Material(
                    FINAL_SELECTIVE,
                    note=_selection_note(self.working.record, "working"),
                )
            )
        made.append(Material(PREP_KIT, amount="one prep per round"))
        made.append(Material(CUVETTES, amount=f"{self.pulses}, one a pulse"))
        return tuple(made)


def enzyme_amount(enzyme: Enzyme, note: str) -> Material:
    """Return one enzyme as a material, carrying what every digest takes of it."""
    return enzyme_material(enzyme, amount=f"{ENZYME_UL:g} µL per digest", note=note)


def round_equipment(*reads: ReadPair | None) -> tuple[str, ...]:
    """Return the hardware a round needs, the sequencing following from the reads it takes.

    A read says what it has to carry in one molecule and `synbio.igga.reads` reads that
    as its platform, so the instruments follow from the reads rather than being stated beside
    them. Each protocol passes the reads its own steps run, so no page asks for an instrument
    it never loads; a build designing none lists no sequencer at all.
    """
    return (*ROUND_EQUIPMENT, *_sequencers([one for one in reads if one is not None]))


def _sequencers(reads: Sequence[ReadPair]) -> tuple[str, ...]:
    """Return one instrument per platform these reads ask for, naming its own reads."""
    taken: dict[Platform, list[str]] = {}
    for one in reads:
        taken.setdefault(one.platform, []).append(one.name)
    return tuple(
        f"{platform.replace(' ', '-').capitalize()} sequencer, for the {listed(names)} "
        f"{'read' if len(names) == 1 else 'reads'} of the finished library"
        for platform, names in taken.items()
    )


def vector_names(destinations: Sequence[tuple[str, str]]) -> list[str]:
    """Say each destination as the bench reads it: what it is called, and the file holding it."""
    return [f"{name} ({file})" if file else name for name, file in destinations]


def with_pair(pair: ReadPair | None, sheet: str) -> str:
    """Name the designed pair, the sheet holding it and its amplicon, or say nothing.

    A pair the bench has to order is a pair the step says where to find, so the sentence names
    the sheet beside the two primers rather than leaving the reader to look for them.
    """
    if pair is None:
        return ""
    from_sheet = f" from {sheet}" if sheet else ""
    return (
        f", on {pair.forward.name} and {pair.reverse.name}{from_sheet}, which give a "
        f"{pair.amplicon_length} bp amplicon"
    )


def as_platform(pair: ReadPair | None) -> str:
    """Say what the amplicon asks of the sequencing, which follows from what it has to carry."""
    return "" if pair is None else f" as a {pair.platform}"


def marks_sentence(constructs: int, marks: RepresentationMarks, what: str) -> Expectation:
    """State the three marks the counts are judged on, and the depth they are judged at.

    The three are a pooled library's acceptance bar, so the line carries where they were read.
    """
    depth = reads_for_representation(constructs, marks.reads_per_member) if constructs else 0
    at = f", which is {depth:,} reads over {constructs:,} combinations" if depth else ""
    return Expectation(
        f"At least {marks.seen:.1%} {what} seen; a 90th/10th percentile skew ratio below "
        f"{marks.skew:g}, judged at {marks.reads_per_member} or more reads a member{at}.",
        citation=MARKS_CITATION,
    )


def _selection_note(record: SequenceRecord | None, which: str) -> str:
    """Return what this vector's transformants are selected on, read off its own marker.

    A record annotating no marker this method can name a drug for, and a vector this run never
    read, leave the plate to the reader rather than naming one, and `stages.ROUND_SELECTION`
    then stands as the protocol's hole.
    """
    plate = stages.selection_for(record) if record is not None else ""
    marker = selection_marker(record) if record is not None else None
    if not plate or marker is None:
        return f"the {which} vector's own antibiotic, which this plan does not name"
    return f"LB with {plate}, the {which} vector's own marker ({marker.name})"
