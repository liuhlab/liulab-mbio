"""Protocol 04: get every block in hand and close each cargo into the DMX entry vector.

One assembly a block, and two nested PCRs ahead of it where the blocks come from a pool: the
first pulls a batch out of the whole pool, the second pulls one block out of its batch. One
archived well a design comes out.

Every run writes this page. The external stuffers are the entry vector's own bases, so a block
carries no site the external enzyme reads however it was made, and a round can release it only
once it sits on that vector. `arrival` holds everything the two routes differ in, and every hook
of the page reads it rather than asking again which route this is.
"""

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import KW_ONLY, dataclass, field, replace
from itertools import batched

from mbio.bench.amounts import SOURCES as AMOUNT_SOURCES
from mbio.bench.gels import choose_ladder
from mbio.bench.goldengate import (
    INSERT_RATIO,
    KIT,
    assembly_amounts,
    assembly_program,
    assembly_reaction,
)
from mbio.bench.goldengate import SOURCES as GOLDEN_GATE_SOURCES
from mbio.bench.materials import kit
from mbio.bench.pcr import PRIMER_STOCK_UM, pcr_program, pcr_reaction
from mbio.bench.pcr import SOURCES as PCR_SOURCES
from mbio.bench.plates import plate, seat
from mbio.bench.reactions import WATER
from mbio.bench.steps import listed
from mbio.enzymes import get_enzyme
from mbio.primers.polymerase import melting_temperature
from mbio.protocol.figures import LIGATION_CITATION, ligation_figure
from mbio.protocol.model import (
    Citation,
    Figure,
    Gel,
    Lane,
    Material,
    Note,
    Plate,
    ReactionTable,
    Source,
    Step,
    Troubleshooting,
    figured,
    sectioned,
)
from mbio.protocol.model import (
    Item as Handed,
)
from synbio.igga.bench import CUTSMART
from synbio.igga.cargo import Batch, PoolPlan
from synbio.igga.figures import PoolStage, pool_pcr_figure
from synbio.igga.method import SYNTHESIS_ENZYME, Scheme
from synbio.igga.protocols.ordering import (
    POOL_POLYMERASE,
    POOL_SOURCES,
    POOL_UNIFORMITY_CITATION,
    pool_materials,
)
from synbio.igga.protocols.primer_plates import working_plate
from synbio.igga.protocols.protocol import Protocol
from synbio.igga.protocols.run import ARCHIVE_ITEM, RECOVERY, SELECTIVE, Run, vector_names

#: What the page is headed and what the chain names it by.
CREATION = "Fragment assembly"

#: The recipient named in the published DMX cloning method.
DMX_RECIPIENT = "E. cloni EXPRESS BL21(DE3) electrocompetent cells"
DMX_CLONING_CITATION = Citation("Qian-DMX", "Cloning into DMX vector")
DMX_SI = Citation("Qian assembly SI", "Day 1.2")
DNA_CONCENTRATOR = kit("D4003")
GEL_EXTRACTION = kit("D4007")
Q5_DNTP = "Q5 dNTP mix"
CCDB_CITATION = Citation("Addgene-ccdB", "CcdB resistant E. coli strains complete the system")
CREATION_SOURCES: dict[str, Source] = {
    DMX_CLONING_CITATION.source: Source(
        "Qian et al. 2026, Accelerating protein design by scaling experimental characterization",
        url="https://doi.org/10.1038/s41467-026-76740-9",
    ),
    DMX_SI.source: Source(
        "Qian et al., supplementary methods for DMX",
        url=(
            "https://media.springernature.com/original/springer-static/esm/art%3A"
            "10.1038%2Fs41467-026-76740-9/MediaObjects/41467_2026_76740_MOESM1_ESM.pdf"
        ),
    ),
    CCDB_CITATION.source: Source(
        "Addgene, Plasmids 101: CcdB",
        url="https://blog.addgene.org/plasmids-101-ccdb-the-toxic-key-to-efficient-cloning",
    ),
}

#: The two nested PCRs that pull one block out of the pool, in the order the steps run them.
POOL_STAGES: tuple[PoolStage, ...] = ("PCR1", "PCR2")

#: How many wells the plate PCR2 runs in holds. One batch is one plate of PCR2, which is what
#: fixes `synbio.igga.method.ORTHOGONAL_SPLIT`'s 96 inner primers.
PCR2_WELLS = 96
PCR2_PLATE = "PCR2 plate"

#: Twist's own cycle counts for amplifying an oligo pool: each band's longest oligo in nt, then
#: the fewest and the most cycles it allows. FRM-001034 REV 8 p. 2 and DOC-4060 REV 1.0 give the
#: same three. ``docs/research/oligo-pool-pcr-cycles.md`` section 2.
POOL_CYCLE_BANDS: tuple[tuple[int, int, int], ...] = ((100, 6, 10), (150, 10, 12), (350, 12, 14))

#: The document PCR1's cycle count is cited to, and where in it the count stands. The second
#: document giving the same bands is `ordering.POOL_SOURCES`, which this page also cites.
POOL_CYCLE_SOURCE_KEY = "FRM-001034"
POOL_CYCLE_CITATION = Citation(POOL_CYCLE_SOURCE_KEY, "p. 2, cycle chart")
CYCLE_SOURCES: dict[str, Source] = {
    POOL_CYCLE_SOURCE_KEY: Source(
        "Twist Bioscience, Amplifying Twist Oligo Pools",
        edition="REV 8",
        url="https://www.twistbioscience.com/content/dam/twistbioscience/resources/2026-01/"
        "FRM-001034-AmplifyingOligoPools-REV8%20singles.pdf",
        read_as="plain curl",
        date="2026-10-07",
    )
}

#: The hardware the pool route needs on top of a round's, which no reagent table covers.
POOL_EQUIPMENT: tuple[str, ...] = (
    "Thermocycler taking a 96-well plate",
    "Gel tank and a transilluminator",
)


@dataclass(frozen=True, slots=True)
class AssemblyTable:
    """The DNA one assembly table takes besides the vector, and how many wells take it.

    Parameters
    ----------
    dna
        One row each: what the row is called, and how long that DNA is in base pairs.
    wells
        How many wells the table is set up for.
    insert_count
        How many fragments the single measured insert input represents.
    """

    dna: tuple[tuple[str, int], ...]
    wells: int
    insert_count: int = 1


def block_tables(lengths: Sequence[int]) -> tuple[AssemblyTable, ...]:
    """Return one assembly table a block length, shortest first.

    A block ordered whole arrives as one piece, and what a fixed molar amount of it weighs
    follows its own length, so blocks of one length share a table and a block of another length
    takes its own.

    Examples
    --------
    >>> [(one.dna, one.wells) for one in block_tables([900, 300, 300])]
    [((('the block, 300 bp', 300),), 2), ((('the block, 900 bp', 900),), 1)]
    """
    counted = Counter(lengths)
    return tuple(
        AssemblyTable(((f"the block, {length:,} bp", length),), counted[length])
        for length in sorted(counted)
    )


@dataclass(frozen=True, slots=True)
class Arrival:
    """How this run's blocks reach their assembly, which is all the two routes differ in.

    `arrival` is the one place the two are told apart; every hook of the page reads this.

    Parameters
    ----------
    pieces
        The piece counts a block arrives in, fewest first. A block ordered whole is one piece.
    tables
        The DNA each assembly table takes, in the order they print.
    counted
        What the assembly step's title says each well is set up from: the spread of piece
        counts, or that every block arrives whole.
    held
        What one well holds, as the instruction names it.
    opening
        How the summary opens.
    ahead
        The steps that run before the assembly.
    notes
        What the assembly step says about this route alone.
    troubles
        What the assembly step troubleshoots that only this route can go wrong at.
    materials, equipment, plates, sources
        What the route adds to the page that the assembly itself does not.
    """

    pieces: tuple[int, ...]
    _: KW_ONLY
    tables: tuple[AssemblyTable, ...]
    counted: str
    held: str
    opening: str
    ahead: tuple[Step, ...] = ()
    notes: tuple[Note | str, ...] = ()
    troubles: tuple[Troubleshooting, ...] = ()
    materials: tuple[Material, ...] = ()
    equipment: tuple[str, ...] = ()
    plates: tuple[Plate, ...] = ()
    sources: Mapping[str, Source] = field(default_factory=dict)

    @property
    def most(self) -> int:
        """The most pieces any block arrives in, which the cycling is sized for."""
        return self.pieces[-1]


def arrival(run: Run) -> Arrival:
    """Return how this run's blocks reach their assembly.

    A build ordering its blocks whole takes each as one piece. A build pulling them out of a
    pool takes each as the pieces its cargo was split into, and runs two PCRs to pull them out.
    """
    pool = run.pool
    if pool is None:
        return Arrival(
            (1,),
            tables=block_tables([part.length for part in run.parts]),
            counted="one piece each",
            held="that well's own block",
            opening="Close",
            notes=(
                "One table a block length: the same picomoles of a longer block weigh more, so "
                "a well takes the table its own block's length prints.",
            ),
            troubles=(
                Troubleshooting(
                    "A block comes out short",
                    "The well took the wrong block, or the vendor shipped it short. Check that "
                    f"block's length against {run.sheet}, then set the well up again from its "
                    "own tube; a well takes one block and no other.",
                ),
            ),
        )
    counts = Counter(split.pieces for split in pool.splits)
    pieces = tuple(sorted(counts))
    piece_bp = pool.pool.layout.length - pool.pool.layout.primer_length
    return Arrival(
        pieces,
        tables=tuple(
            AssemblyTable(
                ((f"PCR2 mixture, {_counted(count, 'fragment')}", piece_bp),),
                counts[count],
                insert_count=count,
            )
            for count in pieces
        ),
        # A pool whose cargo fits one oligo gives every block in one piece, like an ordered block.
        counted=(
            "one piece each" if pieces == (1,) else f"from its {pieces[0]} to {pieces[-1]} pieces"
        ),
        held="its own cleaned PCR2 mixture",
        opening="Pull every block out of the ordered pool and close",
        ahead=_amplified(run, pool),
        notes=(
            f"{SYNTHESIS_ENZYME} cuts each oligo back to its fragment, so the primer sites, the "
            "recognition sites and the padding all stay outside the cargo.",
            "Each PCR2 well contains one mixture of equally long amplicons. Its table gives "
            "the target total for the fragment count on the PCR2 plate map.",
            "The DNA measurement gives total mass. It cannot determine the share from each "
            "fragment in the mixture.",
        ),
        troubles=(
            Troubleshooting(
                "A block comes out short",
                "A piece was missing from the well. Check that well's PCR2 lane before "
                "assembling it again; the pieces of one block are not interchangeable.",
            ),
        ),
        materials=(
            *pool_materials(pool, run.pool_sheet, run.primer_sheet),
            _pcr_dntp_material(),
        ),
        equipment=POOL_EQUIPMENT,
        plates=_pcr2_plates(pool),
        sources=dict(POOL_SOURCES) | CYCLE_SOURCES | dict(PCR_SOURCES),
    )


class Creation(Protocol):
    """Get every block in hand and close each one's cargo into the DMX entry vector.

    The arrival is built once, for the page: every hook reads it, and building it builds the
    two amplification steps and their figures.
    """

    def __init__(self, reached: Arrival) -> None:
        """Hold how this run's blocks arrive, which is the whole of what the two routes differ in."""
        self.reached = reached

    def title(self, run: Run) -> str:
        """Return the page's own heading."""
        return CREATION

    def summary(self, run: Run) -> str:
        """Return what the assembly, and the two PCRs ahead of it, come to."""
        return (
            f"{self.reached.opening} each one's cargo into the DMX entry vector, one archived "
            "well a design."
        )

    def steps(self, run: Run) -> tuple[Step, ...]:
        """Return the assembly, and the two amplifications ahead of it where there is a pool."""
        return (
            *self.reached.ahead,
            *sectioned(
                "Close each cargo into its vector",
                figured(_assembly_step(run, self.reached), _cargo_ligation_figure(run)),
            ),
        )

    def consumes(self, run: Run) -> tuple[Handed, ...]:
        """Return the blocks or the pool they come out of, the working plate, and the vector."""
        return (run.ordered, *working_plate(run), *run.blocks)

    def produces(self, run: Run) -> tuple[Handed, ...]:
        """Hand on the original colonies and a frozen stock for each design."""
        return (run.archive, run.candidates)

    def carried(self, run: Run) -> tuple[Material, ...]:
        """Return what the route buys and the cells that receive its cargo."""
        return (
            *self.reached.materials,
            replace(
                DNA_CONCENTRATOR,
                amount="one column per assembly, plus one per PCR2 well if using a pool",
            ),
            replace(GEL_EXTRACTION, amount="one column per entry vector digest"),
            Material(
                DMX_RECIPIENT,
                supplier="Lucigen",
                amount=f"{len(run.parts)} aliquots, one per assembly",
                citation=DMX_CLONING_CITATION,
            ),
        )

    def shares(self, run: Run) -> tuple[str, ...]:
        """Return the rounds' reagents this one digest, clean-up and transformation takes.

        It opens a vector, cleans up and transforms, so it buys those; it preps nothing and
        never reaches the working vector, so it buys neither.
        """
        return (
            run.entry_reagent,
            run.scheme.entry.name,
            CUTSMART,
            RECOVERY,
            SELECTIVE,
        )

    def equipment(self, run: Run) -> tuple[str, ...]:
        """Return the hardware the route needs to make and transform the cargo."""
        return tuple(
            dict.fromkeys(
                (
                    *self.reached.equipment,
                    "Gel tank and a transilluminator",
                    "Electroporator and cuvettes",
                    "Microcentrifuge and fluorometer (Qubit)",
                )
            )
        )

    def plates(self, run: Run) -> tuple[Plate, ...]:
        """Label candidate stocks in the same order as their assembly inputs."""
        batches = (
            tuple(batch.blocks for batch in run.pool.batches)
            if run.pool is not None
            else tuple(batched((part.name for part in run.parts), PCR2_WELLS, strict=False))
        )
        stocks = tuple(
            plate(
                ARCHIVE_ITEM if len(batches) == 1 else f"{ARCHIVE_ITEM} {number}",
                PCR2_WELLS,
                holds="one pooled stock of independent candidates per design",
                labels=seat(blocks, PCR2_WELLS),
            )
            for number, blocks in enumerate(batches, 1)
        )
        return (*self.reached.plates, *stocks)

    def sources(self, run: Run) -> dict[str, Source]:
        """Return the sources for the cloning and the route that supplied the cargo.

        The kit manual and the mass conversion are among them: this page borrows the kit's own
        cycling and weighs its reaction in it, so the reference resolves in a chain that runs
        no round and never reaches the protocols those documents were first named by.
        """
        return (
            dict(AMOUNT_SOURCES)
            | dict(GOLDEN_GATE_SOURCES)
            | CREATION_SOURCES
            | dict(self.reached.sources)
        )


def pool_cycles(length_nt: int) -> tuple[int, int]:
    """Return the fewest and the most cycles Twist allows a pool of this length.

    The count is banded by length, so it follows the build's own oligo length rather than
    sitting fixed in the source. A pool longer than the last band takes that band's count: the
    table stops where the product does.

    Examples
    --------
    >>> pool_cycles(350)
    (12, 14)
    >>> pool_cycles(60)
    (6, 10)
    >>> pool_cycles(400)
    (12, 14)
    """
    for longest, fewest, most in POOL_CYCLE_BANDS:
        if length_nt <= longest:
            return (fewest, most)
    _, fewest, most = POOL_CYCLE_BANDS[-1]
    return (fewest, most)


def _amplified(run: Run, pool: PoolPlan) -> tuple[Step, ...]:
    """Return the two PCRs that pull one block out of the pool, each showing what it makes."""
    sequences = {one.name: one.sequence for one in pool.pool.primers}
    layout = pool.pool.layout
    batches = pool.batches
    first = _annealing(((one.forward, one.outer) for one in batches), sequences)
    second = _annealing(pool.inner_pairs, sequences)
    stock = run.primer_plates.working_um if run.primer_plates is not None else PRIMER_STOCK_UM
    made = (
        _pcr1_step(batches, first, layout.length, run.pcr1_cycles, stock),
        _pcr2_step(
            pool,
            batches,
            len(run.parts),
            second,
            layout.length - layout.primer_length,
            run.pcr2_cycles,
            stock,
        ),
    )
    return sectioned(
        "Amplify the pool",
        *(
            figured(one, pool_pcr_figure(pool, stage=stage, path=run.oligo))
            for one, stage in zip(made, POOL_STAGES, strict=True)
        ),
    )


def _pcr2_plates(pool: PoolPlan) -> tuple[Plate, ...]:
    """Label each PCR2 well with its design, primers and assembly table."""
    reverse = {oligo.source: oligo.primers[1] for oligo in pool.pool.oligos}
    counts = Counter(oligo.source for oligo in pool.pool.oligos)
    batches = pool.batches
    return tuple(
        plate(
            PCR2_PLATE if len(batches) == 1 else f"{PCR2_PLATE} {batch.number}",
            PCR2_WELLS,
            holds=f"one design per well, from PCR1 batch {batch.number}",
            labels=seat(
                (
                    f"{name} | forward {batch.forward} | reverse {reverse[name]} | "
                    f"{_counted(counts[name], 'fragment')}"
                    for name in batch.blocks
                ),
                PCR2_WELLS,
            ),
        )
        for batch in batches
    )


def _pool_pcr_table(
    *,
    reactions: int,
    title: str,
    primer_stock_um: float = PRIMER_STOCK_UM,
    per_well_primers: bool = False,
) -> ReactionTable:
    """Keep the dNTP row specific to Q5 and mark varying primers as per-well additions."""
    table = pcr_reaction(
        POOL_POLYMERASE, reactions=reactions, title=title, primer_stock_um=primer_stock_um
    )
    return replace(
        table,
        components=tuple(
            replace(row, name=Q5_DNTP)
            if row.name == "dNTP mix"
            else replace(row, master_mix=False)
            if per_well_primers and row.name in {"Forward primer", "Reverse primer"}
            else row
            for row in table.components
        ),
    )


def _pcr_dntp_material() -> Material:
    """Name the same Q5 dNTP dose on the shopping list and in the reaction."""
    table = _pool_pcr_table(reactions=1, title="")
    row = next(component for component in table.components if component.name == Q5_DNTP)
    return Material(
        row.name,
        supplier="NEB",
        catalog="N0447",
        storage="-20 °C",
        amount=f"{row.volume_ul:g} µL a reaction, {row.stock}",
        citation=Citation(POOL_POLYMERASE.pcr.cycles_source, "reaction setup"),
    )


def _annealing(
    pairs: Iterable[tuple[str, str]], sequences: Mapping[str, str]
) -> tuple[float, float]:
    """Return the lowest and the highest annealing temperature these primer pairs ask for, °C."""
    found = [
        POOL_POLYMERASE.annealing_temperature(
            melting_temperature(sequences[one], POOL_POLYMERASE),
            melting_temperature(sequences[other], POOL_POLYMERASE),
        )
        for one, other in pairs
    ]
    return min(found), max(found)


def _counted(number: int, word: str) -> str:
    """Say a count and its noun, the noun plural only where the count is not one."""
    return f"{number} {word}" if number == 1 else f"{number} {word}s"


def _one_band(name: str, length_bp: int, *, title: str) -> Gel:
    """Return the gel one lane of a PCR makes, which is the same lane in every tube of it."""
    return Gel(choose_ladder((length_bp,)), (Lane(name, (length_bp,)),), title=title)


def _band_note(low: float, high: float) -> str:
    """Say what annealing temperature a block of tubes runs at, and the spread it covers."""
    if low == high:
        return f"Every pair anneals at {low:g} °C, so one block of tubes takes them all."
    return (
        f"The pairs anneal between {low:g} and {high:g} °C. The program runs at {low:g}, the "
        "lowest of them, so one block of tubes takes them all."
    )


def _pcr1_step(
    batches: Sequence[Batch],
    annealing: tuple[float, float],
    length_bp: int,
    measured: int | None,
    primer_stock_um: float,
) -> Step:
    """Pull one batch of blocks out of the whole pool, which is what PCR1 is for.

    `measured` is the count this build ran its own polymerase at. With one the step prints it
    and says whose it is; without one it prints Twist's fewest and carries H29.
    """
    from synbio.igga import stages

    low, high = annealing
    fewest, most = pool_cycles(length_bp)
    pairs = "; ".join(f"batch {one.number}: {one.forward} with {one.outer}" for one in batches)
    band = Note(
        f"The band for a {length_bp} nt pool is {fewest} to {most} cycles, and more cycles "
        "give worse uniformity"
        + (
            f", so {fewest} is what prints."
            if measured is None
            else ", and it is stated against another polymerase."
        ),
        citation=POOL_UNIFORMITY_CITATION,
    )
    return Step(
        f"PCR1: pull {_counted(len(batches), 'batch')} out of the pool",
        key="pcr1",
        instructions=(
            f"Set up {_counted(len(batches), 'reaction')}, one a batch, with the pool as template.",
            f"Give each its own pair: {pairs}.",
            "Run the program below. On a real-time instrument, add an intercalating dye and stop "
            "before the curve plateaus; the printed count is what to run without one.",
        ),
        tables=(
            _pool_pcr_table(
                reactions=len(batches),
                title="PCR1, one tube a batch",
                primer_stock_um=primer_stock_um,
                per_well_primers=len(batches) > 1,
            ),
        ),
        programs=(
            pcr_program(
                POOL_POLYMERASE,
                annealing_temperature=low,
                amplicon_length=length_bp,
                cycles=fewest if measured is None else measured,
                cycles_citation=POOL_CYCLE_CITATION if measured is None else None,
                title="PCR1",
            ),
        ),
        gels=(_one_band("PCR1 product", length_bp, title="PCR1, any batch"),),
        expected=(
            f"One band at {length_bp} bp in every batch, which is the whole oligo.",
            f"Batch sizes: "
            f"{', '.join(f'{one.number} holds {len(one.blocks)}' for one in batches)}.",
        ),
        notes=(
            _band_note(low, high),
            *(
                ()
                if measured is None
                else (
                    f"{measured} cycles is what this run measured for its own polymerase, not a "
                    "published count.",
                )
            ),
            band,
            "The outer primer is what makes a batch a batch: it is dropped at PCR2, so a block "
            "cannot be pulled out of a batch it does not sit in.",
        ),
        holes=() if measured is not None else (stages.PCR1_POLYMERASE,),
        troubleshooting=(
            Troubleshooting(
                "No band",
                "Drop the annealing temperature by 3 °C and check the pool went in.",
            ),
            Troubleshooting(
                "A hump after the peak on a Bioanalyzer or TapeStation trace",
                "Heteroduplexes, which is what over-amplification leaves. Run it again with "
                "fewer cycles. What too many cycles cost is dropout, chimeras and polymerase "
                "error; pooling the blocks equimolar later restores the evenness but none of "
                "those.",
            ),
        ),
    )


def _pcr2_step(
    pool: PoolPlan,
    batches: Sequence[Batch],
    blocks: int,
    annealing: tuple[float, float],
    length_bp: int,
    measured: int | None,
    primer_stock_um: float,
) -> Step:
    """Pull one block out of its batch, after which a block is named by the well it sits in.

    Without a `measured` count the program's count is blank: Twist's band is for amplifying the
    pool as it arrives, and this reaction's template is PCR1's product, so the reader is given
    the rule that stops the reaction and `synbio.igga.stages.PCR2_CYCLES` stands where the
    number would be. A build that has measured its own count prints it instead.
    """
    from synbio.igga import stages

    low, high = annealing
    stopping = (
        "Run the program below. Nobody published a cycle count for this reaction, so run it "
        "on a real-time instrument with an intercalating dye and stop before the curve "
        "plateaus."
        if measured is None
        else f"Run the program below, stopping at {measured} cycles."
    )
    return Step(
        f"PCR2: pull each of the {blocks} blocks out of its batch",
        key="pcr2",
        instructions=(
            f"Set up {blocks} reactions, one per design, using the PCR2 plate maps.",
            "Add the named forward and reverse primers separately to each well.",
            "Add its plate's PCR1 batch as the template.",
            stopping,
        ),
        tables=(
            _pool_pcr_table(
                reactions=blocks,
                title="PCR2, one well a block",
                primer_stock_um=primer_stock_um,
                per_well_primers=True,
            ),
        ),
        programs=(
            pcr_program(
                POOL_POLYMERASE,
                annealing_temperature=low,
                amplicon_length=length_bp,
                # Neither count is published, so neither has anything to cite; without one,
                # `stages.PCR2_CYCLES` stands where the number would be.
                cycles=measured,
                cycles_citation=None,
                title="PCR2",
            ),
        ),
        gels=(_one_band("PCR2 product", length_bp, title="PCR2, any well"),),
        expected=(
            f"One band at {length_bp} bp in every well, the outer primer's "
            f"{pool.pool.layout.primer_length} nt shorter than PCR1's.",
            f"{blocks} wells filled across {_counted(len(batches), 'plate')}.",
        ),
        notes=(
            _band_note(low, high),
            *(
                ()
                if measured is None
                else (f"{measured} cycles is what this run measured, not a published count.",)
            ),
            "A block is named by its well from here on, not by anything in the tube.",
        ),
        holes=() if measured is not None else (stages.PCR2_CYCLES,),
        troubleshooting=(
            Troubleshooting(
                "A band at PCR1's length",
                "The outer primer region was not dropped. Check the inner primer went in, and "
                "that the template is PCR1's product and not the pool.",
            ),
            Troubleshooting(
                "A hump after the peak on a Bioanalyzer or TapeStation trace",
                "Heteroduplexes, which is what over-amplification leaves. Run it again with "
                "fewer cycles; the forward primer is the whole batch's, so over-cycling here "
                "also pulls a neighbour's product into the well.",
            ),
        ),
    )


def _assembly_step(run: Run, reached: Arrival) -> Step:
    """Clone each block's cargo into the opened DMX entry vector, one well a block.

    The entry vector supplies the external stuffers the cargo is not synthesised with, and its
    own marker is what selects a well that closed. Every part enters on the method's one entry
    overhang, so one entry vector takes every position's block. The reaction and its cycling are
    NEB's kit table for the most pieces any block takes, so one master mix covers the plate.

    `reached` is all the step reads of the route: how a block arrives, the tables that weighs it
    in, and what the route alone has to say. The reaction is otherwise the same one, the vector
    and the cargo being the same bases either way, which is what makes the two interchangeable.
    """
    scheme = run.scheme
    opened = run.entry_opened
    enzyme = get_enzyme(SYNTHESIS_ENZYME)
    cargo = [part.length for part in run.parts]
    named = listed(vector_names((run.entry_named,)))
    plated = run.entry_selection or "the entry vector's own marker, which this plan does not name"
    tables = []
    for recipe in reached.tables:
        table = assembly_reaction(
            enzyme,
            assembly_amounts(opened, recipe.dna, insert_ratio=INSERT_RATIO * recipe.insert_count),
            system=KIT,
            reactions=recipe.wells,
            measured=True,
            fragments=recipe.insert_count + 1,
        )
        tables.append(
            replace(
                table,
                title=(
                    f"{table.title}: {recipe.dna[0][0]}" if len(reached.tables) > 1 else table.title
                ),
                components=tuple(
                    replace(row, master_mix=False) if row.name == WATER else row
                    for row in table.components
                ),
            )
        )
    return Step(
        f"Assemble each cargo into the entry vector, {reached.counted}",
        key="assemble-cargo",
        instructions=(
            f"Open {named} with {scheme.entry.name} in CutSmart buffer using the enzyme manual.",
            f"Gel-isolate the {opened[1]:,} bp backbone and recover it with {GEL_EXTRACTION.name}.",
            *(
                ()
                if run.pool is None
                else (f"Clean each PCR2 mixture separately with {DNA_CONCENTRATOR.name}.",)
            ),
            "Measure the cleaned backbone and each insert input with a dsDNA fluorometer.",
            f"Set up one assembly per design with {reached.held} and the opened entry vector.",
            "Enter both measured concentrations in the matching table and add water to 20 µL.",
            "Run the Golden Gate program below.",
            f"Clean each assembly with {DNA_CONCENTRATOR.name} and elute it in 10 µL water.",
            "Measure the cleaned DNA with a dsDNA fluorometer.",
            "Calculate the volume for 90 ng of cleaned DNA per 50 µL of cells.",
            "Keep within the cell manual's sample volume limit, and record the mass transferred.",
            f"Electroporate into {DMX_RECIPIENT} following the manufacturer's instructions.",
            "Recover each transformation in 1 mL recovery medium at 37 °C and 250 rpm for 1 hour.",
            f"Spread each design in a labeled area on {plated} to yield isolated colonies.",
            "Grow the plates overnight at 37 °C.",
            f"Pool a small sample from each of at least "
            f"{max((one.colonies for one in run.validations), default=2)} "
            "separate colonies in the matching cargo archive well.",
            "Freeze the pooled stocks at -80 °C in glycerol and keep the design and well labels.",
            "Keep the original labeled selective plates for DMX validation.",
        ),
        tables=tuple(tables),
        programs=(assembly_program(enzyme, fragments=reached.most + 1, system=KIT),),
        expected=(
            f"{len(run.parts)} plasmids, one a block: the entry vector carrying that block's "
            f"cargo, {min(cargo):,} to {max(cargo):,} bp of it.",
            f"Each cargo reads: the overhang its part enters on, its coding bases, the internal "
            f"stuffer, its barcode, and the {scheme.cloning_scar} cloning scar. That is the "
            f"whole of what {run.sheet} orders; the external stuffers either side of it in the "
            "closed plasmid are the entry vector's own bases.",
        ),
        notes=(
            *reached.notes,
            Note(
                "The cleanup and recovery follow Qian's library workflow. Their pulse used "
                "90 ng in 50 µL of cells. For these separate designs, keep the DNA volume and "
                "mass within the cell manual's limits.",
                citation=DMX_SI,
            ),
            f"Every part enters on the same {len(scheme.entry_overhang)} bases, "
            f"{scheme.entry_overhang}, so one entry vector takes every block whatever position "
            "it fills.",
            Note(
                f"For an entry vector carrying ccdB, {scheme.entry.name} removes the cassette. "
                "Counter-selection requires cells that express ccdB from an intact vector "
                "and are susceptible to CcdB.",
                citation=CCDB_CITATION,
            ),
        ),
        troubleshooting=(
            *reached.troubles,
            Troubleshooting(
                "A plate comes up empty",
                "Check a sample of the entry digest on a gel before repeating the assembly.",
            ),
        ),
    )


def _cargo_ligation_figure(run: Run) -> Figure | None:
    """Return the cassette a cargo replaces, at base level: where the assembly joins it."""
    found = run.entry_vector
    if found is None:
        return None
    vector, name, path = found
    scheme: Scheme = run.scheme
    return ligation_figure(
        vector.record,
        path=path,
        junction=(vector.stuffer.start, vector.stuffer.end),
        enzymes=(scheme.entry.name,),
        caption=(
            f"The cassette {scheme.entry.name} cuts out of {name}, which a cargo replaces. The "
            "cargo enters on the four bases its position spells here."
        ),
        citation=LIGATION_CITATION,
    )
