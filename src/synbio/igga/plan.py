"""One combinatorial library, planned from a `project.json` and nothing else.

`plan_igga` is the one way in. It reads the build, sorts the part lists, chooses the overhang
standard the proteins cost least, builds every part's synthesis sequence, makes the vector a
destination, simulates every round, works out what each round takes at the bench and how many
colonies it needs, and hands the finished records to `synbio.igga.gate` to be judged.
`LibraryPlan.write` puts one directory's worth of output in one place: the
synthesis order sheet, the barcode table, the amino-acid change table, a record for every round,
the two vectors the build runs on, the protocol as JSON data, and the page rendered from it.

The method is `synbio.igga.method.IGGA` and is not an argument. What a build chooses is
`synbio.igga.project.Build`'s, and `docs/adr/0010-method-in-code.md` draws the line
between them.

**Every position enters on the method's own entry overhang.** The plan pins all of them to it,
so the standard chooses no entry overhang at all and its remaining job is the terminus respelling
and what that costs. A vector already carrying an internal stuffer spells those bases in DNA that
exists; one that has to be retrofitted has the method's own stuffer put in.
`docs/adr/0024-one-entry-overhang-every-position.md` records the decision and what it is paid in.

**A build runs on two vectors.** The destination is what a round opens and closes again. The
DMX entry vector is what a part is validated on and released from, and it is where the external
stuffers live, so every part sits on one whatever position it fills and whether it was ordered
whole or built from the pool. They are two molecules in two tubes, each cut by its own pair.
"""

import os
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Literal

from mbio.barcodes import BarcodeRules
from mbio.bench.amounts import Amount
from mbio.bench.coverage import RoundCoverage, constructs, plan_coverage
from mbio.bench.plates import seat
from mbio.bench.pools import oligo_record, pool_sheet, primer_inventory
from mbio.bench.prices import PriceRecord, read_prices
from mbio.checks import Check, Status
from mbio.cloning.plan import as_record, status
from mbio.codons import codon_usage
from mbio.ligase import LigaseProfile, read_profile
from mbio.protocol.model import Check as Badge
from mbio.protocol.model import Project
from mbio.protocol.render import write_run_files
from mbio.protocol.report import write_checks
from mbio.sequence import SequenceRecord
from mbio.snapgene import write_dna
from mbio.translate import translate
from synbio import dmx
from synbio.dmx.carrier import SeatedParts, seat_parts
from synbio.dmx.kit import Kit, read_kit
from synbio.dmx.plan import prepare_barcode_sheets, write_barcode_sheets
from synbio.igga.bench import (
    RoundBench,
    digest_amount,
    ligation_amounts,
    pool_floor_ng_ul,
    transformation_amount,
)
from synbio.igga.cargo import (
    PoolPlan,
    carrier_part,
    design_pool,
    read_bands,
    read_primers,
)
from synbio.igga.chain import project as chain_of
from synbio.igga.collection import PartCollection, read_collection
from synbio.igga.figures import OLIGO_FILE
from synbio.igga.gate import Verdict, check_library
from synbio.igga.method import Scheme
from synbio.igga.parts import (
    Part,
    barcode_rules,
    barcode_table,
    change_table,
    design_parts,
    synthesis_sheet,
)
from synbio.igga.project import Build, PrimerPlates, read_build
from synbio.igga.protocols import Run
from synbio.igga.reads import ReadPairs, read_pairs, read_sheet
from synbio.igga.rounds import Round, assemble_rounds, representative, write_records
from synbio.igga.stages import selection_for
from synbio.igga.standard import PartList, Standard, cost_standard
from synbio.igga.vector import (
    Destination,
    Site,
    Working,
    cargo_enzyme,
    destination_vector,
    donor_cassette,
    loaded_donor,
    released_cargo,
    working_vector,
)

#: What a part list holds: the proteins each member codes for, or the DNA it is already coded in.
type Kind = Literal["protein", "dna"]

#: How a record's name says which part list it belongs to. ``{position}`` stands for a position's
#: name, and what is around it holds that name to a word boundary, so ``N_ATF2`` names position
#: ``N`` and ``C_NFAT`` does not. A caller whose names read another way passes another pattern.
NAME_PATTERN = r"(?<![A-Za-z0-9]){position}(?![A-Za-z0-9])"

#: What `LibraryPlan.write` calls the sheets it writes. The records are named by
#: `synbio.igga.rounds`, which writes one for each round and the product for the
#: last, and the run's own pages by `mbio.protocol.render`.
PARTS_FILE = "parts.tsv"
BARCODE_FILE = "barcodes.tsv"
CHANGE_FILE = "changes.tsv"
POOL_FILE = "pool.tsv"
POOL_PRIMER_FILE = "pool-primers.tsv"
READ_PRIMER_FILE = "library-read-primers.tsv"

#: What `LibraryPlan.write` calls the vector a round opens: the build's own, retrofit and all.
DESTINATION_FILE = "destination.dna"

#: What `LibraryPlan.write` calls the DMX entry vector every part is released from. The build's
#: own file is the same molecule; the bench reads this one, which the pages link.
ENTRY_VECTOR_FILE = "entry-vector.dna"

#: What `LibraryPlan.write` calls the working vector the final assembly opens: the backbone the
#: build named with the ccdB cassette in it. The build's own file is the backbone before that,
#: so the bench needs this one and the page names it.
WORKING_VECTOR_FILE = "working-vector-ccdb.dna"

#: What the plate of seated parts is called, where the build names a carrier to seat them in.
CARRIER_PLATE = "Part carrier plate"


@dataclass(frozen=True, slots=True)
class Files:
    """The files a library plan writes.

    Parameters
    ----------
    parts
        The synthesis order sheet: every block to order, with its barcode on the same row.
        ``None`` for a plan made from parts a lab already holds, which orders nothing.
    barcodes
        Which barcode names which part, and where it sits in the finished block.
    changes
        Every amino acid the overhang standard moved, wild type beside synthesised. ``None``
        where the parts were supplied: this plan wrote no base, so it moved no amino acid.
    records
        One annotated record a round, the last of them the representative construct.
    protocol_data
        The run's protocols as one JSON file, which ``protocol render`` turns back into pages.
    protocol
        Every page rendered from `protocol_data`: the index first, then one page a protocol,
        then the two pages the run shares.
    pool, pool_primers
        The oligo pool to order and the primers that amplify it. Both are ``None`` where the
        build names no primer set, because the primer sites are templated on the oligo and
        nothing can be written without them.
    oligo
        One oligo of the pool as a record, carrying the three primer roles at the sites it spells
        them: what `synbio.igga.figures.pool_pcr_figure` is drawn over. ``None`` wherever
        the pool is.
    read_primers
        The pairs that read the finished library back, designed against the simulated records:
        linkage, representation, and representation again after the move into a working vector.
    destination
        The vector a round opens, a file: the build's own with whatever the retrofit changed.
    entry_vector
        The DMX entry vector every part is released from, a file.
    working_vector
        The working vector the final assembly opens, cassette and all, or ``None`` where the
        build names none.
    maps
        The map each record a figure draws opens to, an interactive page beside the protocol.
    reports
        The checks in JSON and HTML.
    """

    parts: Path | None
    barcodes: Path
    changes: Path | None
    destination: Path
    entry_vector: Path
    records: tuple[Path, ...]
    protocol_data: Path
    protocol: tuple[Path, ...]
    pool: Path | None = None
    pool_primers: Path | None = None
    oligo: Path | None = None
    read_primers: Path | None = None
    working_vector: Path | None = None
    maps: tuple[Path, ...] = ()
    dmx_sheets: tuple[Path, ...] = ()
    reports: tuple[Path, ...] = ()

    @property
    def paths(self) -> tuple[Path, ...]:
        """Every file written, by kind: the sheets, the records, the protocol, then the pool.

        Not the order they were written: the pool is written before the pages render.
        """
        written = (
            self.parts,
            self.barcodes,
            self.changes,
            self.destination,
            self.entry_vector,
            *self.records,
            self.working_vector,
            self.protocol_data,
            *self.protocol,
            *self.maps,
            self.pool,
            self.pool_primers,
            self.oligo,
            self.read_primers,
            *self.dmx_sheets,
            *self.reports,
        )
        return tuple(path for path in written if path is not None)


@dataclass(frozen=True, slots=True)
class LibraryPlan:
    """One planned library: what it costs, what it makes, and what the bench has to do.

    Parameters
    ----------
    build
        What this build chose: its positions, its inputs and its dials.
    scheme
        The method the build was planned by.
    vector
        The record the plan was made from, before any retrofit.
    destination
        The vector a round can open, and what making it one changed.
    entry
        The DMX entry vector every position's cargo closes into and every part is released from,
        with the cassette this method's own entry enzyme opens it on. One entry overhang serves
        every position, so one of these serves a whole build.
    part_lists
        One per position, in the build's order: each member's name and the protein it codes for,
        whether it was given as protein or read off DNA.
    coding
        One per position: the coding sequence a member came already coded in, empty for a member
        written from the host's codon usage.
    standard
        The overhang standard the build works to, and what it charges each part.
    parts
        Every part's synthesis sequence, in position order and then list order.
    rounds
        One a position, in the order they run. The last round's product is the representative
        construct and the ones before it are the intermediates.
    coverage
        What each round has to cover, and what its colony floor leaves out.
    bench
        What each round takes at the bench, computed from that round's own lengths.
    verdict
        What `synbio.igga.gate` made of the finished design: every tube, every cargo,
        every barcode set and the product.
    host
        The codon usage table the coding bases were written for.
    name
        What each round's product is called.
    prices
        The price record the protocol's bill is costed against, if the caller holds one. Its
        quantities compute either way; with no record every money cell is a hole.
    pool
        The oligo pool every block is synthesised from, where the build names a primer set.
        `synbio.igga.cargo` designs it.
    working
        The vector the finished library is moved into, where the build names one, and the
        enzyme chosen to admit it. `None` leaves the library in the destination vector.
    seated
        Every part in its own well of the carrier the build names. `None` where it names none,
        and the parts are already in hand.
    has_profile
        Whether the gate had a supplied ligase matrix.
    supplied
        Whether the parts came in as a collection a lab already holds rather than being designed
        here. A supplied plan is the downstream half alone: no synthesis order, no block to
        make, and nothing to read back.
    barcode_kit
        The DMX barcode kit this run reads its validation marks from, where one was supplied.
        `None` leaves the method's own default, which ships no sequence.
    """

    build: Build
    scheme: Scheme
    vector: SequenceRecord
    destination: Destination
    entry: Destination
    part_lists: tuple[PartList, ...]
    coding: tuple[Mapping[str, str], ...]
    standard: Standard
    parts: tuple[Part, ...]
    rounds: tuple[Round, ...]
    coverage: tuple[RoundCoverage, ...]
    bench: tuple[RoundBench, ...]
    verdict: Verdict
    host: str
    name: str = ""
    prices: PriceRecord | None = None
    pool: PoolPlan | None = None
    working: Working | None = None
    seated: SeatedParts | None = None
    has_profile: bool = False
    supplied: bool = False
    barcode_kit: Kit | None = None
    # Where `reads` keeps its one design: `slots=True` leaves no room for a `cached_property`.
    _designed: list[ReadPairs] = field(default_factory=list, init=False, repr=False, compare=False)

    @property
    def product(self) -> SequenceRecord:
        """The representative construct: the last round's product."""
        return self.rounds[-1].product

    @property
    def constructs(self) -> int:
        """How many distinct constructs the part lists yield."""
        return constructs([len(one) for one in self.part_lists])

    @property
    def representative_parts(self) -> tuple[Part, ...]:
        """The one part a position the records were simulated from."""
        return tuple(one.part for one in self.rounds)

    @property
    def named_entry_vector(self) -> tuple[str, str]:
        """The entry vector as the protocol says it: what it is called, and the file holding it."""
        return (self.entry.record.name or "the DMX entry vector", ENTRY_VECTOR_FILE)

    @property
    def reads(self) -> ReadPairs:
        """The pairs that read this library back, designed against the records it simulated.

        Designed when first asked for, and once a plan: the pairs follow from the plan, which
        cannot change.
        """
        if not self._designed:
            self._designed.append(read_pairs(self.scheme, self.rounds, self.working))
        return self._designed[0]

    @property
    def validations(self) -> tuple[dmx.Validation, ...]:
        """What reading these designs back takes, one a route, and empty where none is named.

        The build's floor chooses the designs and its routes read them. The bench is sized
        from that set and not from the part list, so a design the floor leaves out costs no
        well, no plate and no reagent. Every plate it pours is selected on the destination's own
        marker, which is not the marker the published read-back was written for.

        A build naming two routes reads the same designs on each: they are the ways of one job,
        and the bench does one of them.
        """
        chosen = designs(self.parts, self.pool)
        found = (
            dmx.validation(
                dmx.ROUTES[name],
                chosen,
                self.build.validate_from,
                selection=selection_for(self.destination.record),
                index_plate=self.build.index_plate,
            )
            for name in self.build.routes
        )
        return tuple(one for one in found if one is not None)

    @property
    def checks(self) -> tuple[Check, ...]:
        """Every check the gate made, in the order it made them.

        The plan judges nothing itself: these are `verdict`'s, so a design this pipeline wrote
        and one an agent composed are judged by the same code.
        """
        return self.verdict.checks

    @property
    def status(self) -> Status:
        """The worst status of any check."""
        return status(self.checks)

    def chain(self) -> Project:
        """Return this plan as the chain of protocols the bench works through, in order.

        The `Project` returned is `mbio.protocol.model.Project`, a chain of protocols,
        and not what this plan was made from, which is a `Build`.
        """
        return chain_of(
            Run(
                scheme=self.scheme,
                positions=self.build.positions,
                barcode_length=self.build.barcode.length,
                vector=self.vector,
                destination=self.destination,
                part_lists=self.part_lists,
                standard=self.standard,
                parts=self.parts,
                rounds=self.rounds,
                bench=self.bench,
                constructs=self.constructs,
                checks=self.verdict.summary,
                host=self.host,
                sheet="" if self.supplied else PARTS_FILE,
                barcodes=BARCODE_FILE,
                changes="" if self.supplied else CHANGE_FILE,
                read_sheet=READ_PRIMER_FILE,
                validations=self.validations,
                prices=self.prices,
                pool=self.pool,
                pool_sheet=POOL_FILE,
                primer_sheet=POOL_PRIMER_FILE,
                entry_named=self.named_entry_vector,
                entry=self.entry,
                destination_file=DESTINATION_FILE,
                working=self.working,
                reads=self.reads,
                marks=self.build.marks,
                linkage_fidelity=self.build.linkage_fidelity,
                working_file="" if self.working is None else WORKING_VECTOR_FILE,
                final_assembly=self.build.final_assembly,
                pcr1_cycles=self.build.pcr1_cycles,
                pcr2_cycles=self.build.pcr2_cycles,
                primer_plates=self.build.primer_plates,
                seated=self.seated,
                supplied=self.supplied,
            )
        )

    def report(self) -> Project:
        """Return this plan's chain carrying exactly the checks its check report writes.

        Two of them are the plan's rather than the gate's: a ligation nothing measured on-target
        and a barcode sheet the kit refused. `write` writes these rows, and a project overview
        reads them off here rather than restating them, so the two cannot disagree about what
        this stage was judged on.
        """
        return self._reported(self.chain())

    def _reported(self, project: Project) -> Project:
        """Return `project` carrying the two checks this plan adds to the gate's own.

        The pages render without them: a protocol says what the bench does, and these say what
        nothing could judge and what the export was stopped on.
        """
        checks = project.checks
        if not self.has_profile:
            skipped = Badge("ligation on-target rate", None, "No ligase matrix was supplied.")
            checks = (*checks, skipped)
        try:
            prepare_barcode_sheets(self.validations, self.barcode_kit)
        except ValueError as error:
            checks = (*checks, Badge("DMX barcode sheets", "fail", str(error)))
        return replace(project, checks=checks)

    def write(self, directory: str | os.PathLike[str]) -> Files:
        """Write the sheets, the records, the protocol data and its page into `directory`.

        The directory is made when it is not there. The files are named by `PARTS_FILE`,
        `BARCODE_FILE`, `CHANGE_FILE`, `DESTINATION_FILE` and `ENTRY_VECTOR_FILE`, by
        `synbio.igga.rounds`
        for the records and by `mbio.protocol.render`, which puts a chain of protocols in
        its own `PROTOCOL_DIR`, and a second run over the same inputs writes the same bytes.

        A plan made from a supplied part collection writes neither the order sheet nor the
        change table: it orders nothing and it wrote no base. The barcode table stays, because
        what names which part is what decodes the sequencing afterwards.

        Raises
        ------
        ValueError
            If a check fails. The reports are written and order export stops.
        """
        out = Path(directory)
        project = self.chain()
        try:
            pending, references = prepare_barcode_sheets(self.validations, self.barcode_kit)
        except ValueError:
            # `_reported` judges the same refusal; this is the copy the sheets come from.
            pending, references = {}, {}
        reports = write_checks(self._reported(project), out, references=references)
        # Parts a lab already holds are ordered from nobody, and this plan moved no amino acid.
        sheet = changes = None
        if not self.supplied:
            sheet = out / PARTS_FILE
            sheet.write_text(synthesis_sheet(self.parts), encoding="utf-8")
            changes = out / CHANGE_FILE
            changes.write_text(change_table(self.standard), encoding="utf-8")
        barcodes = out / BARCODE_FILE
        barcodes.write_text(barcode_table(self.parts, self.build.position_count), encoding="utf-8")
        records = write_records(self.rounds, out)
        destination = out / DESTINATION_FILE
        write_dna(self.destination.record, destination)
        entry = out / ENTRY_VECTOR_FILE
        write_dna(self.entry.record, entry)
        working = None
        if self.working is not None:
            working = out / WORKING_VECTOR_FILE
            write_dna(self.working.record, working)
        pool = primers = oligo = None
        if self.pool is not None:
            pool = out / POOL_FILE
            pool.write_text(pool_sheet(self.pool.pool), encoding="utf-8")
            primers = out / POOL_PRIMER_FILE
            primers.write_text(
                pool_primer_order(self.pool, self.build.primer_plates), encoding="utf-8"
            )
            oligo = out / OLIGO_FILE
            write_dna(
                oligo_record(
                    self.pool.pool.oligos[0],
                    layout=self.pool.pool.layout,
                    primers=self.pool.pool.primers,
                ),
                oligo,
            )
        # The pages draw the records beside them, so every record is written before they render.
        written = write_run_files(project, out)
        reads = out / READ_PRIMER_FILE
        reads.write_text(read_sheet(self.reads), encoding="utf-8")
        return Files(
            sheet,
            barcodes,
            changes,
            destination,
            entry,
            records,
            written.data,
            written.pages,
            pool,
            primers,
            oligo,
            reads,
            working,
            written.maps,
            write_barcode_sheets(pending, out),
            reports,
        )


def pool_primer_order(pool: PoolPlan, plates: PrimerPlates | None) -> str:
    """Add the actual pair and plate assignments to the oligo-pool primer inventory."""
    heading, *inventory = primer_inventory(pool.pool).splitlines()
    names = tuple(primer.name for primer in pool.pool.primers)
    stock = {name: well for well, name in seat(names, plates.wells).items()} if plates else {}
    uses: dict[str, dict[str, None]] = {name: {} for name in names}
    for batch in pool.batches:
        uses[batch.forward][f"PCR1 with {batch.outer}"] = None
        uses[batch.outer][f"PCR1 with {batch.forward}"] = None
    for oligo in pool.pool.oligos:
        forward, reverse, _ = oligo.primers
        uses[forward][f"PCR2 with {reverse} ({oligo.source})"] = None
        uses[reverse][f"PCR2 with {forward} ({oligo.source})"] = None
    rows = [heading + "\tstage_pair_and_design\tstock_well\tdelivery\tnmol_per_well"]
    for name, row in zip(names, inventory, strict=True):
        delivery = f"dry {plates.wells}-well plate" if plates else ""
        nmol = f"{plates.nanomoles:g}" if plates else ""
        rows.append("\t".join((row, "; ".join(uses[name]), stock.get(name, ""), delivery, nmol)))
    return "\n".join(rows) + "\n"


def designs(parts: Sequence[Part], pool: PoolPlan | None) -> tuple[dmx.Design, ...]:
    """Return one design a part, in the pieces the pool was actually split into.

    That count is what a design's chance of a clean colony falls with, so it is read off the
    split rather than guessed from the block's length: a fragment gives up bases to the overhang
    either side, so arithmetic on the oligo length alone only ever bounds it from below. A
    build naming no primer set writes no pool, and each block is then one ordered piece.

    Raises
    ------
    ValueError
        If the pool was not split from these parts.

    Examples
    --------
    >>> [one.fragments for one in designs(plan.parts, plan.pool)]  # doctest: +SKIP
    [1, 2, 5]
    """
    if pool is None:
        return tuple(dmx.Design(one.name, 1) for one in parts)
    return tuple(
        dmx.Design(part.name, split.pieces) for part, split in zip(parts, pool.splits, strict=True)
    )


def plan_igga(
    build: Build | str | os.PathLike[str],
    *,
    collection: PartCollection | str | os.PathLike[str] | None = None,
    parts: Sequence[Mapping[str, str]] | None = None,
    kind: Kind = "protein",
    site: Site | None = None,
    working_site: Site | None = None,
    pattern: str = NAME_PATTERN,
    rules: BarcodeRules | None = None,
    allow_uniform: bool = False,
    prices: PriceRecord | str | os.PathLike[str] | None = None,
    profile: LigaseProfile | str | os.PathLike[str] | None = None,
    profile_sheet: str | int | None = None,
    barcode_kit: Kit | str | os.PathLike[str] | None = None,
) -> LibraryPlan:
    """Plan the whole library `build` asks for, by the method `build` is built under.

    One round appends one part list to every member of the library at once, so the rounds run in
    the build's own order and the product of each opens the next. The same inputs return the
    same design: the barcodes are drawn from the build's seed, and nothing else here is random.

    Where the build names a working vector, the enzyme that admits cargo to it is chosen from
    that vector alone before any block is designed, and reserved so no block spells it. The
    ordering is the pipeline's, not the user's.

    Parameters
    ----------
    build
        What this build chooses, or a path to the JSON holding it;
        `synbio.igga.project.read_build` reads one. It names the parts FASTA and the
        vector by path.
    collection
        The parts a lab already holds, or a path to the JSON holding them;
        `synbio.igga.collection.read_collection` reads one from anywhere on disk. Given,
        nothing is designed: these are the blocks, and the plan is the rounds and the final
        transfer alone. The build then supplies the stock and the dials the rounds need, and
        may name no fragment-synthesis input, because this plan makes no fragment. Left out,
        this designs and orders the parts as well -- the verb's whole former scope, which no
        command now reaches
        (`docs/adr/0033-the-old-scope-stays-in-the-function-and-nowhere-else.md`).
    parts
        One already-sorted mapping per position, in the build's order. The build's own parts
        FASTA is read where this is not given.
    kind
        What the part lists hold. ``"dna"`` is checked and kept rather than written again; only a
        codon a junction or a forbidden site moves is this package's.
    site
        Where to put an internal stuffer, as a feature name or a ``(start, end)`` span. Read only
        where the vector carries none.
    working_site
        The same, for the ccdB cassette of the working vector the build names. Read only where
        that vector carries none.
    pattern
        How a record's name says which part list it belongs to; see `NAME_PATTERN`.
    rules
        What every barcode holds to. Built from the build's own barcode length and distance by
        default; see `synbio.igga.parts.barcode_rules`.
    allow_uniform
        Whether an overhang of one base kind is allowed.
    prices
        A price record the user holds, or a path to one;
        `mbio.bench.prices.read_prices` reads one. The protocol's bill computes its
        quantities either way, and prices nothing without this.
    profile, profile_sheet
        A ligase's own matrix the user holds, or a path to one, and which sheet of it to read;
        `mbio.ligase.read_profile` reads one. Every round then carries how often that
        ligase joins its overhangs. Nothing is designed or ranked on it, so a build plans the
        same design with it and without it.
    barcode_kit
        The 96 DMX barcodes a user holds, or a path to the file holding them;
        `synbio.dmx.kit.read_kit` reads one. Overrides `synbio.dmx.kit.KIT_ENV`, and the run
        records which copy it read. Nothing is designed on it: it names the marks a well the
        build reads back is sequenced under.

    Returns
    -------
    LibraryPlan
        The design, the simulated rounds, what the bench has to do, and the gate's verdict on all
        of it. `synbio.igga.gate.check_library` judges the finished records, so this
        plan and a design an agent composed are judged by the same code.

    Raises
    ------
    ValueError
        If a record's name says no position of the build or says more than one, if two records
        share a name, if a part is not a protein or not a coding sequence, if no overhang
        standard fits the part lists, if a block spells a site the method does not expect or
        gives up no cargo, if the vector cannot be made a destination, if a round cannot ligate,
        if `prices` names a file that is not a price record, if `profile` names one that is
        not a ligation count matrix, if the build states no completeness or designs from
        proteins and names no parts FASTA, or if a supplied `collection` groups by other
        positions than the build fills or stands beside a fragment-synthesis input the build
        names.
    KeyError
        If the build names a codon usage table or an enzyme this package does not ship.
    mbio.barcodes.SpaceExhaustedError
        If a part list is larger than the barcodes its rules allow.

    Examples
    --------
    >>> plan = plan_igga("project.json")  # doctest: +SKIP
    >>> plan.write("library/")  # doctest: +SKIP
    """
    chosen = build if isinstance(build, Build) else read_build(build)
    held = _collection(collection, chosen)
    sized = _completeness(chosen)
    # Read before anything is designed, so a file that is not a matrix is refused at once.
    ligase = _profile(profile, profile_sheet)
    design = chosen.scheme
    positions = chosen.positions
    one = as_record(chosen.vector)
    into = None if chosen.working_vector is None else as_record(chosen.working_vector)
    # Every block has to be free of the cargo enzyme, so it is read off the working vector alone.
    admits = None if into is None else cargo_enzyme([into], scheme=design).enzyme
    reserved = (
        chosen.reserved_extra
        if admits is None
        else tuple(dict.fromkeys((*chosen.reserved_extra, admits.name)))
    )
    if held is not None:
        lists, coded = held.part_lists, None
        standard = held.standard(design)
        built, seated, host = held.parts, None, held.host or chosen.host
    else:
        given = (
            parts
            if parts is not None
            else read_part_lists(parts_fasta(chosen), positions, pattern=pattern)
        )
        lists, coded = part_sequences(checked_lists(given, positions), kind)
        standard = cost_standard(
            design,
            positions,
            lists,
            entry_overhang=design.entry_overhang,
            usage=codon_usage(chosen.host),
            allow_uniform=allow_uniform,
        )
        drawn = (
            rules
            if rules is not None
            else barcode_rules(
                design,
                chosen.barcode.length,
                distance=chosen.barcode.min_distance,
                reserved=reserved,
            )
        )
        built = design_parts(
            design,
            positions,
            lists,
            standard,
            host=chosen.host,
            rules=drawn,
            coding=coded,
            seed=chosen.seed,
            reserved=reserved,
        )
        seated = seated_in_carrier(chosen, design, built, standard)
        host = chosen.host
    destination = destination_vector(one, design, site=site)
    # The donor is its own molecule, cut by its own pair in its own tube: a part on the DMX
    # entry vector, never the record a round opens.
    entry = entry_destination(as_record(chosen.entry_vector), design)
    pool = None if held is not None else designed_pool(chosen, built)
    named = chosen.name or one.name
    chain = representative(built, positions)
    donors = _donors(built, entry)
    rounds = assemble_rounds(
        destination.record,
        chain,
        design,
        positions,
        donors=[donors[part.name] for part in chain],
        name=named,
    )
    rows = plan_coverage([len(each) for each in lists], completeness=sized)
    working = (
        None
        if into is None
        else working_vector(
            into, [rounds[-1].product], scheme=design, site=working_site, enzyme=admits
        )
    )
    judged = check_library(
        chosen,
        destination=destination.record,
        entry=entry.record,
        blocks=_blocks(built, positions, donors),
        products=[one.product for one in rounds],
        barcodes=_barcodes(built, positions),
        working=None if working is None else working.record,
        cargo=None if working is None else working.enzyme,
        profile=ligase,
        pool=None if pool is None else pool.pool,
        batches=() if pool is None else pool.batches,
    )
    kit = (
        barcode_kit
        if barcode_kit is None or isinstance(barcode_kit, Kit)
        else read_kit(barcode_kit)
    )
    return LibraryPlan(
        chosen,
        design,
        one,
        destination,
        entry,
        tuple(lists),
        tuple(coded) if coded is not None else tuple({} for _ in lists),
        standard,
        built,
        rounds,
        rows,
        _bench(rounds, built, rows, entry),
        judged,
        host,
        named,
        prices if prices is None or isinstance(prices, PriceRecord) else read_prices(prices),
        pool,
        working,
        seated,
        has_profile=ligase is not None,
        supplied=held is not None,
        barcode_kit=kit,
    )


#: Which of a build's inputs belong to fragment synthesis, and what each one would make. A plan
#: from parts a lab already holds makes none of them, so naming one is a contradiction.
_SYNTHESIS_INPUTS = (
    ("primers", "an oligo pool to order"),
    ("carrier", "a plate of parts to seat"),
    ("validate_from", "designs to read back"),
    ("routes", "designs to read back"),
)


def parts_fasta(build: Build) -> Path:
    """Return the parts FASTA `build` names, refusing one that designs and names none.

    Raises
    ------
    ValueError
        If the build names no FASTA. Designing a block starts from the proteins, so a plan that
        designs one is given them, by the build or by the caller.
    """
    if build.parts is None:
        raise ValueError(
            "this build names no parts FASTA, and a block is designed from the protein it "
            "codes for: name one, or supply the parts already made"
        )
    return build.parts


def _completeness(build: Build) -> float:
    """Return what the rounds are sized for, refusing a build that reaches them stating none.

    Raises
    ------
    ValueError
        If the build states no completeness. Every round is sized to a chance that nothing is
        missing, and nobody else's chance is this build's to assume.
    """
    if build.completeness is None:
        raise ValueError(
            "this build states no completeness, and every round is sized for a chance that "
            "none of its products is missing: state one between 0 and 1"
        )
    return build.completeness


def _collection(
    given: PartCollection | str | os.PathLike[str] | None, build: Build
) -> PartCollection | None:
    """Read the supplied part collection, or none where the caller supplies none.

    The build and the collection each name the positions, and a plan needs them to be one list:
    the rounds run in the build's order and a part says which of them takes it.

    Raises
    ------
    ValueError
        If the two name different positions, or the build names an input only fragment synthesis
        makes something of.
    """
    if given is None:
        return None
    held = given if isinstance(given, PartCollection) else read_collection(given)
    if held.positions != build.positions:
        raise ValueError(
            f"this build fills {', '.join(build.positions)} and the part collection groups by "
            f"{', '.join(held.positions)}: a round takes the parts of the position it fills, so "
            "the two name one list of positions"
        )
    named = [
        f"{key} ({makes})"
        for key, makes in _SYNTHESIS_INPUTS
        if getattr(build, key) not in (None, ())
    ]
    if named:
        raise ValueError(
            f"this build names {', '.join(named)}, and parts supplied as a collection are "
            "already made: plan the fragment synthesis from the proteins, or drop the key"
        )
    return held


def seated_in_carrier(
    build: Build, scheme: Scheme, parts: Sequence[Part], standard: Standard
) -> SeatedParts | None:
    """Seat every part in the carrier the build names, or none where it names none.

    A part is seated in the form the method gives it a Type IIS flank in, so the enzyme that
    releases it again cuts on the two overhangs its cargo already spells. Those are the pairs
    the standard chose, one a position, and seating checks each part against them.

    Raises
    ------
    ValueError
        If the carrier is not one a part can be seated in, or a part not one it takes;
        `synbio.dmx.carrier.seat` says which.
    """
    if build.carrier is None:
        return None
    pairs = {(one, scheme.scar_overhang) for one in standard.entry_overhangs}
    return seat_parts(
        [carrier_part(one) for one in parts],
        carrier=as_record(build.carrier),
        name=CARRIER_PLATE,
        overhangs=pairs,
    )


def _profile(
    value: LigaseProfile | str | os.PathLike[str] | None, sheet: str | int | None
) -> LigaseProfile | None:
    """Read a ligase profile, or take one already read."""
    if value is None or isinstance(value, LigaseProfile):
        return value
    return read_profile(value, sheet=sheet)


def entry_destination(record: SequenceRecord, scheme: Scheme) -> Destination:
    """Return the DMX entry vector a build names, opened where a round releases a part from it.

    The span is the external enzyme's own, because that is the piece a round frees and the piece
    each part is loaded into. Whether the entry enzyme admits a cargo there is a principle the
    gate checks and not a precondition this holds: a lab's own backbone that releases a part but
    cannot be loaded still plans every round, and `entry cassette` is the failed check that says
    the bench cannot make the donor. A backbone that releases nothing has no span to put a part
    in at all, and that is the one refusal left.

    Raises
    ------
    ValueError
        If the external enzyme frees no piece of this record on the pair a cargo carries.
    """
    if released_cargo(record, scheme) is None:
        raise ValueError(
            f"{scheme.external.name} frees no piece of {record.name or 'this entry vector'} on "
            f"{scheme.entry_overhang} and {scheme.scar_overhang}: a DMX entry vector is what a "
            "round releases a part from, so name one that carries the releasing pair"
        )
    return destination_vector(record, scheme, cassette=donor_cassette(scheme))


def designed_pool(build: Build, parts: Sequence[Part]) -> PoolPlan | None:
    """Design the oligo pool, or none where the build names no primer set.

    The sites that cut a fragment out are templated on the oligo rather than carried by a
    primer, so a pool cannot be written at all without the set. A build naming none still
    plans every other output.
    """
    if build.primers is None:
        return None
    return design_pool(
        parts,
        build,
        primers=read_primers(build.primers),
        bands=read_bands(build.bands),
        seed=build.seed,
    )


def read_part_lists(
    path: str | os.PathLike[str], positions: Sequence[str], *, pattern: str = NAME_PATTERN
) -> tuple[dict[str, str], ...]:
    """Read one FASTA and sort its records into one part list a position, in the build's order.

    A record is ordered under the name the FASTA gives it, and that name is what says which
    position it fills.

    Raises
    ------
    ValueError
        If the file holds no record, if two records share a name, if a name says no position or
        says more than one, or if a position ends up with nothing to fill it.

    Examples
    --------
    >>> read_part_lists("parts.fasta", ("N", "DBD", "C"))  # doctest: +SKIP
    ({'N_ATF2': 'MKT...'}, {'DBD_JUN': 'WQA...'}, {'C_VP64': 'MKT...'})
    """
    return _sorted(part_records(path), positions, pattern)


def part_records(path: str | os.PathLike[str]) -> dict[str, str]:
    """Read every record of a FASTA as its name and the letters it spells.

    The names come back in the file's own order, so a caller that has yet to learn the positions
    can read the grouping off them.

    Raises
    ------
    ValueError
        If the file holds no record, or two records share a name.
    """
    from Bio import SeqIO

    found: dict[str, str] = {}
    # Opened here rather than by name, so the handle is closed rather than left to the collector.
    with Path(path).open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            named = str(record.id)
            if named in found:
                raise ValueError(
                    f"{os.fspath(path)} names {named!r} twice: every part is ordered under its "
                    "own name"
                )
            found[named] = str(record.seq)
    if not found:
        raise ValueError(f"{os.fspath(path)} holds no FASTA record")
    return found


def _sorted(
    records: Mapping[str, str], positions: Sequence[str], pattern: str
) -> tuple[dict[str, str], ...]:
    """Put each record in the one part list its name names.

    Raises
    ------
    ValueError
        If a name says no position or says more than one, or a position is left empty.
    """
    names = list(positions)
    matchers = [
        re.compile(pattern.replace("{position}", re.escape(one)), re.IGNORECASE) for one in names
    ]
    lists: list[dict[str, str]] = [{} for _ in names]
    for named, sequence in records.items():
        hit = [index for index, matcher in enumerate(matchers) if matcher.search(named)]
        if not hit:
            raise ValueError(
                f"the name {named!r} says no position of this build, whose positions are "
                f"{', '.join(names)}. Rename the record, or pass a pattern that reads the "
                "names you already have"
            )
        if len(hit) > 1:
            said = ", ".join(names[index] for index in hit)
            raise ValueError(
                f"the name {named!r} says {len(hit)} positions of this build — {said} — so "
                "which part list it belongs to is ambiguous"
            )
        lists[hit[0]][named] = sequence
    if empty := [one for one, parts in zip(names, lists, strict=True) if not parts]:
        raise ValueError(
            f"no record names position(s) {', '.join(empty)}: every position needs a part list"
        )
    return tuple(lists)


def checked_lists(
    given: Sequence[Mapping[str, str]], positions: Sequence[str]
) -> tuple[Mapping[str, str], ...]:
    """Refuse part lists that are not one a position, or that name one part twice.

    Raises
    ------
    ValueError
        Naming the count, or the name two part lists share.
    """
    lists = tuple(given)
    if len(lists) != len(positions):
        said = ", ".join(positions)
        raise ValueError(
            f"this build has {len(positions)} position(s) — {said} — and "
            f"{len(lists)} part list(s) were given"
        )
    seen: set[str] = set()
    for parts in lists:
        for name in parts:
            if name in seen:
                raise ValueError(
                    f"{name!r} names a part in two part lists: every part is ordered under its "
                    "own name, so the order sheet says which is which"
                )
            seen.add(name)
    return lists


def part_sequences(
    given: Sequence[Mapping[str, str]], kind: Kind
) -> tuple[tuple[PartList, ...], tuple[Mapping[str, str], ...] | None]:
    """Return the protein each part codes for, and the bases it came coded in where it did.

    Raises
    ------
    ValueError
        If `kind` is neither, or a part is not a coding sequence or spells a stop.
    """
    if kind == "protein":
        return tuple({name: one.upper() for name, one in parts.items()} for parts in given), None
    if kind != "dna":
        raise ValueError(f"kind is 'protein' or 'dna', got {kind!r}")
    lists: list[PartList] = []
    coded: list[Mapping[str, str]] = []
    for parts in given:
        lists.append({name: _protein(name, dna) for name, dna in parts.items()})
        coded.append({name: dna.upper() for name, dna in parts.items()})
    return tuple(lists), tuple(coded)


def _protein(name: str, dna: str) -> str:
    """Return what one coding sequence spells, checking it rather than writing it again.

    Raises
    ------
    ValueError
        If it is not a whole number of definite codons, or spells a stop anywhere. A part of a
        library construct is read through in frame, so a stop truncates everything after it.
    """
    try:
        spelled = translate(dna)
    except ValueError as error:
        raise ValueError(f"part {name!r} is not a coding sequence: {error}") from error
    if "*" in spelled:
        raise ValueError(
            f"part {name!r} spells a stop at amino acid {spelled.index('*')}, and every part of "
            "a construct is read through in frame"
        )
    return spelled


def _donors(parts: Sequence[Part], entry: Destination) -> dict[str, SequenceRecord]:
    """Every part as the molecule a round releases it from, keyed by the part's own name.

    That is the part on its DMX entry vector and not the ordered DNA: the vector spells the
    external stuffers, so the block on its own carries no site the external enzyme reads.

    This is where a part is seated, and the only place: the rounds are simulated from these
    molecules and the gate judges these molecules, so neither can be changed without the other.
    """
    return {part.name: loaded_donor(entry, part.sequence, name=part.name) for part in parts}


def _blocks(
    parts: Sequence[Part], positions: Sequence[str], donors: Mapping[str, SequenceRecord]
) -> dict[str, list[SequenceRecord]]:
    """Return the donors `_donors` built, keyed by the position each part fills."""
    return {
        position: [donors[part.name] for part in parts if part.index == index]
        for index, position in enumerate(positions)
    }


def _barcodes(parts: Sequence[Part], positions: Sequence[str]) -> dict[str, list[str]]:
    """Every part's barcode, keyed by the position it fills: the table that decodes a read."""
    return {
        position: [part.barcode for part in parts if part.index == index]
        for index, position in enumerate(positions)
    }


def _mean(lengths: Sequence[int]) -> int:
    """Return the mean of these lengths, to the nearest whole base."""
    return round(sum(lengths) / len(lengths))


def _bench(
    rounds: Sequence[Round],
    parts: Sequence[Part],
    coverage: Sequence[RoundCoverage],
    entry: Destination,
) -> tuple[RoundBench, ...]:
    """Return what each round takes at the bench, weighed at that round's own lengths.

    A round cuts a whole part list in one tube, and what is in that tube is a plasmid a well: the
    DMX entry vector with the part in place of the cassette it gave up. So the donor is weighed
    at that backbone plus the pool's mean block, and the released fragment is the block alone
    less the cloning scar the vector keeps. The destination is one molecule and is weighed
    exactly.

    The donor arrives at `pool_floor_ng_ul`, which is the concentration the protocol tells the
    bench to reach, so the digest table pipettes the volume that floor implies rather than the
    stand-in volume an unmeasured DNA carries. The destination is a plasmid prep and nothing
    states its concentration, so it keeps the stand-in.
    """
    cassette = entry.stuffer.end - entry.stuffer.start
    backbone = len(entry.record) - cassette
    made: list[RoundBench] = []
    for one, row in zip(rounds, coverage, strict=True):
        pool = [part for part in parts if part.index == one.part.index]
        mean = _mean([part.length for part in pool])
        released = mean - (one.part.length - one.released.length)
        block = backbone + released
        destination = one.destination.name or "library"
        donor = f"{one.position} part list"
        made.append(
            RoundBench(
                one.number,
                one.position,
                destination_digest=digest_amount((destination, len(one.destination))),
                donor_digest=digest_amount((donor, block), concentration_ng_ul=pool_floor_ng_ul()),
                ligation=_ligation(
                    destination, len(one.destination) - one.excised.length, donor, released
                ),
                transformation=transformation_amount(
                    (f"round {one.number} ligation", len(one.product))
                ),
                coverage=row,
            )
        )
    return tuple(made)


def _ligation(destination: str, opened: int, donor: str, released: int) -> tuple[Amount, Amount]:
    """Return what one round's ligation takes, the opened destination first."""
    return ligation_amounts((f"{destination}, opened", opened), (f"{donor}, released", released))
