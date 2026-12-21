"""One fragment-synthesis order, planned on its own and readable without a library plan.

`plan_synthesis` is the one way in. It reads the build, sorts the part lists, chooses the
overhang standard the proteins cost least, builds every part's synthesis sequence, designs the
oligo pool where the build names a primer set, seats the parts where it names a carrier, and
hands the finished blocks to `synbio.igga.gate` to be judged. `SynthesisPlan.write` puts
one directory's worth of output in one place: the synthesis order sheet, the barcode table, the
amino-acid change table, the DMX entry vector every block closes into, the protocol as JSON
data, and the pages rendered from it.

**The stage owns fragment assembly, and DMX validation only when asked for.** Reading the
designs back is a separate job the lab may or may not do, so `validate` turns it on and the
build's own floor and routes then say which designs are read and how. Nothing here opens a
destination vector, simulates a round or moves a finished library: that is `synbio.igga`'s,
and a reader of this plan needs none of it. Nor does the build: the chance a round is sized for
is the rounds' own dial, and an order planned here states none.

**An order whose blocks are a library's parts hands them on, and still plans no round.**
`handoff` writes the part collection `synbio.igga.plan.plan_igga` takes, which carries the
parts and nothing beside them and names no file at all, so the library is planned from it
wherever it is afterwards kept.

**The blocks are designed exactly as `synbio.igga.plan.plan_igga` designs them.** Both
entry points read the same `synbio.igga.project.Build`, reserve the same enzymes -- the
working vector's cargo enzyme among them, read before any block is designed -- and draw each
barcode from the same seed, so the same build orders the same DNA whichever verb was typed.
"""

import os
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from mbio.barcodes import BarcodeRules
from mbio.bench.pools import oligo_record, pool_sheet
from mbio.bench.prices import PriceRecord, read_prices
from mbio.checks import Check, Status
from mbio.cloning.plan import as_record, status
from mbio.codons import codon_usage
from mbio.protocol.model import Check as Badge
from mbio.protocol.model import Project
from mbio.protocol.render import write_run_files
from mbio.protocol.report import write_checks
from mbio.sequence import SequenceRecord
from mbio.snapgene import write_dna
from synbio import dmx
from synbio.dmx.carrier import SeatedParts
from synbio.dmx.kit import Kit, read_kit
from synbio.dmx.plan import prepare_barcode_sheets, write_barcode_sheets
from synbio.igga.cargo import PoolPlan
from synbio.igga.collection import COLLECTION_FILE, PartCollection, write_collection
from synbio.igga.figures import OLIGO_FILE
from synbio.igga.gate import (
    Verdict,
    cargo_of,
    check_barcode_set,
    check_cargo,
    check_entry_vector,
    check_pool,
    check_pool_composition,
    check_readback,
)
from synbio.igga.method import Scheme
from synbio.igga.parts import (
    Part,
    barcode_rules,
    barcode_table,
    change_table,
    design_parts,
    synthesis_sheet,
)
from synbio.igga.plan import (
    BARCODE_FILE,
    CHANGE_FILE,
    ENTRY_VECTOR_FILE,
    NAME_PATTERN,
    PARTS_FILE,
    POOL_FILE,
    POOL_PRIMER_FILE,
    Kind,
    checked_lists,
    designed_pool,
    designs,
    entry_destination,
    part_sequences,
    parts_fasta,
    pool_primer_order,
    read_part_lists,
    seated_in_carrier,
)
from synbio.igga.project import Build, read_build
from synbio.igga.protocols import Run
from synbio.igga.stages import selection_for
from synbio.igga.standard import PartList, Standard, cost_standard
from synbio.igga.vector import Destination, cargo_enzyme, loaded_donor
from synbio.synthesis.chain import project as chain_of


@dataclass(frozen=True, slots=True)
class Files:
    """The files a synthesis plan writes.

    Parameters
    ----------
    parts
        The synthesis order sheet: every block to order, with its barcode on the same row.
    barcodes
        Which barcode names which part, and where it sits in the finished block.
    changes
        Every amino acid the overhang standard moved, wild type beside synthesised.
    entry_vector
        The DMX entry vector every block closes into, a file.
    protocol_data
        The stage's protocols as one JSON file, which ``protocol render`` turns back into pages.
    protocol
        Every page rendered from `protocol_data`: the index first, then one page a protocol,
        then the two pages the stage shares.
    pool, pool_primers
        The oligo pool to order and the primers that amplify it. Both are ``None`` where the
        build names no primer set.
    oligo
        One oligo of the pool as a record, carrying the three primer roles at the sites it
        spells them. ``None`` wherever the pool is.
    maps
        The map each record a figure draws opens to, an interactive page beside the protocol.
    dmx_sheets
        The barcode assignments and the read-back primer order, where a validation was asked
        for and takes the barcode-ligation route.
    reports
        The checks in JSON and HTML.
    collection
        The part collection the blocks hand on to the rounds. ``None`` where the order was
        planned for no library.
    """

    parts: Path
    barcodes: Path
    changes: Path
    entry_vector: Path
    protocol_data: Path
    protocol: tuple[Path, ...]
    pool: Path | None = None
    pool_primers: Path | None = None
    oligo: Path | None = None
    maps: tuple[Path, ...] = ()
    dmx_sheets: tuple[Path, ...] = ()
    reports: tuple[Path, ...] = ()
    collection: Path | None = None

    @property
    def paths(self) -> tuple[Path, ...]:
        """Every file written, by kind: the sheets, the record, the pages, then the pool.

        Not the order they were written: the pool is written before the pages render.
        """
        written = (
            self.parts,
            self.barcodes,
            self.changes,
            self.entry_vector,
            self.protocol_data,
            *self.protocol,
            *self.maps,
            self.pool,
            self.pool_primers,
            self.oligo,
            *self.dmx_sheets,
            *self.reports,
            self.collection,
        )
        return tuple(path for path in written if path is not None)


@dataclass(frozen=True, slots=True)
class SynthesisPlan:
    """One planned synthesis order: what to order, what it closes into, and how it is judged.

    Parameters
    ----------
    build
        What this build chose: its positions, its inputs and its dials.
    scheme
        The method the build was planned by.
    vector
        The record a round would open, as the build named it. Read for nothing but the marker a
        read-back's plates are poured on, so both entry points pour the same plate.
    entry
        The DMX entry vector every position's cargo closes into and every part is released
        from, with the cassette this method's own entry enzyme opens it on.
    part_lists
        One per position, in the build's order: each member's name and the protein it codes for.
    coding
        One per position: the coding sequence a member came already coded in, empty for a
        member written from the host's codon usage.
    standard
        The overhang standard the build works to, and what it charges each part.
    parts
        Every part's synthesis sequence, in position order and then list order.
    verdict
        What `synbio.igga.gate` made of the blocks: the entry vector, every cargo, every
        barcode set, and every amplification the pool is pulled apart by.
    host
        The codon usage table the coding bases were written for.
    name
        What this order is called.
    prices
        The price record the bill is costed against, if the caller holds one. Its quantities
        compute either way; with no record every money cell is a hole.
    pool
        The oligo pool every block is synthesised from, where the build names a primer set.
    seated
        Every part in its own well of the carrier the build names. `None` where it names none.
    validate
        Whether this plan reads its designs back. `False` leaves the stage out, whatever floor
        and routes the build names.
    barcode_kit
        The DMX barcode kit this run marks its wells with, where the caller holds a copy. The
        barcode-ligation route's sheets are written from it, and the check report names which
        copy was read.
    handoff
        Whether these blocks are the parts of a library, and so hand on to its rounds.
        `collection` is written where they are. The order itself is the same either way: a
        library is planned from the collection and never from this plan.
    """

    build: Build
    scheme: Scheme
    vector: SequenceRecord
    entry: Destination
    part_lists: tuple[PartList, ...]
    coding: tuple[Mapping[str, str], ...]
    standard: Standard
    parts: tuple[Part, ...]
    verdict: Verdict
    host: str
    name: str = ""
    prices: PriceRecord | None = None
    pool: PoolPlan | None = None
    seated: SeatedParts | None = None
    barcode_kit: Kit | None = None
    validate: bool = False
    handoff: bool = False

    @property
    def collection(self) -> PartCollection:
        """These blocks as the handoff into the rounds, whatever this plan was asked to write.

        What it carries is the parts and nothing beside them: the vectors are stock a build
        names, and the amino acids the standard moved are what this order paid, so a lab
        planning a library from the collection reads neither off it
        (`docs/adr/0029-a-part-collection-is-the-handoff-into-the-rounds.md`).
        """
        return PartCollection(self.build.positions, self.parts, name=self.name, host=self.host)

    @property
    def named_entry_vector(self) -> tuple[str, str]:
        """The entry vector as the protocol says it: what it is called, and the file holding it."""
        return (self.entry.record.name or "the DMX entry vector", ENTRY_VECTOR_FILE)

    @property
    def designs(self) -> tuple[dmx.Design, ...]:
        """Every block as a design: its name, and the count of pieces it was built from.

        This is the whole of what DMX validation is handed, here or from a sheet a lab typed,
        so the stage hands over no sequence and the read-back needs none.
        """
        return designs(self.parts, self.pool)

    @property
    def validations(self) -> tuple[dmx.Validation, ...]:
        """What reading these designs back takes, one a route, and empty where none was asked for.

        The caller asks for the stage and the build's own floor then chooses the designs and
        its routes read them. The bench is sized from that set and not from the part list, so a
        design the floor leaves out costs no well, no plate and no reagent.

        A build naming two routes reads the same designs on each: they are the ways of one job,
        and the bench does one of them.
        """
        if not self.validate:
            return ()
        chosen = self.designs
        found = (
            dmx.validation(
                dmx.ROUTES[name],
                chosen,
                self.build.validate_from,
                selection=selection_for(self.vector),
                index_plate=self.build.index_plate,
            )
            for name in self.build.routes
        )
        return tuple(one for one in found if one is not None)

    @property
    def checks(self) -> tuple[Check, ...]:
        """Every check the gate made, in the order it made them."""
        return self.verdict.checks

    @property
    def status(self) -> Status:
        """The worst status of any check."""
        return status(self.checks)

    def chain(self) -> Project:
        """Return this plan as the chain of protocols the bench works through, in order."""
        return chain_of(
            Run(
                scheme=self.scheme,
                positions=self.build.positions,
                barcode_length=self.build.barcode.length,
                vector=self.vector,
                part_lists=self.part_lists,
                standard=self.standard,
                parts=self.parts,
                rounds=(),
                bench=(),
                constructs=0,
                checks=self.verdict.summary,
                host=self.host,
                sheet=PARTS_FILE,
                barcodes=BARCODE_FILE,
                changes=CHANGE_FILE,
                validations=self.validations,
                prices=self.prices,
                pool=self.pool,
                pool_sheet=POOL_FILE,
                primer_sheet=POOL_PRIMER_FILE,
                entry_named=self.named_entry_vector,
                entry=self.entry,
                pcr1_cycles=self.build.pcr1_cycles,
                pcr2_cycles=self.build.pcr2_cycles,
                primer_plates=self.build.primer_plates,
                seated=self.seated,
            ),
            name=self.name,
        )

    def report(self) -> Project:
        """Return this plan's chain carrying exactly the checks its check report writes.

        `write` writes these rows, and a project overview reads them off here rather than
        restating them, so the two cannot disagree about what this stage was judged on.
        """
        return self._reported(self.chain())

    def _reported(self, project: Project) -> Project:
        """Return `project` carrying the one check this plan adds to the gate's own.

        A barcode sheet the kit refused is the plan's refusal and not the gate's, and the
        pages render without it: a protocol says what the bench does, and this says what the
        export was stopped on.
        """
        try:
            prepare_barcode_sheets(self.validations, self.barcode_kit)
        except ValueError as error:
            failed = Badge("DMX barcode sheets", "fail", str(error))
            return replace(project, checks=(*project.checks, failed))
        return project

    def write(self, directory: str | os.PathLike[str]) -> Files:
        """Write the sheets, the entry vector, the protocol data and its pages into `directory`.

        The directory is made when it is not there. The files are named by `PARTS_FILE`,
        `BARCODE_FILE`, `CHANGE_FILE` and `ENTRY_VECTOR_FILE`, and the stage's own pages by
        `mbio.protocol.render`; a second run over the same inputs writes the same bytes. An
        order that hands on to a library adds the collection, as `COLLECTION_FILE`, which
        names no file beside it and is read from wherever it is afterwards put.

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
        sheet = out / PARTS_FILE
        sheet.write_text(synthesis_sheet(self.parts), encoding="utf-8")
        barcodes = out / BARCODE_FILE
        barcodes.write_text(barcode_table(self.parts, self.build.position_count), encoding="utf-8")
        changes = out / CHANGE_FILE
        changes.write_text(change_table(self.standard), encoding="utf-8")
        entry = out / ENTRY_VECTOR_FILE
        write_dna(self.entry.record, entry)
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
        return Files(
            sheet,
            barcodes,
            changes,
            entry,
            written.data,
            written.pages,
            pool,
            primers,
            oligo,
            written.maps,
            write_barcode_sheets(pending, out),
            reports,
            write_collection(self.collection, out / COLLECTION_FILE) if self.handoff else None,
        )


def plan_synthesis(
    build: Build | str | os.PathLike[str],
    *,
    validate: bool = False,
    handoff: bool = False,
    parts: Sequence[Mapping[str, str]] | None = None,
    kind: Kind = "protein",
    pattern: str = NAME_PATTERN,
    rules: BarcodeRules | None = None,
    allow_uniform: bool = False,
    prices: PriceRecord | str | os.PathLike[str] | None = None,
    barcode_kit: Kit | str | os.PathLike[str] | None = None,
) -> SynthesisPlan:
    """Plan the fragment synthesis `build` asks for, and nothing downstream of it.

    The same inputs return the same design: the barcodes are drawn from the build's seed, and
    nothing else here is random. Where the build names a working vector, the enzyme that admits
    cargo to it is chosen from that vector alone before any block is designed, and reserved so
    no block spells it -- the ordering is the pipeline's, not the user's, and it is
    `synbio.igga.plan.plan_igga`'s too, so both entry points order the same DNA.

    Parameters
    ----------
    build
        What this build chooses, or a path to the JSON holding it;
        `synbio.igga.project.read_build` reads one.
    validate
        Whether to read the designs back. With it, the build's own floor chooses the designs and
        its routes read them; without it, no read-back protocol is written at all.
    handoff
        Whether these blocks are the parts of a library. With it the plan writes the part
        collection its rounds start from; the order is the same either way.
    parts
        One already-sorted mapping per position, in the build's order. The build's own parts
        FASTA is read where this is not given.
    kind
        What the part lists hold. ``"dna"`` is checked and kept rather than written again.
    pattern
        How a record's name says which part list it belongs to; see
        `synbio.igga.plan.NAME_PATTERN`.
    rules
        What every barcode holds to. Built from the build's own barcode length and distance by
        default.
    allow_uniform
        Whether an overhang of one base kind is allowed.
    prices
        A price record the user holds, or a path to one. The bill computes its quantities either
        way, and prices nothing without this.
    barcode_kit
        The DMX barcode kit, or a path to one; `synbio.dmx.kit.read_kit` reads one. It
        overrides the environment variable, and is read only where a read-back takes the
        barcode-ligation route.

    Returns
    -------
    SynthesisPlan
        The blocks to order, the vector they close into, what the bench has to do, and the
        gate's verdict on all of it.

    Raises
    ------
    ValueError
        If the build names no parts FASTA and none is supplied, if a record's name says no
        position of the build or says more than one, if two records share a name, if a part is
        not a protein or not a coding sequence, if no overhang standard fits the part lists, if
        the entry vector releases no cargo, or if `prices` names a file that is not a price
        record.
    KeyError
        If the build names a codon usage table or an enzyme this package does not ship.
    mbio.barcodes.SpaceExhaustedError
        If a part list is larger than the barcodes its rules allow.

    Examples
    --------
    >>> plan = plan_synthesis("project.json", validate=True)  # doctest: +SKIP
    >>> plan.write("synthesis/")  # doctest: +SKIP
    """
    chosen = build if isinstance(build, Build) else read_build(build)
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
    held = (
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
        rules=held,
        coding=coded,
        seed=chosen.seed,
        reserved=reserved,
    )
    entry = entry_destination(as_record(chosen.entry_vector), design)
    pool = designed_pool(chosen, built)
    kit = (
        barcode_kit
        if barcode_kit is None or isinstance(barcode_kit, Kit)
        else read_kit(barcode_kit)
    )
    return SynthesisPlan(
        chosen,
        design,
        one,
        entry,
        tuple(lists),
        tuple(coded) if coded is not None else tuple({} for _ in lists),
        standard,
        built,
        _judged(chosen, built, entry, pool, kit),
        chosen.host,
        chosen.name or one.name,
        prices if prices is None or isinstance(prices, PriceRecord) else read_prices(prices),
        pool,
        seated_in_carrier(chosen, design, built, standard),
        kit,
        validate=validate,
        handoff=handoff,
    )


def _judged(
    build: Build,
    parts: Sequence[Part],
    entry: Destination,
    pool: PoolPlan | None,
    kit: Kit | None = None,
) -> Verdict:
    """Judge what this stage designed: the entry vector, cargos, barcode sets, amplicons, reads.

    Nothing here judges a round or a product: no round has run, and the gate's own reaction
    checks belong to the planner that composes them. What is judged is judged by exactly the
    checks `synbio.igga.gate.check_library` makes of the same molecules, so a block this
    plan orders carries the same verdict at either entry point.

    The pool is this stage's: it designs the oligos and exports the order sheet, so every
    amplification the pool is pulled apart by is judged here, before that sheet can be written
    (`docs/adr/0031-pool-specificity-by-amplicon.md`). A build naming no primer set pools
    nothing and is judged without them.

    The read-back is this stage's too: it is the stage whose pages describe one, so every
    read-back reaction is judged here, on the loaded entry vector a well holds
    (`docs/adr/0035-a-read-back-product-is-predicted-on-the-molecule-the-well-holds.md`).
    """
    made = list(check_entry_vector(entry.record, scheme=build.scheme))
    last = build.positions[-1]
    for index, position in enumerate(build.positions):
        here = [one for one in parts if one.index == index]
        made.extend(check_barcode_set([one.barcode for one in here], build=build, where=position))
        for place, part in enumerate(here):
            made.extend(
                check_cargo(
                    cargo_of(loaded_donor(entry, part.sequence, name=part.name), build),
                    build=build,
                    where=f"the {position} cargo {place + 1}",
                    ends_chain=position == last,
                )
            )
    made.extend(
        check_readback(
            {one.name: loaded_donor(entry, one.sequence, name=one.name) for one in parts},
            build=build,
            kit=kit,
        )
    )
    if pool is not None:
        made.append(check_pool_composition(pool.pool))
        made.extend(check_pool(pool.pool, pool.batches))
    return Verdict(made)
