"""The AP-1 demo planned end to end, from the amino acid sequences and nothing else.

The inputs are `docs/examples/ap1-library`, specified by `docs/research/ap1-demo-build.md`:
72 proteins, a build file and a destination. Every assertion here is on the planned product and
the blocks that make it, not on how the design reached them.
"""

import csv
import re
from collections import Counter
from dataclasses import replace
from decimal import Decimal
from itertools import groupby
from pathlib import Path

import pytest

from mbio.barcodes import MAX_HOMOPOLYMER
from mbio.bench.amounts import dna_amount
from mbio.bench.materials import CUVETTE_ON_ICE, POLYMERASE_ON_ICE
from mbio.bench.steps import WORKING_PLATE_SINGLE_USE
from mbio.enzymes import get_enzyme
from mbio.io import read_record
from mbio.protocol.model import Citation, Note, write_project, write_protocol
from mbio.protocol.render import render_html
from mbio.sequence import SequenceRecord, span_text
from mbio.sites import digest, find_sites
from mbio.translate import translate
from synbio.dmx.carrier import released
from synbio.dmx.plan import prepare_barcode_sheets, write_barcode_sheets
from synbio.igga import plan_igga
from synbio.igga.bench import CUTSMART, LIGASE, SPRI_BEADS, STRAIN
from synbio.igga.cargo import cargo_record, carrier_part
from synbio.igga.gate import check_pool, check_pool_composition
from synbio.igga.method import IGGA
from synbio.igga.plan import WORKING_VECTOR_FILE, pool_primer_order
from synbio.igga.protocols import ASSEMBLY, CREATION, FINAL, ORDERING, PRIMER_PLATES, VALIDATION
from synbio.igga.protocols.run import (
    CARRIER_ITEM,
    CUVETTES,
    FINAL_SELECTIVE,
    PREP_KIT,
    SCHEME_SOURCE_KEY,
    SELECTIVE,
)
from synbio.igga.reads import ALLOWANCE, FLANK
from synbio.igga.vector import released_cargo

from ...chains import whole

DEMO = Path(__file__).parents[3] / "docs" / "examples" / "ap1-library"

#: The two stage directories the published project writes. Both pages here read records beside
#: them: the blocks and the pool under the first, every round's record under the second.
SYNTHESIS = DEMO / "synthesis"
LIBRARY = DEMO / "igga"

#: The enzymes the method reserves: the three a round uses, and BsmBI, which seats a part in its
#: carrier and so must not cut a designed block either.
RESERVED = ("BsaI", "BsmBI", "BbsI", "SrfI", "PmeI")

#: What a block's own internal stuffer puts there, and nothing else: BbsI opens the destination
#: it becomes and SrfI shreds that stuffer afterwards. The sites BsaI releases the block on, and
#: the blunt sites outboard of them, belong to the DMX entry vector, so a block spells none.
EXPECTED_SITES = {"BbsI": 2, "SrfI": 1}


@pytest.fixture(scope="module")
def plan():
    """The demo as its own page runs it: the domesticated backbone, and the prices it ships."""
    return plan_igga(DEMO / "project.json", working_site="EGFP", prices=DEMO / "prices.csv")


@pytest.fixture(scope="module")
def protocol(plan):
    """Every protocol of the run as one, which is what most of these tests ask about."""
    return whole(plan.chain())


def test_the_demo_plans_every_part_and_the_whole_library(plan):
    assert [len(one) for one in plan.part_lists] == [24, 24, 24]
    assert len(plan.parts) == 72
    assert plan.constructs == 24**3 == 13824
    assert [one.position for one in plan.rounds] == ["N", "DBD", "C"]
    # Not a pass: the pool's own composition warns, and the test below pins what on.
    assert plan.status == "warn"


def test_no_reserved_enzyme_reads_a_part_outside_its_stuffers(plan):
    enzymes = tuple(get_enzyme(one) for one in RESERVED)
    for part in plan.parts:
        assert not find_sites(SequenceRecord(part.coding_sequence), enzymes), part.name
        found = find_sites(SequenceRecord(part.sequence), enzymes)
        assert Counter(site.enzyme.name for site in found) == EXPECTED_SITES, part.name


def test_the_product_reads_in_frame_from_its_first_part_to_its_last_barcode(plan):
    bases = str(plan.product.sequence)
    start = bases.index(plan.representative_parts[0].coding_sequence)
    stretch = bases[start : plan.rounds[-1].retained.end]
    assert len(stretch) % 3 == 0
    assert "*" not in translate(stretch)


def test_the_product_keeps_one_barcode_a_round_in_reverse_order(plan):
    bases = str(plan.product.sequence)
    scar = plan.scheme.cloning_scar
    codes = [one.barcode for one in plan.representative_parts]
    assert scar.join(reversed(codes)) in bases
    retained = bases[plan.rounds[-1].retained.start : plan.rounds[-1].retained.end]
    assert len(retained) == plan.build.retained_length == 75
    assert "*" not in translate(retained)


def test_the_block_meets_the_homopolymer_cap_at_a_scar_junction_and_never_passes_it(plan):
    # The block reads barcode-scar-barcode, so a run grows across a junction no barcode holds on
    # its own. Counted here plainly, over the whole context, so it fails if the designer's own
    # junction arithmetic ever admits a run this count can see.
    scar = plan.scheme.cloning_scar
    runs = [
        max(len(tuple(same)) for _, same in groupby(scar + one.barcode + scar))
        for one in plan.parts
    ]
    assert max(runs) <= MAX_HOMOPOLYMER


def test_the_pool_is_one_oligo_a_fragment_every_one_at_the_build_length(plan):
    pool = plan.pool.pool
    assert {len(one) for one in pool.oligos} == {plan.build.oligo_length}
    assert pool.spread == 0.0
    assert pool.count == len(pool.oligos)


def test_the_design_lands_on_the_arithmetic_floor_of_131(plan):
    """Splitting the cargo rather than the block leaves no block over its own floor.

    N_ATF7 overran while the stuffers were synthesised with it: they forced its cut positions,
    and the first forced one spelled GCCG, which is refused as one base kind.
    """
    assert plan.pool.floor == 131
    assert plan.pool.pool.count == 131
    assert plan.pool.over_floor == ()


def test_six_of_the_demos_oligos_cross_the_sourced_gc_ceiling_and_still_export(plan):
    """The check firing on the shipped design is the measurement, not a defect in the design.

    Six are what the filler cannot reach once it is aimed at the ceiling: two carry pads of 6
    and 12 bases, too few to balance their cargo at any composition, and four run out at the
    floor the pad's own GC is held to. What sets the rest is the codon table and the split,
    and neither is downstream of this check, so the verdict warns and the order sheet is still
    written: ``docs/adr/0046-filler-compensates-a-rich-cargo.md`` aims the draw and
    ``docs/adr/0043-whole-oligo-gc-warns.md`` says why what is left over warns.
    """
    pool = plan.pool.pool
    judged = check_pool_composition(pool)
    assert judged.status == "warn"
    assert [round(one, 1) for one in pool.gc_range] == [51.1, 68.0]
    rich = pool.over_gc_ceiling
    assert len(rich) == 6
    assert [one.name for one in rich[:2]] == ["N_MAF_f3", "N_JUND_f3"]
    assert "N_MAF_f3 68.0%" in judged.check.detail


def test_every_amplification_of_the_demos_pool_reads_only_what_it_is_poured_for(plan):
    """One PCR1 and 72 PCR2 reactions, each judged on the templates sharing its tube.

    Every pair finishes the products it is there for and nothing else, so the order sheet
    exports: the demo is the measurement that the check does not fire on correct work.
    """
    judged = check_pool(plan.pool.pool, plan.pool.batches)
    tubes = ["PCR1 of batch 1", *(f"PCR2 of block {one.name} in batch 1" for one in plan.parts)]
    assert [one.where for one in judged] == [one for where in tubes for one in (where, where)]
    assert {one.status for one in judged} == {"pass"}
    assert {one.check.value for one in judged if one.name == "unintended amplicons"} == {0}
    made = {(one.where, one.check.value) for one in judged if one.name == "intended amplicons"}
    pieces = {one.source: one.fragments for one in plan.pool.pool.oligos}
    assert made == {
        ("PCR1 of batch 1", plan.pool.pool.count),
        *((f"PCR2 of block {name} in batch 1", count) for name, count in pieces.items()),
    }


def test_every_oligo_traces_to_its_protein_and_its_fragment(plan):
    names = {one.name for one in plan.parts}
    for oligo in plan.pool.pool.oligos:
        assert oligo.source in names
        assert 1 <= oligo.fragment <= oligo.fragments


def test_every_cargo_reassembles_from_its_own_fragments(plan):
    """What is synthesised is the cargo; the stuffers either side are the destination's."""
    for split, part in zip(plan.pool.splits, plan.parts, strict=True):
        assert split.reassembled() == str(cargo_record(part).sequence)
        assert split.reassembled() in part.sequence


def test_one_entry_vector_takes_every_part_list_of_the_build(plan):
    """A part enters on the method's own overhang wherever it sits, so one backbone serves all."""
    assert plan.entry.record.name == "DMX-entry"
    one = plan.entry
    backbone = next(
        piece
        for piece in digest(one.record, plan.scheme.entry)
        if (piece.start, piece.end) != (one.stuffer.start, one.stuffer.end)
    )
    cargo = [cargo_record(part) for part in plan.parts]

    assert len(cargo) == 72
    assert {(str(each.sequence)[:4], str(each.sequence)[-4:]) for each in cargo} == {
        (backbone.right_overhang, backbone.left_overhang)
    }


def test_the_fragment_counts_sit_at_or_above_lund_s_measured_84_6_per_cent_point(plan):
    counted = dict(plan.pool.pool.fragment_counts())
    assert max(counted) == 5
    assert sum(blocks for pieces, blocks in counted.items() if pieces <= 2) == 56
    assert [row[2] for row in plan.pool.against_lund() if row[0] == 5] == [0.846]


def test_the_pool_reports_that_350_nt_has_no_slack_above_it(plan):
    assert "no slack above it at all" in "; ".join(str(one) for one in plan.pool.item.headroom)


def test_the_bill_carries_the_pool_row_with_its_band_and_the_demos_own_price(plan, protocol):
    """The largest line item is priced by the record the demo ships, and holed without one."""
    row = next(one for one in protocol.bill.rows if one.item.endswith("oligo pool"))
    assert (row.quantity, row.unit) == (131, "oligos")
    assert "131 count, 369 below the next band" in row.headroom
    assert "350 length, no slack above it at all" in row.headroom
    assert row.charge == "2575.00"
    assert row.citation == Citation("prices", "oligo-pool count 101-500; length 301-350")
    assert row.hole is None

    bare = next(
        one
        for one in replace(plan, prices=None).chain().bill.rows
        if one.item.endswith("oligo pool")
    )
    assert bare.charge == ""
    assert bare.hole is not None
    assert bare.hole.kind == "price"


def test_the_demos_price_record_prices_the_nine_keys_it_carries_and_holes_the_rest(plan, protocol):
    """Nine keys priced, every other reagent holed, and no row with neither."""
    bill = protocol.bill
    assert [row.key for row in bill.rows if row.charge] == [
        "oligo-pool",
        "pool-primers",
        "R3539",
        "R3733",
        "R0629",
        "R0560",
        "60242-2",
        "cuvettes",
        "plasmid prep",
    ]
    assert all(bool(row.charge) != (row.hole is not None) for row in bill.rows)
    # Every item the run names and the record does not price, including the ones a protocol
    # states an amount for but the design never sizes.
    assert {row.key for row in bill.rows} >= {
        "E1602",
        "R0745",
        "M0491",
        "M0267",
        "194819",
        "431111",
        "c74290",
        "782270",
        "1402-9700",
        "SPRI paramagnetic beads",
        "Barcoded index primer plate",
    }
    assert (bill.currency, bill.total) == ("USD", "3130.59")
    # The column sums to the figure under it, which is not what rounding a longer total gives.
    assert sum(Decimal(row.charge) for row in bill.rows if row.charge) == Decimal(bill.total)
    record = plan.chain().sources["prices"]
    assert (record.document, record.edition) == ("AP-1 demo price record", "2026-10-08")
    assert record.read_as == "read from prices.csv"


def test_the_cargo_the_reads_run_across_is_the_cargo_the_release_digest_frees(plan):
    """Two derivations of one span, and they have to agree.

    The reads place the cargo by arithmetic over the rounds, because a destination is not
    obliged to free its own; the release step digests for it, because this destination does. A
    drift would hand the bench a pair that does not span what the digest put in the tube.
    """
    freed = released_cargo(plan.rounds[-1].product, plan.scheme)

    assert freed is not None
    over = plan.reads.linkage.amplicon_length - (freed.end - freed.start)
    assert 2 * (FLANK - ALLOWANCE) <= over <= 2 * (FLANK + ALLOWANCE)


def rerouted(plan, **changes):
    """Return the same plan with the build's validation keys replaced."""
    return replace(plan, build=replace(plan.build, **changes))


def read_back(plan, route="index PCR"):
    """Return the run's read-back on one route, of the two this demo offers."""
    return next(one for one in plan.validations if one.route.name == route)


def test_the_demo_reads_all_72_designs_back_as_288_wells(plan):
    """Both routes read the same designs into the same wells: they differ in how a well is marked."""
    assert [one.route.name for one in plan.validations] == ["barcode ligation", "index PCR"]
    for one in plan.validations:
        assert (one.floor, len(one.designs)) == (0, 72)
        assert one.wells == 288 == 72 * 4
        assert [len(picked.labels) for picked in one.picked] == [288]
    assert [index.name for index in read_back(plan).index] == ["index 1", "index 2", "index 3"]


def test_a_floor_above_a_design_shrinks_the_plates_by_exactly_what_it_leaves_out(plan):
    """The bench is sized from the designs read, not from the part list."""
    whole = read_back(plan)
    fewer = read_back(rerouted(plan, validate_from=2))
    left_out = len(whole.designs) - len(fewer.designs)
    assert left_out == 40
    assert fewer.wells == whole.wells - left_out * whole.colonies == 128
    assert sum(len(one.labels) for one in fewer.picked) == 128
    fewest = read_back(rerouted(plan, validate_from=3))
    assert (len(fewest.designs), fewest.wells) == (16, 64)
    assert len(fewest.index) == 1 < len(whole.index)
    assert rerouted(plan, validate_from=6).validations == ()


def test_a_design_is_read_in_the_pieces_the_pool_was_split_into(plan):
    """The count is the split's own, because arithmetic on the oligo length only bounds it."""
    counted = Counter(one.fragments for one in read_back(plan).designs)
    assert dict(plan.pool.pool.fragment_counts()) == counted
    assert max(counted) == 5


def test_a_build_with_no_floor_writes_a_protocol_with_no_validation(plan):
    """DMX validation is optional, and a build that asks for none gets none."""
    polyclonal = rerouted(plan, validate_from=None, routes=())
    assert polyclonal.validations == ()
    titles = [step.title for step in whole(polyclonal.chain()).steps]
    assert "Pick 4 colonies of each design" not in titles
    assert "Order the oligo pool" in titles
    assert titles[titles.index("Order the oligo pool") + 5] == "Pool each part list"


def test_ap1_exports_distinct_fragment_and_validation_primer_orders(plan, tmp_path, monkeypatch):
    """Amplifying the pool and reading a well back order two primer sheets, never one.

    Read off the sheets the export writes, rather than off `write`, which renders every page of
    the run beside them: nothing here is decided by a page.
    """
    monkeypatch.delenv("LIULAB_SYNBIO_DMX_BARCODES", raising=False)
    assert plan.pool is not None
    pool = list(
        csv.DictReader(
            pool_primer_order(plan.pool, plan.build.primer_plates).splitlines(), delimiter="\t"
        )
    )
    pending, _ = prepare_barcode_sheets(plan.validations, plan.barcode_kit)
    assignments, readback = write_barcode_sheets(pending, tmp_path)
    primers = list(csv.DictReader(readback.read_text().splitlines(), delimiter="\t"))
    assert len(pool) == 74
    assert len(primers) == 6
    assert {row["name"] for row in pool}.isdisjoint(row["name"] for row in primers)
    assert {row["nmol_per_well"] for row in pool} == {"25"}
    stock = next(page for page in plan.chain().protocols if page.title == PRIMER_PLATES)
    assert {row["stock_well"]: row["name"] for row in pool} == dict(stock.plates[0].seating)
    op1 = next(row for row in pool if row["name"] == "OP1")
    assert "PCR2 with OP107 (N_JUN)" in op1["stage_pair_and_design"]
    assert len(assignments.read_text().splitlines()) == 289


def test_the_demos_working_vector_is_the_record_shipped_under_its_export_name(plan):
    """The ccdB stock the library moves into is the one the published run wrote out."""
    assert plan.working is not None
    assert read_record(LIBRARY / WORKING_VECTOR_FILE).sequence == plan.working.record.sequence


def test_the_demo_carries_both_read_back_routes_as_the_two_ways_of_one_job(plan):
    """The demo offers both so a reader can read each; a run does one of them, never both."""
    chain = plan.chain()
    ways = [one for one in chain.protocols if one.choice]
    checks = {check.name: check for check in chain.audit()}

    assert [one.title for one in ways] == [
        "DMX validation: barcode ligation",
        "DMX validation: index PCR",
    ]
    assert {one.choice for one in ways} == {"run DMX validation"}
    left = {"clonal picked plate", "well calls"}
    assert [{item.name for item in one.produces} for one in ways] == [left, left]
    assert checks["choices"].status == "pass"
    assert (
        checks["choices"].detail == "2 ways to run DMX validation, each leaving the same 2 things."
    )
    assert checks["handoffs"].status == "pass"
    said = next(one for one in chain.background if one.title == "Run DMX validation")
    assert "Do one of them, never both." in said.body[0]
    assert [one.what for one in chain.inputs if "way only" in one.what] == [
        "the lab's own barcoding plasmids, one group a picked plate, for the barcode ligation "
        "way only",
        "the lab's own index primers, prepared once and called for by a run, for the index PCR "
        "way only",
    ]


def test_no_step_of_either_read_back_way_draws_a_figure(plan):
    """Reading a well neither cuts nor joins, so no step of it has a change to light up."""
    ways = [one for one in plan.chain().protocols if one.title.startswith(VALIDATION)]
    assert len(ways) == 2
    assert [step.title for one in ways for step in one.steps if step.figures] == []


def test_the_demo_emits_a_protocol_on_each_route(plan, protocol):
    """One set of parts, both routes: the ways of one job, never a branch the package picks."""
    index_pcr = protocol
    alone = rerouted(plan, routes=("barcode ligation",)).chain()
    # A build naming one route writes one page, offers no choice and is told nothing.
    assert [one.title for one in alone.protocols][4] == "DMX validation: barcode ligation"
    assert not [one for one in alone.protocols if one.choice]
    assert [one.title for one in alone.background] == ["How this library is designed"]
    assert [check.name for check in alone.audit()] == ["handoffs", "sources"]
    ligation = whole(alone)
    assert "Amplify each well with its own pair" in [one.title for one in index_pcr.steps]
    assert "Barcode each well in lysate" in [one.title for one in ligation.steps]
    # The primer plates come first, and what one well of the format holds is the lab's own.
    plates = ["PLT1"]
    # Both cycle counts stay open: this build states neither, because nobody ran the pilot.
    pcrs = ["H29", "H30"]
    # Block assembly holds nothing open: every position has a destination presenting its own
    # entry overhang, and NEB's kit table sizes the reaction.
    blocks: list[str] = []
    # The linkage read and the final assembly are both answered by what this build states: its
    # own pass mark, its own working vector, and its own mass and ratio for the one-pot tube.
    linkage: list[str] = []
    final: list[str] = []
    # Every amplicon sequencing step — DMX read-back and the finished library's reads — holds
    # the same thing open: no library prep is named, because which one a lab runs follows from
    # the sequencer it owns.
    prep = ["SEQ1"]
    assert [hole.id for step in index_pcr.steps for hole in step.holes] == [
        *plates,
        *pcrs,
        *blocks,
        *prep,
        "IDX1",
        *prep,
        *linkage,
        *prep,
        *prep,
        *final,
        *prep,
    ]
    assert [hole.id for step in ligation.steps for hole in step.holes] == [
        *plates,
        *pcrs,
        *blocks,
        *prep,
        *linkage,
        *prep,
        *prep,
        *final,
        *prep,
    ]
    for one in (ligation, index_pcr):
        assert [check.status for check in one.audit()] == ["pass", "pass", "pass", None]


def test_the_demo_is_left_with_the_six_numbers_no_input_of_its_own_can_give(plan):
    """The demo's floor, counted as the run page counts it: the bill's holes and each
    protocol's, one entry an id. Anything else here is a build field that stopped being read.
    """
    chain = plan.chain()
    found = {row.hole.id: row.hole for row in (chain.bill.rows if chain.bill else ()) if row.hole}
    for protocol in chain.protocols:
        for hole in protocol.all_holes:
            found.setdefault(hole.id, hole)

    # A price hole waits on a tariff the user holds, so it is not one of the bench's six.
    assert {one: hole.kind for one, hole in found.items() if hole.kind != "price"} == {
        "PLT1": "lab",
        "H29": "unpublished",
        "H30": "unpublished",
        "IDX1": "lab",
        "H23": "unpublished",
        "SEQ1": "lab",
    }
    # The batch forward primer serves its own PCR1 and every PCR2 of its batch, so the demo's
    # busiest well is poured far past the rest. Whoever reads this compares it to their plate.
    assert found["PLT1"].missing.endswith(
        "a 96-well plate, whose fullest well is made up to 201 µL"
    )
    assert {hole.id for hole in found.values() if hole.kind == "price"} == {
        row.hole.id for row in (chain.bill.rows if chain.bill else ()) if row.hole
    }


def test_a_chance_too_small_to_print_fixed_prints_as_a_power_of_ten(protocol):
    """A step builder formats it as the page does, so no line reads ``7.27e-07``."""
    grow = next(one for one in protocol.steps if one.title.startswith("Round 3: recover"))
    said = [one.text for one in grow.expectations]
    assert "At that count the chance a named product is missing is 7.27 × 10⁻⁷." in said
    assert not [
        one.text
        for step in protocol.steps
        for one in step.expectations
        if re.search(r"\de-", one.text)
    ]


def test_a_pools_picomoles_print_three_figures_and_not_six(protocol):
    """Every pmol a round states goes through the page's own formatter, not ``{:g}``."""
    said = {one.title: one.expected for one in protocol.steps}
    assert said["Round 1: clean both digests up"] == (
        "DMX-iGGA, opened: 0.00605 pmol is 20 ng at 5363 bp.",
        "N part list, released: 0.00605 pmol is 2.08 ng at 559 bp.",
    )
    assert said["Round 1: ligate the N part list into the library"] == (
        "Nothing visible. 0.00605 pmol of the released part list against 0.00605 pmol of the "
        "opened library is the 1:1 molar ratio.",
    )
    assert said["Round 1: clean the ligation up"] == (
        "Enough for one electroporation: 100 ng is 0.0264 pmol at 6161 bp.",
    )


def test_the_protocol_builds_the_blocks_it_has_a_pool_for_rather_than_ordering_them(protocol):
    """With a pool designed, nothing is ordered as a block: the pool is, resuspended, then used."""
    titles = [step.title for step in protocol.steps]
    start = titles.index("Order the oligo pool")
    assert titles[start : start + 5] == [
        "Order the oligo pool",
        "Resuspend the oligo pool",
        "PCR1: pull 1 batch out of the pool",
        "PCR2: pull each of the 72 blocks out of its batch",
        "Assemble each cargo into the entry vector, from its 1 to 5 pieces",
    ]
    note = next(one.note for one in protocol.materials if one.name == "N part list")
    assert note == "assembled from the oligo pool; pool.tsv says which oligos"


def test_the_pool_is_in_buffer_before_anything_amplifies_it(protocol):
    """PCR1 takes 20 ng/µL of template, so the step before it says how the pool got there."""
    made = next(one for one in protocol.steps if one.title == "Resuspend the oligo pool")
    assert made.instructions[0] == (
        "Divide the total yield in ng printed on the shipping tube label by 20, rounding down, "
        "to get the resuspension volume in µL."
    )
    assert "10 mM Tris buffer, pH 8.0" in made.instructions[1]
    assert made.expected == (
        "One tube of pool in solution at 20 ng/µL or above, with nothing left undissolved on the "
        "wall of the tube.",
    )
    assert not made.holes


def test_the_same_dna_is_billed_once(plan, protocol):
    """A pool buys oligos and primers; a build without one buys blocks. Never both."""
    pooled = [row.item for row in protocol.bill.rows]
    assert "Synthesised blocks" not in pooled
    assert pooled[:2] == ["AP-1 DESynR oligo pool", "Pool amplification primers"]
    primers = next(row for row in protocol.bill.rows if row.item.endswith("primers"))
    assert (primers.quantity, primers.unit) == (74, "primers")
    unpooled = [row.item for row in replace(plan, pool=None).chain().bill.rows]
    assert unpooled[0] == "Synthesised blocks"
    assert "Pool amplification primers" not in unpooled


def test_pcr1_cites_its_cycles_from_the_pool_length_and_pcr2_leaves_them_blank(protocol):
    """A 350 nt pool sits in Twist's top band; nothing sources the count for PCR2's template."""
    steps = {one.title.split(":")[0]: one for one in protocol.steps}
    first, second = steps["PCR1"], steps["PCR2"]

    cycling = first.programs[0].stages[1]
    assert cycling.cycles == 12
    assert cycling.citation is not None
    assert cycling.citation.source in protocol.sources
    assert second.programs[0].stages[1].cycles is None
    assert [hole.id for hole in second.holes] == ["H30"]


def test_pcr2_allocates_primers_per_design_well(plan):
    primer_plates = plan.build.primer_plates
    assert primer_plates is not None
    configured = replace(
        plan, build=replace(plan.build, primer_plates=replace(primer_plates, working_um=20))
    )
    creation = next(one for one in configured.chain().protocols if one.title == CREATION)
    pcr2 = next(step for step in creation.steps if step.key == "pcr2")
    rows = {one.name: one for one in pcr2.tables[0].components}
    assert not rows["Reverse primer"].master_mix
    assert not rows["Forward primer"].master_mix
    assert rows["Reverse primer"].stock == "20 µM"
    assert rows["Reverse primer"].volume_ul == 1.25
    assert sum(row.volume_ul for row in rows.values()) == 50
    assert rows["Q5 dNTP mix"].volume_ul == 1.0
    dntp = next(one for one in creation.materials if one.name == "Q5 dNTP mix")
    assert dntp.amount == "1 µL a reaction, 10 mM each"
    pcr2_plate = next(one for one in creation.plates if one.name == "PCR2 plate")
    assert len(pcr2_plate.labels) == 72
    for position, label in pcr2_plate.labels.items():
        design, _, reverse, _ = label.split(" | ")
        primers = next(oligo.primers for oligo in plan.pool.pool.oligos if oligo.source == design)
        assert reverse == f"reverse {primers[1]}"
        archive = next(one for one in creation.plates if one.name == "cargo archive plate")
        assert archive.labels[position] == design


def test_the_pulse_prints_on_the_row_that_names_the_cells_manual(protocol):
    """The program belongs to the cells, so the settings and their source sit on one row."""
    cells = next(one for one in protocol.materials if one.catalog == "60242-2")
    assert cells.citation == Citation("MA133", "p. 4-5")
    assert "1800 V, 600 Ω and 10 µF" in cells.note
    step = next(one for one in protocol.steps if "electroporate" in one.title)
    assert any("1800 V, 600 Ω and 10 µF" in line for line in step.instructions)
    assert {"MA133", "Qian SI"} <= set(protocol.sources)


def test_the_assembly_step_names_the_entry_vector_and_sizes_itself_from_nebs_table(plan, protocol):
    """Every cargo closes into the one DMX entry vector, in NEB's own kit reaction."""
    step = next(one for one in protocol.steps if one.title.startswith("Assemble"))
    opened = len(plan.entry.record) - (plan.entry.stuffer.end - plan.entry.stuffer.start)

    table = step.tables[0]
    assert "E1602" in table.title
    rows = {one.name: one for one in table.components}
    weighed = dna_amount("backbone", opened, pmol=0.05).nanograms
    assert rows["DMX-entry, opened"].final == f"0.05 pmol ({weighed:g} ng)"
    assert rows["T4 DNA Ligase Buffer"].stock == "10X"
    expected_inputs = ["0.05", "0.1", "0.15", "0.2", "0.25"]
    assert len(step.tables) == len(expected_inputs)
    for reaction, expected_input in zip(step.tables, expected_inputs, strict=True):
        inputs = [row for row in reaction.components if row.name.startswith("PCR2")]
        assert len(inputs) == 1
        assert inputs[0].final.startswith(f"{expected_input} pmol")
        assert inputs[0].calculator is not None
        assert sum(row.volume_ul for row in reaction.components) == 20
        assert [row.volume_ul for row in reaction.components if row.final == "1X"] == [2]
        assert not next(
            row for row in reaction.components if row.name == "Nuclease-free water"
        ).master_mix
    assert step.programs[0].stages[-1].incubations[0].temperature_c == 60.0
    assert not step.holes
    assert step.instructions[0].startswith("Open DMX-entry (entry-vector.dna) with BsmBI")


def test_fragment_assembly_names_its_recipient_and_the_ccdb_condition(plan):
    """The cells in the transformation instruction are the ones the bench buys for DMX."""
    creation = next(one for one in plan.chain().protocols if one.title == CREATION)
    step = next(one for one in creation.steps if one.key == "assemble-cargo")
    recipient = "E. cloni EXPRESS BL21(DE3) electrocompetent cells"

    cells = next(one for one in creation.materials if one.name == recipient)
    assert cells.supplier == "Lucigen"
    assert cells.citation is not None
    assert (
        creation.sources[cells.citation.source].url == "https://doi.org/10.1038/s41467-026-76740-9"
    )
    assert any(f"Electroporate into {recipient}" in line for line in step.instructions)
    assert any("4 separate colonies" in line for line in step.instructions)
    assert "independent transformants" in creation.produces[0].what
    for validation in (one for one in plan.chain().protocols if one.title.startswith(VALIDATION)):
        assert creation.produces[1] in validation.consumes
        assert validation.steps[0].title == "Set out the original selective plates"
    assert any(
        "express ccdB" in note.text and "susceptible to CcdB" in note.text
        for note in step.notes
        if isinstance(note, Note)
    )


def test_the_final_assembly_is_written_out_from_what_the_build_states(protocol):
    """Five steps, every one of them there, and no hole left where the build names its own."""
    steps = protocol.steps[-5:]

    assert [one.title for one in steps] == [
        "Pick the working vector and confirm PaqCI opens it",
        "Release the cargo with BsaI and PmeI",
        "Assemble the cargo into pLVX-TetOne-dom with PaqCI",
        "Clean the assembly up and electroporate into Endura ElectroCompetent Cells",
        "Read representation in the final vector",
    ]
    for step in steps:
        assert step.instructions, step.title
        assert step.expected, step.title
    assert "At least 195,386 net colonies: the floor for the 0.99 chance" in " ".join(
        steps[3].expected
    )
    # The paper runs its own last transfer by the methods it gives for a round, so the release
    # and the clean-up around the assembly are sized rather than held open.
    assert steps[1].tables[0].components[0].final.endswith("(1000 ng)")
    assert "at 1x the volume" in steps[3].instructions[0]
    assert steps[0].instructions[1].startswith("Have it made to working-vector-ccdb.dna")
    assert steps[2].instructions[0].startswith("Add 75 ng of working vector")
    # The cargo is never pipetted, so its row is the whole release and its weight is the
    # cargo's share by length of the 1,000 ng the release cut. Only the vector is stated.
    cargo, vector = steps[2].tables[0].components[:2]
    assert (cargo.final, cargo.volume_ul) == ("0.252 pmol (167.21 ng)", 50.0)
    assert vector.final == "0.0123 pmol (75 ng)"
    assert [n.text for n in steps[2].noted[-2:]] == [
        "75 ng of vector is what this run measured, not a published figure. The cargo is not "
        "measured out: the release tube goes in whole.",
        "The release delivers the cargo at 20.5:1 over the vector, which is what the digest "
        "frees and not a ratio anyone sets.",
    ]
    # Only the read at the end holds anything open, and what it holds open is the prep.
    assert [hole.id for step in steps for hole in step.holes] == ["SEQ1"]


def test_the_demo_puts_its_cassette_at_the_first_of_two_egfp_annotations(plan):
    """Addgene annotates EGFP twice on this deposit, so which one answers `--working-site` is set.

    The two spans share an end and differ by three bases at the start, and the cassette goes at
    the start of the first the record lists. Both annotations survive, shifted by what went in.
    """
    backbone = read_record(DEMO / "working-vector.gb")
    before = [one.segments[0].start for one in backbone.features if one.name == "EGFP"]
    assert before == [2513, 2516]

    after = [one.segments[0].start for one in plan.working.record.features if one.name == "EGFP"]
    cassette = len(plan.working.record) - len(backbone)
    assert after == [start + cassette for start in before]
    assert plan.working.enzyme.name == "PaqCI"


def test_a_build_naming_no_working_vector_carries_the_hole_one_fills(plan):
    """H31 is the demo's own input doing the work: take the vector away and the hole comes back."""
    steps = whole(replace(plan, working=None).chain()).steps[-5:]

    assert steps[0].title == "Pick the working vector"
    assert steps[2].title == "Assemble the cargo into the working vector"
    assert not steps[2].programs
    assert [hole.id for step in steps for hole in step.holes] == ["H31", "H31", "SEQ1"]


def test_the_read_backs_plates_are_declared_and_every_well_resolves(protocol):
    """Index PCR pours picked and index plates, and each now belongs to a plate the page draws."""
    one = protocol
    named = {
        well.plate
        for step in one.steps
        for transfer in step.transfers
        for move in transfer.moves
        for well in (move.source, move.destination)
    }
    drawn = {plate.name: plate for plate in one.plates}

    assert named <= set(drawn)
    assert {"picked 1", "index 1"} <= set(drawn)
    assert drawn["picked 1"].labels["A1"] == "quarter 1"
    assert not drawn["picked 1"].seating
    assert [c.status for c in one.audit() if c.name == "wells"] == ["pass"]


def test_the_demo_names_kanamycin_wherever_the_paper_named_carbenicillin(protocol, tmp_path):
    """The destination is KanR, so no plate, well or broth of a round carries the drug D11 rules out.

    Asserted on the file the pipeline ships, so a vessel's or a plate's wording counts too. The
    working vector is AmpR and its own transfer does plate on carbenicillin, which is the one
    line the ban does not cover.
    """
    written = write_protocol(protocol, tmp_path / "protocol.json").read_text()
    rounds = [
        line
        for line in written.splitlines()
        if "carbenicillin" in line or "ampicillin" in line
        if "working vector's own marker" not in line
    ]

    assert "kanamycin" in written
    assert rounds == []


def test_the_run_is_one_protocol_a_sitting_and_every_handover_resolves(plan):
    """What one page hands the next is the point of the split, so the chain is checked."""
    chain = plan.chain()

    assert [one.title for one in chain.protocols] == [
        "Part carrier",
        "Primer plates",
        "Cargo ordering and pool preparation",
        "Fragment assembly",
        "DMX validation: barcode ligation",
        "DMX validation: index PCR",
        "iGGA",
        "Final cargo ligation",
    ]
    assert [len(one.steps) for one in chain.protocols] == [1, 5, 2, 3, 7, 6, 27, 5]
    assert [one.audit()[0].status for one in (chain,)] == ["pass"]
    handed = {item.name for item in chain.inputs}
    for one in chain.protocols:
        assert {item.name for item in one.consumes} <= handed, one.title
        handed |= {item.name for item in one.produces}
    assert "the library in its working vector" in handed


def test_the_demo_seats_every_part_in_its_carrier_before_any_round_runs(plan):
    """A part is a lab resource built once, so the run opens by putting all 72 away."""
    seated = plan.seated
    page = plan.chain().protocols[0]
    rounds = next(one for one in plan.chain().protocols if one.title == ASSEMBLY)

    assert seated is not None
    assert (seated.products, seated.plate.wells) == (72, 96)
    assert seated.plate.labels["A1"] == plan.parts[0].name
    assert len(seated.records[0]) == 3519 + len(carrier_part(plan.parts[0]))
    assert [step.key for step in page.steps] == ["seat-parts"]
    assert [one.name for one in page.produces] == [CARRIER_ITEM]
    # The rounds pool their donors out of it, so the chain reads across the new page.
    assert CARRIER_ITEM in [one.name for one in rounds.consumes]


def test_a_build_naming_no_carrier_seats_nothing_and_opens_where_it_did(plan):
    """Parts already in hand need no reaction, so the run is the one it was before."""
    bare = replace(plan, build=replace(plan.build, carrier=None), seated=None)
    chain = bare.chain()

    assert chain.protocols[0].title == PRIMER_PLATES
    assert CARRIER_ITEM not in [one.name for one in chain.inputs]
    assert chain.audit()[0].status == "pass"


def test_a_part_is_seated_in_the_form_its_carrier_releases_it_from(plan):
    """A part goes in flanked, so BsmBI cuts it back out on the overhangs its cargo spells."""
    part = plan.parts[0]
    seated = carrier_part(part)

    assert released(seated) == (plan.standard.entry_overhangs[0], IGGA.scar_overhang)
    assert cargo_record(part).sequence in seated.sequence


def test_a_repeated_caution_rides_its_material_and_no_step_of_the_run_stores_one(plan):
    """A caution the bench reads on four pages is one sentence, carried by the tube it is about."""
    chain = plan.chain()
    shown = {
        (one.title, step.key): tuple(c.text for c in one.cautions_for(step))
        for one in chain.protocols
        for step in one.steps
        if one.cautions_for(step)
    }

    assert shown == {
        ("Primer plates", "resuspend-primers"): (
            "Spin the plate down before taking the seal off.",
        ),
        ("Cargo ordering and pool preparation", "resuspend-pool"): (
            "Spin the tube down before taking the cap off.",
        ),
        ("Fragment assembly", "pcr1"): (POLYMERASE_ON_ICE,),
        ("Fragment assembly", "pcr2"): (POLYMERASE_ON_ICE,),
        ("DMX validation: index PCR", "index-pcr"): (POLYMERASE_ON_ICE,),
        ("iGGA", "round-1-electroporate"): (CUVETTE_ON_ICE,),
        ("iGGA", "round-2-electroporate"): (CUVETTE_ON_ICE,),
        ("iGGA", "round-3-electroporate"): (CUVETTE_ON_ICE,),
        ("Final cargo ligation", "electroporate-and-grow"): (CUVETTE_ON_ICE,),
    }
    written = {step.key for one in chain.protocols for step in one.steps if step.cautions}
    assert written == {"resuspend-primers", "resuspend-pool"}


def test_every_step_sits_under_a_stage_of_its_own_protocol(plan):
    """A page of 27 steps reads as rounds, so each step says which stage it belongs to."""
    chain = plan.chain()
    rounds = next(one for one in chain.protocols if one.title == "iGGA")

    written = [one for one in chain.protocols if one.title not in {"Part carrier", "Primer plates"}]
    assert all(step.section for one in written for step in one.steps)
    assert list(dict.fromkeys(step.section for step in rounds.steps)) == [
        "Pool the part lists",
        "Round 1",
        "Round 2",
        "Round 3",
        "Read the library back",
    ]


def test_a_route_the_package_does_not_ship_is_refused(plan):
    with pytest.raises(ValueError, match="route is 'both'"):
        rerouted(plan, routes=("both",))


def test_the_primer_plates_are_written_only_where_the_build_says_how(plan):
    """The amounts are nobody's to guess, so a build stating none gets no such sitting."""
    plates = plan.chain().protocols[1]
    bare = rerouted(plan, primer_plates=None).chain()

    assert plates.title == "Primer plates"
    assert len(plates.oligos) == len(plan.pool.pool.primers) == 74
    assert [one.name for one in plates.produces] == [
        "primer stock plate",
        "primer working plate 1",
    ]
    assert [one.name for one in plates.plates] == [
        "primer stock plate",
        "primer working plate 1",
    ]
    assert bare.protocols[1].title == "Cargo ordering and pool preparation"
    assert bare.audit()[0].status == "pass"


def test_the_primers_are_ordered_once_however_the_run_is_split(plan):
    """A plated run orders its primers in that sitting, so the pool step stops ordering them."""
    plated = [step.title for step in whole(plan.chain()).steps]
    bare = [step.title for step in whole(rerouted(plan, primer_plates=None).chain()).steps]

    assert "Order the oligo pool" in plated
    assert "Order the primers" in plated
    assert "Order the oligo pool and the primers that amplify it" in bare
    assert "Order the primers" not in bare


def test_the_single_use_rule_reaches_both_pages_that_handle_the_working_plate(plan):
    """Protocol 02 pours the plate and protocol 04 thaws it, so the rule travels to both."""
    pages = {one.title: one for one in plan.chain().protocols}
    handling = (pages[PRIMER_PLATES], pages[CREATION])

    for page in handling:
        carried = [
            (item.name, rule) for item in (*page.consumes, *page.produces) for rule in item.rules
        ]
        assert carried == [("primer working plate 1", WORKING_PLATE_SINGLE_USE)]
        assert WORKING_PLATE_SINGLE_USE.detail in render_html(page, base=SYNTHESIS / "protocol")


def test_no_rendered_field_prints_a_parenthesised_plural(plan, tmp_path):
    """A reader follows a count and its noun, never ``tube(s)``: `counted` says both."""
    written = tmp_path / "project.json"
    write_project(plan.chain(), written)

    assert "(s)" not in written.read_text(encoding="utf-8")


def test_the_linkage_read_prints_the_block_1_based_and_inclusive(plan, protocol):
    """A span the bench reads counts from 1 and includes its last base, as the map prints one."""
    last = plan.rounds[-1]
    step = next(one for one in protocol.steps if one.title == "Read linkage")

    said = " ".join(step.expected)

    assert span_text(last.block.start, last.block.end, len(last.product)) in said
    assert f"{last.block.start}-{last.block.end}" not in said


def test_a_prep_step_counts_the_sites_its_own_round_s_product_carries(plan, protocol):
    """The library keeps the pair the final ligation releases it on, so no page says otherwise."""
    one = plan.rounds[0]
    step = next(step for step in protocol.steps if step.key == "round-1-prep")

    assert len(find_sites(one.product, one.scheme.external)) == 2
    assert step.expected[1] == (
        "BbsI cuts it in 2 places, around the stuffer the part carried in. BsaI cuts it in "
        "2 places, as it cut the destination: the part brought none in."
    )


def test_the_demo_maps_name_their_enzymes_because_a_default_map_draws_none():
    """Every enzyme a round turns on cuts twice but SrfI, and a map shows the unique cutters."""
    product = read_record(LIBRARY / "product.dna")
    named = ["BbsI", "BsaI", "PmeI", "SrfI"]

    cuts = Counter(site.enzyme.name for site in find_sites(product, named) if site.cuts)
    assert cuts == {"BbsI": 2, "BsaI": 2, "PmeI": 2, "SrfI": 1}


def test_a_page_lists_only_the_reagents_its_own_steps_reach(plan):
    """A materials table sends nobody to a freezer for a reagent no step of that page uses."""
    listed = {page.title: {one.name for one in page.materials} for page in plan.chain().protocols}
    working = plan.working
    assert working is not None
    destination = f"{plan.vector.name or 'destination'} vector"
    carried = f"{working.record.name or 'Working'} vector"
    creation, rounds, final = listed[CREATION], listed[ASSEMBLY], listed[FINAL]

    # Protocol 04 opens the entry vector, cleans up and transforms; it preps nothing, never
    # opens the destination and never reaches the vector the library ends in.
    assert {"DMX-entry vector", CUTSMART, "Zymoclean Gel DNA Recovery Kit"} <= creation
    assert "DNA Clean & Concentrator-5" in creation
    assert STRAIN not in creation
    assert STRAIN in rounds & final
    assert destination not in creation
    assert any(one.startswith(IGGA.entry.name) for one in creation)
    assert not {carried, PREP_KIT, CUVETTES, FINAL_SELECTIVE} & creation
    assert destination in rounds
    assert carried not in rounds
    assert carried in final
    assert destination not in final


def test_every_reagent_the_rounds_share_lands_on_a_page(plan):
    """Deriving a page's list from its steps may narrow a table; it may never lose an order."""
    working = plan.working
    assert working is not None
    bought = {one.name for page in plan.chain().protocols for one in page.materials}

    assert {
        f"{plan.vector.name or 'destination'} vector",
        f"{working.record.name or 'Working'} vector",
        CUTSMART,
        CUVETTES,
        FINAL_SELECTIVE,
        PREP_KIT,
        SELECTIVE,
        SPRI_BEADS,
        STRAIN,
    } <= bought


def test_a_page_cites_only_the_golden_gate_kit_its_own_materials_buy(plan):
    """A round runs the method's own chemistry, so no kit answers for its reactions."""
    chain = plan.chain()
    for one in chain.protocols:
        bought = " ".join(f"{m.name} {m.catalog}" for m in one.materials)
        for kit in ("E1601", "E1602"):
            assert kit not in one.sources or kit in bought, f"{one.title} cites {kit}"

    # The one thing the final protocol borrows from that module is its cycling, and it cites
    # the documents that cycling is read from.
    final = next(one for one in chain.protocols if one.title == FINAL)
    said = " ".join(source.document for source in final.sources.values())
    assert "NEBridge Ligase Master Mix" in said


def test_every_document_a_page_lists_is_one_a_sentence_on_it_cites(plan):
    """`citing` keeps the list to what the page points at, so no entry stands unreachable."""
    for one in plan.chain().protocols:
        assert set(one.sources) == one.cited, one.title


def test_the_ordering_page_cites_only_the_document_its_own_numbers_come_from(plan):
    """Ordering a pool and resuspending it runs no PCR and pours no gel."""
    ordering = next(one for one in plan.chain().protocols if one.title == ORDERING)

    assert "DOC-4060" in ordering.sources
    for unused in ("colony-pcr", "N3200", "agarose-resolution", "FRM-001034"):
        assert unused not in ordering.sources, unused


def test_the_method_source_links_the_page_it_names(plan):
    """A sources list prints a bare path as text, so the method gives its address too."""
    rounds = next(one for one in plan.chain().protocols if one.title == ASSEMBLY)
    named = rounds.sources[SCHEME_SOURCE_KEY]

    assert "docs/projects/igga.md" in named.document
    assert named.url.startswith("https://")


def test_an_unjudged_badge_never_says_how_many_it_judged(plan):
    """`ligation fidelity no verdict: 4 judged` reads as a contradiction before the detail."""
    summary = plan.verdict.summary
    grouped = [one for one in summary if one.status is None and "including:" in one.detail]

    assert grouped, "the demo should group at least one unjudged check"
    for one in grouped:
        assert "judged" not in one.detail, one.detail


def test_only_the_library_in_its_working_vector_is_called_finished(plan, protocol):
    """Two molecules called the finished library is one name too many for a bench to follow."""
    run = plan.chain()
    assert run.protocols  # the demo names a working vector, so the two are different molecules

    prep = next(one for one in protocol.steps if one.key == "round-3-prep")
    assert "the library the rounds built" in " ".join(one.text for one in prep.expectations)
    assert "finished library" not in " ".join(one.text for one in prep.expectations)

    said = " ".join(
        text
        for step in protocol.steps
        for text in (
            *step.instructions,
            *(one.text for one in step.expectations),
            *(n.text for n in step.noted),
        )
    )
    assert "finished library" not in said


def test_a_share_of_nothing_reads_as_none(plan, protocol):
    """0.0% is what a rounded share prints; none of them is what this one means."""
    linkage = next(one for one in protocol.steps if one.key == "read-linkage")
    said = " ".join(n.text for n in linkage.noted)

    assert "None of the single-base deletions" in said
    assert "0.0% of the single-base deletions" not in said


def _said(page) -> str:
    """Every word of a page a bench reader sees, steps and tables alike."""
    return " ".join(
        text
        for step in page.steps
        for text in (
            step.title,
            *step.instructions,
            *(one.text for one in step.cautions),
            *(one.text for one in step.expectations),
            *(one.text for one in step.noted),
            *(one.name for table in step.tables for one in table.components),
            *(table.title or "" for table in step.tables),
            *(program.title or "" for program in step.programs),
        )
    )


def test_no_page_mixes_dmx_chemistry_with_igga_chemistry(plan):
    """The two methods are compatible, not one method. Each page runs one of them.

    DMX makes a part and proves it: a Type IIS enzyme admits the cargo, T4 ligase joins it, and
    the counter-selection that leaves on the same cut is what keeps an empty clone off the plate.
    iGGA joins validated parts: it carries no counter-selection, so the two blunt enzymes cut
    what must not survive and T7 ligase, which joins no blunt end, is what makes that a
    selection. Put T4 in a round and the round has no selection left; name a chopper on a DMX
    page and someone adds an enzyme that does nothing there.

    Both have been written as one more than once, which is why this is a test and not a rule in
    a document.
    """
    pages = {page.title: _said(page) for page in plan.chain().protocols}
    blunt = IGGA.blunt_enzymes
    dmx_pages = [title for title in pages if title == CREATION or title.startswith(VALIDATION)]

    # The rounds are iGGA's: T7 and the choppers, and no T4 anywhere near the ligation.
    rounds = pages[ASSEMBLY]
    assert LIGASE in rounds
    assert "T4" not in rounds
    assert all(one in rounds for one in blunt)

    # Every page that runs DMX reaches neither the other ligase nor either chopper.
    assert dmx_pages, sorted(pages)
    for title in dmx_pages:
        assert LIGASE not in pages[title], title
        assert not [one for one in blunt if one in pages[title]], title


def test_the_transfer_never_heats_the_ligase_its_own_page_refuses_to_heat(plan):
    """The one hybrid page: DMX's cargo enzyme and ccdB, joined by iGGA's ligase.

    Because the release tube hands over blunt-ended backbone, the transfer has to run the ligase
    that refuses a blunt end, in the buffer that carries PEG. The page renders the rule forbidding
    heat on that pair, so it must not also prescribe the 60 °C soak NEB's T4 cycling ends with:
    it told the reader to go straight to the clean-up and then to heat the tube.
    """
    final = next(one for one in plan.chain().protocols if one.title == FINAL)
    step = next(one for one in final.steps if one.key == "assemble-into-working-vector")
    labels = [
        one.label
        for program in step.programs
        for stage in program.stages
        for one in stage.incubations
    ]
    forbids = [
        rule.detail
        for material in final.materials
        for rule in material.rules
        if rule.kind == "forbids" and rule.when == "PEG"
    ]

    assert LIGASE in " ".join(step.instructions)
    assert "End soak" not in labels, labels
    assert forbids, "the page no longer carries the rule this test exists for"
    assert any("heat-inactivate" in one for one in forbids)
