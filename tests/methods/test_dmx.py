"""DMX: how a well is addressed, how deep its read must be, and what the kit has to be."""

import csv
import hashlib
import json
from dataclasses import replace

import pytest

from mbio.bench.readback import WellVerdict, reformat
from mbio.checks import Check
from mbio.primers.specificity import pair_amplicons
from mbio.protocol.model import Citation, Step, Timer, Well
from mbio.sequence import Segment, SequenceRecord, reverse_complement
from synbio.dmx import kit, method, plan_dmx, read_build, references, steps

from ..kits import kit_text, write_kit


def test_address_factorises_across_the_axes():
    """A well's marks are its index in mixed radix, and the plate is its own axis."""
    first = method.address(method.ROUTE_LIGATION, plate=0, well=0)
    assert first.marks == (1, 1, 1, 1)
    last = method.address(
        method.ROUTE_LIGATION, plate=0, well=method.ROUTE_LIGATION.wells_per_plate - 1
    )
    assert last.marks == (24, 24, 24, 1)
    assert (
        len({method.address(method.ROUTE_LIGATION, plate=0, well=n).marks for n in range(500)})
        == 500
    )


def test_the_plate_axis_tells_two_plates_apart():
    """Two wells at the same position on different plates differ only in the plate's mark."""
    here = method.address(method.ROUTE_INDEX_PCR, plate=0, well=7)
    there = method.address(method.ROUTE_INDEX_PCR, plate=5, well=7)
    assert here.well_marks == there.well_marks
    assert (here.plate_mark, there.plate_mark) == (1, 6)


def test_ligation_addresses_a_compressed_plate_and_index_pcr_the_levseq_set():
    """Three groups reach past 1,536 wells, and 96 by 96 reaches 9,216."""
    assert method.ROUTE_LIGATION.wells_per_plate >= method.COMPRESSED_WELLS
    assert method.ROUTE_INDEX_PCR.capacity == 9216


def test_an_address_past_the_route_is_refused():
    """A well or a plate the route cannot tell apart is named rather than wrapped."""
    with pytest.raises(ValueError, match="past the last"):
        method.address(method.ROUTE_INDEX_PCR, plate=0, well=method.INDEX_WELLS)
    with pytest.raises(ValueError, match="past the last"):
        method.address(method.ROUTE_INDEX_PCR, plate=method.INDEX_WELLS, well=0)


def test_below_the_floor_is_no_verdict_rather_than_a_fail():
    """A well nobody could call carries None, which is what keeps it out of the compaction."""
    assert method.depth_check(method.ROUTE_LIGATION, 151).status == "pass"
    assert method.depth_check(method.ROUTE_LIGATION, 150).status is None
    assert method.depth_check(method.ROUTE_LIGATION, 149).status is None
    assert method.depth_check(method.ROUTE_INDEX_PCR, 21).status == "pass"
    assert method.depth_check(method.ROUTE_INDEX_PCR, 11).status == "warn"
    assert method.depth_check(method.ROUTE_INDEX_PCR, 9).status is None


def test_the_wanted_mark_is_exceeded_and_the_tolerable_one_is_reached():
    """LevSeq's SI wants an alignment count above 20 and puts detection's floor at 10 reads.

    So 20 itself is only tolerated, while 10 itself still carries a verdict.
    """
    assert method.depth_check(method.ROUTE_INDEX_PCR, 20).status == "warn"
    assert method.depth_check(method.ROUTE_INDEX_PCR, 10).status == "warn"


def test_the_floor_travels_with_the_route_and_a_build_may_only_raise_it():
    """Not a strict and a lenient setting of one scale, so neither floor is the other's."""
    assert method.ROUTE_LIGATION.wanted_reads != method.ROUTE_INDEX_PCR.wanted_reads
    assert method.depth_check(method.ROUTE_INDEX_PCR, 25, wanted=30).status == "warn"
    with pytest.raises(ValueError, match="raise"):
        method.depth_check(method.ROUTE_INDEX_PCR, 25, wanted=5)


def test_a_well_too_thin_to_call_is_judged_on_its_depth_alone():
    """The two questions run in order, which is why a shallow well is never a failure."""
    designed = "AGGAATGTTCC"
    thin = method.judge_well(
        Well("picked", "A1"), route=method.ROUTE_LIGATION, reads=4, called=(), designed=designed
    )
    deep = judged(("AGGAA",), designed)
    assert [one.name for one in thin.checks] == ["reads_per_well"]
    assert thin.called is False
    assert [one.name for one in deep.checks] == ["reads_per_well", "designed region", "picked A2"]
    assert deep.status == "fail"


DESIGNED = "AGGAATGAAACCGTTCCGATTACAGG"


def judged(called: tuple[str, ...], designed: str = DESIGNED):
    """Return the verdict on a well read deeply, by the barcode ligation route."""
    well = Well("picked", "A2")
    return method.judge_well(
        well, route=method.ROUTE_LIGATION, reads=400, called=called, designed=designed
    )


def test_a_well_passes_on_an_exact_match_and_fails_on_one_mismatch_or_a_mixture():
    """A barcode that no longer names its member cannot be put right by the linkage read."""
    assert judged((DESIGNED,)).status == "pass"
    assert judged((DESIGNED[:12] + "T" + DESIGNED[13:],)).status == "fail"
    mixed = judged((DESIGNED, DESIGNED[:-1] + "A"))
    assert [one.status for one in mixed.checks] == ["pass", "fail", "fail"]
    nothing = judged(())
    assert [one.status for one in nothing.checks] == ["pass", None]
    assert reformat((nothing,)) == (nothing,)


@pytest.mark.parametrize(
    ("called", "detail"),
    [
        (DESIGNED[:13], "the consensus leaves 13 designed bases unread: 14 .. 26"),
        (DESIGNED[:9] + "N" + DESIGNED[10:], "the consensus leaves 1 designed base unread: 10"),
    ],
    ids=["cut short", "interior N"],
)
def test_a_consensus_that_leaves_a_designed_base_unread_fails_the_well(called, detail):
    """The call spans the whole amplicon, so a designed base it does not read is missing."""
    well = judged((called,))
    region = well.checks[1]
    assert (region.status, region.detail) == ("fail", detail)
    assert well.status == "fail"
    assert reformat((well,)) == ()


def test_a_soft_masked_consensus_is_read_in_any_case():
    assert judged((DESIGNED.lower(),)).status == "pass"
    assert judged((DESIGNED[:13].lower() + DESIGNED[13:],)).status == "pass"


def test_a_consensus_that_is_not_dna_is_refused_naming_the_well_letter_and_base():
    """On a plate of 1536 wells, the message has to say which one."""
    with pytest.raises(ValueError, match=r"'picked A2' holds 'X' at base 13"):
        judged((DESIGNED[:12] + "X" + DESIGNED[13:],))


def test_a_kit_the_user_holds_is_read_and_its_chain_checked(tmp_path):
    """The sequences are not package data, and a file that is not the kit is refused by name."""
    held = kit.read_kit(write_kit(tmp_path, kit_text()))
    assert len(held.barcodes) == kit.GROUPS * kit.GROUP_SIZE
    assert held.at(2, 3).name == "DMX_2_3"
    names = [
        one.name
        for one in method.barcodes_for(held, method.address(method.ROUTE_LIGATION, plate=0, well=0))
    ]
    assert names == ["DMX_1_1", "DMX_2_1", "DMX_3_1", "DMX_4_1"]


def test_a_barcoded_template_is_closed_and_every_read_back_pair_reads_the_long_way_round(tmp_path):
    """Measured: the five pieces in a line predict no product, and the circle predicts three.

    Every one of the six primers binds a barcode facing outward across the design, so a pair
    amplifies only round a closed circle, and every product runs past the record's length as
    `docs/adr/0001-coordinates.md` has a span across the origin do.
    """
    held = kit.read_kit(write_kit(tmp_path, kit_text()))
    design = kit.CHAIN[0] + "ATG" + "GCT" * 20 + "AA"
    closed = method.barcoded_template(held, design, name="one design")
    assert closed.topology == "circular"
    assert closed.sequence.startswith(design)
    flat = SequenceRecord(closed.sequence, name="one design")
    for (_, forward), (_, reverse) in method.READBACK_PAIRS:
        assert pair_amplicons(forward, reverse, [flat]) == ()
        (made,) = pair_amplicons(forward, reverse, [closed])
        assert made.end > len(closed.sequence)
        assert closed.covers(made.span, Segment(0, len(design)))


def test_nothing_that_cannot_close_a_circle_builds_a_template(tmp_path):
    """A design off the chain, a row the enzyme does not free, and a kit spelt the other way.

    None of the three can close a circle round a design, so each is refused by what does not
    meet rather than spliced together by a substring search that cannot see the cut.
    """
    held = kit.read_kit(write_kit(tmp_path, kit_text()))
    with pytest.raises(ValueError, match="barcode ligation can mark no design"):
        method.barcoded_template(held, "TTTT" + "ATGGCT")
    misstated = replace(
        held,
        barcodes=tuple(
            replace(one, overhang5=reverse_complement(one.overhang5)) for one in held.barcodes
        ),
    )
    with pytest.raises(ValueError, match="the pair its row states"):
        method.barcoded_template(misstated, kit.CHAIN[0] + "ATGGCT")
    flipped = replace(
        held,
        barcodes=tuple(
            replace(
                one,
                overhang5=reverse_complement(one.overhang3),
                overhang3=reverse_complement(one.overhang5),
                sequence=reverse_complement(one.sequence),
            )
            for one in held.barcodes
        ),
    )
    with pytest.raises(ValueError, match="closes no circle"):
        method.barcoded_template(flipped, kit.CHAIN[0] + "ATGGCT")


def test_a_read_back_planned_from_names_alone_predicts_no_product_and_says_what_it_lacks():
    """The coverage statement is the half of the product check that needs no sequence."""
    designs = [method.Design("one", 3)]
    ligation = method.validation(method.ROUTE_LIGATION, designs, 1)
    assert ligation is not None
    bare = method.readback_coverage(ligation)
    assert bare.status is None
    assert bare.name == method.READBACK
    assert "0 of 3 read-back PCRs" in bare.detail
    assert "barcode kit" in bare.detail
    indexed = method.validation(method.ROUTE_INDEX_PCR, designs, 1)
    assert indexed is not None
    assert "0 of 1 read-back PCR " in method.readback_coverage(indexed).detail
    assert "barcode kit" not in method.readback_coverage(indexed).detail


def test_a_file_that_is_not_the_kit_says_what_one_is(tmp_path):
    """A short file, a missing column and a broken chain are each refused with the shape."""
    with pytest.raises(ValueError, match=r"missing\.tsv"):
        kit.read_kit(tmp_path / "missing.tsv")
    with pytest.raises(ValueError, match="rows, not 96"):
        kit.read_kit(write_kit(tmp_path, kit_text(size=2)))
    with pytest.raises(ValueError, match="missing column"):
        kit.read_kit(write_kit(tmp_path, "name\tgroup\n"))


@pytest.mark.parametrize(
    ("name", "error"),
    [("  ", "blank stock name"), (" DMX_1_2 ", "duplicate stock name")],
)
def test_a_kit_refuses_ambiguous_stock_names(tmp_path, name, error):
    text = kit_text().replace("DMX_1_1\t", f"{name}\t", 1)
    with pytest.raises(ValueError, match=error):
        kit.read_kit(write_kit(tmp_path, text))


def test_the_kit_is_not_shipped_and_the_refusal_says_where_to_put_one(monkeypatch):
    """Finding it the way the ligase matrix is found means an env var and no default file."""
    monkeypatch.delenv(kit.KIT_ENV, raising=False)
    with pytest.raises(ValueError, match=kit.KIT_ENV):
        kit.read_kit()


def test_index_pcr_seats_each_sample_under_the_pair_its_address_names(tmp_path):
    """The plate is derived from the address, so there is no plate map to carry."""
    plate = method.index_plate("index", 96, plate=3)
    assert plate.wells == method.INDEX_WELLS
    assert plate.labels["A1"] == "forward 1, reverse 4"
    assert plate.labels["H12"] == "forward 96, reverse 4"
    with pytest.raises(ValueError, match="do not fit"):
        method.index_plate("index", 97)


def test_picking_fills_one_quarter_of_the_plate_at_a_time():
    """288 wells give three full index plates, not four part-filled ones."""
    picked = method.picked_plate("picked 1", 288)
    assert len(picked.labels) == 288
    assert picked.catalog == method.PICKED_CATALOG
    assert set(picked.labels.values()) == {"quarter 1", "quarter 2", "quarter 3"}
    assert picked.labels["A1"] == "quarter 1"
    assert picked.labels["B1"] == "quarter 3"
    assert "B2" not in picked.labels
    with pytest.raises(ValueError, match="do not fit"):
        method.picked_plate("picked 1", 385)


def test_index_pcr_samples_one_quarter_of_a_picked_plate_into_each_index_plate():
    """One well in four lines up under the head, so each pass is one full index plate."""
    picked = method.picked_plate("picked 1", 288)
    index = [method.index_plate(f"index {n}", 96, plate=n - 1) for n in (1, 2, 3)]
    moves = method.sampling(picked, index)
    assert [len(one.moves) for one in moves] == [96, 96, 96]
    assert moves[0].instrument == method.MULTICHANNEL
    assert moves[0].moves[0].volume_ul == method.SAMPLE_UL
    assert moves[0].moves[1].source.well == "A3"
    assert moves[0].moves[1].destination.well == "A2"
    assert index[0].catalog == method.INDEX_CATALOG
    with pytest.raises(ValueError, match="one index plate covers one quarter"):
        method.sampling(picked, index[:2])


def sized(route, designs, floor):
    """Return what these designs take to read back, refusing the None a floor reading none gives."""
    one = method.validation(route, designs, floor)
    assert one is not None
    return one


def test_a_floor_reads_back_every_design_in_that_many_fragments_or_more():
    """Omitted reads nothing, zero reads every design, and the rest is a comparison."""
    some = (method.Design("two", 2), method.Design("five", 5), method.Design("twelve", 12))
    assert method.validated(some, None) == ()
    assert method.validated(some, 0) == some
    assert [one.name for one in method.validated(some, 5)] == ["five", "twelve"]
    assert method.validated(some, 13) == ()
    with pytest.raises(ValueError, match="below none"):
        method.validated(some, -1)
    with pytest.raises(ValueError, match="at least one fragment"):
        method.Design("none", 0)


def test_the_bench_is_sized_from_the_designs_read_and_not_from_the_design_list():
    """A design the floor leaves out costs no well, so the plates shrink by exactly those wells."""
    some = tuple(method.Design(f"d{n}", 1 + n % 4) for n in range(72))
    whole = sized(method.ROUTE_INDEX_PCR, some, 0)
    assert (whole.wells, len(whole.picked), len(whole.index)) == (288, 1, 3)
    assert [len(one.labels) for one in whole.picked] == [288]
    fewer = sized(method.ROUTE_INDEX_PCR, some, 4)
    assert len(fewer.designs) == 18
    assert fewer.wells == 72
    assert [len(one.labels) for one in fewer.picked] == [72]
    assert len(fewer.index) == 1
    assert method.validation(method.ROUTE_INDEX_PCR, some, 5) is None
    assert method.validation(method.ROUTE_INDEX_PCR, some, None) is None


def test_ligation_compresses_four_picked_plates_into_one_and_index_pcr_neither():
    """Each route's plates follow from the shared wells, and neither pours the other's."""
    many = tuple(method.Design(f"d{n}", 2) for n in range(400))
    ligation = sized(method.ROUTE_LIGATION, many, 0)
    assert ligation.wells == 1600
    assert len(ligation.picked) == 5
    assert len(ligation.compressed) == 2
    with pytest.raises(ValueError, match="only the index PCR route"):
        assert ligation.index
    index_pcr = sized(method.ROUTE_INDEX_PCR, many, 0)
    assert len(index_pcr.index) == 17
    assert [one.labels["A1"] for one in index_pcr.index[:2]] == [
        "forward 1, reverse 1",
        "forward 1, reverse 2",
    ]
    with pytest.raises(ValueError, match="only the barcode ligation route"):
        assert index_pcr.compressed


def test_the_steps_print_each_design_chance_beside_the_floor():
    """The number reads as a choice: the floor is stated and the curve is printed beside it."""
    some = (method.Design("two", 2), method.Design("eight", 8))
    one = sized(method.ROUTE_INDEX_PCR, some, 2)
    made = steps.validation_steps(one)
    assert [step.title for step in made][:2] == [
        "Array 2 designs and grow",
        "Pick 4 colonies of each design",
    ]
    assert "2 fragments or more" in " ".join(n.text for n in made[0].noted)
    assert "2 fragments: 1 design, 100.0% of picks clean" in [n.text for n in made[1].noted]
    assert "8 fragments: 1 design, 66.7% of picks clean" in [n.text for n in made[1].noted]


def test_no_step_spells_emphasis_the_page_renders_as_asterisks():
    """A page renders what a step says and nothing more, so Markdown reads as punctuation."""
    some = (method.Design("one", 2),)
    said = [
        text
        for route in (method.ROUTE_INDEX_PCR, method.ROUTE_LIGATION)
        for step in steps.validation_steps(sized(route, some, 2))
        for text in (
            *step.instructions,
            *(n.text for n in step.noted),
            *(one.text for one in step.expectations),
        )
    ]
    assert [text for text in said if "*" in text] == []


def pooling(one) -> Step:
    """Return the step that pools the marked plates and sequences them."""
    return next(step for step in steps.validation_steps(one) if step.key == "pool-and-sequence")


def barcoding(designs) -> Step:
    """Return the step that barcodes every well of a plate in lysate."""
    made = steps.validation_steps(sized(method.ROUTE_LIGATION, designs, 0))
    return next(step for step in made if step.key == "barcode-wells")


def test_the_ligation_route_lyses_every_well_before_a_barcode_goes_in():
    """The route's material is lysate, so the page carries the step that makes it."""
    made = steps.validation_steps(sized(method.ROUTE_LIGATION, (method.Design("one", 2),), 0))
    keys = [step.key for step in made]
    assert keys[keys.index("compress-plates") + 1 : keys.index("barcode-wells")] == ["lyse-wells"]
    lysis = made[keys.index("lyse-wells")]
    said = " ".join(lysis.instructions)
    assert f"{method.LYSIS_C:g} °C water bath" in said
    assert f"{method.LYSIS_SECONDS // 60} minutes" in said
    assert method.SEAL_CATALOG in said
    assert lysis.timers == (Timer("Lysis", method.LYSIS_SECONDS),)
    assert "lysate" in " ".join(one.text for one in lysis.expectations).lower()
    # The bath is sealed shut and the barcodes go in afterwards, so the plate is sealed twice.
    assert [line for line in lysis.instructions if "Seal" in line]
    assert [line for line in barcoding((method.Design("one", 2),)).instructions if "Seal" in line]


def test_the_lysis_step_places_the_figure_that_disagrees_with_the_protocol_text():
    """A reader with the figure open sees a shorter, cooler lysis, so the page says so."""
    made = steps.validation_steps(sized(method.ROUTE_LIGATION, (method.Design("one", 2),), 0))
    lysis = next(step for step in made if step.key == "lyse-wells")
    note = next(one for one in lysis.noted if "figure" in one.text)
    assert "20 minutes" in note.text
    assert "95 °C" in note.text
    assert note.citation == Citation("Qian SI", "Day 4.1")
    assert "Qian SI" in method.SOURCES


def test_the_barcode_ligation_uses_the_published_hold():
    """Fragment count does not change the lysate barcoding program."""
    few = barcoding((method.Design("few", 2),)).programs
    many = barcoding((method.Design("many", 7),)).programs
    assert len(few) == len(many) == 1
    assert [stage.cycles for stage in few[0].stages] == [1]
    assert [(one.temperature_c, one.seconds) for one in few[0].stages[0].incubations] == [
        (37, 3600),
        (60, 300),
        (4, None),
    ]
    assert many[0] == few[0]
    assert method.barcode_ligation_pieces() == kit.GROUPS + 1


def test_the_barcode_ligations_cycling_names_the_protocol_it_was_read_from():
    """Every number on the page resolves to a document, so a reader can check the manufacturer."""
    program = barcoding((method.Design("one", 2),)).programs[0]
    cited = [one.citation for one in program.stages if one.citation]
    assert len(cited) == len(program.stages)
    assert {one.source for one in cited} == {"Qian SI"}
    assert all(one.source in method.SOURCES for one in cited)


def test_each_barcode_pool_gets_three_separate_pcrs_before_sequencing():
    one = sized(method.ROUTE_LIGATION, (method.Design("one", 2),), 0)
    said = pooling(one)
    assert [table.title for table in said.tables] == [
        "DMX 2_fw and DMX 1_rv",
        "DMX 4_fw and DMX 3_rv",
        "DMX 6_fw and DMX 5_rv",
    ]
    assert all(sum(c.volume_ul for c in table.components) == 25 for table in said.tables)
    assert [stage.cycles for stage in said.programs[0].stages] == [1, 10, 1]
    assert "200 × g" in said.instructions[0]
    assert said.instructions[-1] == "Sequence the pool."
    joined = " ".join(said.instructions)
    assert "SQK-LSK114" not in joined
    assert "FLO-MIN114" not in joined
    assert "200 fmol" not in joined
    assert all(m.catalog != "SQK-LSK114" for m in method.validation_materials(one))


def test_the_flow_cell_note_counts_the_plates_this_read_pools():
    """Both numbers follow from the run: what it pools, and what its address could tell apart."""
    one = sized(method.ROUTE_LIGATION, (method.Design("one", 2),), 0)
    assert len(steps.pooled_plates(one)) == 1
    note = " ".join(n.text for n in pooling(one).noted)
    assert "This read pools 1 plate." in note
    assert f"tell {method.ROUTE_LIGATION.plate_axis} plates apart" in note
    many = sized(method.ROUTE_INDEX_PCR, tuple(method.Design(f"d{n}", 2) for n in range(50)), 0)
    assert len(steps.pooled_plates(many)) == 3
    assert "This read pools 3 plates." in " ".join(n.text for n in pooling(many).noted)


def test_both_routes_hold_library_prep_open_and_index_pcr_holds_the_marks():
    """Neither route names a sequencing kit, and only index PCR waits on the lab's primer plate."""
    some = (method.Design("one", 2),)
    index_pcr = steps.validation_steps(sized(method.ROUTE_INDEX_PCR, some, 0))
    assert [hole.id for step in index_pcr for hole in step.holes] == ["IDX1", "SEQ1"]
    ligation = steps.validation_steps(sized(method.ROUTE_LIGATION, some, 0))
    assert [hole.id for step in ligation for hole in step.holes] == ["SEQ1"]


def test_validation_equipment_matches_each_route():
    some = (method.Design("one", 2),)
    ligation = sized(method.ROUTE_LIGATION, some, 0)
    index_pcr = sized(method.ROUTE_INDEX_PCR, some, 0)
    assert "Thermocycler for pooled read-back PCR" in method.validation_equipment(ligation)
    assert "60 °C incubator" in method.validation_equipment(ligation)
    assert "Thermocycler taking a 1536-well plate" not in method.validation_equipment(ligation)
    assert "Thermocycler taking a 96-well plate" in method.validation_equipment(index_pcr)


def test_standalone_ligation_exports_traceable_assignments_and_primer_order(tmp_path, monkeypatch):
    monkeypatch.delenv(kit.KIT_ENV, raising=False)
    build = read_build("docs/examples/ap1-readback/build.json")
    plan = plan_dmx(replace(build, route="barcode ligation", index_plate=""))
    files = plan.write(tmp_path)
    overview = json.loads(files.protocol_data.read_text())["overview"]
    assert overview["Barcode kit"] == "Stock names only"
    assert overview["Barcode kit origin"] == references.METHOD_DEFAULT
    assert "Stock names only" in files.protocol.read_text()
    assignments, primers = files.barcode_sheets
    rows = list(csv.DictReader(assignments.read_text().splitlines(), delimiter="\t"))
    assert len(rows) == 128
    assert len({(row["lysate_plate"], row["lysate_well"]) for row in rows}) == 128
    assert [rows[0][f"barcode_{n}"] for n in range(1, 5)] == [
        "DMX_1_1",
        "DMX_2_1",
        "DMX_3_1",
        "DMX_4_1",
    ]
    pick = next(step for step in plan.protocol().steps if step.key == "pick-colonies")
    assert assignments.name in pick.instructions[0]
    assert all(field in pick.instructions[0] for field in ("design", "live_plate", "live_well"))
    assert rows[0]["live_well"] == "A1"
    assert len(list(csv.DictReader(primers.read_text().splitlines(), delimiter="\t"))) == 6


def test_the_kit_report_identifies_the_file_used_for_this_run(tmp_path, monkeypatch):
    path = write_kit(tmp_path, kit_text())
    monkeypatch.setenv(kit.KIT_ENV, str(path))
    build = read_build("docs/examples/ap1-readback/build.json")
    plan = plan_dmx(replace(build, route="barcode ligation", index_plate=""))
    monkeypatch.delenv(kit.KIT_ENV)
    files = plan.write(tmp_path / "run")
    assert "umi_1_5to3" in files.barcode_sheets[0].read_text().splitlines()[0]
    overview = json.loads(files.protocol_data.read_text())["overview"]
    assert overview["Barcode kit"] == "96 records, complete"
    assert overview["Barcode kit origin"] == references.USER_FILE
    assert overview["Barcode kit version"] == method.SOURCES["Qian SI"].edition
    with path.open("rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    assert overview["Barcode kit SHA-256"] == digest
    assert "kanamycin" in overview["Selection"]
    page = files.protocol.read_text()
    assert path.name not in page
    assert digest in page


def test_the_reference_defaults_resolve_with_their_source_version_and_scope(monkeypatch):
    """A clean installation resolves each set's provenance, and invents neither set's records."""
    monkeypatch.delenv(kit.KIT_ENV, raising=False)
    build = read_build("docs/examples/ap1-readback/build.json")
    ligation = plan_dmx(replace(build, route="barcode ligation", index_plate="")).references
    qian = method.SOURCES["Qian SI"]
    assert ligation["Barcode kit source"] == qian.document
    assert ligation["Barcode kit version"] == qian.edition
    assert ligation["Barcode kit scope"] == "96 barcodes in 4 groups of 24"
    assert ligation["Barcode kit"] == "Stock names only"
    assert ligation["Barcode kit origin"] == references.METHOD_DEFAULT
    indexed = plan_dmx(build).references
    assert indexed["Index primers source"] == references.UNKNOWN
    assert indexed["Index primers version"] == references.UNKNOWN
    assert indexed["Index primers scope"] == "96 forward and 96 reverse marks, 192 primers"
    assert indexed["Index primers"] == "Plate name only"
    assert "Barcode kit" not in indexed


def test_overriding_the_kit_records_its_copy_and_leaves_the_other_set_alone(tmp_path, monkeypatch):
    """An override is named on the call, so one plan's copy cannot leak into another's report."""
    monkeypatch.delenv(kit.KIT_ENV, raising=False)
    path = write_kit(tmp_path, kit_text())
    build = read_build("docs/examples/ap1-readback/build.json")
    ligation = replace(build, route="barcode ligation", index_plate="")
    overridden = plan_dmx(ligation, barcode_kit=path).references
    assert overridden["Barcode kit"] == "96 records, complete"
    assert overridden["Barcode kit origin"] == references.USER_FILE
    assert overridden["Barcode kit SHA-256"] == kit.read_kit(path).sha256
    assert overridden["Barcode kit source"] == plan_dmx(ligation).references["Barcode kit source"]
    assert plan_dmx(ligation).references["Barcode kit origin"] == references.METHOD_DEFAULT
    assert plan_dmx(build, barcode_kit=path).references == plan_dmx(build).references


def test_a_partial_kit_is_never_reported_as_the_complete_set(tmp_path, monkeypatch):
    """What a run holds is counted against a complete copy, so short of one says how short."""
    monkeypatch.delenv(kit.KIT_ENV, raising=False)
    whole = kit.read_kit(write_kit(tmp_path, kit_text()))
    build = read_build("docs/examples/ap1-readback/build.json")
    ligation = replace(build, route="barcode ligation", index_plate="")
    half = kit.Kit(whole.path, whole.barcodes[: kit.GROUPS * kit.GROUP_SIZE // 2])
    partial = plan_dmx(ligation, barcode_kit=half).references
    assert partial["Barcode kit"] == "48 records of 96, incomplete"
    assert partial["Barcode kit scope"] == "96 barcodes in 4 groups of 24"
    assert partial["Barcode kit origin"] == references.USER_FILE
    assert "Barcode kit SHA-256" not in partial
    with pytest.raises(ValueError, match="no barcode"):
        plan_dmx(ligation, barcode_kit=half).write(tmp_path / "run")
    assert not (tmp_path / "run").exists()


def test_standalone_ligation_refuses_too_many_plates_before_writing(tmp_path, monkeypatch):
    monkeypatch.delenv(kit.KIT_ENV, raising=False)
    designs = tmp_path / "designs.tsv"
    designs.write_text("name\tfragments\n" + "".join(f"D{n}\t{n}\n" for n in range(1, 26)))
    build = read_build("docs/examples/ap1-readback/build.json")
    plan = plan_dmx(
        replace(build, designs=designs, validate_from=0, route="barcode ligation", index_plate=""),
        by_fragments=True,
    )
    out = tmp_path / "run"
    with pytest.raises(ValueError, match=r"25 barcoding plates; one run can mark at most 24"):
        plan.write(out)
    assert not out.exists()


def test_representative_uses_the_first_pass_and_its_original_live_well():
    one = sized(method.ROUTE_LIGATION, (method.Design("one", 2), method.Design("two", 3)), 0)
    moves = one.compressions[0].moves
    calls = [
        WellVerdict(moves[2].destination, (Check("sequence", "pass", 1),)),
        WellVerdict(moves[0].destination, (Check("sequence", "fail", 0),)),
        WellVerdict(moves[1].destination, (Check("sequence", "pass", 1),)),
        WellVerdict(moves[4].destination, (Check("sequence", "warn", 0.5),)),
    ]
    assert method.passing_representatives(one, calls) == {"one": moves[1].source}


def test_the_plates_a_pick_fills_name_where_their_numbers_were_read():
    """Both routes pick into these two, so a reader of either page can follow the numbers back."""
    some = (method.Design("one", 2),)
    for route in (method.ROUTE_LIGATION, method.ROUTE_INDEX_PCR):
        cited = {
            one.name: one.citation
            for one in method.validation_materials(sized(route, some, 0))
            if one.citation
        }
        assert cited["25 cm BioAssay plate"] == Citation("Qian SI", "Day 2")
        assert cited[f"{method.PICKED_WELLS}-well culture plate"] == Citation("Qian SI", "Day 3")
        assert all(one.source in method.SOURCES for one in cited.values())


def test_the_index_pcr_is_one_wells_share_of_levseqs_published_mix():
    """Scaled back to a full plate the table is the SI's own, and the Taq carries its units."""
    table = method.index_pcr_reaction()
    assert round(sum(one.volume_ul for one in table.components), 2) == method.INDEX_PCR_UL
    assert table.mix_volumes(method.INDEX_WELLS)[:4] == (144.0, 28.8, 7.2, 57.6)
    taq = next(one for one in table.components if one.name.startswith("Taq"))
    assert (taq.volume_ul, taq.stock, taq.final) == (0.05, "5 U/µL", "0.25 units")


def test_the_index_pcr_touches_down_before_it_plateaus():
    """One stepping stage of ten cycles, then 25 more: 35 in all, the SI's two loops as two."""
    stages = method.index_pcr_program().stages
    assert [stage.cycles for stage in stages] == [1, 10, 25, 1, 1]
    anneal = stages[1].incubations[1]
    assert (anneal.temperature_c, anneal.delta_c, anneal.last_c(10)) == (68.0, -0.5, 63.5)


def said_by(one) -> str:
    """Every line this read-back prints that could name a drug."""
    return " ".join(
        (
            *(plate.holds for plate in one.picked),
            *(material.note or "" for material in method.validation_materials(one)),
            *(line for step in steps.validation_steps(one) for line in step.instructions),
        )
    )


def test_every_plate_is_selected_on_the_drug_the_caller_read_off_the_vector():
    """This method rebuilt its DMX vector KanR, so nothing the read-back pours is carbenicillin."""
    one = method.validation(
        method.ROUTE_LIGATION, (method.Design("one", 2),), 0, selection="50 µg/mL kanamycin"
    )
    assert one is not None

    said = said_by(one)

    assert "carbenicillin" not in said
    assert said.count("50 µg/mL kanamycin") == 5


def test_a_read_that_cannot_name_the_drug_leaves_it_to_the_record():
    """A caller naming none prints the vector's own antibiotic rather than the paper's."""
    said = said_by(sized(method.ROUTE_LIGATION, (method.Design("one", 2),), 0))

    assert "carbenicillin" not in said
    assert said.count("the vector's own antibiotic") == 5
