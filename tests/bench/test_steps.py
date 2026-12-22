"""The shared protocol steps, each built from plain facts with no assembly plan."""

import pytest

from mbio.bench.pcr import cycle_citation
from mbio.bench.phenotype import Phenotype
from mbio.bench.plates import primer_plates
from mbio.bench.steps import (
    WORKING_PLATE_SINGLE_USE,
    dpni_step,
    library_prep,
    pcr_step,
    phenotype_sentences,
    primer_plate_protocol,
    primer_plate_steps,
    sequencing_step,
)
from mbio.primers import Q5
from mbio.protocol.model import Citation, Note, Oligo, Protocol
from mbio.sequence import Feature, Segment, Strand


def test_a_pcr_step_is_built_from_a_parts_name_and_its_reaction() -> None:
    step = pcr_step(
        "GFP",
        "GFP plasmid",
        749,
        polymerase=Q5,
        annealing_temperature=61.0,
        extension_seconds=20,
        cycles=20,
        cycles_citation=cycle_citation(Q5),
    )

    assert step.title == "Amplify GFP"
    # Keyed by the amplicon and not by the title, so rewording the title keeps the step's mark.
    assert step.key == "pcr-gfp"
    assert step.instructions[-1] == (
        "Run the program below: 61 °C annealing and 20 s extension for a 749 bp product."
    )
    assert [table.title for table in step.tables] == ["GFP PCR"]
    (program,) = step.programs
    assert program.title == "GFP PCR"
    cycled = program.stages[1]
    assert cycled.cycles == 20
    assert cycled.citation == Citation("M0491", "thermocycling conditions")
    assert [(one.label, one.temperature_c) for one in cycled.incubations][1] == ("Anneal", 61.0)
    assert step.expected == ("One band at 749 bp.",)
    assert "GFP plasmid template" in step.troubleshooting[0].solution
    assert step.notes == ()


def test_the_sequencing_step_ends_by_checking_each_read_against_the_file_it_is_handed() -> None:
    step = sequencing_step((), junctions=["AATG"], inserts=["GFP"], product="clone.dna")

    assert step.instructions[-1] == (
        "Check each read against clone.dna; keep a clone only when every junction and insert "
        "reads true."
    )


def test_a_pcr_step_leaves_an_unsourced_count_blank_and_carries_the_callers_notes() -> None:
    step = pcr_step(
        "GFP",
        "GFP plasmid",
        749,
        polymerase=Q5,
        annealing_temperature=61.0,
        extension_seconds=20,
        cycles=None,
        cycles_citation=None,
        notes=("Why this PCR is special.",),
    )

    assert step.programs[0].stages[1].cycles is None
    assert step.programs[0].stages[1].citation is None
    assert step.noted == (Note("Why this PCR is special."),)


def test_a_callers_note_sits_after_the_steps_own() -> None:
    step = dpni_step(
        ("backbone",), (("pUC19", 19),), notes=("This pipeline's own reason for the digest.",)
    )

    assert step.instructions[0] == "Add 20 units of DpnI to the backbone PCR and mix."
    assert step.noted == (
        Note(
            "DpnI cuts GATC only where Dam has methylated it, so it cuts pUC19 (19 Dam sites) "
            "and leaves the PCR product, which carries no methylation.",
            citation=Citation("REBASE-DpnI", "DpnI"),
        ),
        Note("This pipeline's own reason for the digest."),
    )


@pytest.mark.parametrize(
    ("annotated", "sentence"),
    [
        (True, "There is a ribosome binding site annotated ahead of GFP, so the clone may make "),
        (False, "There is no ribosome binding site annotated ahead of GFP, so the clone is not "),
    ],
)
def test_the_ribosome_binding_site_reads_as_english_either_way(
    annotated: bool, sentence: str
) -> None:
    coding = Feature("GFP", "CDS", (Segment(100, 800),), strand=Strand.FORWARD)
    promoter = Feature("lac promoter", "promoter", (Segment(0, 50),), strand=Strand.FORWARD)
    phenotype = Phenotype((100, 800), coding, promoter, 50, True, annotated, None, None)

    assert phenotype_sentences(phenotype, ["GFP"])[1].startswith(sentence)


def _index_oligos(count: int = 3) -> tuple[Oligo, ...]:
    """Routine primers to order once, as an order sheet's rows."""
    return tuple(Oligo(f"IDX{n}", "ACGTACGTACGTACGTACGT") for n in range(1, count + 1))


def _plate_protocol(copies: int = 2) -> Protocol:
    return primer_plate_protocol(
        _index_oligos(),
        wells=96,
        copies=copies,
        nanomoles=25.0,
        stock_um=100.0,
        working_um=1.0,
        draws={one.name: 2.5 for one in _index_oligos()},
    )


def test_a_primer_plate_protocol_produces_one_item_per_plate() -> None:
    one = _plate_protocol()

    assert one.consumes == ()
    assert [item.name for item in one.produces] == [
        "primer stock plate",
        "primer working plate 1",
        "primer working plate 2",
    ]
    assert one.produces[0].spec == ("100 µM",)
    assert one.produces[1].spec[0] == "1 µM"
    assert {item.storage for item in one.produces} == {"-20 °C"}
    assert [plate.name for plate in one.plates] == [item.name for item in one.produces]


def test_a_working_plate_carries_the_rule_that_it_is_never_put_back() -> None:
    """It reaches both steps that name a plate: the one splitting them and the one storing them."""
    one = _plate_protocol()
    split, stored = one.steps[-2], one.steps[-1]

    assert [(carrier, rule.subject) for carrier, rule in one.rules_for(stored)] == [
        ("primer working plate 1", "return to the freezer"),
        ("primer working plate 2", "return to the freezer"),
    ]
    assert [carrier for carrier, _ in one.rules_for(split)] == [
        "primer working plate 1",
        "primer working plate 2",
    ]
    assert {rule.kind for _, rule in one.rules_for(stored)} == {"forbids"}
    # The last is the holes check, which the plate format's own capacity leaves open.
    assert [check.status for check in one.audit()] == ["pass", "pass", "pass", None]

    # The item carries it, so it travels to whichever protocol is handed the plate. Not a
    # material row, which would have a reader order what this protocol makes, and not the
    # plate, which stands on this page alone.
    assert "primer working plate 1" not in [material.name for material in one.materials]
    handed = next(item for item in one.produces if item.name == "primer working plate 1")
    assert handed.rules == (WORKING_PLATE_SINGLE_USE,)
    assert [plate.rules for plate in one.plates] == [(), (), ()]


def test_the_primers_ordered_once_are_the_protocols_own_order_sheet() -> None:
    one = _plate_protocol()

    assert [oligo.name for oligo in one.oligos] == ["IDX1", "IDX2", "IDX3"]
    assert one.steps[0].title == "Order the primers"


def test_the_split_moves_every_stock_well_into_the_same_well_of_each_copy() -> None:
    one = _plate_protocol()
    (split,) = [step for step in one.steps if step.transfers]

    assert [transfer.title for transfer in split.transfers] == [
        "Stock into primer working plate 1",
        "Stock into primer working plate 2",
    ]
    moves = split.transfers[0].moves
    assert len(moves) == 3
    assert all(move.source.well == move.destination.well for move in moves)
    assert {move.volume_ul for move in moves} == {1.0}
    assert "99 µL of nuclease-free water" in split.instructions[0]


def test_the_resuspension_volume_reaches_the_stock_concentration() -> None:
    made = primer_plates(["IDX1"], wells=96, copies=1)
    steps = primer_plate_steps(
        made,
        nanomoles=25.0,
        stock_um=100.0,
        working_um=1.0,
        draws={"IDX1": 2.5},
        diluent="water",
    )

    assert "250 µL of water" in steps[1].instructions[0]


def test_a_primer_plate_protocol_refuses_a_working_plate_no_weaker_than_the_stock() -> None:
    with pytest.raises(ValueError, match="dilutes nothing"):
        primer_plate_protocol(
            _index_oligos(),
            wells=96,
            copies=1,
            nanomoles=25.0,
            stock_um=10.0,
            working_um=10.0,
            draws={one.name: 2.5 for one in _index_oligos()},
        )


def test_a_working_well_is_made_up_to_what_its_own_reactions_draw() -> None:
    """One primer serves a whole batch and the rest one reaction each, so one well is bigger."""
    one = primer_plate_protocol(
        _index_oligos(),
        wells=96,
        copies=1,
        nanomoles=25.0,
        stock_um=100.0,
        working_um=10.0,
        draws={"IDX1": 2.5, "IDX2": 2.5, "IDX3": 182.5},
    )
    (split,) = [step for step in one.steps if step.transfers]
    carried = {move.destination.well: move.volume_ul for move in split.transfers[0].moves}
    held = one.plates[1].labels

    # 182.5 µL drawn and the mix overage over it, against a microlitre of stock diluted tenfold.
    assert held["A3"] == "201 µL"
    assert held["A1"] == held["A2"] == "10 µL"
    assert carried["A3"] > carried["A1"] == carried["A2"]
    assert one.produces[1].spec == ("10 µM", "10 to 201 µL per well")


def test_the_split_step_holds_the_plate_format_s_capacity_open() -> None:
    """Nothing here knows what one well holds, so the busiest volume stands beside the step."""
    one = primer_plate_protocol(
        _index_oligos(),
        wells=96,
        copies=1,
        nanomoles=25.0,
        stock_um=100.0,
        working_um=10.0,
        draws={"IDX1": 2.5, "IDX2": 2.5, "IDX3": 182.5},
    )
    (split,) = [step for step in one.steps if step.transfers]
    (hole,) = split.holes

    assert hole.id == "PLT1"
    assert hole.kind == "lab"
    # The largest the run asks for, which is what a reader compares against the plate they hold.
    assert "201 µL" in hole.missing
    assert "96-well" in hole.missing
    assert [check.status for check in one.audit()] == ["pass", "pass", "pass", None]


def test_a_primer_plate_protocol_refuses_a_primer_nothing_draws_on() -> None:
    with pytest.raises(ValueError, match="IDX3"):
        primer_plate_protocol(
            _index_oligos(),
            wells=96,
            copies=1,
            nanomoles=25.0,
            stock_um=100.0,
            working_um=10.0,
            draws={"IDX1": 2.5, "IDX2": 2.5},
        )


def test_library_prep_hole_is_a_shared_lab_hole() -> None:
    """No method sees the lab's sequencer, so library prep stays open under one shared id."""
    hole = library_prep(where="the pooled read-back amplicons")
    assert hole.id == "SEQ1"
    assert hole.kind == "lab"
    assert hole.where == "the pooled read-back amplicons"
    with pytest.raises(ValueError, match="where"):
        library_prep(where="   ")
