"""What one run settles for every protocol of its chain, read on that seam and not off a plan.

`synbio.igga.protocols.run.Run` is what a planner hands its protocols, and a reagent, a plate or
a selection note it decides is decided once, here. The case below is a stage that runs no round
of its own: it still closes each cargo into the DMX entry vector, so it counts its outgrowths by
design and plates on that vector rather than on the destination a round would have opened.
"""

from mbio.sequence import Feature, Segment, SequenceRecord
from synbio.igga.method import IGGA
from synbio.igga.plan import entry_destination
from synbio.igga.protocols.run import RECOVERY, SELECTIVE, Run
from synbio.igga.standard import Standard
from synbio.igga.vector import entry_cassette

#: One position of one member, which is all the run below is asked about.
LISTS = ({"N_a": "MKTAEK"},)


def marked(name: str, marker: str) -> SequenceRecord:
    """One vector carrying the entry cassette and the resistance gene its plates select on."""
    return SequenceRecord(
        "TA" * 40 + entry_cassette(IGGA).bases + "TA" * 40,
        topology="circular",
        name=name,
        features=(Feature(marker, "CDS", (Segment(0, 30),)),),
    )


def staged() -> Run:
    """A run of one part list that opens no destination: the fragment-synthesis stage's own."""
    return Run(
        scheme=IGGA,
        positions=("N",),
        barcode_length=10,
        vector=marked("destination", "KanR"),
        part_lists=LISTS,
        standard=Standard(("AATG",), scar_overhang="GCTT"),
        parts=(),
        rounds=(),
        bench=(),
        constructs=0,
        checks=(),
        host="e-coli-k12",
        sheet="parts.tsv",
        barcodes="barcodes.tsv",
        entry=entry_destination(marked("entry", "AmpR"), IGGA),
        entry_named=("the DMX entry vector", "entry-vector.dna"),
    )


def test_a_run_with_no_round_counts_its_outgrowths_by_design_and_plates_on_the_entry_vector():
    bought = {one.name: one for one in staged().round_materials}

    assert bought[RECOVERY].amount == "one outgrowth per design"
    # The entry vector's own marker, and never the destination's, which no round here opens.
    assert bought[SELECTIVE].note == (
        "LB with 100 µg/mL carbenicillin, the entry vector's own marker (AmpR)"
    )
