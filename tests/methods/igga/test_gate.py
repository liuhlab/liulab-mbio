"""The method's gate, on a design that is known good and on seven it is known to break.

The good half is `docs/examples/ap1-library`, read as committed files rather than planned again:
the gate judges finished records, so what it reads here is what an agent would hand it. Each bad
half breaks one rule of that same design, and every break is one that was actually measured --
the BsmBI sites that reached designed coding regions before #220, a fragment out of frame, a
barcode spelling a stop where the construct reads it, two barcodes inside the distance rule, and
a block one base short of the length convention it was built to.

The rounds run in the DMX vector, so the gate judges every destination as one. The AP-1
destination is the rebuilt DMX vector; a DMX vector is also built here from the method's own
stuffers, so a break can be laid in one without touching a committed record, and a stand-in no
well read reaches stands beside it.
"""

import csv
from collections import defaultdict
from pathlib import Path

import pytest

from mbio.enzymes import Enzyme, get_enzyme
from mbio.io import read_record
from mbio.ligase import LigaseProfile
from mbio.primers.placement import find_binding_sites
from mbio.sequence import Segment, SequenceRecord, reverse_complement, span_text
from mbio.sites import CutSite, find_sites, released
from mbio.translate import translate
from synbio import dmx
from synbio.igga.bench import choppers
from synbio.igga.cargo import Batch
from synbio.igga.gate import (
    WELL_PRIMERS,
    Verdict,
    check_cargo,
    check_dmx_vector,
    check_entry_vector,
    check_library,
    check_reaction,
    check_readback,
    final_assembly_reactions,
    library_reactions,
)
from synbio.igga.method import IGGA
from synbio.igga.project import read_build
from synbio.igga.vector import Cassette, destination_vector, entry_cassette, loaded_donor

from ...kits import read_kit as read_test_kit

DEMO = Path(__file__).parents[3] / "docs" / "examples" / "ap1-library"

#: The two stage directories the published project writes, which is where its sheets and records
#: are: the order sheet under the first, every round's record and the barcode table under the
#: second.
SYNTHESIS = DEMO / "synthesis"
LIBRARY = DEMO / "igga"

#: Where a break is cut into a donor's cargo, counted from the cargo's own first base: inside the
#: coding bases of every part the demo designs, past the entry overhang each begins on and short
#: of the internal stuffer each ends with.
INSIDE_CODING = 20

#: BsmBI's recognition site, which is the one no block may spell anywhere.
BSMBI = "CGTCTC"

#: The overhang the parent DMX0001's third BsaI site leaves, measured on the deposited map. It is
#: neither overhang a part carries, nor the reverse complement of either.
STRAY_OVERHANG = "ACCG"

#: Bases spelling no site of the method's enzymes, laid round the DMX vector's cassette.
FILLER = "ACGATCGTTA" * 20


@pytest.fixture(scope="module")
def build():
    return read_build(DEMO / "project.json")


@pytest.fixture(scope="module")
def blocks():
    """Each ordered block on the DMX entry vector, which is the molecule a round releases.

    The sheet holds the cargo alone; the sites that free it are the vector's.
    """
    entry = destination_vector(
        read_record(DEMO / "entry-vector.gb"), IGGA, cassette=entry_cassette(IGGA)
    )
    found = defaultdict(list)
    with (SYNTHESIS / "parts.tsv").open(encoding="utf-8") as sheet:
        for row in csv.DictReader(sheet, delimiter="\t"):
            found[row["position"]].append(loaded_donor(entry, row["sequence"], name=row["name"]))
    return dict(found)


@pytest.fixture(scope="module")
def barcodes():
    found = defaultdict(list)
    with (LIBRARY / "barcodes.tsv").open(encoding="utf-8") as table:
        for row in csv.DictReader(table, delimiter="\t"):
            found[row["position"]].append(row["barcode"])
    return dict(found)


@pytest.fixture(scope="module")
def destination():
    return read_record(DEMO / "vector.gb")


@pytest.fixture(scope="module")
def products():
    return [read_record(LIBRARY / name) for name in ("round-1.dna", "round-2.dna", "product.dna")]


@pytest.fixture(scope="module")
def entry():
    """The DMX entry vector the build names, as the plan hands it over: unloaded, as it is held."""
    return read_record(DEMO / "entry-vector.gb")


@pytest.fixture(scope="module")
def judge(build, destination, entry, blocks, barcodes, products):
    """Judge the AP-1 design, with whatever part of it a test swapped out."""

    def run(**changed) -> Verdict:
        given = {
            "destination": destination,
            "entry": entry,
            "blocks": blocks,
            "barcodes": barcodes,
            "products": products,
            **changed,
        }
        return check_library(build, **given)

    return run


@pytest.fixture(scope="module")
def good(judge) -> Verdict:
    return judge()


def _swap(blocks, position, index, sequence):
    """Return the blocks with one of them replaced."""
    changed = {name: list(found) for name, found in blocks.items()}
    changed[position][index] = SequenceRecord(
        sequence, topology="circular", name=f"broken {position}"
    )
    return changed


def _broken(donor, at, bases, *, cut=0):
    """That donor's sequence with `bases` written into its cargo `at` bases in.

    `cut` bases are dropped there instead of overwritten, which is how a frame is broken. The
    offset is counted from the cargo's own first base, the backbone around it being no part of
    what a block is judged on.
    """
    start = _cargo_at(donor) + at
    one = str(donor.sequence)
    return one[:start] + bases + one[start + len(bases) + cut :]


def _piece(donor):
    """The piece BsaI frees from a donor: the one leaving on the cloning scar, which is the cargo."""
    return next(
        one for one in released(donor, IGGA.external) if one.right_overhang == IGGA.cloning_scar
    )


def _cargo_at(donor):
    """Where the cargo begins in a donor: the first base of the piece BsaI frees from it."""
    return _piece(donor).start


def _freed(donor):
    """The cargo one round frees from a donor, as the molecule a cargo rule is read on."""
    piece = _piece(donor)
    return SequenceRecord(donor.bases(piece.start, piece.end), name=donor.name)


def _feature_at(donor, name):
    """Where the feature of that name begins, the loaded donor's coordinates being its own."""
    return next(one for one in donor.features if one.name == name).segments[0].start


def _from_the_start_codon(donor):
    """What a donor spells from the vector's own start codon, read to the first stop."""
    at = _feature_at(donor, "start codon")
    bases = str(donor.sequence)
    read = (bases[at:] + bases[:at])[: (len(bases) // 3) * 3]
    return translate(read).partition("*")[0]


def _codes(barcodes, position, index, code):
    """Return the barcode table with one barcode replaced."""
    changed = {name: list(found) for name, found in barcodes.items()}
    changed[position][index] = code
    return changed


def _entry_vector(broken=""):
    """An entry-shaped vector: the method's own entry cassette, read by the well primers.

    The arms are the same two external stuffers a destination's cassette is flanked by, so what
    tells the two apart is only what lies between them.
    """
    forward, reverse = WELL_PRIMERS
    return SequenceRecord(
        FILLER
        + forward[:10]
        + broken
        + forward[10:]
        + FILLER[:20]
        + entry_cassette(IGGA).bases
        + FILLER[:20]
        + reverse_complement(reverse)
        + FILLER,
        topology="circular",
        name="entry",
    )


def _dmx_vector(broken=""):
    """A DMX-shaped vector, with `broken` laid inside the forward primer's footprint.

    The cassette is the method's own external stuffers, which carry a blunt site outboard of
    each releasing site, and a primer that reads a well binds either side of it. The cargo
    carries an internal stuffer, so the blunt site a part brings is there to be judged too.
    """
    forward, reverse = WELL_PRIMERS
    cargo = FILLER[:100] + IGGA.internal_stuffer + FILLER[:100]
    return SequenceRecord(
        FILLER
        + forward[:10]
        + broken
        + forward[10:]
        + FILLER[:20]
        + IGGA.external_stuffer_5
        + cargo
        + IGGA.external_stuffer_3
        + FILLER[:20]
        + reverse_complement(reverse)
        + FILLER,
        topology="circular",
        name="DMX-test",
    )


def _round_destination():
    """A destination correct for the round that opens it, and carrying nothing a round does not.

    The method's own geometry less the donor's chopper: a lab's own vector need carry no PmeI
    site, since PmeI acts on the donor in the donor's tube.
    """
    return SequenceRecord(
        str(_dmx_vector().sequence).replace("GTTTAAAC", "GTATAAAC"),
        topology="circular",
        name="round destination",
    )


def _unshredded():
    """A DMX vector whose stuffer core SrfI no longer reads, its BbsI pair untouched."""
    return SequenceRecord(
        str(_dmx_vector().sequence).replace("GCCCGGGC", "GCCCAGGC"),
        topology="circular",
        name="unshredded",
    )


# The known-good half.


def test_the_gate_passes_the_ap1_design_it_was_given(good):
    assert good.status == "pass"
    assert not good.failures


def test_the_gate_judges_every_molecule_of_the_design(good, build):
    named = {one.name for one in good.judgements}
    assert named == {
        "destination opens",
        "donor releases",
        "ends distinguishable",
        "ligation fidelity",
        "cargo sites",
        "cargo frame",
        "well primers",
        "blunt sites",
        "entry cassette",
        "donor release",
        "barcode chain",
        "BbsI sites",
        "barcode spacing",
        "barcode reading",
        "barcode block",
        "product opens",
        "terminal block",
        "terminal stop",
    }
    cargo = [one for one in good.judgements if one.name == "cargo sites"]
    assert len(cargo) == 72


def test_a_fidelity_nothing_judges_carries_no_verdict(good):
    assert good["ligation fidelity"].status is None
    assert good["ligation fidelity"].check.value > 0.9


# A ligase matrix the user holds. The rates are this file's own, chosen either side of
# `STRONG_LIGATION`; the sheet name is the one Bilotti 2022's workbook carries, and none of
# that workbook is here.
AP1_OVERHANGS = ("AGGA", "AGAT", "GCAT", "TTCC")
SHEET = "File S7. T7 PEG"


def _t7_peg(**rates: float):
    """A sheet of a workbook the user holds, joining each AP-1 overhang at the rate asked for.

    A rate is per 100,000 events, which the filler row makes exact.
    """
    joined = {one: rates.get(one, 300.0) for one in AP1_OVERHANGS}
    counts = {one: {reverse_complement(one): round(rate * 10)} for one, rate in joined.items()}
    counts["AAAA"] = {"TTTT": 1_000_000 - sum(row[one] for row in counts.values() for one in row)}
    return LigaseProfile(
        Path("File S1_NAR.xlsx"),
        conditions=SHEET,
        overhang_length=4,
        observations=1_000_000,
        counts=counts,
    )


def test_without_a_ligase_matrix_the_ligation_is_judged_as_it_always_was(good):
    assert "ligation on-target rate" not in {one.name for one in good.judgements}


def test_a_ligase_matrix_adds_a_check_and_moves_the_fidelity_score_not_at_all(good, judge):
    judged = judge(profile=_t7_peg())

    assert judged["ligation fidelity"].check == good["ligation fidelity"].check
    assert judged["ligation on-target rate"].status == "pass"
    assert judged.status == "pass"


def test_an_overhang_the_ligase_joins_rarely_warns_and_names_the_sheet(judge):
    judged = judge(profile=_t7_peg(AGGA=60.8))

    one = judged["ligation on-target rate"]
    assert one.status == "warn"
    assert "AGGA at 60.8" in one.check.detail
    assert SHEET in one.check.detail
    assert judged.status == "warn"
    assert not judged.failures


def test_the_chain_is_two_digests_and_a_ligation_a_round(build, destination, blocks, products):
    made = library_reactions(build, destination=destination, blocks=blocks, products=products)
    assert [one.kind for one in made] == ["digest", "digest", "ligation"] * 3
    assert made[0]["destination"].one is destination
    assert made[3]["destination"].one is products[0]
    assert len(made[1]["donor"]) == 24


def test_the_gate_hands_back_the_findings_behind_its_checks(good):
    """A clean design draws no failure, and what it does point at is the cassette it read.

    The two principles read off the entry vector's own digest hand back the span they read, so a
    map can draw the cassette the molecule was judged on. Its coordinates are the digest's, taken
    from the shipped record.
    """
    cassette = Segment(370, 800)

    assert not good.failures
    assert good.findings == (cassette, cassette)


def test_a_cargo_of_whole_codons_reads_the_entry_vector_s_six_histidine_tag(build, blocks):
    """What a validated well's clone makes: the part, and the tag the entry vector carries past it.

    Once a cargo goes in, 21 bases of the default entry vector stand in the reading path, the
    start codon among them: 11 from that codon to the cargo and 10 from the cargo to the tag. So
    a cargo of whole codons — which is what `check_cargo` holds every block but the chain's last
    to — leaves the tag in frame and reads it. The block that ends the chain is one base past whole codons by the method's own rule, and
    reads no tag on this vector or any other. Nothing in iGGA needs the tag; a well that validates
    a part is sequenced, and the protein it makes is what the bench sees.
    """
    last = build.positions[-1]
    read: dict[str, int] = {}
    for position, donors in blocks.items():
        for donor in donors:
            freed = _freed(donor)
            frame = next(
                one
                for one in check_cargo(freed, build=build, ends_chain=position == last)
                if one.name == "cargo frame"
            )
            assert frame.status == "pass", donor.name
            assert len(freed) % 3 == (1 if position == last else 0), donor.name
            read[position] = read.get(position, 0) + ("HHHHHH" in _from_the_start_codon(donor))

    assert read == {position: 0 if position == last else 24 for position in build.positions}
    assert sum(read.values()) == 48
    # The 21 bases themselves, on one donor: what is left of the vector between the start codon
    # and the tag once the cargo has taken the cassette's place.
    donor = blocks[build.positions[0]][0]
    start, tag = (_feature_at(donor, name) for name in ("start codon", "6xHis"))
    assert tag - start - len(_freed(donor)) == 21


# The known-bad half: one rule at a time.


def test_a_bsmbi_site_in_a_designed_coding_region_is_caught(judge, blocks):
    broken = _broken(blocks["N"][0], INSIDE_CODING, BSMBI)
    verdict = judge(blocks=_swap(blocks, "N", 0, broken))
    assert verdict.status == "fail"
    failed = verdict["cargo sites"]
    assert failed.status == "fail"
    assert "carries 1 site it must not, of BsmBI" in failed.check.detail
    assert {one.enzyme.name for one in failed.findings} == {"BsmBI"}


def test_a_fragment_out_of_frame_is_caught(judge, blocks):
    broken = _broken(blocks["N"][0], INSIDE_CODING, "", cut=1)
    verdict = judge(blocks=_swap(blocks, "N", 0, broken))
    assert verdict.status == "fail"
    failed = verdict["cargo frame"]
    assert failed.status == "fail"
    assert failed.check.value == 2
    assert "a cargo another part follows" in failed.check.detail


def test_a_capping_block_one_base_short_is_caught(judge, blocks):
    broken = _broken(blocks["C"][0], INSIDE_CODING, "", cut=1)
    verdict = judge(blocks=_swap(blocks, "C", 0, broken))
    assert verdict.status == "fail"
    failed = next(
        judged
        for judged in verdict.failures
        if judged.name == "cargo frame" and judged.where.startswith("the C")
    )
    assert failed.check.value == 0
    assert "the block that ends the chain" in failed.check.detail


def test_a_stop_codon_at_the_barcodes_frame_offset_is_caught(judge, barcodes):
    verdict = judge(barcodes=_codes(barcodes, "N", 0, "TATAATTGTCT"))
    assert verdict.status == "fail"
    failed = verdict["barcode reading"]
    assert failed.status == "fail"
    assert "a stop, at phase 1" in failed.check.detail


def test_two_barcodes_inside_the_distance_rule_are_caught(judge, barcodes):
    near = barcodes["N"][0][:-1] + ("A" if barcodes["N"][0][-1] != "A" else "C")
    verdict = judge(barcodes=_codes(barcodes, "N", 1, near))
    assert verdict.status == "fail"
    failed = verdict["barcode spacing"]
    assert failed.status == "fail"
    assert failed.check.value == 1
    assert "under the 3 two parts of one list need" in failed.check.detail


def test_a_product_that_does_not_carry_the_barcodes_the_table_names_is_caught(
    judge, build, products
):
    bases = str(products[-1].sequence)
    at = bases.find(build.scheme.internal_stuffer_core) + len(build.scheme.internal_stuffer_core)
    broken = bases[:at] + "AAATTTGGGCC" + bases[at + build.barcode.length :]
    verdict = judge(
        products=[*products[:-1], SequenceRecord(broken, topology="circular", name="broken")]
    )
    assert verdict.status == "fail"
    failed = verdict["barcode block"]
    assert failed.status == "fail"
    assert "names no part of position C" in failed.check.detail


def test_a_destination_the_round_cannot_open_cleanly_is_caught(judge, destination):
    bases = str(destination.sequence)
    broken = bases[:100] + "GAAGAC" + bases[106:]
    verdict = judge(destination=SequenceRecord(broken, topology="circular", name="broken"))
    assert verdict.status == "fail"
    failed = verdict["destination opens"]
    assert failed.status == "fail"
    assert (
        "BbsI leaves 1 of 1 destination of round 1 opening uncut in the 2 places"
        in failed.check.detail
    )


def test_a_destination_that_cannot_receive_the_part_fails_the_ligation(judge, destination):
    """The scar overhang is moved off the destination, its recognition site left where it was.

    The cut count is still two, so `destination opens` passes and nothing else looks at the
    molecule that has to receive the part. The tube is what says so: the donor's digest is the
    external enzyme with the blunt chopper beside it, which leaves the cargo the only piece with
    overhangs at both ends, so a third end in the ligation can only be the destination's own.
    """
    scar = next(
        one for one in find_sites(destination, IGGA.internal) if one.overhang == IGGA.scar_overhang
    )
    at = min(scar.top_cut, scar.bottom_cut)
    bases = str(destination.sequence)
    moved = bases[:at] + "GGTT" + bases[at + len(IGGA.scar_overhang) :]
    broken = SequenceRecord(moved, topology="circular", name="moved scar")
    verdict = judge(destination=broken)

    assert len(find_sites(broken, IGGA.internal)) == 2
    assert verdict["destination opens"].status == "pass"
    failed = verdict["ends distinguishable"]
    assert failed.status == "fail"
    assert "AGGA, GGTT, TTCC" in failed.check.detail


# The DMX vector, which the validating experiment amplifies a well of.


def test_a_destination_carrying_only_the_rounds_own_blunt_site_is_taken(build):
    """The geometry a round opens on: BbsI either side of the stuffer, SrfI in its core.

    The donor's chopper is the donor's. A lab's own destination may carry none, and the round
    still runs, because BsaI and PmeI act on the part in the part's own tube.
    """
    vector = _round_destination()

    assert len(find_sites(vector, IGGA.blunt_for_the_destination)) == 1
    assert not find_sites(vector, (get_enzyme("PmeI"),))
    (judged,) = check_dmx_vector(vector, build=build)
    assert judged.status == "pass"


def test_the_blunt_site_a_destination_answers_for_is_the_one_in_the_piece_it_gives_up(build):
    """The stuffer core's own chopper is judged; the two the external stuffers carry are not.

    PmeI sits outboard of each releasing cut, for the tube that frees the finished cargo. No
    round cuts there, so the piece BbsI gives up is the window and SrfI is what fills it.
    """
    vector = _dmx_vector()
    bases = str(vector.sequence)
    (piece,) = [
        one
        for one in released(vector, (IGGA.internal,))
        if one.right_overhang == IGGA.scar_overhang
    ]
    (judged,) = check_dmx_vector(vector, build=build)

    assert judged.status == "pass"
    assert bases.count("GTTTAAAC") == 2
    assert judged.check.value == bases.count("GCCCGGGC") == 1
    assert span_text(piece.start, piece.end, len(vector)) in judged.check.detail


def test_a_blunt_site_outside_the_piece_a_round_gives_up_is_caught(build):
    """A chopper reading the backbone cuts what the round keeps, and what a well reads with it."""
    (judged,) = check_dmx_vector(_dmx_vector(broken="GCCCGGGC"), build=build)

    assert judged.status == "fail"
    assert "where the digest that opens it would cut what the round keeps" in judged.check.detail
    (finding,) = judged.findings
    assert isinstance(finding, CutSite)
    assert finding.enzyme.name == "SrfI"


def test_a_blunt_site_inside_a_primers_footprint_is_caught():
    """A chopper cutting where a primer binds leaves that well no product and no verdict.

    Asked of the entry vector, which is the molecule a read-back well holds and the one whose
    blunt sites a releasing cut and a primer's footprint bound.
    """
    vector = _entry_vector(broken="GTTTAAAC")
    bases = str(vector.sequence)
    reads = WELL_PRIMERS[0][10:]
    clear = bases.index(reads) + len(reads) + 1
    (judged,) = [one for one in check_entry_vector(vector) if one.name == "blunt sites"]
    assert judged.status == "fail"
    assert f"PmeI at {bases.index('GTTTAAAC') + 1} .." in judged.check.detail
    assert f"outside {clear} .." in judged.check.detail
    (finding,) = judged.findings
    assert isinstance(finding, CutSite)
    assert finding.enzyme.name == "PmeI"


def test_a_vector_a_primer_no_longer_reads_says_so_rather_than_passing():
    bases = str(_entry_vector().sequence).replace(WELL_PRIMERS[0], FILLER[: len(WELL_PRIMERS[0])])
    vector = SequenceRecord(bases, topology="circular", name="unread")
    (judged,) = [one for one in check_entry_vector(vector) if one.name == "blunt sites"]
    assert judged.status == "fail"
    assert "binds it in 0 places" in judged.check.detail


def test_a_backbone_neither_primer_reads_leaves_the_blunt_sites_unjudged_not_absent():
    """The check reports that it could not run, rather than dropping out of the verdict.

    A backbone neither primer reads gives nothing to bound a blunt site against, so there is no
    measurement to make -- but omitting the check let a vector with no promoter and no read-back
    report four passes out of four and nothing said the fifth principle had gone unasked.
    """
    bases = str(_entry_vector().sequence)
    for one in WELL_PRIMERS:
        for spelled in (one, reverse_complement(one)):
            bases = bases.replace(spelled, FILLER[: len(spelled)])
    vector = SequenceRecord(bases, topology="circular", name="unreadable")

    judgements = check_entry_vector(vector)
    (judged,) = [one for one in judgements if one.name == "blunt sites"]

    assert len(judgements) == 5
    assert judged.status is None
    assert "neither primer that reads a well binds" in judged.check.detail

    # The no-verdict row has to survive being grouped and ranked, which is where a status of
    # None meets the rest of the verdict. It carries through as itself, raises no failure, and
    # leaves the worst verdict among the other four alone.
    verdict = Verdict(judgements)
    summary = {one.name: one.status for one in verdict.summary}

    assert len(verdict.summary) == 5
    assert summary["blunt sites"] is None
    assert verdict.failures == ()
    assert verdict.status == "pass"


def test_an_entry_vector_is_judged_on_the_principles_and_a_destination_is_not_one(build):
    """What the method asks of entry stock, and the molecule the checks tell apart.

    A destination carries an internal stuffer where an entry vector carries the entry pair and
    the counter-selection, so the enzyme a cargo enters by reads nothing in it. One word for the
    two is what let a donor be read as a destination.
    """
    entry = _entry_vector()
    judged = check_entry_vector(entry)
    assert [one.name for one in judged] == [
        "entry cassette",
        "donor release",
        "barcode chain",
        "BbsI sites",
        "blunt sites",
    ]
    assert {one.status for one in judged} == {"pass"}

    refused = check_entry_vector(_dmx_vector(), where="the destination")
    (named,) = [one for one in refused if one.name == "entry cassette"]
    assert named.status == "fail"
    assert f"no cassette for {IGGA.entry.name} to excise" in named.check.detail


def test_entry_stock_reports_bbsi_on_both_strands_even_across_its_origin():
    bases = "TCTTC" + str(_entry_vector().sequence) + "GAAGACCAG"
    stock = SequenceRecord(bases, topology="circular", name="stock")

    (judged,) = [one for one in check_entry_vector(stock) if one.name == "BbsI sites"]

    assert judged.status == "fail"
    assert [one.span for one in judged.findings if isinstance(one, CutSite)] == [
        Segment(len(bases) - 9, len(bases) - 3),
        Segment(len(bases) - 1, len(bases) + 5),
    ]
    assert span_text(len(bases) - 1, len(bases) + 5, len(bases)) in judged.check.detail


def test_the_barcode_chain_is_judged_on_the_donor_and_not_on_what_a_round_opens(build):
    """Barcode ligation reads a well, and a well holds a loaded entry vector.

    The design the chain shuts its circle on is what the external enzyme frees from that
    molecule, so the entry vector is where this is asked. A destination releases its own stuffer
    on the same pair and would answer the question for a molecule the read-back never sees.
    """
    (chain,) = [one for one in check_entry_vector(_entry_vector()) if one.name == "barcode chain"]
    assert chain.status == "pass"
    assert (
        f"on {dmx.CHAIN[0]} and {dmx.CHAIN[-1]}, the pair the kit's barcode chain closes on"
        in chain.check.detail
    )
    assert "barcode chain" not in [one.name for one in check_dmx_vector(_dmx_vector(), build=build)]


def test_an_entry_vector_releasing_another_pair_marks_no_design(build):
    """A design entering on an inner chain overhang is one no barcode ligation can mark."""
    inner = dmx.CHAIN[1]
    stuffer = IGGA.external_stuffer_5
    bases = str(_entry_vector().sequence).replace(
        stuffer, stuffer[: -len(IGGA.entry_overhang)] + inner
    )
    vector = SequenceRecord(bases, topology="circular", name="off-chain")
    (chain,) = [one for one in check_entry_vector(vector) if one.name == "barcode chain"]
    assert chain.status == "fail"
    assert (
        f"on {inner} and {dmx.CHAIN[-1]}, where the kit's barcode chain closes on {dmx.CHAIN[0]}"
        in chain.check.detail
    )


def test_an_entry_vector_with_no_blunt_site_beside_a_releasing_cut_is_refused():
    """What keeps an escaped donor off the plate, now that nothing rests on a marker.

    The backbone a round discards is held together by nothing else: PmeI cuts it either side of
    the part, and a re-ligated PmeI junction spells the site again and is cut again.
    """
    bases = str(_entry_vector().sequence).replace("GTTTAAAC", "GTATAAAC")
    vector = SequenceRecord(bases, topology="circular", name="blunt-free")
    (blunt,) = [one for one in check_entry_vector(vector) if one.name == "blunt sites"]
    assert blunt.status == "fail"
    assert blunt.check.value == 0
    assert "no blunt site between a BsaI site and the primer that reads a well" in (
        blunt.check.detail
    )


def test_a_cargo_carrying_an_annealing_region_is_caught(judge, blocks, build):
    """A second priming site in a well leaves that well's read uncallable.

    Two findings, not one: the cargo rule reads a binding site, and the index PCR reads what the
    tube makes of it. Here they agree, because a site inside the cargo faces the backbone's own
    site on the far side of it and a second product does form.
    """
    broken = _broken(blocks["N"][0], INSIDE_CODING, WELL_PRIMERS[0])
    verdict = judge(blocks=_swap(blocks, "N", 0, broken))
    assert verdict.status == "fail"
    failed = verdict["well primers"]
    assert failed.status == "fail"
    assert "a second priming site" in failed.check.detail
    (finding,) = failed.findings
    assert isinstance(finding, Segment)
    assert "read-back products" not in {one.name for one in verdict.judgements}
    (product,) = [
        one
        for one in check_readback(
            {"broken N": SequenceRecord(broken, topology="circular", name="broken N")}, build=build
        )
        if one.where == "the index PCR of broken N"
    ]
    assert product.status == "fail"
    assert "also makes" in product.check.detail


def test_every_ap1_read_back_predicts_its_product_and_nothing_else(build, blocks, tmp_path):
    """The measurement behind the gate: it does not fire on the design it was given.

    Every one of the published example's blocks, as the molecule a read-back well holds, judged
    on all four reactions a design is read by. A gate that fires on correct work is evidence
    against the gate, and this one was shown not to before it was committed: ADR 0035.

    With no kit the barcode ligation route's three reads a design are NOT EVALUATED and name
    the input they lacked; the index PCR is judged either way, since the marks a lab buys are
    5' tails that move no binding site.
    """
    donors = {one.name: one for each in blocks.values() for one in each}
    assert len(donors) == 72
    bare = check_readback(donors, build=build)
    assert len(bare) == 72 * (1 + len(dmx.READBACK_PAIRS))
    indexed = [one for one in bare if one.where.startswith("the index PCR of")]
    unevaluated = [one for one in bare if "barcode-ligation read-back pair" in one.where]
    assert [one.status for one in indexed] == ["pass"] * 72
    assert {one.status for one in unevaluated} == {None}
    assert dmx.KIT_ENV in unevaluated[0].check.detail
    assert "the forward well primer with the reverse well primer" in indexed[0].check.detail
    assert "which reads across the design" in indexed[0].check.detail

    whole = check_readback(donors, build=build, kit=read_test_kit(tmp_path))
    assert [one.status for one in whole] == ["pass"] * 288


def test_a_design_spelling_a_read_back_primer_makes_a_second_barcoded_product(
    build, blocks, tmp_path
):
    """One region, two tubes, two answers: an amplicon where it faces a partner, and nothing else.

    The region is a barcode-ligation read-back primer's. On the barcoded molecule it faces that
    pair's own site across the design and a second product forms. In the index PCR of the same
    well neither primer reads it, so it is a site with nothing facing it and establishes
    nothing -- which is what tells a design merely carrying a region from one that amplifies.
    """
    held = read_test_kit(tmp_path)
    name = blocks["N"][0].name
    good = check_readback({name: blocks["N"][0]}, build=build, kit=held)
    assert {one.status for one in good} == {"pass"}
    broken = SequenceRecord(
        _broken(blocks["N"][0], INSIDE_CODING, dmx.READBACK_PAIRS[0][0][1]),
        topology="circular",
        name=name,
    )
    judged = check_readback({name: broken}, build=build, kit=held)
    first, rest = judged[0], judged[1:]
    assert first.where == f"the index PCR of {name}"
    assert first.status == "pass"
    assert [one.status for one in rest] == ["fail", "pass", "pass"]
    assert "also makes" in rest[0].check.detail


def test_a_destination_no_well_primer_reads_owes_the_rounds_geometry_too(judge):
    """A stand-in carrying a cassette and nothing else: no well read reaches it, and it is judged.

    The rule reads the piece the internal enzyme frees and no primer at all, so what a well read
    reaches bears on nothing it asks. The stand-in answers for the geometry, and one whose
    stuffer core nothing shreds fails.
    """
    bases = FILLER + IGGA.internal_stuffer + FILLER
    stand_in = SequenceRecord(bases, topology="circular", name="stand-in")
    chopperless = SequenceRecord(
        bases.replace("GCCCGGGC", "GCCCAGGC"), topology="circular", name="chopperless stand-in"
    )

    assert not [one for region in WELL_PRIMERS for one in find_binding_sites(region, stand_in)]
    judged = judge(destination=stand_in)
    assert [one.where for one in judged.judgements if one.name == "blunt sites"] == [
        "the DMX vector",
        "the DMX entry vector",
    ]
    assert judged["blunt sites"].status == "pass"

    broken = judge(destination=chopperless)
    assert broken.status == "fail"
    assert "nothing re-cuts the excised stuffer" in broken["blunt sites"].check.detail


def test_a_dmx_destination_is_judged_as_one_through_the_whole_build(judge):
    assert judge(destination=_dmx_vector())["blunt sites"].status == "pass"


def test_a_dmx_destination_whose_stuffer_nothing_shreds_fails_the_build(judge):
    """SrfI out of the stuffer core, the BbsI pair left: the round still opens it, and reseals."""
    verdict = judge(destination=_unshredded())
    assert verdict.status == "fail"
    failed = verdict["blunt sites"]
    assert failed.status == "fail"
    assert "nothing re-cuts the excised stuffer" in failed.check.detail


#: The enzyme that admits cargo to a working vector here, as #256 chose for pLVX.
CARGO = "PaqCI"


def _carrying(cassette: Cassette) -> SequenceRecord:
    """A circular plasmid of filler giving `cassette` up to its own enzyme."""
    return SequenceRecord(cassette.bases + FILLER, topology="circular", name="stand-in")


def _cassette(enzyme: Enzyme, payload: str, *, left: str = "", right: str = "") -> Cassette:
    """A piece `enzyme` frees, cutting out onto `left` at one end and `right` at the other."""
    reach = ("TA" * enzyme.top_cut)[: enzyme.top_cut - len(enzyme.site)]
    bases = (
        (left or IGGA.entry_overhang)
        + reach
        + reverse_complement(enzyme.site)
        + payload
        + enzyme.site
        + reach
        + (right or IGGA.scar_overhang)
    )
    return Cassette(bases, enzyme, (), "the digest this stand-in is cut in")


@pytest.fixture(scope="module")
def final():
    """The two molecules of a final assembly: a library to free cargo from, and a working vector."""
    library = _carrying(_cassette(IGGA.external, "ACGTTGCA" * 12))
    working = _carrying(_cassette(get_enzyme(CARGO), "ACGTTGCA" * 20))
    return library, working


def test_the_final_assembly_is_two_digests_and_a_ligation(build, final):
    library, working = final
    made = final_assembly_reactions(
        build, library=library, working=working, cargo=get_enzyme(CARGO)
    )
    judged = [one for reaction in made for one in check_reaction(reaction, build=build)]

    assert [one.kind for one in made] == ["digest", "digest", "ligation"]
    assert made[-1]["destination"].cutters == (get_enzyme(CARGO),)
    assert made[-1]["donor"].cutters == (IGGA.external, *choppers(IGGA)[1])
    assert [one.status for one in judged] == ["pass", "pass", "pass", None]
    assert "AGGA, TTCC" in judged[2].check.detail


def test_a_working_vector_opening_on_the_wrong_ends_fails_the_ligation(build, final):
    """The digest passes it: two cuts is two cuts. Only the ends it leaves say it is wrong."""
    library, _ = final
    askew = _carrying(_cassette(get_enzyme(CARGO), "ACGTTGCA" * 20, left="AAAA", right="TTTT"))
    made = final_assembly_reactions(build, library=library, working=askew, cargo=get_enzyme(CARGO))
    judged = [one for reaction in made for one in check_reaction(reaction, build=build)]

    assert [one.status for one in judged[:2]] == ["pass", "pass"]
    assert judged[2].status == "fail"
    assert "AAAA, AGGA, TTCC, TTTT" in judged[2].check.detail


def test_a_build_names_both_the_working_vector_and_its_enzyme_or_neither(judge, final):
    _, working = final
    with pytest.raises(ValueError, match="name both, or neither"):
        judge(working=working)


def test_a_pool_is_judged_with_the_batches_it_is_pulled_out_in_or_not_at_all(judge, build):
    """Blocks a lab already holds are amplified from nothing, so neither is given for them."""
    with pytest.raises(ValueError, match="name both, or neither"):
        judge(batches=(Batch(1, forward="OP107", outer="OP146", blocks=("N_JUN",)),))
    assert "unintended amplicons" not in {one.name for one in judge().checks}


def test_a_donor_held_in_a_circular_backbone_is_judged_on_its_cargo(judge, blocks):
    """Two pieces come off a circular donor, and the cloning scar says which one is the part.

    Every donor is one: the external stuffers are the entry vector's bases, so the backbone cut
    from around the cargo carries the same two overhangs the other way round. The donor swapped
    in is the same circle read from inside its cargo, so that cargo now ends past the record's
    length and every rule holding it is read round the origin.
    """
    turned = _turned(blocks["N"][0], _cargo_at(blocks["N"][0]) + 10)
    pieces = released(turned, IGGA.external)
    (cargo,) = [one for one in pieces if one.right_overhang == IGGA.cloning_scar]

    assert len(pieces) == 2
    assert cargo.end > len(turned)
    assert judge(blocks=_swap_record(blocks, "N", 0, turned)).status == "pass"


def test_a_releasing_site_in_the_backbone_a_round_throws_away_frees_the_cargo_anyway(judge, blocks):
    """A third releasing cut halves backbone the digest discards, and the cargo still comes whole.

    This is the parent DMX0001 as a lab holds it: its third BsaI site lies in AmpR, and the
    `ACCG` that cut leaves is neither overhang a part carries nor the reverse complement of
    either, so the two backbone halves rejoin each other and nothing else. A rule counting cuts,
    and one counting the ends in the ligation, each refuse this molecule.
    """
    donor = blocks["N"][0]
    one = str(donor.sequence)
    at = _cargo_at(donor) - 200
    stray = one[:at] + f"{IGGA.external.site}A{STRAY_OVERHANG}" + one[at + 11 :]
    broken = SequenceRecord(stray, topology="circular", name="three-cut donor")
    pieces = released(broken, IGGA.external)
    ends = {end for piece in pieces for end in (piece.left_overhang, piece.right_overhang)}

    assert len(find_sites(broken, IGGA.external)) == 3
    assert len(pieces) == 3
    assert sum(one.left_overhang == IGGA.entry_overhang for one in pieces) == 1
    assert ends == {IGGA.entry_overhang, IGGA.scar_overhang, STRAY_OVERHANG}
    assert judge(blocks=_swap_record(blocks, "N", 0, broken)).status == "pass"


def test_a_releasing_site_inside_the_cargo_leaves_no_piece_carrying_the_whole_design(judge, blocks):
    """The failure that matters: no fragment then bears both overhangs, so nothing is released.

    Barcode ligation shuts its circle on the design, and a design cut in two cannot shut it.
    `docs/research/cargo-site-freedom.md` measured the fragments.
    """
    broken = _broken(blocks["N"][0], INSIDE_CODING, IGGA.external.site)
    verdict = judge(blocks=_swap(blocks, "N", 0, broken))
    cut = SequenceRecord(broken, topology="circular")
    pieces = released(cut, IGGA.external)

    assert not [
        one
        for one in pieces
        if (one.left_overhang, one.right_overhang) == (IGGA.entry_overhang, IGGA.scar_overhang)
    ]
    failed = verdict["donor releases"]
    assert failed.status == "fail"
    assert (
        f"free no whole cargo from 1 of 24 donors of round 1 release, on "
        f"{IGGA.entry_overhang} and {IGGA.scar_overhang}" in failed.check.detail
    )


def _turned(donor, at):
    """Return that donor as the same circle read from `at`, which puts `at` at the origin."""
    bases = str(donor.sequence)
    return SequenceRecord(bases[at:] + bases[:at], topology="circular", name="turned donor")


def _swap_record(blocks, position, index, record):
    """Return the blocks with one of them replaced by a record as it stands."""
    changed = {name: list(found) for name, found in blocks.items()}
    changed[position][index] = record
    return changed
