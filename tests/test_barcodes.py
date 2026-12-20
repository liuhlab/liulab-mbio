import dataclasses
import json
from itertools import combinations
from pathlib import Path

import pytest

from mbio.barcodes import (
    GC_BAND,
    MAX_HOMOPOLYMER,
    METRIC,
    MIN_DISTANCE,
    BarcodeRules,
    SpaceExhaustedError,
    check_barcodes,
    deletion_ambiguity,
    design_barcodes,
    separation,
)
from mbio.sequence import SequenceRecord
from mbio.sites import has_site

# The published scheme: an 11-base barcode joined to the one before it by a four-base cloning
# scar, so a barcode and its scar are five codons and the block stays in frame.
LENGTH = 11
SCAR = "AGCG"
FORBIDDEN = ["BsaI", "BbsI"]

# Measured below, not assumed: the published barcode begins one base into a codon.
PHASE = 1

RULES = BarcodeRules(LENGTH, scar=SCAR, forbidden=FORBIDDEN)

# Spells no BsmBI site on its own; the scar in front of it completes CGTCTC.
JUNCTION_SITE = "TCTCAAGT"

# CAC CAT TA|A: the stop is finished by the first base of the scar, not by the barcode.
JUNCTION_STOP = "CACCATTA"

# The reverse complement of the BsaI site, GGTCTC, inside the barcode itself.
REVERSE_SITE = "GAGACCAAGTT"

# GGGGG is at the cap on its own; the scar ahead of it ends in G, which makes six.
JUNCTION_RUN = "GGGGGATCTAC"

# TTTTT is at the cap and sits where the scar meets it, but the scar opens on A and leaves it.
CAPPED_RUN = "ACGATCTTTTT"

# What a mark that names one well is joined to on its 3' side and nothing on its 5' side: the
# reverse well primer, read off `synbio.igga.gate.WELL_PRIMERS` so this module keeps mbio's side
# of the import. It opens GCCCC, which is what the marks below complete a site with.
ANNEALING = "GCCCCAAGGGGTTATGCTAGTTATTGCTC"

# The enzymes the chain that reads such a mark cuts with.
CHAIN = ["BsaI", "BsmBI", "BbsI", "PmeI", "SrfI"]

# Marks that spell no site alone and spell one once joined to that region, each with the enzyme
# it hands a site to and how many bases past the mark that site reaches. Drawn by this module
# under rules that saw no junction: issue #704, measured over 1,920 marks in
# `docs/research/barcode-design-capacity.md`.
JUNCTION_MARKS = (("AGTGAGAC", "BsmBI", 1), ("TTTGGGAGAC", "BsmBI", 1), ("TCGCCCGG", "SrfI", 2))


def distance(one: str, other: str) -> int:
    """Count the mismatches, independently of the module under test."""
    return sum(a != b for a, b in zip(one, other, strict=True))


@pytest.fixture(scope="module")
def published(data_dir: Path) -> dict[str, list[str]]:
    """The three published part lists, keyed by the position each fills."""
    data = json.loads((data_dir / "ap1-barcodes.json").read_text(encoding="utf-8"))
    return data["part_lists"]


def test_a_set_is_the_size_and_the_length_that_was_asked_for() -> None:
    found = design_barcodes(24, RULES)
    assert len(found) == 24
    assert len(set(found)) == 24
    assert {len(one) for one in found} == {LENGTH}


def test_every_pair_within_a_part_list_stands_the_distance_apart() -> None:
    found = design_barcodes(12, RULES)
    pairs = list(combinations(found, 2))
    assert len(pairs) == 66
    assert min(distance(one, other) for one, other in pairs) >= MIN_DISTANCE


def test_no_barcode_carries_a_forbidden_site_in_either_orientation() -> None:
    for barcode in design_barcodes(12, RULES):
        # With the scar on either side, so a site spanning the junction would be found too.
        assert not has_site(SequenceRecord(SCAR + barcode + SCAR), FORBIDDEN)


def test_a_site_the_barcode_spells_backwards_is_found() -> None:
    assert has_site(SequenceRecord(REVERSE_SITE), "BsaI")
    (problem,) = check_barcodes([REVERSE_SITE], RULES)
    assert problem == f"{REVERSE_SITE} spells a BsaI site"


def test_a_site_only_the_cloning_scar_completes_is_found() -> None:
    rules = BarcodeRules(len(JUNCTION_SITE), scar=SCAR, forbidden=["BsmBI"])
    assert not has_site(SequenceRecord(JUNCTION_SITE), "BsmBI")
    (problem,) = check_barcodes([JUNCTION_SITE], rules)
    assert problem == (
        f"{JUNCTION_SITE} spells a BsmBI site across the junction with the cloning scar"
    )


def test_a_site_only_what_the_barcode_is_joined_to_on_one_side_completes_is_found() -> None:
    for mark, enzyme, past in JUNCTION_MARKS:
        free = BarcodeRules(len(mark), phase=None, forbidden=CHAIN)
        # Clean alone, and clean with a flank that stops short of the bases the site needs.
        assert check_barcodes([mark], free) == ()
        short = dataclasses.replace(free, flank=("", ANNEALING[: past - 1]))
        assert check_barcodes([mark], short) == ()
        joined = dataclasses.replace(free, flank=("", ANNEALING))
        assert check_barcodes([mark], joined) == (
            f"{mark} spells a {enzyme} site across the junction with the flanking sequence",
        )


def test_a_draw_that_is_given_the_flank_hands_back_no_mark_the_junction_spoils() -> None:
    rules = BarcodeRules(8, phase=None, flank=("", ANNEALING), forbidden=CHAIN)
    marks = design_barcodes(96, rules, seed=4)
    assert len(set(marks)) == 96
    for mark in marks:
        assert not has_site(SequenceRecord(mark + ANNEALING), CHAIN)


def test_a_site_lying_wholly_inside_the_flank_is_the_flank_s_and_refuses_no_barcode() -> None:
    # A flank is a stretch of someone else's molecule and can carry a site of its own. No barcode
    # put it there and none can take it away, so it refuses none.
    carrier = "CCGGTCTCAT"
    assert has_site(SequenceRecord(carrier), "BsaI")
    rules = BarcodeRules(8, phase=None, flank=(carrier, ""), forbidden=["BsaI", "BsmBI"])
    assert check_barcodes(["ACGTACGT"], rules) == ()
    # A site the barcode puts a base in is still found, on whichever side the flank sits.
    behind = BarcodeRules(len(JUNCTION_SITE), phase=None, flank=("AGCG", ""), forbidden=["BsmBI"])
    assert check_barcodes([JUNCTION_SITE], behind) == (
        f"{JUNCTION_SITE} spells a BsmBI site across the junction with the flanking sequence",
    )


def test_no_barcode_spells_a_stop_in_the_frame_the_construct_reads() -> None:
    for barcode in design_barcodes(12, RULES):
        codons = [(barcode + SCAR)[at : at + 3] for at in range(0, LENGTH + len(SCAR), 3)]
        assert not {"TAA", "TAG", "TGA"} & set(codons)


def test_a_stop_only_the_cloning_scar_completes_is_found() -> None:
    rules = BarcodeRules(len(JUNCTION_STOP), scar=SCAR)
    (problem,) = check_barcodes([JUNCTION_STOP], rules)
    assert problem == f"{JUNCTION_STOP} spells TAA, a stop, at phase 0"
    # Nothing translates it, so neither the frame rule nor the stop rule applies.
    assert check_barcodes([JUNCTION_STOP], BarcodeRules(len(JUNCTION_STOP), phase=None)) == ()


def test_the_indel_aware_metric_reads_its_paper_s_worked_example_as_two_edits() -> None:
    # Buschmann & Bystrykh 2013: CAGG and CGTC differ at three positions, but deleting the A and
    # substituting one base leaves CGT, which a read running on into a C spells as CGTC.
    rules = BarcodeRules(4, phase=None, max_homopolymer=None, metric="sequence-levenshtein")
    assert check_barcodes(["CAGG", "CGTC"], rules) == (
        "CAGG and CGTC stand 2 edits apart, under the 3 one part list needs",
    )
    assert check_barcodes(["CAGG", "CGTC"], dataclasses.replace(rules, metric="hamming")) == ()


def test_a_held_set_of_two_lengths_is_checked_wherever_the_metric_can_count_it() -> None:
    # A set someone brings may hold a barcode a base short of the rest. Its length is refused
    # either way; the indel-aware metric also names the pair no read tells apart, ACGT being what
    # a lost T leaves. A mismatch has no position to count that pair in, so Hamming says nothing.
    rules = BarcodeRules(5, phase=None, max_homopolymer=None)
    assert check_barcodes(["ACGTT", "ACGT"], rules) == (
        "ACGT is 4 bases, not the 5 asked for",
        "ACGTT and ACGT stand 0 edits apart, under the 3 one part list needs",
    )
    assert check_barcodes(["ACGTT", "ACGT"], dataclasses.replace(rules, metric="hamming")) == (
        "ACGT is 4 bases, not the 5 asked for",
    )


def test_a_four_base_indel_aware_code_is_the_size_its_paper_published() -> None:
    # Buschmann & Bystrykh 2013 publish a four-base code correcting one error, and it holds four
    # barcodes. This draw finds four others, and no fifth barcode exists to find.
    rules = BarcodeRules(4, phase=None, max_homopolymer=None)
    assert len(design_barcodes(4, rules)) == 4
    with pytest.raises(SpaceExhaustedError, match="every one of the 256"):
        design_barcodes(5, rules)


def test_one_deletion_can_leave_two_barcodes_reading_alike_and_the_share_is_counted() -> None:
    # Worked by hand: dropping the first base of ACGTT and the last of CGTTG both leave CGTT, so
    # one deletion of each is ambiguous, of the ten two five-base barcodes hold between them.
    assert deletion_ambiguity(["ACGTT", "CGTTG"]) == 0.2
    assert deletion_ambiguity(["ACGTT"]) == 0.0


def test_the_cost_of_each_metric_is_the_one_the_other_does_not_pay() -> None:
    # A Hamming set leaves deletions that read as another barcode; the indel-aware set does not.
    # It pays in space instead: at five bases it runs out where the Hamming rule still fills.
    short = BarcodeRules(5, phase=None, metric="hamming")
    indel = dataclasses.replace(short, metric="sequence-levenshtein")
    assert deletion_ambiguity(design_barcodes(24, short)) > 0
    assert deletion_ambiguity(design_barcodes(8, indel)) == 0
    with pytest.raises(SpaceExhaustedError, match="24 barcodes of 5 bases"):
        design_barcodes(24, indel)


def test_a_metric_that_is_neither_is_refused_naming_both() -> None:
    with pytest.raises(ValueError, match="'hamming' or 'sequence-levenshtein'"):
        BarcodeRules(LENGTH, scar=SCAR, metric="levenshtein")  # type: ignore[arg-type]


def test_a_barcode_and_scar_that_are_not_whole_codons_are_refused() -> None:
    with pytest.raises(ValueError, match="not a whole number of codons"):
        BarcodeRules(10, scar=SCAR)


def test_a_flank_that_describes_a_block_or_a_frame_as_well_is_refused() -> None:
    # A barcode is joined to a scar on both sides or to a flank on one; it is not both layouts.
    with pytest.raises(ValueError, match="not to both"):
        BarcodeRules(8, scar=SCAR, flank=("", ANNEALING), phase=None)
    # A flank is someone else's molecule, so no construct reads the barcode as codons through it.
    with pytest.raises(ValueError, match="a flank carries no reading frame"):
        BarcodeRules(9, flank=("", ANNEALING))
    with pytest.raises(ValueError, match="a flank needs definite bases"):
        BarcodeRules(8, flank=("", "NNNN"), phase=None)


def test_the_dials_default_to_a_homopolymer_cap_and_to_no_gc_band() -> None:
    assert (MIN_DISTANCE, MAX_HOMOPOLYMER, GC_BAND, METRIC) == (3, 5, None, "sequence-levenshtein")
    # A run over the cap is rejected by default, and turning the cap off accepts it.
    run = "AAAAAACGTCG"
    assert check_barcodes([run], RULES)[0].endswith("run of 6 A, over the cap of 5")
    assert check_barcodes([run], BarcodeRules(LENGTH, scar=SCAR, max_homopolymer=None)) == ()
    # No GC band by default, and a band is there to be turned on.
    lean = "AACAAATTAGT"
    assert check_barcodes([lean], RULES) == ()
    banded = BarcodeRules(LENGTH, scar=SCAR, gc_band=(0.4, 0.6))
    assert check_barcodes([lean], banded)[0].endswith("outside the band 40% to 60%")


def test_the_cap_reads_the_run_the_block_carries_through_the_barcode() -> None:
    # The block reads barcode-scar-barcode, so the scar either side is part of the run, and a
    # barcode legal alone is refused for what the junction makes of it.
    refusal = check_barcodes([JUNCTION_RUN], RULES)[0]
    assert refusal.endswith(
        "carries a run of 6 G across the junction with the cloning scar, over the cap of 5"
    )
    assert check_barcodes([JUNCTION_RUN], BarcodeRules(LENGTH, phase=None)) == ()
    # A run at the cap that the scar does not reach is still legal.
    assert check_barcodes([CAPPED_RUN], RULES) == ()
    # A run inside the scar alone is the scar's, and refuses no barcode.
    assert check_barcodes(["CGTCGTCGTCG"], BarcodeRules(LENGTH, scar="AAAAAA", phase=None)) == ()


def test_the_same_request_returns_the_same_set_and_another_seed_another() -> None:
    assert design_barcodes(8, RULES) == design_barcodes(8, RULES)
    assert design_barcodes(8, RULES) != design_barcodes(8, RULES, seed=1)


def test_the_draw_is_shuffled_and_not_a_walk_of_the_space_in_order() -> None:
    # A walk in order opens on a run of one base and stays poor in G and C; a seeded shuffle
    # spans the range. `docs/research/barcode-design.md` measures both.
    content = sorted(sum(base in "GC" for base in one) for one in design_barcodes(24, RULES))
    assert content[0] <= 4
    assert content[-1] >= 7


def test_a_set_bigger_than_the_space_is_refused_naming_the_rule_that_took_it() -> None:
    with pytest.raises(SpaceExhaustedError) as refusal:
        design_barcodes(40, BarcodeRules(3))
    said = str(refusal.value)
    assert "40 barcodes of 3 bases were asked for" in said
    assert "the distance rule (at least 3 edits within a part list) rejected" in said
    assert "the stop-codon rule rejected" in said


def test_the_published_set_holds_every_rule_this_module_designs_to(
    published: dict[str, list[str]],
) -> None:
    # The cap of 5 is the one default the published set does not meet, so it is turned off here
    # and measured on its own below.
    rules = BarcodeRules(LENGTH, scar=SCAR, phase=PHASE, forbidden=FORBIDDEN, max_homopolymer=None)
    for name, barcodes in published.items():
        assert len(barcodes) == 24, name
        # Under both metrics. The set was designed on mismatches alone, and it stands three edits
        # apart as well, so the indel-aware default rejects nothing that was published — and no
        # deletion of one of its barcodes reads as another.
        assert check_barcodes(barcodes, rules) == (), name
        assert check_barcodes(barcodes, dataclasses.replace(rules, metric="hamming")) == (), name
        assert deletion_ambiguity(barcodes) == 0.0, name


def test_the_published_part_lists_stand_further_apart_within_than_across(
    published: dict[str, list[str]],
) -> None:
    within = {
        name: min(distance(one, other) for one, other in combinations(barcodes, 2))
        for name, barcodes in published.items()
    }
    assert within == {"N": 3, "bZIP": 4, "C": 4}
    across = min(
        distance(one, other)
        for first, second in combinations(published, 2)
        for one in published[first]
        for other in published[second]
    )
    # Two, which is why the distance rule is held within a part list and not across the library.
    assert across == 2


def test_the_default_cap_rejects_one_published_barcode_and_the_inherited_band_would_reject_half(
    published: dict[str, list[str]],
) -> None:
    every = [one for barcodes in published.values() for one in barcodes]
    assert len(every) == 72
    # Distance is a part-list rule, and this measures the composition dials over all three, so
    # it is turned down to the one mismatch that only says the barcodes are distinct.
    capped = BarcodeRules(LENGTH, scar=SCAR, phase=PHASE, distance=1)
    assert [problem.split()[0] for problem in check_barcodes(every, capped)] == ["GCTTTTTTGGC"]
    # The 40-60% band the literature inherited would throw out more than half of a set that
    # worked, which is the measurement that keeps the band off by default.
    banded = BarcodeRules(
        LENGTH, scar=SCAR, phase=PHASE, distance=1, max_homopolymer=None, gc_band=(0.4, 0.6)
    )
    assert len(check_barcodes(every, banded)) == 37


def test_the_published_block_is_read_one_base_into_a_codon(
    published: dict[str, list[str]],
) -> None:
    # Nothing states which frame the block is read in, so it is measured here rather than
    # assumed: at phase 1 no published barcode spells a stop, and at either other phase many do.
    every = [one for barcodes in published.values() for one in barcodes]
    stops: dict[int, int] = {}
    for phase in (0, 1, 2):
        rules = BarcodeRules(LENGTH, scar=SCAR, phase=phase, max_homopolymer=None, distance=1)
        stops[phase] = sum("a stop" in problem for problem in check_barcodes(every, rules))
    assert stops == {0: 16, 1: 0, 2: 30}
    assert PHASE == 1


def test_a_barcode_read_in_two_frames_is_checked_in_both_and_told_which(
    published: dict[str, list[str]],
) -> None:
    # A construct can read one barcode in more than one frame: the published set is clean at
    # phase 1 and carries 16 stops at phase 0, measured above, and holding it to both frames
    # together finds those 16 and names the frame each falls in.
    every = [one for barcodes in published.values() for one in barcodes]
    both = BarcodeRules(LENGTH, scar=SCAR, phase=(0, 1), max_homopolymer=None, distance=1)
    stops = [problem for problem in check_barcodes(every, both) if "a stop" in problem]
    assert len(stops) == 16
    assert all("at phase 0" in problem for problem in stops)
    # And a set drawn under both frames spells no stop in either, read independently here.
    for barcode in design_barcodes(12, both):
        block = SCAR + barcode + SCAR
        for phase in (0, 1):
            opened = block[len(SCAR) - phase :]
            codons = [opened[at : at + 3] for at in range(0, LENGTH + len(SCAR), 3)]
            assert not {"TAA", "TAG", "TGA"} & set(codons), (barcode, phase)


def test_how_far_apart_a_set_stands_is_the_closest_pair_in_it() -> None:
    assert separation(["ACGTT", "ACGAA", "TTTTT"]) == 2
    assert separation(["ACGTT", "ACGAT"]) == 1


def test_a_designed_set_stands_at_least_as_far_apart_as_it_was_asked_to() -> None:
    designed = design_barcodes(40, RULES)
    assert separation(designed, metric=RULES.metric) >= RULES.distance


def test_a_set_stands_apart_by_the_metric_it_is_measured_with() -> None:
    # One deletion reads as the other, which Hamming counts as four mismatches and the
    # sequence-Levenshtein metric as the one edit a read would actually make.
    pair = ["ACGTT", "CGTTA"]
    assert separation(pair, metric="hamming") == 4
    assert separation(pair, metric="sequence-levenshtein") == 1


def test_a_set_with_no_pair_has_no_distance_to_measure() -> None:
    with pytest.raises(ValueError, match="two barcodes up"):
        separation(["ACGTT"])


def test_a_metric_nothing_counts_by_is_refused() -> None:
    with pytest.raises(ValueError, match="a metric is"):
        separation(["ACGTT", "TTTTT"], metric="guesswork")  # type: ignore[arg-type]
