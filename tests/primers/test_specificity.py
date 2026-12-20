"""What one pair makes across the templates of a tube: which products, and how sure.

The two things this answers that no other primer check does: a product is its template and both
its endpoints rather than its length, and a product needing a mismatch is predicted rather than
proven.
"""

from mbio.primers.specificity import Amplicon, check_specificity, pair_amplicons
from mbio.sequence import SequenceRecord, reverse_complement

from .sequences import MCS_FWD

#: Reads back along the top strand, 20 bases of it, and shares no 15-mer with `MCS_FWD`.
REV = "GCCTTGGAGAGGAGTTCTGC"

#: Lies between the two sites, spelling no site of either primer.
BETWEEN = "TTCGATCGATCGATCGATCA"


def amplified(spacer=BETWEEN, name="one"):
    """One template a pair amplifies end to end: the forward site, a gap, then the reverse site."""
    return SequenceRecord(MCS_FWD + spacer + reverse_complement(REV), name=name)


def test_an_unintended_product_the_length_of_the_intended_one_is_still_unintended():
    """A second pair of sites further along makes a product of exactly the intended length.

    Identity is the template and both endpoints, so the 60 bp at 70 is a different product from
    the 60 bp at 0, and only the one the tube is for is intended.
    """
    doubled = SequenceRecord(
        MCS_FWD
        + BETWEEN
        + reverse_complement(REV)
        + "ACGTACGTAC"
        + MCS_FWD
        + BETWEEN
        + reverse_complement(REV),
        name="one",
    )
    found = check_specificity(MCS_FWD, REV, [doubled], [Amplicon("one", 0, 60)])
    assert found.missing == ()
    assert [(one.start, one.end, one.length) for one in found.proven] == [
        (0, 130, 130),
        (70, 130, 60),
    ]
    assert found.predicted == ()


def test_a_site_with_nothing_facing_it_finishes_no_product():
    """One template carrying the forward site alone: a primer that binds there amplifies nothing."""
    lone = SequenceRecord(BETWEEN + MCS_FWD + BETWEEN, name="two")
    assert pair_amplicons(MCS_FWD, REV, [lone]) == ()


def test_a_product_needing_a_mismatch_is_predicted_and_not_proven():
    """The same pair on a template whose reverse site mismatches one base, 10 in from its 3' end.

    Searched for perfect matches the template carries no site at all; allowed one mismatch it
    carries a product the thermodynamics make plausible, which is a prediction and not a proof.
    """
    tail = list(reverse_complement(REV))
    tail[9] = "A" if tail[9] != "A" else "C"
    near = SequenceRecord(MCS_FWD + BETWEEN + "".join(tail), name="two")
    wanted = [Amplicon("one", 0, 60)]
    strict = check_specificity(MCS_FWD, REV, [amplified(), near], wanted)
    assert (strict.proven, strict.predicted, strict.missing) == ((), (), ())
    loose = check_specificity(MCS_FWD, REV, [amplified(), near], wanted, mismatches=1)
    assert loose.proven == ()
    assert loose.missing == ()
    assert [(one.template, one.start, one.end, one.mismatches) for one in loose.predicted] == [
        ("two", 0, 60, (0, 1))
    ]
