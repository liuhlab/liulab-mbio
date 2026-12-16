"""What the overhang standard chooses, what it charges the proteins, and what it refuses.

The method here is laid out from the shipped enzyme definitions, as `test_method.py` lays the
shipped one out, so nothing states an overhang that the DNA does not spell.
"""

import pytest

from mbio.codons import amino_acid
from mbio.enzymes import Enzyme, get_enzyme
from mbio.overhangs import refusal
from mbio.sequence import reverse_complement
from synbio.igga.method import Scheme
from synbio.igga.standard import design_standard, junction_residues

INTERNAL = "BsaI"
EXTERNAL = "BbsI"
CORE_CHOPPER = "SrfI"
FLANK_CHOPPER = "PmeI"

#: The overhang a part enters on, the cloning scar, and the positions a build fills. Every
#: position carries the method's own stuffers, so one entry overhang is stated.
ENTRY = "CTCC"
SCAR = "AGCG"
TWO = ("p1", "p2")

#: Two part lists whose members disagree about their junction: one ends in D and the other in K,
#: and no single codon spells both, so no overhang joins them without changing a residue.
FIRST = {"a": "MKTD", "b": "MKTK"}
SECOND = {"x": "MKTQ", "y": "WKTQ"}

#: Three N-domain endings the paper reports, and a following list far enough from E that the
#: junction's codon is cheapest charged to the N domain.
ENDINGS = {"ATF2": "MKTQED", "ATF4": "MKTQEK", "ATF6": "MKTQIA"}
FOLLOWING = {f"b{index}": "WQAAA" for index in range(5)}
LAST = {"c1": "MKTQ"}


def pad(length: int) -> str:
    """`length` bases spelling no site any of the method's enzymes reads."""
    return ("TA" * length)[:length]


def external_5(overhang: str, cutter: Enzyme, chopper: Enzyme) -> str:
    """A 5' external stuffer whose `cutter` cut leaves `overhang` as its last bases."""
    reach = pad(cutter.top_cut - len(cutter.site))
    return pad(3) + chopper.site + pad(3) + cutter.site + reach + overhang


def external_3(scar: str, cutter: Enzyme, chopper: Enzyme) -> str:
    """A 3' external stuffer whose `cutter` cut leaves `scar` as its first bases."""
    reach = pad(cutter.top_cut - len(cutter.site))
    return scar + reach + reverse_complement(cutter.site) + pad(3) + chopper.site + pad(3)


def core(cutter: Enzyme, chopper: Enzyme, scar: str = SCAR) -> str:
    """A shared internal stuffer core, carrying both of the cuts that open a stuffer.

    Each cut is placed from `cutter`'s own offsets: one cuts back into whatever prefix precedes
    the core, and one leaves `scar` as the stuffer's last bases. The filler length is what keeps
    the retained region a whole number of codons.
    """
    lead = cutter.bottom_cut - len(cutter.site) - cutter.overhang_length
    reach = cutter.top_cut - len(cutter.site)
    return (
        pad(lead)
        + reverse_complement(cutter.site)
        + pad(3)
        + chopper.site
        + pad(5)
        + cutter.site
        + pad(reach)
        + scar
    )


def scheme() -> Scheme:
    """A valid method, every position carrying its stuffers."""
    cutter, chopper = get_enzyme(EXTERNAL), get_enzyme(FLANK_CHOPPER)
    return Scheme(
        "test",
        internal_enzyme=INTERNAL,
        external_enzyme=EXTERNAL,
        blunt_enzymes=(CORE_CHOPPER, FLANK_CHOPPER),
        internal_stuffer_prefix=pad(2) + ENTRY,
        internal_stuffer_core=core(get_enzyme(INTERNAL), get_enzyme(CORE_CHOPPER)),
        external_stuffer_5=external_5(ENTRY, cutter, chopper),
        external_stuffer_3=external_3(SCAR, cutter, chopper),
        cloning_scar=SCAR,
    )


def retained_codons(made: Scheme, candidate: str) -> tuple[str, ...]:
    """The codons a first entry overhang's own bases fall in, in the stuffer the product retains.

    The terminal stuffer is never excised, so the product reads it in frame from its first base,
    and the prefix ends with the overhang admitting position one.
    """
    prefix = made.internal_stuffer_prefix
    head = prefix[: len(prefix) - len(candidate)]
    stuffer = head + candidate + made.internal_stuffer_core
    return tuple(
        stuffer[at : at + 3] for at in range((len(head) // 3) * 3, len(head) + len(candidate), 3)
    )


@pytest.fixture(scope="module")
def made():
    """A method laid out from the shipped enzyme definitions."""
    return scheme()


@pytest.fixture(scope="module")
def standard(made):
    """What the designer returns over the two part lists, with nothing pinned."""
    return design_standard(made, TWO, (FIRST, SECOND))


def test_the_standard_returns_one_overhang_a_position_and_the_method_s_scar(made, standard):
    assert len(standard.entry_overhangs) == len(TWO)
    assert standard.scar_overhang == made.cloning_scar
    assert len(standard.choices) == len(TWO) + 1


def test_every_chosen_overhang_holds_the_reused_rules(made, standard):
    chosen = (*standard.entry_overhangs, standard.scar_overhang)

    for index, overhang in enumerate(chosen):
        others = (*chosen[:index], *chosen[index + 1 :])
        assert (
            refusal(
                overhang,
                made.internal,
                taken=others,
                avoid=(made.external, *made.blunt),
            )
            is None
        )


def test_no_overhang_spells_a_stop_where_the_product_reads_through_it(standard):
    for overhang in standard.entry_overhangs:
        donated, _ = junction_residues(len(overhang))
        start = (3 - donated) % 3
        codons = [overhang[at : at + 3] for at in range(start, len(overhang), 3)]
        assert all(codon not in ("TAA", "TAG", "TGA") for codon in codons)


def test_the_published_terminal_changes_are_reproduced():
    """Every position pinned to one entry overhang, which is what a build now works to.

    `ENTRY` spells ``TCC`` as the junction's own codon and leaves ``C`` as the last base of the
    one before it, so each N domain ends in S and keeps whichever residue that base allows.
    """
    made = scheme()
    positions = ("N", "bZIP", "C")

    standard = design_standard(
        made, positions, (ENDINGS, FOLLOWING, LAST), pinned=dict.fromkeys(positions, ENTRY)
    )

    charged = {
        one.part: (one.wild_type, one.synthesised)
        for one in standard.termini
        if one.position == "N" and one.end == "3'"
    }
    assert charged == {
        "ATF2": ("ED", "DS"),
        "ATF4": ("EK", "DS"),
        "ATF6": ("IA", "IS"),
    }


def test_a_junction_no_overhang_spells_unchanged_is_reported(standard):
    assert "p2" in standard.forced
    assert standard.cost > 0
    assert {one.part for one in standard.changes}


def test_the_first_entry_overhang_spells_no_stop_in_the_retained_stuffer(made, standard):
    spelled = retained_codons(made, standard.entry_overhangs[0])

    assert spelled
    assert all(amino_acid(one) != "*" for one in spelled)


def test_a_pinned_overhang_spelling_a_retained_stop_is_refused(made):
    with pytest.raises(ValueError, match="stop"):
        design_standard(made, TWO, (FIRST, SECOND), pinned={"p1": "AGGA"})


def test_a_pinned_overhang_is_kept_and_charges_no_part_list_its_5_terminus(made):
    starts_with_s = {"a": "SKTD", "b": "SKTK"}

    pinned = design_standard(made, TWO, (starts_with_s, SECOND), pinned={"p1": "CTCC"})

    assert pinned.entry_overhangs[0] == "CTCC"
    assert not [one for one in pinned.termini if one.position == "p1" and one.end == "5'"]


def test_several_positions_pinned_to_one_overhang_settle_together(made):
    """Two pinned overhangs may be the same bases, because neither is a designed junction."""
    shared = design_standard(made, TWO, (FIRST, SECOND), pinned={"p1": ENTRY, "p2": ENTRY})

    assert shared.entry_overhangs == (ENTRY, ENTRY)
    assert shared.scar_overhang == SCAR


def test_a_designed_junction_cannot_take_a_pinned_overhang_or_a_near_duplicate(made):
    """What the narrowing leaves: a pinned overhang still binds every junction designed around it."""
    designed = design_standard(made, TWO, (FIRST, SECOND), pinned={"p1": ENTRY})

    assert designed.entry_overhangs[0] == ENTRY
    assert (
        refusal(
            designed.entry_overhangs[1],
            made.internal,
            reserved=(ENTRY,),
            avoid=(made.external, *made.blunt),
        )
        is None
    )


def test_the_standard_a_build_works_to_is_fixed_and_nothing_is_searched(made):
    """Every entry overhang pinned and the scar the method's own leaves no set to choose between.

    This is what the pinning is for: the designer prices the one reading each junction has and
    refuses no candidate on the way to it, so the standard is the method's rather than a search
    result. The cost model itself is pinned by
    `test_the_published_terminal_changes_are_reproduced`.
    """
    fixed = design_standard(made, TWO, (FIRST, SECOND), pinned=dict.fromkeys(TWO, ENTRY))

    assert [one.overhang for one in fixed.choices] == [ENTRY, ENTRY, SCAR]
    assert all(one.junction.overhang == one.overhang for one in fixed.choices)
    assert not [one for choice in fixed.choices for one in choice.rejected]


def test_a_pinned_overhang_is_held_to_every_rule(made):
    """Its one exception is another pinned overhang, which has a test of its own.

    A rule about the overhang alone still refuses it, and so does the caller's own reservation.
    """
    with pytest.raises(ValueError, match="palindrome"):
        design_standard(made, TWO, (FIRST, SECOND), pinned={"p1": "GGCC"})

    with pytest.raises(ValueError, match="reserved"):
        design_standard(made, TWO, (FIRST, SECOND), pinned={"p1": ENTRY}, reserved=[ENTRY])


def test_a_pinned_name_that_is_not_a_position_is_refused(made):
    with pytest.raises(ValueError, match="not positions of this build"):
        design_standard(made, TWO, (FIRST, SECOND), pinned={"nowhere": "AGGT"})


def test_part_lists_must_match_the_positions(made):
    with pytest.raises(ValueError, match="part list"):
        design_standard(made, TWO, (FIRST,))


def test_a_protein_shorter_than_a_junction_spells_is_refused(made):
    with pytest.raises(ValueError, match="amino acid"):
        design_standard(made, TWO, ({"tiny": "M"}, SECOND))


def test_the_rejection_trail_names_the_rule_that_refused_a_candidate(made, standard):
    wanted = standard.entry_overhangs[0]

    # A pinned junction settles first, so pinning the second position to what the first would
    # otherwise take leaves the first to refuse it. The method fixed that overhang, so the
    # trail says it is reserved rather than that it duplicates a junction free to move.
    again = design_standard(made, TWO, (FIRST, SECOND), pinned={"p2": wanted})
    trail = [one for choice in again.choices for one in choice.rejected]

    assert ("reserved", wanted) in {(one.rule, one.overhang) for one in trail}
    assert all(one.detail for one in trail)


def test_an_overhang_the_caller_reserves_is_held_out_and_refused_as_reserved(made, standard):
    wanted = standard.entry_overhangs[0]

    held = design_standard(made, TWO, (FIRST, SECOND), reserved=[wanted])
    refused = refusal(wanted, made.internal, reserved=[wanted])

    assert wanted not in (*held.entry_overhangs, held.scar_overhang)
    assert refused is not None
    assert refused.rule == "reserved"
