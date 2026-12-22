"""Dressing a split cargo as an orderable oligo pool."""

import re
from decimal import Decimal

import pytest

from mbio.bench.pools import (
    GC_CEILING,
    MAX_HOMOPOLYMER,
    Oligo,
    OligoLayout,
    Pool,
    PrimerSite,
    build_oligo,
    gc_check,
    headroom,
    oligo_record,
    pad_bases,
    pool_item,
    pool_sheet,
    primer_inventory,
)
from mbio.bench.prices import Band
from mbio.sequence import Segment, SequenceRecord, Strand, gc_percent, reverse_complement
from mbio.sites import find_sites
from mbio.split import split_cargo

CARGO = SequenceRecord(
    "".join(
        "ACGTTGCAAGCTTCGAGGATCCTAGCATGCTAGGCCATTAACGGTTACGATCGATTACGCAT"[i % 62] for i in range(700)
    ),
    name="demo",
)
#: A cargo rich enough that an unbiased pad would leave the oligo at 68% GC, and lean enough
#: that a pad can still bring it to the ceiling. One fragment, so the pad is the whole balance.
RICH_CARGO = SequenceRecord(
    "CCCGTGGCCAGTGCCCGTAGCTCCTGGGCCGGGCCTGGGCGCCTCGCGAGTCGGCACGGGCCGCGATAGGGCTGCGGCTCGGGCTGCGCGCG"
    "ACACCTTCGGCCGCCTCGGTGCGGCGGAGCAGCCCGTCCGGCCCTCTGCCGCCTACTCCGTCGGCGCGGTGCGCGGCCCTCCCGACGGGCGC"
    "CACCCGACCCGTCCTGGGCGGCACAACTTCCAGTGG",
    name="rich",
)

#: Richer again, and 20 bases longer, so the pad it leaves cannot reach the ceiling at any
#: composition. What a pool carries when the cargo alone puts it over.
TOO_RICH_CARGO = SequenceRecord(
    "TCGTCGCGACTCCCTGGGCCCGCCTGCCTGCCGGCGATGCTCCCAGCGGGACCCGGCGACCGGCCGCTGCAGTCCGGTGGGCGGCGGGCCGC"
    "GGGCGCATCGCGTTCGACTGGGCCACGGCCATCCAGGCCGGGCGCCCGCGTCCCGGCCCGGCGTCGGACGGCGGTCCCGGGTCCGGGCGCTA"
    "CCGCTCAGGGCTGGGCGGCGCCGGGCCCGCCGGTCCGCCAGAGCGACGGGCCCGGC",
    name="too rich",
)

FORWARD = (PrimerSite("P1 batch forward", "OP1", "AAACACGTGGCAAACATTCC"),)
REVERSE = (
    PrimerSite("P2 gene reverse", "OP2", "AAACCGGAGCCATACAGTAC"),
    PrimerSite("P3 batch outer", "OP3", "AAAGCACTCTTAGGCCTCTG"),
)


@pytest.fixture
def pool():
    layout = OligoLayout(350, enzyme="BsmBI")
    split = split_cargo(CARGO, layout.cutter, budget=layout.budget)
    oligos = tuple(
        build_oligo(
            split,
            one,
            name=f"demo_f{one.index + 1}",
            source="demo",
            layout=layout,
            forward=FORWARD,
            reverse=REVERSE,
            avoid=["BsaI", "BbsI"],
        )
        for one in split.fragments
    )
    return Pool("demo", layout=layout, oligos=oligos, primers=(*FORWARD, *REVERSE))


def composed(*members: tuple[str, str]) -> Pool:
    """A pool of oligos written by hand, so each one's composition is the test's own literal."""
    return Pool(
        "demo",
        layout=OligoLayout(350, enzyme="BsmBI"),
        oligos=tuple(
            Oligo(
                name,
                bases,
                source="demo",
                fragment=1,
                fragments=1,
                span=Segment(0, len(bases)),
                cargo_length=len(bases),
                overhangs=("AAAA", "TTTT"),
                primers=(),
                pad=0,
            )
            for name, bases in members
        ),
    )


#: Three 20-mers counted by hand: 11, 12 and 14 of 20 bases are G or C.
MIXED = (("low", "GGCGGCGGCGGATATATATA"), ("mid", "GGCGGCGGCGGCATATATAT"))
RICH = ("rich", "GGCGGCGGCGGCGGATATAT")

#: Bases to pad against that end in no run, so the screen shuts no base out of the last
#: positions and a draw lands on the composition it was asked for.
NEUTRAL_TAIL = "ACGTTGCAAGCTTCGAGGAT"


def test_the_layout_leaves_the_span_the_split_is_budgeted_by():
    layout = OligoLayout(350, enzyme="BsmBI")
    assert layout.overhead == 74
    assert layout.budget.span == 276


def test_every_oligo_is_one_length_so_the_pool_sits_inside_the_uniformity_band(pool):
    assert {len(one) for one in pool.oligos} == {350}
    assert pool.spread == 0.0


def test_the_sheet_carries_each_oligo_s_whole_molecule_gc():
    rows = [line.split("\t") for line in pool_sheet(composed(*MIXED, RICH)).splitlines()]
    assert rows[0][-1] == "gc"
    assert [row[-1] for row in rows[1:]] == ["55.0", "60.0", "70.0"]


def test_a_pool_over_the_sourced_ceiling_warns_and_names_what_crosses_it():
    check = gc_check(composed(*MIXED, RICH))
    assert check.status == "warn"
    assert check.value == 70.0
    assert "rich" in check.detail
    assert "low" not in check.detail
    assert "Aird" in check.detail


def test_a_pool_inside_the_ceiling_passes_and_still_reports_its_spread():
    check = gc_check(composed(*MIXED))
    assert check.status == "pass"
    assert check.value == 60.0
    assert "55.0" in check.detail
    assert f"{GC_CEILING:g}" in check.detail


def test_an_oligo_carries_two_designed_cuts_and_no_other(pool):
    for one in pool.oligos:
        assert len(find_sites(SequenceRecord(one.sequence), "BsmBI")) == 2


def test_an_oligo_says_which_cargo_and_which_fragment_it_came_from(pool):
    assert [one.fragment for one in pool.oligos] == list(range(1, pool.count + 1))
    assert {one.source for one in pool.oligos} == {"demo"}
    assert all(one.fragments == pool.count for one in pool.oligos)
    rows = pool_sheet(pool).splitlines()
    assert rows[0].split("\t")[:4] == ["name", "sequence", "length", "source"]
    assert len(rows) == pool.count + 1


def test_the_inventory_names_every_primer_with_its_role_and_its_sequence(pool):
    rows = [line.split("\t") for line in primer_inventory(pool).splitlines()[1:]]
    assert [row[0] for row in rows] == ["OP1", "OP2", "OP3"]
    assert [row[1] for row in rows] == [one.role for one in (*FORWARD, *REVERSE)]
    assert [row[2] for row in rows] == [one.sequence for one in (*FORWARD, *REVERSE)]


def test_the_filler_spells_no_forbidden_site_in_the_context_it_sits_in():
    filler = pad_bases("GAGACG", "TTTTTTTT", 80, avoid=["BsaI", "BsmBI"], seed=3)
    whole = "GAGACG" + filler + "TTTTTTTT"
    assert len(filler) == 80
    assert not find_sites(SequenceRecord(whole[6:]), ["BsaI", "BsmBI"])


def test_the_filler_carries_no_homopolymer_run_longer_than_the_cap():
    """Every draw, not a lucky one: a uniform draw spells a run of six every few hundred bases."""
    tail = "ACGTTGCAAGCTTCGAGGAT"
    run = re.compile(r"(.)\1{" + str(MAX_HOMOPOLYMER) + "}")
    for seed in range(10):
        whole = "GAGACG" + pad_bases("GAGACG", tail, 190, avoid=["BsmBI"], seed=seed) + tail
        assert not run.search(whole)


def test_the_filler_is_the_same_bases_on_a_second_run():
    assert pad_bases("AAAA", "TTTT", 40, avoid=["BsaI"], seed=7) == pad_bases(
        "AAAA", "TTTT", 40, avoid=["BsaI"], seed=7
    )


def test_a_filler_asked_for_a_composition_draws_that_many_g_and_c():
    """A quarter of 40 bases is ten, which is the count whatever the seed."""
    for seed in range(5):
        filler = pad_bases("GAGACG", NEUTRAL_TAIL, 40, avoid=["BsaI"], gc_target=25.0, seed=seed)
        assert len(filler) == 40
        assert sum(base in "GC" for base in filler) == 10


def test_a_composition_the_screen_will_not_spell_is_an_aim_and_not_a_bound():
    """Forbidding consecutive A/T bases shuts the lean pair out whenever the previous base is A/T.

    The draw takes the other pair rather than failing, so it lands over the aim. Which is the
    whole of what a target promises: `gc_check` is the only reader of the finished figure.
    """
    drawn = [
        sum(
            base in "GC"
            for base in pad_bases(
                "GAGACG",
                NEUTRAL_TAIL,
                40,
                avoid_bases=("AA", "AT", "TA", "TT"),
                gc_target=25.0,
                seed=one,
            )
        )
        for one in range(5)
    ]
    assert min(drawn) >= 19
    assert max(drawn) < 40


def test_a_biased_filler_is_screened_and_capped_like_an_unbiased_one():
    """The lean draw is where the run cap bites hardest: two bases carry three quarters of it."""
    run = re.compile(r"(.)\1{" + str(MAX_HOMOPOLYMER) + "}")
    for seed in range(10):
        filler = pad_bases("GAGACG", NEUTRAL_TAIL, 190, avoid=["BsmBI"], gc_target=25.0, seed=seed)
        whole = "GAGACG" + filler + NEUTRAL_TAIL
        assert not run.search(whole)
        assert not find_sites(SequenceRecord(whole[6:]), ["BsmBI"])


def test_a_biased_filler_is_reproducible_from_its_seed_and_differs_on_another():
    def drawn(seed: int) -> str:
        return pad_bases("GAGACG", NEUTRAL_TAIL, 60, avoid=["BsaI"], gc_target=30.0, seed=seed)

    assert drawn(7) == drawn(7)
    assert drawn(7) != drawn(8)


def test_pad_bases_refuses_an_out_of_range_gc_target():
    for bad in (-1.0, 101.0):
        with pytest.raises(ValueError, match="between 0 and 100"):
            pad_bases("GAGACG", NEUTRAL_TAIL, 20, gc_target=bad)


def test_the_3_prime_flank_screens_only_the_boundary_and_not_every_filler_position():
    """A 3' flank starting with GTCTC forbids C (BsmBI) and G (BsaI) at the last base only.

    Screening every earlier position against `after` banned both G and C across the whole filler,
    turning a 178-base pad into pure A and T.
    """
    after = "GTCTCATGCTAGCCACGTAT"
    filler = pad_bases(
        "GAGACG", after, 178, avoid=["BsaI", "BsmBI", "BbsI", "PmeI", "SrfI"], seed=0
    )
    assert len(filler) == 178
    # The interior draws normally (~50% GC), while the final base still refuses C and G.
    assert 40.0 <= gc_percent(filler) <= 60.0
    assert filler[-1] not in "CG"
    whole = "GAGACG" + filler + after
    assert not find_sites(SequenceRecord(whole[6:]), ["BsaI", "BsmBI", "BbsI", "PmeI", "SrfI"])


def test_pad_bases_still_screens_a_motif_spanning_the_entire_short_filler_into_the_3_prime_flank():
    """At count=1 the single filler base meets both flanks at once."""
    # `GTTT` + base + `AAC` spells PmeI (GTTTAAAC) only if base == 'A',
    # and `C` + `GTCTC` / `G` + `GTCTC` spell BsmBI / BsaI.
    for seed in range(10):
        one = pad_bases("GTTTA", "ACGTCTC", 1, avoid=["PmeI"], seed=seed)
        assert one != "A"
        assert not find_sites(SequenceRecord("GTTTA" + one + "ACGTCTC"), ["PmeI"])


def padded(cargo: SequenceRecord) -> tuple[Oligo, str]:
    """One oligo built from the first fragment of `cargo`, and the filler it carries."""
    layout = OligoLayout(350, enzyme="BsmBI")
    split = split_cargo(cargo, layout.cutter, budget=layout.budget)
    oligo = build_oligo(
        split,
        split.fragments[0],
        name="demo_f1",
        source="demo",
        layout=layout,
        forward=FORWARD,
        reverse=REVERSE,
        avoid=["BsaI", "BbsI"],
    )
    record = oligo_record(oligo, layout=layout, primers=(*FORWARD, *REVERSE))
    [found] = [one for one in record.features if one.name == "filler"]
    place = found.segments[0]
    return oligo, str(record.sequence)[place.start : place.end]


def test_the_filler_cools_a_rich_cargo_to_the_ceiling_the_pool_is_read_against():
    """The target is the cargo's, not a figure of the filler's own: a leaner cargo is left be.

    The rich cargo here would carry a 71% oligo on an unbiased pad. The filler brings it to the
    ceiling and no lower, which is what makes this a target rather than the band ADR 0042
    refused.
    """
    oligo, filler = padded(RICH_CARGO)
    assert gc_percent(oligo.sequence) <= GC_CEILING
    assert gc_percent(filler) < 50


def test_a_cargo_the_ceiling_does_not_bind_on_draws_its_filler_unbiased():
    """Compensation only ever cools. Reaching 65% here would mean enriching the pad past half,
    and the clamp at an unbiased draw is what stops the mechanism heating a balanced molecule.
    """
    oligo, filler = padded(CARGO)
    assert gc_percent(oligo.sequence) < GC_CEILING
    # 20 of this cargo's 40 pad bases, which is half of them, counted off the oligo by hand.
    assert (len(filler), sum(base in "GC" for base in filler)) == (40, 20)


def test_a_cargo_too_rich_for_its_pad_draws_at_the_floor_and_raises_nothing():
    """No composition clears the ceiling here, so the draw stops at the floor rather than
    chasing it to nothing. The oligo is written, over the ceiling, for `gc_check` to report.
    """
    oligo, filler = padded(TOO_RICH_CARGO)
    assert gc_percent(oligo.sequence) > GC_CEILING
    # 9 of this cargo's 36 pad bases, which is the quarter the spacer floor spells, by hand.
    assert (len(filler), sum(base in "GC" for base in filler)) == (36, 9)


def test_a_quantity_at_the_top_of_its_band_says_it_has_no_slack():
    assert str(headroom("length", 350, [Band("length", Decimal(301), Decimal(350))])) == (
        "350 length, no slack above it at all"
    )
    assert headroom("length", 400, [Band("length", Decimal(301), Decimal(350))]) is None


def test_the_bill_line_carries_the_count_and_the_band_without_any_price(pool):
    item = pool_item(
        pool,
        key="oligo-pool",
        bands={"length": (Band("length", Decimal(301), Decimal(350)),)},
    )
    assert item.quantity == pool.count
    assert item.unit == "oligos"
    assert [str(one) for one in item.headroom] == ["350 length, no slack above it at all"]


def test_an_oligo_draws_as_a_record_with_every_primer_where_it_reads() -> None:
    """The three-primer figure is drawn over this: two nested pairs on one bar."""
    cargo = SequenceRecord("ATG" + "ACGTTGCA" * 8, name="block")
    layout = OligoLayout(160, enzyme="BsaI")
    sites = (
        PrimerSite("forward", "F1", "ACACGACGCTCTTCCGATCT"[:20]),
        PrimerSite("inner", "I1", "TGTGCTGCGAGAAGGCTAGA"),
        PrimerSite("outer", "O1", "GTGACTGGAGTTCAGACGTG"),
    )
    split = split_cargo(cargo, layout.cutter, budget=layout.budget)
    one = build_oligo(
        split,
        split.fragments[0],
        name="block_f1",
        source="block",
        layout=layout,
        forward=sites[:1],
        reverse=sites[1:],
    )

    record = oligo_record(one, layout=layout, primers=sites)

    assert record.sequence == one.sequence
    placed = {
        p.name: (p.binding_sites[0].start, p.binding_sites[0].end, p.binding_sites[0].strand)
        for p in record.primers
    }
    assert placed["F1"] == (0, 20, Strand.FORWARD)
    assert placed["I1"][2] is Strand.REVERSE
    assert placed["O1"][1] == len(one.sequence)
    # Each primer lies where the oligo spells it, forward or reverse-complemented.
    for name, (start, end, strand) in placed.items():
        spelt = next(s.sequence for s in sites if s.name == name)
        here = one.sequence[start:end]
        assert here == (spelt if strand is Strand.FORWARD else reverse_complement(spelt))
    [fragment] = [f for f in record.features if f.name.startswith("block fragment")]
    assert one.sequence[fragment.segments[0].start : fragment.segments[0].end].endswith(
        split.sequence(split.fragments[0])[-10:]
    )


def test_an_oligo_naming_a_primer_the_pool_does_not_carry_is_refused() -> None:
    cargo = SequenceRecord("ATG" + "ACGTTGCA" * 8, name="block")
    layout = OligoLayout(160, enzyme="BsaI")
    sites = (
        PrimerSite("forward", "F1", "ACACGACGCTCTTCCGATCT"),
        PrimerSite("inner", "I1", "TGTGCTGCGAGAAGGCTAGA"),
        PrimerSite("outer", "O1", "GTGACTGGAGTTCAGACGTG"),
    )
    split = split_cargo(cargo, layout.cutter, budget=layout.budget)
    one = build_oligo(
        split,
        split.fragments[0],
        name="block_f1",
        source="block",
        layout=layout,
        forward=sites[:1],
        reverse=sites[1:],
    )
    with pytest.raises(ValueError, match="which the pool does not carry"):
        oligo_record(one, layout=layout, primers=sites[:2])
