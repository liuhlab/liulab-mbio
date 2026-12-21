"""The oligo pool's own rules, on blocks and primer sheets small enough to read.

`test_ap1_demo.py` keeps what the pool does at AP-1's scale; here is what each function decides
alone: which primer a block takes, what a sheet or a band may say, and what is refused.
"""

import random
from dataclasses import replace
from decimal import Decimal
from itertools import zip_longest
from pathlib import Path

import pytest

from mbio.bench.pools import PrimerSite, oligo_record
from mbio.enzymes import get_enzyme
from mbio.overhangs import MIN_DISTANCE
from mbio.primers.placement import find_binding_sites
from mbio.primers.specificity import pair_amplicons
from mbio.sequence import Segment, SequenceRecord, reverse_complement
from mbio.sites import find_sites
from synbio.igga.cargo import (
    PRIMER_LENGTH,
    cargo_record,
    design_pool,
    read_bands,
    read_primers,
)
from synbio.igga.gate import check_pool
from synbio.igga.method import IGGA, ORTHOGONAL_SPLIT, SYNTHESIS_ENZYME
from synbio.igga.parts import Part
from synbio.igga.project import Build

INNER, FORWARD, OUTER = (count for _, count in ORTHOGONAL_SPLIT)
TOTAL = INNER + FORWARD + OUTER

# An entry overhang that is not the scheme's, and that the split picks as an internal junction
# of the core below when nothing holds it out.
OTHER_ENTRY = "CAGG"


def bases(rng, length):
    """Draw a block with no T, so it spells no site of an enzyme the method reserves."""
    return "".join(rng.choice("ACG") for _ in range(length))


def block(name, sequence, index=0, head=IGGA.entry_overhang):
    """Wrap a core in the two overhangs a block is ordered between, which is what is split.

    `head` respells the entry overhang, so a block can enter on one that is not the scheme's.
    """
    return Part(
        name,
        "N",
        index=index,
        sequence=head + sequence + IGGA.cloning_scar,
        barcode="",
        protein="",
        coding=Segment(len(head), len(head) + len(sequence)),
    )


def sheet(tmp_path, rows, header="name\trole\tsequence"):
    path = tmp_path / "primers.tsv"
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


def entries(**spare):
    """Every primer of the set as ``(name, role)``, grouped by role and named in that order.

    A role named in `spare` is given that many primers more than the method allots it, and a
    negative count holds that many back.
    """
    found = []
    for role, count in ORTHOGONAL_SPLIT:
        for _ in range(count + spare.get(role.split()[0], 0)):
            found.append((f"p{len(found)}", role))
    return found


def woven(entries):
    """The same primers, the roles interleaved: what a sheet may list and an order sheet may not."""
    queues = {role: [one for one in entries if one[1] == role] for _, role in entries}
    return [one for row in zip_longest(*queues.values()) for one in row if one is not None]


def rows(entries):
    return [f"{name}\t{role}\t{'ACG' * 7}" for name, role in entries]


@pytest.fixture(scope="module")
def build():
    return Build(
        "tiny",
        positions=("N",),
        parts=Path("parts.fasta"),
        vector=Path("vector.dna"),
        entry_vector=Path("entry-vector.dna"),
        host="human",
        oligo_length=350,
        batch_size=2,
        completeness=0.99,
    )


@pytest.fixture(scope="module")
def primers():
    rng = random.Random(2)
    roles = [role for role, count in ORTHOGONAL_SPLIT for _ in range(count)]
    return tuple(
        PrimerSite(role, f"P{index}", bases(rng, PRIMER_LENGTH)) for index, role in enumerate(roles)
    )


@pytest.fixture(scope="module")
def parts():
    """A one-oligo block, a three-oligo block and a short one: three blocks, two batches."""
    rng = random.Random(2)
    return [
        block("a", bases(rng, 200), 0),
        block("b", bases(rng, 600), 1),
        block("c", bases(rng, 90), 2),
    ]


@pytest.fixture(scope="module")
def pooled(parts, build, primers):
    return design_pool(parts, build, primers=primers)


def test_the_cargo_split_is_the_whole_block_the_vendor_is_given(parts):
    """What is synthesised runs from the overhang a part enters on to its cloning scar.

    The external stuffers are the DMX entry vector's, so a block is its cargo and nothing else
    and the split carries all of it.
    """
    one = parts[0]
    cargo = str(cargo_record(one).sequence)
    assert cargo.startswith(IGGA.entry_overhang)
    assert cargo.endswith(IGGA.scar_overhang)
    assert cargo == one.sequence


def test_a_block_becomes_one_named_oligo_a_fragment(pooled):
    assert [(one.name, one.source, one.fragment, one.fragments) for one in pooled.pool.oligos] == [
        ("a_f1", "a", 1, 1),
        ("b_f1", "b", 1, 3),
        ("b_f2", "b", 2, 3),
        ("b_f3", "b", 3, 3),
        ("c_f1", "c", 1, 1),
    ]
    assert [str(one.cargo.name) for one in pooled.splits] == ["a", "b", "c"]


def test_the_count_equals_the_floor_where_no_block_forces_one_more(pooled):
    assert pooled.floor == pooled.pool.count == 5
    assert pooled.over_floor == ()


def test_a_fragment_count_lund_measured_carries_its_share_and_an_unmeasured_one_carries_nothing(
    pooled,
):
    """Read as measured: three fragments is an anchor of Lund's curve, and one fragment is not."""
    assert set(pooled.against_lund()) == {(1, 2, None), (3, 1, 0.938)}


def test_a_batch_shares_its_outer_and_forward_primers_and_a_gene_its_own_inner(pooled):
    used = {one.source: one.primers for one in pooled.pool.oligos}
    assert used["a"] == ("P96", "P0", "P131")
    assert used["b"] == ("P96", "P1", "P131")
    assert used["c"] == ("P97", "P0", "P132")
    assert [one.name for one in pooled.pool.primers] == ["P96", "P0", "P131", "P1", "P97", "P132"]


def test_a_primer_feeds_one_pcr1_a_batch_and_one_pcr2_a_block(pooled):
    """What sizes a working well: a batch forward is in every reaction of its batch."""
    assert pooled.primer_reactions == {"P96": 3, "P131": 1, "P97": 2, "P132": 1, "P0": 2, "P1": 1}
    assert set(pooled.primer_reactions) == {one.name for one in pooled.pool.primers}


def test_no_internal_junction_spells_the_vector_s_two_overhangs(pooled, build):
    held = {build.scheme.entry_overhang, build.scheme.scar_overhang}
    for oligo in pooled.pool.oligos:
        assert not held & set(oligo.overhangs[1:-1])


def apart(one, other):
    """How many bases two overhangs differ in, counted against the nearer strand."""
    return min(
        sum(a != b for a, b in zip(one, partner, strict=True))
        for partner in (other, reverse_complement(other))
    )


def test_a_block_entering_on_an_overhang_that_is_not_the_scheme_s_holds_its_own_pair_out(
    build, primers
):
    """A block whose entry overhang is respelt still joins nothing to its own two ends."""
    head = OTHER_ENTRY
    one = block("own", bases(random.Random(2), 600), head=head)
    cargo = str(cargo_record(one).sequence)
    assert (cargo[: len(OTHER_ENTRY)], cargo[-len(IGGA.scar_overhang) :]) == (
        OTHER_ENTRY,
        IGGA.scar_overhang,
    )
    assert apart(OTHER_ENTRY, IGGA.entry_overhang) >= MIN_DISTANCE
    split = design_pool([one], build, primers=primers).splits[0]
    assert split.pieces == 3
    for overhang in split.overhangs:
        assert apart(overhang, OTHER_ENTRY) >= MIN_DISTANCE
        assert apart(overhang, IGGA.scar_overhang) >= MIN_DISTANCE


def filler_of(pool, oligo):
    """The padding one oligo carries, taken where `oligo_record` marks it."""
    record = oligo_record(oligo, layout=pool.layout, primers=pool.primers)
    [found] = [one for one in record.features if one.name == "filler"]
    return str(record.sequence)[found.segments[0].start : found.segments[0].end]


def test_the_filler_is_screened_against_every_enzyme_the_method_cuts_with(parts, build, primers):
    """Not only the cutter that frees the fragment from the amplicon.

    A site of any of the method's enzymes in the filler cuts the pool in whichever tube holds
    that enzyme. One draw spelling none proves nothing, so this reads a run of them: the filler
    is up to 190 bases drawn at random, and a site lands in a few per cent of them.
    """
    scheme = build.scheme
    held = (scheme.internal, scheme.external, *scheme.blunt)
    for seed in range(10):
        plan = design_pool(parts, build, primers=primers, seed=seed)
        for oligo in plan.pool.oligos:
            assert not find_sites(SequenceRecord(filler_of(plan.pool, oligo)), held)


def test_one_block_does_not_redraw_at_a_seed_what_its_neighbour_drew_at_the_next(build):
    """Each block's filler was seeded ``seed + index``, which two pairs reach the same way.

    So block ``i`` at seed ``s`` and block ``i - 1`` at seed ``s + 1`` walked one random
    stream, and a user changing the seed got the last draw shifted by a block rather than a
    fresh one. What the two blocks are given here is what makes the collision legible rather
    than what causes it: one cargo between them, and two gene primers of one GC content, so
    the draws are aimed alike and screened alike and only the key they are seeded from is
    left to tell them apart. Drawn blind, the pair came out the same 68 bases.
    """
    rng = random.Random(0)
    roles = [role for role, count in ORTHOGONAL_SPLIT for _ in range(count)]
    primers = tuple(
        PrimerSite(role, f"P{index}", bases(rng, PRIMER_LENGTH)) for index, role in enumerate(roles)
    )
    twins = [block(name, bases(random.Random(3), 200), index) for index, name in enumerate("ab")]
    here = design_pool(twins, build, primers=primers, seed=0)
    there = design_pool(twins, build, primers=primers, seed=1)
    assert filler_of(here.pool, here.pool.oligos[1]) != filler_of(there.pool, there.pool.oligos[0])


def test_the_same_seed_writes_the_same_oligos_and_another_draws_other_filler(
    parts, build, primers, pooled
):
    again = design_pool(parts, build, primers=primers)
    other = design_pool(parts, build, primers=primers, seed=5)
    assert [one.sequence for one in again.pool.oligos] == [
        one.sequence for one in pooled.pool.oligos
    ]
    assert other.pool.oligos[0].sequence != pooled.pool.oligos[0].sequence


def test_the_bill_line_carries_its_key_and_the_headroom_of_the_bands_it_is_given(
    parts, build, primers, pooled
):
    assert pooled.item.headroom == ()
    banded = design_pool(
        parts,
        build,
        primers=primers,
        bands=read_bands({"count": ["1-4", "5-"], "length": ["301-350"]}),
        key="vendor-pool",
    )
    assert banded.item.key == "vendor-pool"
    assert {(one.quantity, one.band.low) for one in banded.item.headroom} == {
        ("count", 5),
        ("length", 301),
    }


def test_a_block_that_spells_no_legal_overhang_set_is_refused_and_says_so(build, primers):
    with pytest.raises(ValueError, match=r"block 'flat'.*no legal overhang set exists"):
        design_pool([block("flat", "A" * 600)], build, primers=primers)


def test_a_primer_set_short_of_the_allotment_is_refused_and_says_what_it_allots(
    parts, build, primers
):
    with pytest.raises(ValueError, match=rf"allots {TOTAL} primers .* {TOTAL - 1} were given"):
        design_pool(parts, build, primers=primers[:-1])


def test_an_empty_block_is_refused_by_name(parts, build, primers):
    hollow = Part("hollow", "N", index=3, sequence="", barcode="", protein="", coding=Segment(0, 1))
    with pytest.raises(ValueError, match="block 'hollow' is empty"):
        design_pool([*parts, hollow], build, primers=primers)


def test_a_block_carrying_the_synthesis_site_names_the_block_and_the_offset(build, primers):
    """A hand-built block spelling BsmBI on its bottom strand: the split refuses it."""
    carrier = block("carrier", bases(random.Random(3), 97) + "GAGACG" + bases(random.Random(4), 97))
    with pytest.raises(ValueError, match=r"block 'carrier'.*BsmBI site\(s\), the first at 101 "):
        design_pool([carrier], build, primers=primers, seed=7)


def test_a_batch_wider_than_the_plate_of_inner_primers_is_refused(parts, build, primers):
    wide = replace(build, batch_size=INNER + 1)
    with pytest.raises(ValueError, match=rf"batch_size is {INNER + 1}.*{INNER} .*one plate"):
        design_pool(parts, wide, primers=primers)


def test_a_sheet_gives_every_primer_the_role_it_states(tmp_path):
    found = read_primers(sheet(tmp_path, rows(entries())))
    assert [one.name for one in found] == [f"p{index}" for index in range(TOTAL)]
    roles = [one.role for one in found]
    assert [roles.count(role) for role, _ in ORTHOGONAL_SPLIT] == [INNER, FORWARD, OUTER]
    assert roles == sorted(roles, key=[role for role, _ in ORTHOGONAL_SPLIT].index)


def test_the_roles_may_interleave_and_a_role_is_read_in_the_order_the_sheet_lists_it(tmp_path):
    """The same set, woven: the primers come back grouped, each role in its own sheet order.

    Which rows carry a role is the sheet's to say; the order inside one is the plate seating.
    """
    woven_sheet = read_primers(sheet(tmp_path, rows(woven(entries()))))
    assert woven_sheet == read_primers(sheet(tmp_path, rows(entries())))


def test_a_sheet_may_carry_a_byte_order_mark_and_blank_rows(tmp_path):
    path = sheet(tmp_path, ["", *rows(entries())])
    path.write_text("﻿" + path.read_text(encoding="utf-8"), encoding="utf-8")
    assert len(read_primers(path)) == TOTAL


@pytest.mark.parametrize("header", ["sequence\trole\tname", "name\tsequence", "name"])
def test_a_sheet_without_the_name_role_and_sequence_columns_is_not_a_primer_sheet(tmp_path, header):
    with pytest.raises(ValueError, match="is not a primer sheet"):
        read_primers(sheet(tmp_path, rows(entries()), header=header))


def test_an_empty_file_is_not_a_primer_sheet(tmp_path):
    path = tmp_path / "empty.tsv"
    path.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="is not a primer sheet"):
        read_primers(path)


def test_a_primer_with_no_sequence_is_named_by_its_line(tmp_path):
    with pytest.raises(ValueError, match=r"line 3 .* no sequence"):
        read_primers(sheet(tmp_path, ["p0\tP1 batch forward\tACGT", "p1\tP1 batch forward\t"]))


def test_a_row_naming_no_role_of_this_method_is_named_by_its_line(tmp_path):
    with pytest.raises(ValueError, match=r"line 2 .* the role 'P4 batch inner'"):
        read_primers(sheet(tmp_path, ["p0\tP4 batch inner\tACGT", *rows(entries())]))


def test_a_role_short_of_its_allotment_says_how_many_it_holds(tmp_path):
    role, allotted = ORTHOGONAL_SPLIT[0]
    with pytest.raises(ValueError, match=rf"holds {allotted - 1} '{role}' primers"):
        read_primers(sheet(tmp_path, rows(entries(P2=-1))))


def test_a_role_given_more_than_its_allotment_is_refused_rather_than_cut_to_it(tmp_path):
    """The spare primers are dropped silently nowhere: a wrong plate is ordered off that."""
    role, allotted = ORTHOGONAL_SPLIT[1]
    with pytest.raises(ValueError, match=rf"holds {allotted + 2} '{role}' primers and this "):
        read_primers(sheet(tmp_path, rows(entries(P1=2))))


def test_a_band_with_no_top_is_open_and_a_stated_one_holds_both_ends():
    bands = read_bands({"count": ["1-96", "97-"], "length": ["301-350"]})
    assert [one.high for one in bands["count"]] == [Decimal(96), None]
    assert bands["count"][1].holds(Decimal(10_000))
    assert bands["length"][0].holds(Decimal(301))
    assert not bands["length"][0].holds(Decimal(351))


def test_nothing_stated_reads_no_bands():
    assert read_bands({}) == {}


def test_a_quantity_the_pool_is_not_banded_by_is_refused():
    with pytest.raises(ValueError, match="not by 'price'"):
        read_bands({"price": ["1-2"]})


@pytest.mark.parametrize("written", ["350", "-350"])
def test_a_band_not_written_low_dash_high_is_refused(written):
    with pytest.raises(ValueError, match="not written 'low-high'"):
        read_bands({"length": [written]})


#: What the doctored blocks below are drawn from. Not the seed the primer set is drawn from:
#: that one hands the first block the first primer of the set, which is a second site nobody laid.
CLEAN_SEED = 3


def doctored(build, primers, inserts, length=200, count=2):
    """Return a pool of `count` blocks whose first block's core carries `inserts`.

    Each insert is a sequence and the offset into the core it is written at, which is how a
    primer site is laid inside a block that has no business carrying one. The rest of the core
    is drawn clean, so the only site a block carries is the one a test put there.
    """
    rng = random.Random(CLEAN_SEED)
    core = list(bases(rng, length))
    for sequence, offset in inserts:
        core[offset : offset + len(sequence)] = list(sequence)
    parts = [block("a", "".join(core), 0)]
    parts += [block(name, bases(rng, length), index) for index, name in enumerate("bc"[:count], 1)]
    return design_pool(parts, build, primers=primers)


#: Where a primer site laid at the first base of a block's core lands in that block's oligo: the
#: forward primer, the synthesis site and its spacer, then the entry overhang the cargo opens on.
CORE_AT = PRIMER_LENGTH + len(get_enzyme(SYNTHESIS_ENZYME).site) + 1 + len(IGGA.entry_overhang)


@pytest.fixture(scope="module")
def inner_on_another_block(build, primers):
    """Block a carrying the reverse complement of block b's inner primer, 67 bases in.

    The two blocks share one batch, so b's PCR2 pair -- the batch forward primer and b's own
    inner primer -- reads a's oligo as well as its own, and the product it makes there is the
    one #689 reports.
    """
    inner = reverse_complement(primers[1].sequence)
    return doctored(build, primers, [(inner, 67 - CORE_AT - len(inner))])


def test_a_pcr2_pair_amplifying_another_block_of_its_batch_fails_with_the_product_it_makes(
    inner_on_another_block,
):
    """The known reproduction: one block carries another's inner primer, so PCR2 is not specific.

    `design_pool` writes the pool, because nothing about one oligo is wrong; what is wrong is
    which templates one pair reads, which only the tube shows.
    """
    pooled = inner_on_another_block
    judged = check_pool(pooled.pool, pooled.batches)
    failed = [one for one in judged if one.status == "fail"]
    assert [(one.where, one.name, one.check.value) for one in failed] == [
        ("PCR2 of block b in batch 1", "unintended amplicons", 1)
    ]
    assert "a_f1" in failed[0].check.detail
    assert "1 .. 67" in failed[0].check.detail
    assert failed[0].findings == (Segment(0, 67),)


def test_a_pcr1_pair_reading_a_block_of_another_batch_fails_and_names_that_batch(build, primers):
    """Block a, of the first batch, carrying the second batch's own pair facing each other.

    PCR1 runs on the whole ordered pool, so a batch's pair meets every other batch's oligos and
    a block that spells both of them is amplified in the wrong tube.
    """
    forward = primers[INNER + 1].sequence
    outer = reverse_complement(primers[INNER + FORWARD + 1].sequence)
    pooled = doctored(build, primers, [(forward, 30), (outer, 80)], count=3)
    judged = check_pool(pooled.pool, pooled.batches)
    failed = [one for one in judged if one.status == "fail"]
    assert [(one.where, one.name, one.check.value) for one in failed] == [
        ("PCR1 of batch 2", "unintended amplicons", 1)
    ]
    assert "70 bp on a_f1 at 62 .. 131" in failed[0].check.detail


@pytest.fixture(scope="module")
def forward_on_another_batch(build, primers):
    """Block a carrying the second batch's forward primer and nothing facing it.

    Block c sits in that second batch and takes the same inner primer as block a, which is what
    the method does with 96 inner primers and more blocks than that: it reuses them, one plate of
    PCR2 at a time.
    """
    return doctored(build, primers, [(primers[INNER + 1].sequence, 30)], count=3)


def test_an_inner_primer_reused_in_another_batch_reads_only_the_batch_it_is_poured_into(
    forward_on_another_batch, primers
):
    """The pair of block c's PCR2 would amplify block a, and block a is in another tube.

    An isolated binding site is no amplicon either: the second batch's forward primer binds
    block a's oligo, and PCR1 of that batch finds nothing there, because no site of its pair
    faces it.
    """
    pooled = forward_on_another_batch
    first, second = (one.sequence for one in pooled.pool.oligos if one.source in "ac")
    assert {one.source: one.primers[1] for one in pooled.pool.oligos}["c"] == primers[0].name
    would = pair_amplicons(
        primers[INNER + 1].sequence,
        primers[0].sequence,
        [SequenceRecord(first, name="a_f1")],
    )
    assert [(one.template, one.length) for one in would] == [("a_f1", 269)]
    assert len(find_binding_sites(primers[INNER + 1].sequence, SequenceRecord(second))) == 1
    assert {one.status for one in check_pool(pooled.pool, pooled.batches)} == {"pass"}


def test_a_pcr2_pair_that_finishes_nothing_on_its_own_block_fails_by_name(build, primers):
    """An oligo whose inner primer site is gone: the tube is there to amplify it and cannot.

    Nothing `design_pool` writes looks like this, so the oligo is broken by hand, as every other
    deliberate break in this suite is.
    """
    clean = doctored(build, primers, [])
    oligo = clean.pool.oligos[0]
    tail = sum(len(one) for one in clean.pool.primers if one.name in oligo.primers[2:])
    broken = oligo.sequence[: -tail - PRIMER_LENGTH] + "A" * PRIMER_LENGTH + oligo.sequence[-tail:]
    pool = replace(clean.pool, oligos=(replace(oligo, sequence=broken), *clean.pool.oligos[1:]))
    failed = [one for one in check_pool(pool, clean.batches) if one.status == "fail"]
    assert [(one.where, one.name, one.check.value) for one in failed] == [
        ("PCR2 of block a in batch 1", "intended amplicons", 0)
    ]
    assert "a_f1" in failed[0].check.detail
    assert failed[0].findings == (Segment(0, len(broken) - tail),)


def test_a_near_match_on_another_block_warns_and_is_found_only_where_it_is_asked_for(
    build, primers
):
    """The same plant as the known reproduction, one base out: a product the bases do not carry.

    The exact search proves nothing there, so the pool passes. Asked for a near match, the same
    tube reports the amplicon primer3 makes plausible, and it warns rather than fails: a
    predicted product is not a proven one
    (`docs/adr/0031-pool-specificity-by-amplicon.md`).
    """
    inner = reverse_complement(primers[1].sequence)
    at = len(inner) // 2
    off = inner[:at] + {"A": "C", "C": "A", "G": "T", "T": "G"}[inner[at]] + inner[at + 1 :]
    pooled = doctored(build, primers, [(off, 67 - CORE_AT - len(off))])

    assert {one.status for one in check_pool(pooled.pool, pooled.batches)} == {"pass"}

    loose = check_pool(pooled.pool, pooled.batches, mismatches=1)

    warned = [one for one in loose if one.status == "warn"]
    assert not [one for one in loose if one.status == "fail"]
    assert [(one.where, one.name) for one in warned] == [
        ("PCR2 of block b in batch 1", "unintended amplicons")
    ]
    assert "a_f1" in warned[0].check.detail
