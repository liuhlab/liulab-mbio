"""Which barcoding plate a design is picked onto, when a read groups its plates by piece count."""

from synbio.dmx.method import COMPRESSED_WELLS, Design, plate_groups


def test_designs_of_one_fragment_count_share_a_barcoding_plate():
    """One count is one plate's worth, and a count overrunning a plate takes a second."""
    same = tuple(Design(f"d{number}", 4) for number in range(10))
    assert plate_groups(same, by_fragments=True) == (same,)
    fits = COMPRESSED_WELLS // 4
    many = tuple(Design(f"d{number}", 4) for number in range(fits + 16))
    groups = plate_groups(many, by_fragments=True)
    assert [len(group) for group in groups] == [fits, 16]
    assert tuple(one for group in groups for one in group) == many


def test_designs_of_differing_fragment_counts_do_not_share_a_plate():
    """Each count takes plates of its own, lowest first; without the flag a plate takes any."""
    some = (Design("a", 7), Design("b", 2), Design("c", 7), Design("d", 2))
    groups = plate_groups(some, by_fragments=True)
    assert [[one.name for one in group] for group in groups] == [["b", "d"], ["a", "c"]]
    assert [len({one.fragments for one in group}) for group in groups] == [1, 1]
    assert plate_groups(some) == (some,)
