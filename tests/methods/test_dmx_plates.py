"""Which barcoding plate a design is picked onto, and what every plate of a read holds.

One decision — whether the read groups its plates by piece count — settles the picked plates, the
barcoding plates and what each of those pools, so all three are asserted together here.
"""

import pytest

from synbio.dmx.method import (
    COMPRESSED_WELLS,
    ROUTE_INDEX_PCR,
    ROUTE_LIGATION,
    Design,
    Route,
    Validation,
    plate_groups,
)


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


#: One read's designs: five built from two pieces and three from seven, so grouping them by piece
#: count fills plates differently from filling them in the order the designs were given.
DESIGNS = (
    *(Design(f"a{number}", 2) for number in range(5)),
    *(Design(f"b{number}", 7) for number in range(3)),
)

#: Colonies a design, chosen so a group fills one picked plate and part of a second.
COLONIES = 96


def read(route: Route, *, by_fragments: bool) -> Validation:
    """One validation of `DESIGNS` on this route, picked `COLONIES` a design."""
    return Validation(route, DESIGNS, floor=2, colonies=COLONIES, by_fragments=by_fragments)


def test_a_read_that_groups_nothing_fills_its_plates_in_the_order_the_designs_were_given():
    one = read(ROUTE_LIGATION, by_fragments=False)

    assert not one.grouped
    assert [plate.name for plate in one.picked] == ["picked 1", "picked 2"]
    assert [len(plate.labels) for plate in one.picked] == [384, 384]
    assert one.pooled == (2,)
    assert [plate.note for plate in one.compressed] == ["4 picked plates to one"]
    assert [move.title for move in one.compressions] == ["Compress 2 picked plates into lysate 1"]
    assert [sorted(move.plates) for move in one.compressions] == [
        ["lysate 1", "picked 1", "picked 2"]
    ]


def test_a_read_grouped_by_piece_count_gives_each_count_its_own_plates():
    one = read(ROUTE_LIGATION, by_fragments=True)

    assert one.grouped
    assert [len(plate.labels) for plate in one.picked] == [384, 96, 288]
    assert one.pooled == (2, 1)
    assert [plate.note for plate in one.compressed] == [
        "designs in 2 fragments; up to 4 picked plates to one",
        "designs in 7 fragments; up to 4 picked plates to one",
    ]
    assert [move.title for move in one.compressions] == [
        "Compress 2 picked plates into lysate 1",
        "Compress 1 picked plates into lysate 2",
    ]
    assert [sorted(move.plates) for move in one.compressions] == [
        ["lysate 1", "picked 1", "picked 2"],
        ["lysate 2", "picked 3"],
    ]


@pytest.mark.parametrize("by_fragments", [False, True])
def test_the_index_pcr_route_groups_nothing_and_pours_no_barcoding_plate(by_fragments):
    """Only the route pooling a plate whole groups, so the flag is safe to pass either route."""
    one = read(ROUTE_INDEX_PCR, by_fragments=by_fragments)

    assert not one.grouped
    assert [len(plate.labels) for plate in one.picked] == [384, 384]
    assert one.pooled == (2,)
    for plate in (lambda: one.compressed, lambda: one.compressions):
        with pytest.raises(ValueError, match="only the barcode ligation route pours this plate"):
            plate()
