"""Plates, where each thing sits in one, and the moves between them.

Format is one parameter — the well count — and `mbio.protocol.model.FORMATS` holds the
rows and columns of each, 1536 included. A plate says where a thing sits and nothing else; what
differs between the reactions stays on the reaction, so the two can never disagree.

Two functions cover every move the bench makes, because they are all one shape. `compact`
re-lays a set of wells out densely into a destination, which is a plain or an acoustic transfer
when the sources are a whole plate in order, and a compaction when the wells that failed are
left out of the sources. `pool` runs many wells into one, which is a pool and a per-plate donor
pool both.
"""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

from mbio.protocol.model import (
    FORMATS,
    MIX_OVERAGE,
    Citation,
    Hole,
    Move,
    Plate,
    Transfer,
    Vessel,
    Well,
    number,
    row_label,
)

__all__ = [
    "FORMATS",
    "LEAST_PIPETTED_UL",
    "Plate",
    "PrimerPlates",
    "Transfer",
    "Vessel",
    "Well",
    "compact",
    "interleave",
    "plate",
    "pool",
    "primer_plates",
    "row_label",
    "seat",
    "well_capacity",
    "wells_of",
    "working_well_ul",
]

#: The least anyone measures out well by well, µL. It floors what a diluted well is made up to:
#: under it the carry from the stock the well is diluted from is a fraction nobody can pipette.
LEAST_PIPETTED_UL = 1.0


def working_well_ul(drawn_ul: float, *, dilution: float, overage: float = MIX_OVERAGE) -> float:
    """Return what one well of a diluted plate is made up to, to give up `drawn_ul` over a run.

    A well holds what the reactions it feeds take out of it, at the excess a shared volume is
    already made at, so a primer every reaction of a batch draws on takes a well many times the
    one a single reaction draws on. One number for every well would have to cover the busiest,
    and the plate would then pour away what the rest never touch.

    Parameters
    ----------
    drawn_ul
        What the whole run takes out of the well.
    dilution
        How many fold the well is diluted from the stock it is split from, which is the stock
        concentration over the working one.
    overage
        The excess, `mbio.protocol.model.MIX_OVERAGE` by default.

    Raises
    ------
    ValueError
        If the draw is not positive, the dilution is under one, or the overage is negative.

    Examples
    --------
    >>> working_well_ul(182.5, dilution=10)
    200.75
    >>> working_well_ul(2.5, dilution=10)
    10.0
    """
    if drawn_ul <= 0:
        raise ValueError(f"a well gives up a positive volume, not {drawn_ul}")
    if dilution < 1:
        raise ValueError(f"a dilution is one fold or more, not {dilution}")
    if overage < 0:
        raise ValueError(f"an overage is not negative, and this one is {overage}")
    return round(max(drawn_ul * (1 + overage), LEAST_PIPETTED_UL * dilution), 2)


def well_capacity(largest_ul: float, *, wells: int) -> Hole:
    """Return the hole standing where a `wells` format's working volume would be.

    A well is made up to what the run draws out of it, and nothing bounds that above: the bound
    is the plate's, and a PCR plate, a deep-well block and a 384 differ by severalfold at the
    same well count. `FORMATS` knows how a format is laid out and not what one of its wells
    holds, so the plan says so rather than pouring a volume nobody can. The hole carries the
    largest volume the run asks of any well, which is the one number to read against the plate
    on the bench.

    Raises
    ------
    ValueError
        If the largest volume is not positive.

    Examples
    --------
    >>> well_capacity(201.0, wells=96).missing
    'no working volume for a 96-well plate, whose fullest well is made up to 201 µL'
    """
    if largest_ul <= 0:
        raise ValueError(f"a well is made up to a positive volume, not {largest_ul}")
    return Hole(
        "PLT1",
        f"no working volume for a {wells}-well plate, whose fullest well is made up to "
        f"{number(largest_ul)} µL",
        "lab",
        where="the working plates, what one well holds",
        filled_by="the plate the run is poured into, which carries its own working volume",
    )


def plate(
    name: str,
    wells: int,
    *,
    catalog: str = "",
    holds: str = "",
    seating: Mapping[str, str] | None = None,
    labels: Mapping[str, str] | None = None,
    note: str = "",
) -> Plate:
    """Return a plate of `wells` wells, seating `seating` and labelled `labels`.

    `seating` names what sits in a well and resolves against the protocol; `labels` describes a
    well and resolves against nothing. `seat` writes either.

    Raises
    ------
    ValueError
        If `wells` is no format a plate comes in, or a seated or labelled well is off the array.

    Examples
    --------
    >>> plate("barcodes", 384, seating={"A1": "UMI-1"}).columns
    24
    """
    return Plate(
        name,
        wells,
        catalog=catalog,
        holds=holds,
        seating=dict(seating or {}),
        labels=dict(labels or {}),
        note=note,
    )


def wells_of(one: Plate, *, start: int = 0, count: int | None = None) -> tuple[Well, ...]:
    """Return `count` of the plate's wells in reading order, from `start`."""
    names = one.well_names[start : None if count is None else start + count]
    return tuple(Well(one.name, name) for name in names)


def seat(names: Iterable[str], wells: int, *, start: int = 0) -> dict[str, str]:
    """Return `names` seated in reading order from the `start`-th well of a `wells` format.

    Raises
    ------
    ValueError
        If `wells` is no format, or the names run past the last well.

    Examples
    --------
    >>> seat(["UMI-1", "UMI-2"], 96)
    {'A1': 'UMI-1', 'A2': 'UMI-2'}
    """
    if wells not in FORMATS:
        raise ValueError(f"{wells} wells is no format; one of {', '.join(str(n) for n in FORMATS)}")
    rows, columns = FORMATS[wells]
    names = tuple(names)
    if start + len(names) > wells:
        raise ValueError(
            f"{len(names)} names from well {start + 1} run past a {wells}-well plate's last well"
        )
    places = [
        f"{row_label(row)}{column}" for row in range(rows) for column in range(1, columns + 1)
    ]
    return dict(zip(places[start:], names, strict=False))


@dataclass(frozen=True, slots=True)
class PrimerPlates:
    """A stock plate and the working plates split from it, seated alike.

    One seating covers them all, so a well's address names the same primer on every plate and a
    step can give one address for all of them.

    Parameters
    ----------
    stock
        The plate the primers are resuspended in, thawed only to split a working plate from it.
    working
        One plate per copy, numbered from 1.
    """

    stock: Plate
    working: tuple[Plate, ...]

    @property
    def plates(self) -> tuple[Plate, ...]:
        """Every plate, the stock first."""
        return (self.stock, *self.working)


def primer_plates(
    names: Sequence[str],
    *,
    wells: int,
    copies: int = 1,
    stock: str = "primer stock plate",
    working: str = "primer working plate",
    catalog: str = "",
) -> PrimerPlates:
    """Return `names` seated in one stock plate and `copies` working plates of the same format.

    The names are seated in reading order, and every plate carries that one seating.

    Raises
    ------
    ValueError
        If there is no primer or no working plate, `wells` is no format, or the names run past
        the last well.

    Examples
    --------
    >>> made = primer_plates(["IDX1", "IDX2"], wells=96, copies=2)
    >>> [one.name for one in made.plates]
    ['primer stock plate', 'primer working plate 1', 'primer working plate 2']
    >>> made.working[1].seating["A2"]
    'IDX2'
    """
    ordered = tuple(names)
    if not ordered:
        raise ValueError("a primer plate holds at least one primer")
    if copies < 1:
        raise ValueError(f"{copies} copies is none to run from: make at least one working plate")
    seating = seat(ordered, wells)
    return PrimerPlates(
        plate(stock, wells, catalog=catalog, seating=seating),
        tuple(
            plate(f"{working} {number}", wells, catalog=catalog, seating=seating)
            for number in range(1, copies + 1)
        ),
    )


def interleave(wells: int, into: int) -> tuple[tuple[str, ...], ...]:
    """Return a `wells` plate's well names grouped into the passes an `into` plate covers it in.

    A denser plate's wells sit at a fraction of a smaller one's spacing, so one well in that many
    lines up under a head built for the smaller format and the plate is covered in that many
    passes. Each group is in the smaller format's own reading order, so group *i*'s *j*-th name
    is where the *j*-th well of pass *i* sits.

    Raises
    ------
    ValueError
        If either count is no format a plate comes in, or the smaller format's rows and columns
        do not divide the larger one's.

    Examples
    --------
    >>> passes = interleave(384, 96)
    >>> len(passes), len(passes[0]), passes[0][:2], passes[3][:2]
    (4, 96, ('A1', 'A3'), ('B2', 'B4'))
    """
    for count in (wells, into):
        if count not in FORMATS:
            raise ValueError(
                f"{count} wells is no format; one of {', '.join(str(n) for n in FORMATS)}"
            )
    rows, columns = FORMATS[wells]
    small_rows, small_columns = FORMATS[into]
    if rows % small_rows or columns % small_columns:
        raise ValueError(
            f"a {into}-well plate's {small_rows} x {small_columns} does not divide a "
            f"{wells}-well plate's {rows} x {columns}, so no head covers one in whole passes"
        )
    down, across = rows // small_rows, columns // small_columns
    groups: list[list[str]] = [[] for _ in range(down * across)]
    for row in range(rows):
        for column in range(columns):
            groups[(row % down) * across + column % across].append(f"{row_label(row)}{column + 1}")
    return tuple(tuple(one) for one in groups)


def compact(
    sources: Sequence[Well],
    destination: Plate,
    volume_ul: float | Sequence[float],
    *,
    title: str,
    instrument: str = "",
    start: int = 0,
    note: str = "",
    citation: Citation | None = None,
) -> Transfer:
    """Return `sources` moved into `destination`'s wells densely, in reading order from `start`.

    The caller passes the wells that still hold something, so the ones that failed are simply
    absent and the destination is dense. Hand it a whole plate's wells in order and it is a
    plain or an acoustic transfer; hand it four plates' good wells and it is a compaction.

    `volume_ul` is one volume for every move, or one per source where the wells are not all
    filled alike. The shape is the same either way, so a page draws a stamp for the first and
    a move a row for the second.

    Raises
    ------
    ValueError
        If there are no sources, they run past the destination's last well, or the volumes
        given are not one per source.

    Examples
    --------
    >>> big, small = plate("picked", 384), plate("pooled", 96)
    >>> compact(wells_of(big, count=2), small, 2.0, title="Compact").moves[1].destination
    Well(plate='pooled', well='A2')
    >>> compact(wells_of(big, count=2), small, (2.0, 5.0), title="Compact").moves[1].volume_ul
    5.0
    """
    if not sources:
        raise ValueError(f"{title}: a transfer needs at least one source well")
    places = destination.well_names[start:]
    if len(sources) > len(places):
        raise ValueError(
            f"{title}: {len(sources)} wells do not fit a {destination.wells}-well plate "
            f"from well {start + 1}"
        )
    amounts = (
        [float(volume_ul)] * len(sources) if isinstance(volume_ul, float | int) else list(volume_ul)
    )
    if len(amounts) != len(sources):
        raise ValueError(
            f"{title}: {len(amounts)} volumes for {len(sources)} source wells, and a move "
            "takes one each"
        )
    moves = tuple(
        Move(source, Well(destination.name, place), amount)
        for source, place, amount in zip(sources, places, amounts, strict=False)
    )
    return Transfer(title, moves, instrument=instrument, note=note, citation=citation)


def pool(
    sources: Sequence[Well],
    destination: Well,
    volume_ul: float,
    *,
    title: str,
    instrument: str = "",
    note: str = "",
    citation: Citation | None = None,
) -> Transfer:
    """Return every well of `sources` run into the one `destination`.

    Raises
    ------
    ValueError
        If there are no sources.

    Examples
    --------
    >>> one = plate("lysate", 1536)
    >>> pool(wells_of(one, count=3), Well("reservoir", "1"), 3.5, title="Pool").plates
    ('lysate', 'reservoir')
    """
    if not sources:
        raise ValueError(f"{title}: a pool needs at least one source well")
    moves = tuple(Move(source, destination, volume_ul) for source in sources)
    return Transfer(title, moves, instrument=instrument, note=note, citation=citation)
