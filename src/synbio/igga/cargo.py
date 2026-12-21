"""The oligo pool a library's blocks are synthesised from, and the primers that amplify it.

A block longer than one oligo is ordered as several and assembled in one pot before it is a
part. This is where that happens for this method: each block's cargo is split by
`mbio.split`, each fragment is dressed as an oligo by `mbio.bench.pools`, and the
method's own choices are what this module supplies -- which enzyme cuts the oligo, which two
overhangs are held out by name, and which primer of the orthogonal set serves which role.

**A block is its cargo, so the whole of it is split.** The external stuffers either side of a
cargo in the finished donor are the DMX entry vector's own bases, and they are each other's
reverse complement but for the overhang: synthesising them would give every block two ends that
anneal to each other and nothing to assemble into. So they are not ordered on either route, and
a block's outermost overhangs are the ones the part enters and leaves its vector on.

The two reserved overhangs are each block's own interface, read off its cargo rather than
stated: a block enters its vector on the first and leaves its cloning scar as the last, so an
internal junction spelling either would ligate a fragment straight into the vector.

**The pool's count is reported twice on purpose.** `PoolPlan.floor` is the arithmetic: the
fewest oligos the length budget could ever need. `Pool.count` is the design: what the split
actually spends, which is one more wherever a block's forced cuts spell no legal overhang. The
two differing is a fact about a block, not a defect, and the report names which block.
"""

import os
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import KW_ONLY, dataclass
from decimal import Decimal
from math import ceil
from pathlib import Path

from mbio.bench.pools import (
    SPACER,
    Oligo,
    OligoLayout,
    Pool,
    PrimerSite,
    build_oligo,
    pool_item,
)
from mbio.bench.prices import Band, Item
from mbio.bench.readback import CLEAN_COLONY_CURVE
from mbio.enzymes import get_enzyme
from mbio.sequence import SequenceRecord, reverse_complement
from mbio.split import CargoSplit, Fragment, fewest_pieces, split_cargo
from synbio.igga.method import ORTHOGONAL_SPLIT, SYNTHESIS_ENZYME
from synbio.igga.parts import Part, block_enzymes
from synbio.igga.project import Build

#: How long one primer of the orthogonal set is.
PRIMER_LENGTH = 20

#: What the pool is priced and banded by: how many oligos, and how long each one is.
QUANTITIES = ("count", "length")


@dataclass(frozen=True, slots=True)
class Batch:
    """One PCR1 tube, and the plate of PCR2 reactions it feeds.

    Parameters
    ----------
    number
        Which batch it is, counting from one.
    forward, outer
        The pair PCR1 pulls the whole batch out of the pool by, named as the inventory names
        them.
    blocks
        The blocks in it, in the order their inner primers were allotted, which is the order
        they sit in the PCR2 plate.
    """

    number: int
    _: KW_ONLY
    forward: str
    outer: str
    blocks: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class PoolPlan:
    """One library's oligo pool, what it was split from, and what it is banded by.

    Parameters
    ----------
    pool
        Every oligo to order, with the primers that pull each one out.
    splits
        One per block, in the order the parts were given.
    floor
        The fewest oligos the length budget could need, summed over the blocks. The design
        spends this or more.
    item
        The pool as one line of a bill: its count, its bands and its headroom. The money is
        `mbio.bench.prices.bill`'s, and a hole wherever nobody holds a tariff.
    """

    pool: Pool
    _: KW_ONLY
    splits: tuple[CargoSplit, ...]
    floor: int
    item: Item

    @property
    def over_floor(self) -> tuple[str, ...]:
        """Each block the design spends an oligo more on than the arithmetic allows for."""
        return tuple(
            str(split.cargo.name)
            for split in self.splits
            if split.pieces > fewest_pieces(len(split.cargo.sequence), split.budget)
        )

    @property
    def batches(self) -> tuple[Batch, ...]:
        """Which blocks share one PCR1, and the pair that pulls them out of the pool together.

        Read back off the oligos rather than worked out again: the forward and outer pair every
        one of a block's oligos carries is the pair PCR1 amplifies that block's batch by, so a
        batch here and an oligo on the sheet cannot disagree.
        """
        found: dict[tuple[str, str], list[str]] = {}
        for oligo in self.pool.oligos:
            forward, _, outer = oligo.primers
            blocks = found.setdefault((forward, outer), [])
            if oligo.source not in blocks:
                blocks.append(oligo.source)
        return tuple(
            Batch(number, forward=forward, outer=outer, blocks=tuple(blocks))
            for number, ((forward, outer), blocks) in enumerate(found.items(), 1)
        )

    @property
    def inner_pairs(self) -> tuple[tuple[str, str], ...]:
        """Each pair PCR2 pulls one block out of its batch by: the batch forward, the block inner."""
        return tuple(
            dict.fromkeys((oligo.primers[0], oligo.primers[1]) for oligo in self.pool.oligos)
        )

    @property
    def primer_reactions(self) -> dict[str, int]:
        """How many reactions of the run draw on each primer, named as the inventory names it.

        One PCR1 a batch and one PCR2 a block, so a batch forward is counted once for its own
        PCR1 and again for every block of its batch, while an outer or an inner primer serves
        the one reaction it is in. It is what sizes that primer's working-plate well.
        """
        counted: Counter[str] = Counter()
        for batch in self.batches:
            counted[batch.forward] += 1 + len(batch.blocks)
            counted[batch.outer] += 1
        for _forward, inner in self.inner_pairs:
            counted[inner] += 1
        return dict(counted)

    def against_lund(self) -> tuple[tuple[int, int, float | None], ...]:
        """How many blocks take each fragment count, beside the share Lund saw clone perfectly.

        Read as measured from `mbio.bench.readback.CLEAN_COLONY_CURVE`: a count Lund did
        not measure carries ``None``, because this reports what the paper saw, not an estimate.
        """
        measured = dict(CLEAN_COLONY_CURVE)
        counted = self.pool.fragment_counts()
        return tuple((pieces, blocks, measured.get(pieces)) for pieces, blocks in counted.items())


def read_primers(path: str | os.PathLike[str]) -> tuple[PrimerSite, ...]:
    """Read the orthogonal primer set from a three-column sheet the user holds.

    The columns are ``name``, ``role`` and ``sequence``, tab separated, one primer a row. A role
    is spelled as `ORTHOGONAL_SPLIT` names it, which is how the order sheet beside the pool
    spells it too, and `ORTHOGONAL_SPLIT` says how many primers each role takes.

    The roles may interleave: a role's primers are taken in the order the sheet lists them, and
    that order is the seating, so the inner primers are read out as one plate of PCR2. The
    primers come back grouped by role, in the order the roles are allotted in.

    Raises
    ------
    ValueError
        If the file is not that sheet, a row names no role of this method or no sequence, or a
        role is given more or fewer primers than it is allotted.
    """
    rows = Path(path).read_text(encoding="utf-8-sig").splitlines()
    if not rows or rows[0].split("\t")[:3] != ["name", "role", "sequence"]:
        raise ValueError(
            f"{os.fspath(path)} is not a primer sheet; expected tab-separated columns "
            "name, role, sequence"
        )
    found: dict[str, list[PrimerSite]] = {role: [] for role, _ in ORTHOGONAL_SPLIT}
    for line, row in enumerate(rows[1:], 2):
        if not row.strip():
            continue
        cells = row.split("\t")
        if len(cells) < 3 or not cells[2].strip():
            raise ValueError(f"line {line} of {os.fspath(path)} names a primer with no sequence")
        role = cells[1].strip()
        if role not in found:
            raise ValueError(
                f"line {line} of {os.fspath(path)} gives the role {role!r}, and this method "
                f"allots {', '.join(repr(one) for one, _ in ORTHOGONAL_SPLIT)}"
            )
        found[role].append(PrimerSite(role, cells[0].strip(), cells[2].strip()))
    for role, allotted in ORTHOGONAL_SPLIT:
        held = len(found[role])
        if held != allotted:
            raise ValueError(
                f"{os.fspath(path)} holds {held} {role!r} primers and this method allots {allotted}"
            )
    return tuple(one for role, _ in ORTHOGONAL_SPLIT for one in found[role])


def design_pool(
    parts: Sequence[Part],
    build: Build,
    *,
    primers: Sequence[PrimerSite],
    bands: Mapping[str, Sequence[Band]] | None = None,
    key: str = "oligo-pool",
    seed: int = 0,
) -> PoolPlan:
    """Split the cargo of every block of `parts`, each fragment one oligo of one pool.

    A batch is one PCR1 and one plate of PCR2, so a gene takes its own inner primer from the
    batch it sits in and the batch takes a forward and an outer primer of its own. The batches
    are equal, which is what the evenness measurement behind `Build.batch_size` argues for.

    Parameters
    ----------
    parts
        Every block to synthesise, as `synbio.igga.parts.design_parts` wrote them.
    build
        What this build chose: the oligo length, the batch size and the reserved enzymes.
    primers
        The orthogonal set, already in role order; `read_primers` reads one.
    bands
        The vendor's bands for each of `QUANTITIES`, which the headroom is measured against.
        A quantity with no band carries none, and nothing is estimated.
    key
        What a price record prices the pool by.
    seed
        What the filler is drawn from, so a second run writes the same oligos.

    Raises
    ------
    ValueError
        If the batch is wider than the plate of inner primers, or the primer set is short of
        what the method allots. Also if a block is empty, the split refuses it, or its oligo
        spells a site this method cuts with -- each of those naming the block.
    """
    _check_batch(build.batch_size)
    scheme = build.scheme
    layout = OligoLayout(
        build.oligo_length,
        enzyme=SYNTHESIS_ENZYME,
        primers=len(ORTHOGONAL_SPLIT),
        primer_length=PRIMER_LENGTH,
    )
    overhang = scheme.external.overhang_length
    reserved = tuple(one.name for one in build.reserved_enzymes)
    # The split is held clear of what is reserved, the cargo enzyme included. The oligo round it
    # is held clear of every enzyme this method cuts with: the filler and the joins it makes are
    # drawn here and sit in the pool until each of those tubes has had it.
    avoid = tuple(one.name for one in block_enzymes(scheme, reserved))
    batches = _batches(len(parts), build.batch_size)
    inner, forward, outer = _allot(primers)
    oligos: list[Oligo] = []
    splits: list[CargoSplit] = []
    floor = 0
    used: list[PrimerSite] = []
    for index, part in enumerate(parts):
        batch, place = batches[index]
        if not part.sequence:
            raise ValueError(f"block {part.name!r} is empty, so there is nothing to synthesise")
        record = cargo_record(part)
        # The cargo begins on the overhang this block enters its vector on and ends on its
        # cloning scar, which the scheme's pair need not spell.
        cargo = str(record.sequence)
        try:
            split = split_cargo(
                record,
                layout.cutter,
                budget=layout.budget,
                reserved=(cargo[:overhang], cargo[-overhang:]),
                avoid=reserved,
            )
        except ValueError as refusal:
            raise ValueError(f"block {part.name!r}: {refusal}") from refusal
        splits.append(split)
        floor += fewest_pieces(len(record.sequence), layout.budget)
        head = (forward[batch % len(forward)],)
        tail = (inner[place], outer[batch % len(outer)])
        used.extend((*head, *tail))
        for fragment in split.fragments:
            oligos.append(
                _oligo(
                    split,
                    fragment,
                    source=part.name,
                    layout=layout,
                    forward=head,
                    reverse=tail,
                    avoid=avoid,
                    # Keyed, not added: `seed + index` sends block i at seed s and block i - 1
                    # at seed s + 1 down one random stream, so a changed seed returns the last
                    # draw shifted by a block. A key no two pairs spell is what makes a seed
                    # a user changes an independent draw.
                    seed=f"{seed}:{index}",
                )
            )
    pool = Pool(
        build.name,
        layout=layout,
        oligos=tuple(oligos),
        primers=tuple(dict.fromkeys(used)),
    )
    return PoolPlan(
        pool, splits=tuple(splits), floor=floor, item=pool_item(pool, key=key, bands=bands)
    )


def cargo_record(part: Part) -> SequenceRecord:
    """Return one block as a record named for its part: the cargo, which is the whole of it.

    A block is the cargo and nothing else, from the overhang the part enters on through the
    cloning scar. The external stuffers either side of it in the finished donor are the DMX
    entry vector's own bases and are not synthesised, so there is nothing here to cut off.
    Which overhangs a block ends on is read off the block itself, and no method states them.
    """
    return SequenceRecord(part.sequence, name=part.name)


def carrier_part(part: Part, *, spacer: str = SPACER) -> SequenceRecord:
    """Return one part in the form its carrier takes it: its cargo between two inward sites.

    The method gives a part two usable forms, the carrier plasmid and a product carrying the
    `synbio.igga.method.SYNTHESIS_ENZYME` flank. This is the second, which is what is
    seated: the cuts fall at the cargo's own two ends, so it comes back out on the overhangs it
    already spells. The flank is the one every oligo of the pool already carries, laid round a
    cargo carried whole rather than round a fragment of it.

    Examples
    --------
    >>> from mbio.sequence import Segment
    >>> from synbio.igga.method import IGGA
    >>> bases = IGGA.entry_overhang + "GGC" + IGGA.cloning_scar
    >>> part = Part("FLAG", "N", index=0, sequence=bases, barcode="", protein="G",
    ...             coding=Segment(4, 7))
    >>> carrier_part(part).sequence
    'CGTCTCAAGGAGGCTTCCTGAGACG'
    """
    site = get_enzyme(SYNTHESIS_ENZYME).site
    cargo = cargo_record(part)
    opening = site + spacer
    closing = reverse_complement(opening)
    return SequenceRecord(opening + cargo.sequence + closing, name=cargo.name)


def _check_batch(size: int) -> None:
    """Refuse a batch holding more blocks than the method has inner primers to name them by.

    Raises
    ------
    ValueError
        Naming the batch size, the role it outruns and the rule that fixes it.
    """
    role, plate = ORTHOGONAL_SPLIT[0]
    if size > plate:
        raise ValueError(
            f"batch_size is {size} and this method allots {plate} {role} primers, one to a "
            "block, because one batch is exactly one plate of PCR2"
        )


def _allot(
    primers: Sequence[PrimerSite],
) -> tuple[Sequence[PrimerSite], Sequence[PrimerSite], Sequence[PrimerSite]]:
    """Cut the set into its three roles, in the order it is allotted in.

    Raises
    ------
    ValueError
        If the set is short of the allotment, which `read_primers` holds a sheet to as well.
    """
    inner, forward, outer = (count for _, count in ORTHOGONAL_SPLIT)
    allotted = inner + forward + outer
    if len(primers) < allotted:
        raise ValueError(
            f"this method allots {allotted} primers across its {len(ORTHOGONAL_SPLIT)} roles "
            f"and {len(primers)} were given"
        )
    return (
        primers[:inner],
        primers[inner : inner + forward],
        primers[inner + forward : inner + forward + outer],
    )


def _oligo(
    split: CargoSplit,
    fragment: Fragment,
    *,
    source: str,
    layout: OligoLayout,
    forward: Sequence[PrimerSite],
    reverse: Sequence[PrimerSite],
    avoid: Sequence[str],
    seed: int | str,
) -> Oligo:
    """Dress one fragment as an oligo, naming the block and the draw where it is refused.

    A refusal and not a fresh draw: `mbio.bench.pools.pad_bases` already screens the
    filler against every one of those sites in the context it sits in, so a site reaching the
    oligo's own check is one the block carries on a strand, which no redraw clears.

    Raises
    ------
    ValueError
        Naming the block, which fragment of it, and the seed the filler was drawn from.
    """
    try:
        return build_oligo(
            split,
            fragment,
            name=f"{source}_f{fragment.index + 1}",
            source=source,
            layout=layout,
            forward=forward,
            reverse=reverse,
            avoid=avoid,
            seed=seed,
        )
    except ValueError as refusal:
        raise ValueError(
            f"block {source!r} fragment {fragment.index + 1} of {split.pieces}, filler drawn "
            f"from key {seed}: {refusal}"
        ) from refusal


def _batches(parts: int, size: int) -> tuple[tuple[int, int], ...]:
    """Which batch each part sits in and where in it, over batches of equal size.

    A larger library divides into equal batches rather than full ones and a remainder, because
    the evenness a pool is judged on compares subpools against each other.
    """
    count = max(1, ceil(parts / size))
    each = ceil(parts / count)
    return tuple((index // each, index % each) for index in range(parts))


def read_bands(stated: Mapping[str, Iterable[str]]) -> Mapping[str, tuple[Band, ...]]:
    """Read the vendor's bands for each quantity, written ``low-high`` with no top left empty.

    Raises
    ------
    ValueError
        If a quantity is not one the pool is banded by, or a band is not written that way.

    Examples
    --------
    >>> read_bands({"length": ["301-350"]})["length"][0].holds(Decimal(350))
    True
    """
    out: dict[str, tuple[Band, ...]] = {}
    for quantity, written in stated.items():
        if quantity not in QUANTITIES:
            raise ValueError(
                f"a pool is banded by {', '.join(QUANTITIES)}, and not by {quantity!r}"
            )
        bands: list[Band] = []
        for one in written:
            low, dash, high = str(one).partition("-")
            if not dash or not low.strip():
                raise ValueError(f"band {one!r} of {quantity} is not written 'low-high'")
            top = high.strip()
            bands.append(Band(quantity, Decimal(low.strip()), Decimal(top) if top else None))
        out[quantity] = tuple(bands)
    return out
