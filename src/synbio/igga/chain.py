"""A library run as the chain of protocols the bench works through, in order.

This module holds the order and nothing else about any one protocol: which protocols a run
includes, how the run's reagents spread across them, and what no single protocol owns — the
background a reader is told first, the bill for the whole run, and the checks that judge the
design. Each protocol is a module of `synbio.igga.protocols`, and adding a fact to one
is an edit there.

The chain is the order someone does the work in: seat the parts in their carrier, plate the
primers, order the blocks, make the cargo, read back the designs the build asks for, join the
part lists round by round, and move the finished library into a working vector.
"""

from collections.abc import Iterable, Sequence
from dataclasses import replace

from mbio.bench.prices import Item
from mbio.bench.prices import bill as priced
from mbio.bench.steps import badges
from mbio.checks import counted
from mbio.protocol.figures import SOURCE as FIGURE_SOURCE
from mbio.protocol.figures import SOURCE_KEY as FIGURE_SOURCE_KEY
from mbio.protocol.model import (
    Bill,
    Material,
    Project,
    Source,
    Step,
    Topic,
    by_place,
    names,
)
from mbio.protocol.model import Item as Handed
from mbio.protocol.model import Protocol as Page
from mbio.sequence import position_text
from synbio import dmx
from synbio.igga import stages
from synbio.igga.bench import ENZYME_UL, STRAIN, STRAIN_CATALOG, choppers
from synbio.igga.cargo import PoolPlan
from synbio.igga.protocols.assembly import Assembly
from synbio.igga.protocols.creation import Creation, arrival
from synbio.igga.protocols.final import FinalLigation
from synbio.igga.protocols.ordering import POOL_MATERIAL, Ordering
from synbio.igga.protocols.primer_plates import PrimerPlating
from synbio.igga.protocols.protocol import Protocol
from synbio.igga.protocols.run import (
    BLOCKS_ITEM,
    CUVETTES,
    DESTINATION_ITEM,
    ENTRY_VECTOR_ITEM,
    PREP_KIT,
    WORKING_ITEM,
    Run,
)
from synbio.igga.protocols.seating import Seating
from synbio.igga.protocols.validation import ReadBack
from synbio.igga.vector import Destination

#: What a price record prices the synthesis order and the bill's own source by. Neither has a
#: catalogue number, so each is keyed by the name the protocol's own row already carries. The
#: pool's own key is the build's, through `synbio.igga.cargo.design_pool`.
BLOCKS_KEY = "synthesised blocks"
POOL_PRIMER_KEY = "pool-primers"
PRICES_SOURCE = "prices"


def ordered(run: Run) -> tuple[Protocol, ...]:
    """Return the protocols this run writes, in the order the bench works through them.

    A run naming a carrier opens by seating its parts, which is a lab resource built once and
    goes in before any round runs; one naming none holds its parts already. A run plating no
    primers opens at the ordering protocol. Every run then makes its cargo, the external
    stuffers being the DMX entry vector's bases however a block was made. A run stating no
    fragment-count floor reads nothing back, and one naming more than one route writes one
    read-back protocol per route, next to each other, because they are the ways of one job.

    A run whose parts were supplied as a collection orders none and makes none, so it opens at
    the first round: the ordering and the cargo are the fragment synthesis someone else did.
    """
    made: list[Protocol] = []
    if run.seated is not None:
        made.append(Seating())
    if run.plated:
        made.append(PrimerPlating())
    if not run.supplied:
        made.append(Ordering())
        made.append(Creation(arrival(run)))
    made += [ReadBack(one) for one in run.validations]
    made += [Assembly(), FinalLigation()]
    return tuple(made)


def project(run: Run) -> Project:
    """Return the run as the chain of protocols the bench works through, in order.

    Each protocol says what it is handed and what it leaves, and nothing else about the run.

    The bill and the design checks are the run's, not one protocol's: two protocols buying the
    same cells would otherwise be counted twice, and no one protocol judges the design. The
    bill is drawn from the reagent lists, so an item a protocol names is on it. Money comes
    only from `run.prices`, and every row it does not price carries a hole. The record those
    rows cite is the run's own source, since the bill sits on a page no protocol owns.
    """
    made = assembled(
        run,
        ordered(run),
        title=f"{run.vector.name or 'Library'}: {len(run.part_lists)} part lists in "
        f"{len(run.rounds)} rounds",
        background=(Topic("How this library is designed", _highlights(run)), *_choosing(run)),
        inputs=_inputs(run),
    )
    pages = made.protocols
    return replace(
        made,
        summary=(
            f"Join {len(run.parts)} synthesised parts into {run.constructs:,} distinct constructs "
            f"in {len(run.rounds)} rounds, over {_places(pages)} protocols. Each round opens "
            f"the library with {run.scheme.internal.name}, releases one part list with "
            f"{run.scheme.external.name}, ligates the two, and transforms, grows and preps the "
            "result for the round after it."
        ),
        bill=_consumed(run, [one.materials for one in pages]),
    )


def assembled(
    run: Run,
    made: Sequence[Protocol],
    *,
    title: str,
    background: Sequence[Topic] = (),
    inputs: Sequence[Handed] = (),
) -> Project:
    """Return these protocols as one project, each page listing only what its own steps name.

    What a stage of a run says about itself -- what it is called, what the reader is told first
    and what the bench already holds before it -- is the stage's own, so it is given here rather
    than read off the run. The summary and the bill are not: both are counted over the pages
    this returns, so a caller states them with `dataclasses.replace` once it holds them.
    """
    staged = [one.steps(run) for one in made]
    spread = _spread(run, made, staged)
    sources = _sources(run, made)
    pages = tuple(
        one.page(run, steps=steps, materials=bought, sources=sources)
        for one, steps, bought in zip(made, staged, spread, strict=True)
    )
    return Project(
        title,
        background=tuple(background),
        files=run.files,
        inputs=tuple(inputs),
        protocols=pages,
        checks=badges(run.checks),
        sources={PRICES_SOURCE: run.prices.source} if run.prices else {},
    )


def _places(pages: Sequence[Page]) -> int:
    """Return how many protocols the bench works through, which is fewer than the pages.

    The ways of one job stand in one place and the bench does one of them.
    """
    return len(by_place(pages, lambda one: one.choice))


def _choosing(run: Run) -> tuple[Topic, ...]:
    """Return what to weigh where the bench picks a route, and nothing where it does not.

    The topic is `dmx`'s: comparing that method's own routes is the method's knowledge.
    """
    return (dmx.route_choice(),) if run.read_back_is_a_choice else ()


def _spread(
    run: Run, made: Sequence[Protocol], staged: Sequence[Sequence[Step]]
) -> list[tuple[Material, ...]]:
    """Return each protocol's reagent list: what its own steps use, and nothing else.

    One list a protocol, in the chain's own order. A reagent the run shares goes to the
    protocols whose steps name it and to the ones that claim it in `Protocol.shares`; a
    reagent one protocol buys alone goes to it, or to the protocols naming it where another
    does. A page can therefore list nothing no step of it reaches. The lists are keyed by
    where a protocol stands in the chain and not by its heading, so two protocols could share
    a heading without sharing a reagent.
    """
    found: list[list[Material]] = [[] for _ in made]

    def naming(material: Material) -> list[int]:
        return [
            place
            for place, steps in enumerate(staged)
            if any(names(material.name, step.named) for step in steps)
        ]

    for place, one in enumerate(made):
        for material in one.carried(run):
            _bought(found, material, naming(material) or [place])
    for material in run.round_materials:
        claiming = [
            place
            for place, one in enumerate(made)
            if any(names(claim, (material.name,)) for claim in one.shares(run) if claim)
        ]
        _bought(found, material, sorted({*naming(material), *claiming}))
    return [tuple(group) for group in found]


def _bought(found: list[list[Material]], material: Material, places: Iterable[int]) -> None:
    """Put `material` on each of those protocols' lists, once each."""
    for place in places:
        if material not in found[place]:
            found[place].append(material)


def _sources(run: Run, made: Sequence[Protocol]) -> dict[str, Source]:
    """Return every document this run could cite; `citing` drops the ones a protocol did not.

    Every protocol is handed the whole set, because one of them draws a figure another's
    module sources and a reference the reader follows back has to resolve either way.
    """
    found = dict(stages.SOURCES) | {FIGURE_SOURCE_KEY: FIGURE_SOURCE}
    for one in made:
        found |= one.sources(run)
    return found


def _inputs(run: Run) -> tuple[Handed, ...]:
    """Return what the bench holds before the first protocol: stock the run does not make.

    A run whose parts were supplied makes no cargo, so the plate of them is one more thing it
    holds rather than something a protocol of its own leaves.
    """
    made = [run.to_seat] if run.seated is not None else []
    if run.supplied:
        made.append(run.archive)
    found = run.entry_vector
    made += [
        Handed(
            ENTRY_VECTOR_ITEM,
            f"{found[1] if found else 'the entry vector'}, which every position's block closes "
            "into and every round releases a part from",
            storage="-20 °C",
        ),
        Handed(
            DESTINATION_ITEM,
            f"{run.vector.name or 'the destination'}, which round 1 opens",
            storage="-20 °C",
        ),
    ]
    made += run.marking_stocks
    if run.working is not None:
        made.append(
            Handed(
                WORKING_ITEM,
                f"{run.working.record.name or 'the backbone'} the finished library ends in",
                storage="-20 °C",
            )
        )
    return tuple(made)


def _highlights(run: Run) -> tuple[str, ...]:
    """Return what the facts mean, a sentence each."""
    scheme, standard, destination = run.scheme, run.standard, run.destination
    last = run.bench[-1]
    said = [
        f"One round appends one part list to every member of the library at once, so "
        f"{len(run.rounds)} rounds make {run.constructs:,} constructs out of "
        f"{sum(one.coverage.part_list_size for one in run.bench)} synthesised parts.",
        f"The product keeps {scheme.internal.name}'s sites, which is what lets the next round "
        f"open it, and loses {scheme.external.name}'s with the external stuffers.",
    ]
    said += _entering(run, destination)
    if run.supplied:
        said.append(
            "Your parts were supplied as a collection, so this plan writes no base and changes "
            "no amino acid: every block goes into a round as you hold it."
        )
    elif standard.cost:
        said.append(
            f"The overhang standard changes {counted(standard.cost, 'amino acid')} across "
            f"{counted(len(standard.changes), 'part end')}; {run.changes} has wild type beside "
            "synthesised, and that is what you are about to pay for."
        )
    else:
        said.append(
            "The overhang standard changes no amino acid: every part list already spells its "
            "junctions."
        )
    said.append(
        f"The last round needs {last.coverage.colonies:,} colonies for a "
        f"{last.coverage.completeness:g} chance that none of its {last.coverage.products:,} "
        f"products is missing, which is {last.coverage.coverage:.0f}x its products. A round "
        "short of that floor loses members no later round can put back."
    )
    said.append(
        f"The finished barcode block is "
        f"{scheme.barcode_block_length(run.barcode_length, len(run.positions))} bp and reads in "
        f"the reverse of the order the rounds ran; {run.barcodes} says which barcode names which "
        "part."
    )
    return tuple(said)


def _entering(run: Run, destination: Destination | None) -> tuple[str, ...]:
    """Say which overhang a part enters the first position on, and where that overhang came from.

    Nothing where the run opens no destination: a stage that runs no round retrofits no vector,
    so there is no edit for its reader to read before ordering one.
    """
    if destination is None:
        return ()
    standard, first = run.standard, run.positions[0]
    if destination.edit is None:
        return (
            f"Your vector already carried an internal stuffer, so every part enters position "
            f"{first} on {standard.entry_overhangs[0]}, which is the overhang that stuffer "
            "spells: DNA that exists cannot be re-chosen.",
        )
    return (
        f"Your vector carried no internal stuffer, so one was put in at "
        f"{position_text(destination.stuffer.start, len(destination.record))} carrying "
        f"{standard.entry_overhangs[0]}, the overhang this design chose. Read the edit before "
        "you order the vector.",
    )


def _consumed(run: Run, listed: Sequence[Sequence[Material]] = ()) -> Bill:
    """Return what this build buys: the quantities the design computes, then everything else.

    **Every reagent the run names is a row.** The ones the design sizes come first, in the
    quantities it computes. Each remaining material of `listed` follows -- one list a page, as
    the pages print them -- carrying the amount its own row states, because the buffer, the
    beads and the plates scale with volumes the method leaves to the supplier and nobody here
    computes a number for them. Leaving one off would be the bill's own promise broken: where
    nothing prices a row, the money is a hole.

    What the run orders is `ordered_items`', because the synthesis stage buys the same DNA on
    its own page.
    """
    scheme, record = run.scheme, run.prices
    inside, outside = choppers(scheme)
    rounds = len(run.rounds)
    digests = [(scheme.internal, rounds), (scheme.external, rounds)]
    digests += [(one, rounds * ((one in inside) + (one in outside))) for one in scheme.blunt]
    items = [
        *ordered_items(run),
        *(
            Item(
                one.commercial_name or one.name,
                ENZYME_UL * uses,
                unit="µL",
                key=one.catalog_number or "",
                quantities={"volume_ul": ENZYME_UL * uses},
            )
            for one, uses in digests
        ),
        Item(STRAIN, rounds, unit="aliquots", key=STRAIN_CATALOG, quantities={"count": rounds}),
        Item(CUVETTES, rounds, unit="cuvettes", key="cuvettes", quantities={"count": rounds}),
        Item(PREP_KIT, rounds, unit="preps", key="plasmid prep", quantities={"count": rounds}),
    ]
    return priced(
        [*items, *unsized(listed, items, ordered_names(run))], record, source_key=PRICES_SOURCE
    )


def ordered_items(run: Run) -> tuple[Item, ...]:
    """Return the DNA this run orders, as the bill's own rows.

    **The blocks are bought once or not at all.** A build with a pool buys oligos and the
    primers that amplify them, and assembles its blocks from those; one without buys the blocks
    themselves. Billing both would charge the same DNA twice. A run whose parts were supplied
    buys neither: they are DNA the lab holds, and a bill is what this run spends.
    """
    pool = run.pool
    if run.supplied:
        return ()
    if pool is None:
        return (
            Item(
                "Synthesised blocks",
                len(run.parts),
                unit="blocks",
                key=BLOCKS_KEY,
                quantities={
                    "count": len(run.parts),
                    "length_nt": max(one.length for one in run.parts),
                },
            ),
        )
    return (pool.item, _primer_item(pool))


def ordered_names(run: Run) -> set[str]:
    """Return what `ordered_items` already bought, under the names a reagent list calls it."""
    if run.supplied:
        return set()
    return {POOL_MATERIAL} if run.pool else {BLOCKS_ITEM}


def unsized(
    listed: Sequence[Sequence[Material]], sized: Sequence[Item], covered: set[str]
) -> list[Item]:
    """Return a row for every reagent the design does not size, once each, in the chain's order.

    A material is keyed by its catalogue number, and by its name where it has none, which is
    how a price record already prices the pool and the blocks. One already billed by a computed
    quantity is skipped, so the same tube is not bought twice: by key, by name, or by the
    `covered` names a computed row buys under a name of its own.
    """
    billed = {one.key for one in sized} | {one.item for one in sized} | covered
    found: dict[str, Item] = {}
    for group in listed:
        for one in group:
            key = one.catalog or one.name
            if key not in billed and one.name not in billed and key not in found:
                found[key] = Item(one.name, unit=one.amount, key=key)
    return list(found.values())


def _primer_item(pool: PoolPlan) -> Item:
    """Return the amplification primers as one line of the bill, beside the pool's own."""
    primers = pool.pool.primers
    return Item(
        "Pool amplification primers",
        len(primers),
        unit="primers",
        key=POOL_PRIMER_KEY,
        quantities={"count": len(primers), "length": max(len(one) for one in primers)},
    )
