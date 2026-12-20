"""The fragment-synthesis stage as the chain of protocols the bench works through, in order.

The stage owns two protocols and, where the caller asks for it, a third. Seat the parts in
their carrier, plate the primers, order the blocks, make the cargo, and read the designs back.
It owns no round: the library those parts join into is `synbio.igga`'s, and nothing here
opens a destination vector or moves a finished library anywhere.

Every protocol is `synbio.igga.protocols`', because a fragment is synthesised for one
method and carries that method's own sites, overhangs and barcode. What this module holds is
which of them a synthesis order runs and what no one of them owns: what the reader is told
first, and the bill for the stage.
"""

from collections.abc import Sequence
from dataclasses import replace

from mbio.bench.prices import Item
from mbio.bench.prices import bill as priced
from mbio.checks import counted
from mbio.protocol.model import Bill, Material, Project, Topic, by_place
from mbio.protocol.model import Item as Handed
from mbio.protocol.model import Protocol as Page
from synbio import dmx
from synbio.igga.chain import PRICES_SOURCE, assembled, ordered_items, ordered_names, unsized
from synbio.igga.protocols.creation import Creation, arrival
from synbio.igga.protocols.ordering import Ordering
from synbio.igga.protocols.primer_plates import PrimerPlating
from synbio.igga.protocols.protocol import Protocol
from synbio.igga.protocols.run import ENTRY_VECTOR_ITEM, Run
from synbio.igga.protocols.seating import Seating
from synbio.igga.protocols.validation import ReadBack


def ordered(run: Run) -> tuple[Protocol, ...]:
    """Return the protocols this stage writes, in the order the bench works through them.

    A run naming a carrier opens by seating its parts, and one plating no primers opens at the
    ordering protocol. Every run then makes its cargo. A run whose caller asked for no
    validation reads nothing back, and one naming more than one route writes a read-back
    protocol per route, next to each other, because they are the ways of one job.
    """
    made: list[Protocol] = []
    if run.seated is not None:
        made.append(Seating())
    if run.plated:
        made.append(PrimerPlating())
    made.append(Ordering())
    made.append(Creation(arrival(run)))
    made += [ReadBack(one) for one in run.validations]
    return tuple(made)


def project(run: Run, *, name: str = "") -> Project:
    """Return the stage as the chain of protocols the bench works through, in order.

    The stage is titled by what the build calls itself rather than by a vector, because no
    vector it opens is the stage's product: the product is one clone a design, on the DMX
    entry vector.
    """
    made = assembled(
        run,
        ordered(run),
        title=f"{name or 'Fragment synthesis'}: {counted(len(run.parts), 'fragment')} to "
        "synthesise",
        background=(Topic("How these fragments are designed", _highlights(run)), *_choosing(run)),
        inputs=_inputs(run),
    )
    pages = made.protocols
    return replace(
        made,
        summary=(
            f"Order {len(run.parts)} synthesised blocks across "
            f"{counted(len(run.part_lists), 'part list')} and close each one into "
            f"{run.entry_reagent} with {run.scheme.entry.name}, over {_places(pages)} protocols. "
            "What comes out is one clonal stock a design, which the library this lab builds "
            "next is assembled from."
        ),
        bill=_consumed(run, [one.materials for one in pages]),
    )


def _places(pages: Sequence[Page]) -> int:
    """Return how many protocols the bench works through, which is fewer than the pages."""
    return len(by_place(pages, lambda one: one.choice))


def _choosing(run: Run) -> tuple[Topic, ...]:
    """Return what to weigh where the bench picks a route, and nothing where it does not."""
    return (dmx.route_choice(),) if run.read_back_is_a_choice else ()


def _inputs(run: Run) -> tuple[Handed, ...]:
    """Return what the bench holds before the first protocol: stock this stage does not make.

    Neither the destination nor the working vector is among them. A stage that runs no round
    asks for no vector a round opens, so nobody stocks up for work this plan does not cover.
    """
    made = [run.to_seat] if run.seated is not None else []
    found = run.entry_vector
    made.append(
        Handed(
            ENTRY_VECTOR_ITEM,
            f"{found[1] if found else 'the entry vector'}, which every position's block closes "
            "into",
            storage="-20 °C",
        )
    )
    return (*made, *run.marking_stocks)


def _highlights(run: Run) -> tuple[str, ...]:
    """Return what the facts mean, a sentence each."""
    scheme, standard = run.scheme, run.standard
    said = [
        f"{counted(len(run.parts), 'block')} are ordered across "
        f"{counted(len(run.part_lists), 'part list')}: {run.sheet} is the order, and "
        f"{run.barcodes} says which barcode names which part.",
        f"A block carries no external stuffer of its own. {run.entry_reagent} spells them, so "
        f"every part sits on one whatever position it fills, and {scheme.external.name} "
        "releases the same cargo from each.",
    ]
    if standard.cost:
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
        "No round runs here. This plan stops at one clonal stock a design, so a part list can "
        "be ordered, loaded and read back before the library it joins is planned at all."
    )
    return tuple(said)


def _consumed(run: Run, listed: Sequence[Sequence[Material]] = ()) -> Bill:
    """Return what this stage buys: the DNA it orders, then every reagent its pages name.

    The DNA is the one quantity the design sizes, and `synbio.igga.chain.ordered_items`
    sizes it, so a block costs the same whichever entry point ordered it. Each remaining
    material carries the amount its own row states, because the buffer, the beads and the
    plates scale with volumes the method leaves to the supplier. Where nothing prices a row,
    the money is a hole.
    """
    items: list[Item] = list(ordered_items(run))
    return priced(
        [*items, *unsized(listed, items, ordered_names(run))],
        run.prices,
        source_key=PRICES_SOURCE,
    )
