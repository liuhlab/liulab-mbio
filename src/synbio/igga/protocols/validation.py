"""Protocol 05: pick from the original colonies and read each one back.

The library run supplies the selective plates. The read-back chemistry, materials and plate
layouts come from DMX.

A build stating no fragment-count floor reads nothing back and this protocol is not in its
chain. A build naming more than one route writes one of these pages per route, and they are the
ways of one job: the bench does one of them.
"""

from collections.abc import Mapping, Sequence
from dataclasses import replace

from mbio.protocol import model
from mbio.protocol.model import Item as Handed
from mbio.protocol.model import Material, Plate, Source, Step
from synbio import dmx
from synbio.dmx.method import BARCODE_FILES, readback_oligos
from synbio.igga.protocols.protocol import Protocol
from synbio.igga.protocols.run import Run

VALIDATION = dmx.VALIDATION_TITLE


def validation_title(one: dmx.Validation) -> str:
    """Name the read-back protocol for the route that marks its wells."""
    return f"{VALIDATION}: {one.route.name}"


class ReadBack(Protocol):
    """Array, pick, mark and call every design the build's floor asks to read back.

    One of these is written for each route the build named, so a run offering two routes writes
    two pages and the bench does one of them.
    """

    def __init__(self, validation: dmx.Validation) -> None:
        """Hold the read-back this page is written for, which is one route's."""
        self.validation = validation

    def title(self, run: Run) -> str:
        """Return the page's heading, which names the route that marks its wells."""
        return validation_title(self.validation)

    def choice(self, run: Run) -> str:
        """Name the job this page is one way of doing, where the run offers more than one way."""
        return dmx.READ_BACK if run.read_back_is_a_choice else ""

    def summary(self, run: Run) -> str:
        """Return what reading the designs back comes to."""
        return (
            "Pick colonies from the original selective plates, mark each well so sequencing says "
            "which well it came from, and call a pass or a fail per well."
        )

    def steps(self, run: Run) -> tuple[Step, ...]:
        """Start with the original colonies from Fragment assembly."""
        array, *read_back = dmx.validation_steps(self.validation)
        source = replace(
            array,
            title="Set out the original selective plates",
            instructions=(
                "Set out the original selective plates for the designs chosen for DMX validation.",
                "Match the design labels before picking.",
            ),
            expected=("Separate colonies from each design's original transformation.",),
            notes=(),
            troubleshooting=(),
        )
        return (source, *read_back)

    def page(
        self,
        run: Run,
        *,
        steps: Sequence[Step],
        materials: Sequence[Material],
        sources: Mapping[str, Source],
    ) -> model.Protocol:
        """Attach the barcode-ligation route's own sheets to its bench page."""
        page = super().page(run, steps=steps, materials=materials, sources=sources)
        if self.validation.route is not dmx.ROUTE_LIGATION:
            return page
        sheets = tuple(run.records_at + name for name in BARCODE_FILES)
        designs = {one.name for one in self.validation.designs}
        # Each barcode contributes three 25-base primer/UMI segments and one
        # 4-base junction. An additional junction is shared with the insert.
        lengths = [part.length + 4 * (3 * 25 + 4) - 8 for part in run.parts if part.name in designs]
        highlights = (
            (
                *page.highlights,
                f"Expected barcoded PCR products span {min(lengths):,} to {max(lengths):,} bp. "
                "Set Nanopore read length filters for that range.",
            )
            if lengths
            else page.highlights
        )
        return replace(
            page,
            files=(*page.files, *sheets),
            order_sheet=sheets[1],
            oligos=readback_oligos(self.validation),
            highlights=highlights,
        )

    def consumes(self, run: Run) -> tuple[Handed, ...]:
        """Return the original colonies and the stock used to mark them."""
        stock = dmx.marking_stock(self.validation)
        return (run.candidates, *((stock,) if stock else ()))

    def produces(self, run: Run) -> tuple[Handed, ...]:
        """One clone a well, and a call for each of them."""
        return (run.picked, run.calls)

    def carried(self, run: Run) -> tuple[Material, ...]:
        """Return what the route buys, which no other protocol of the run does."""
        return dmx.validation_materials(self.validation)

    def equipment(self, run: Run) -> tuple[str, ...]:
        """Return the hardware the route needs that no reagent table covers."""
        return dmx.validation_equipment(self.validation)

    def plates(self, run: Run) -> tuple[Plate, ...]:
        """Return the plates the read-back fills, so every well a transfer names has one."""
        return self.validation.plates

    def sources(self, run: Run) -> dict[str, Source]:
        """Every document the route could cite."""
        return dict(dmx.SOURCES)
