"""One whole project, planned from its proteins alone and written as stages that stand apart.

`plan_project` is the one way in. It resolves what the run is to be done under, plans fragment
synthesis from the proteins, hands those blocks on as a part collection, and plans the library's
rounds and final transfer from that collection alone. Nothing project-specific is asked for
beyond the proteins: the positions come off the record names, the dials off the method, and the
lab's standing stock off the directory the proteins sit in.

**The stages stay apart.** Each is written into a directory of its own, holding the whole of what
that stage planned, and neither names a file in the other's: the handoff between them is the part
collection, which travels on its own. A collaborator reads one directory and needs nothing above
it, and `synbio.igga.plan_igga` run on that collection by hand plans the same rounds this does
(`docs/adr/0029-a-part-collection-is-the-handoff-into-the-rounds.md`).

**The overview points down and never sideways.** It names each stage, what it planned and how it
was judged, and links the stage's own report. Every verdict on it is read off the same rows that
report is written from, so the overview cannot disagree with the stage it summarises.
"""

import os
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from mbio.bench.prices import PriceRecord
from mbio.checks import Status, counted, worst
from mbio.protocol.model import Project
from mbio.protocol.render import INDEX_FILE, PROTOCOL_DIR
from mbio.protocol.report import reported_checks
from synbio.dmx.kit import Kit
from synbio.igga.collection import COLLECTION_FILE
from synbio.igga.plan import LibraryPlan, Site, plan_igga
from synbio.project.overview import Stage, overview_of, write_overview
from synbio.project.settings import (
    SETTINGS_FILE,
    ProjectSettings,
    read_settings,
    resolve,
    write_settings,
)
from synbio.synthesis.plan import SynthesisPlan, plan_synthesis

#: What each stage's directory is called below the project's own, and what the stage is called
#: on the overview. The order is the order the bench works through them.
SYNTHESIS_DIR = "synthesis"
LIBRARY_DIR = "igga"
SYNTHESIS_STAGE = "Fragment synthesis"
LIBRARY_STAGE = "iGGA"

#: What the checks report of either stage is called, as `mbio.protocol.report` writes it.
CHECKS_FILE = "checks.html"


@dataclass(frozen=True, slots=True)
class Files:
    """The files one project writes: its own three, and whatever each stage wrote.

    Parameters
    ----------
    settings
        Every setting this run resolved, beside where each came from.
    overview_data, overview
        The overview as data, and the page rendered from it.
    synthesis, library
        What each stage wrote, under that stage's own directory, as that stage lists them.
    """

    settings: Path
    overview_data: Path
    overview: Path
    synthesis: tuple[Path, ...]
    library: tuple[Path, ...]

    @property
    def paths(self) -> tuple[Path, ...]:
        """Every file written: the settings, then each stage, then the overview that links them.

        This is the order they were written in, and the overview is last because it names only
        files that are there.
        """
        return (self.settings, *self.synthesis, *self.library, self.overview_data, self.overview)


@dataclass(frozen=True, slots=True)
class ProjectPlan:
    """One whole project: what it resolved, and the two stages it planned under that.

    Parameters
    ----------
    settings
        Every setting this run resolved, and the build it handed each stage.
    synthesis
        The fragment-synthesis stage: the blocks to order, the clones they make, and the
        read-back the build asked for.
    library
        The library stage, planned from the blocks the first stage hands on: the rounds and the
        final transfer, and no order of any kind.
    """

    settings: ProjectSettings
    synthesis: SynthesisPlan
    library: LibraryPlan

    @property
    def name(self) -> str:
        """What this project is called: what named it, or what its destination vector is called."""
        return self.settings.name or self.library.product.name

    @property
    def positions(self) -> tuple[str, ...]:
        """The position groups, in the order the rounds fill them."""
        return self.settings.positions

    @property
    def parts(self) -> dict[str, int]:
        """How many parts fill each position group, under the group's own name."""
        return {
            one: len(self.library.part_lists[index]) for index, one in enumerate(self.positions)
        }

    @property
    def status(self) -> Status:
        """The worst verdict of any check either stage reports."""
        return worst(one.status for one in self.stages())

    def stages(self) -> tuple[Stage, ...]:
        """Return both stages as the overview links them, in the order the bench runs them.

        Each verdict is read off the rows that stage's own check report is written from, the
        protocols' own audits among them, so the overview and the report cannot differ.
        """
        judged = {
            SYNTHESIS_DIR: _judged(self.synthesis.report()),
            LIBRARY_DIR: _judged(self.library.report()),
        }
        read_back = (
            ", ".join(one.route.name for one in self.synthesis.validations)
            if self.synthesis.validations
            else "no"
        )
        return (
            Stage(
                SYNTHESIS_STAGE,
                directory=SYNTHESIS_DIR,
                summary=(
                    f"{counted(len(self.synthesis.parts), 'block')} to order in "
                    f"{counted(len(self.synthesis.part_lists), 'list')}, {read_back} read-back"
                ),
                status=judged[SYNTHESIS_DIR][0],
                unevaluated=judged[SYNTHESIS_DIR][1],
                links=_links(SYNTHESIS_DIR, handoff=COLLECTION_FILE),
            ),
            Stage(
                LIBRARY_STAGE,
                directory=LIBRARY_DIR,
                summary=(
                    f"{counted(self.library.constructs, 'construct')} from "
                    f"{counted(len(self.library.rounds), 'round')}, "
                    f"{len(self.library.product)} bp each"
                ),
                status=judged[LIBRARY_DIR][0],
                unevaluated=judged[LIBRARY_DIR][1],
                links=_links(LIBRARY_DIR),
            ),
        )

    def overview(self) -> dict[str, object]:
        """Return this project's overview as the data its page is rendered from."""
        return overview_of(self.name, self.positions, self.parts, self.stages())

    def write(self, directory: str | os.PathLike[str]) -> Files:
        """Write the settings, both stage directories and the overview into `directory`.

        The directory is made where it is not there, and a second run over the same inputs
        writes the same bytes. The settings go down first and the overview last, so a stage
        whose checks failed has its own reports on disk and no overview names a file that was
        never written.

        Raises
        ------
        ValueError
            If a check of either stage fails. That stage's reports are written and export stops
            there, as it does when the stage is run on its own.
        """
        out = Path(directory)
        settings = write_settings(self.settings, out / SETTINGS_FILE)
        synthesis = self.synthesis.write(out / SYNTHESIS_DIR)
        library = self.library.write(out / LIBRARY_DIR)
        data, page = write_overview(self.overview(), out)
        return Files(settings, data, page, synthesis.paths, library.paths)


def plan_project(
    proteins: str | os.PathLike[str],
    *,
    settings: Mapping[str, object] | str | os.PathLike[str] | None = None,
    stock: str | os.PathLike[str] | None = None,
    name: str = "",
    prices: PriceRecord | str | os.PathLike[str] | None = None,
    site: Site | None = None,
    working_site: Site | None = None,
    barcode_kit: Kit | str | os.PathLike[str] | None = None,
) -> ProjectPlan:
    """Plan the whole project `proteins` describes, under the method's own defaults.

    The proteins are the one project-specific input. Their record names carry the position
    groups, the method sets every dial, and the lab's standing stock is read from the directory
    they sit in; `settings` states whatever this run means to change. Fragment synthesis is
    planned first and hands its blocks on as a part collection, and the rounds are planned from
    that collection alone, so the library this plans is the library
    `synbio.igga.plan_igga` plans from the same file by hand.

    Parameters
    ----------
    proteins
        The FASTA of every part, each record named for the position group it fills and then for
        itself, the two parted by an underscore.
    settings
        What this run states instead of the method's own value, as a mapping or a path to the
        JSON holding it; `synbio.project.settings.read_settings` reads one. A setting written
        as ``null`` takes its key away instead of replacing it.
    stock
        The directory the lab keeps its standing records in. The proteins' own directory where
        this names none.
    name
        What this project is called. It overrides a name the settings state.
    prices
        A price record the user holds, or a path to one. Both stages cost their bills against
        it; the quantities compute without one and every money cell is then a hole.
    site
        Where to put an internal stuffer in the destination vector, read only where that vector
        carries none.
    working_site
        The same, for the ccdB cassette of the working vector.
    barcode_kit
        The DMX barcodes a user holds, or a path to them. Read only where a read-back takes the
        barcode-ligation route.

    Returns
    -------
    ProjectPlan
        What the run resolved, and both stages planned under it.

    Raises
    ------
    ValueError
        If the proteins hold no record, if two records share a name, if a record's name carries
        no position group, if the stock directory keeps no vector or no entry vector, if a
        settings file names a key no build is written with, or on anything either stage refuses.
    KeyError
        If a resolved setting names an enzyme or a codon usage table this package does not ship.

    Examples
    --------
    >>> plan = plan_project("parts.fasta")  # doctest: +SKIP
    >>> plan.write("ap1/")  # doctest: +SKIP
    """
    chosen = resolve(proteins, stock=stock, overrides=_overrides(settings), name=name)
    made = plan_synthesis(
        chosen.synthesis, validate=True, handoff=True, prices=prices, barcode_kit=barcode_kit
    )
    return ProjectPlan(
        chosen,
        made,
        plan_igga(
            chosen.library,
            collection=made.collection,
            prices=prices,
            site=site,
            working_site=working_site,
            barcode_kit=barcode_kit,
        ),
    )


def _overrides(
    given: Mapping[str, object] | str | os.PathLike[str] | None,
) -> Mapping[str, object] | None:
    """Read the settings a run states, from a mapping it holds or the file naming them."""
    if given is None or isinstance(given, Mapping):
        return given
    return read_settings(given)


def _judged(stage: Project) -> tuple[Status | None, int]:
    """Return one stage's verdict and how many of its checks carry none at all.

    Both come off `mbio.protocol.report.reported_checks`, which is the row list the stage's own
    report is written from. A stage reporting nothing carries no verdict rather than a pass.
    """
    rows = [check for _, check in reported_checks(stage)]
    if not rows:
        return None, 0
    return worst(one.status for one in rows), sum(1 for one in rows if one.status is None)


def _links(directory: str, *, handoff: str = "") -> dict[str, str]:
    """Return what one stage's row opens, each a path below the project's directory."""
    found = {
        "protocol": f"{directory}/{PROTOCOL_DIR}/{INDEX_FILE}",
        "checks": f"{directory}/{CHECKS_FILE}",
    }
    if handoff:
        found["parts"] = f"{directory}/{handoff}"
    return found
