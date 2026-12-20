"""`plan_dmx`: the way in. One build file in, one protocol page out.

A run reads designs the lab already holds, so there is no DNA to design and no record to write:
what a plan is here is the protocol someone works through, as a run of one through
`mbio.cloning.plan.as_project`. A run of one is written as one page, so what the build says
about the shape of the run rides on that page rather than on an index of one.

The run is one protocol in three sections, as `synbio.igga` has rendered these same steps
since it first chained them.
"""

import os
from dataclasses import dataclass, replace
from pathlib import Path

from mbio.checks import counted
from mbio.cloning.plan import as_project
from mbio.protocol.model import Check as Badge
from mbio.protocol.model import Item, Project, Protocol, Topic, citing
from mbio.protocol.render import write_run_files
from mbio.protocol.report import write_checks
from synbio.dmx.build import Build, read_build, read_designs
from synbio.dmx.kit import KIT_ENV, Kit, read_kit
from synbio.dmx.method import (
    BARCODE_FILES,
    PICKED_PLATE,
    ROUTE_LIGATION,
    SOURCES,
    VALIDATION_TITLE,
    WELL_CALLS,
    Design,
    Validation,
    barcode_assignments,
    marking_stock,
    readback_coverage,
    readback_oligos,
    readback_primer_order,
    selected_on,
    validation,
    validation_equipment,
    validation_materials,
)
from synbio.dmx.references import facts, resolve
from synbio.dmx.steps import pooled_plates, validation_steps


@dataclass(frozen=True, slots=True)
class Files:
    """The files a read-back plan writes.

    Parameters
    ----------
    protocol_data
        The run as one JSON file, which ``protocol render`` turns back into the page.
    protocol
        The interactive bench protocol, as one self-contained HTML page rendered from
        `protocol_data`.
    reports
        The checks in JSON and HTML.
    """

    protocol_data: Path
    protocol: Path
    barcode_sheets: tuple[Path, ...] = ()
    reports: tuple[Path, ...] = ()

    @property
    def paths(self) -> tuple[Path, ...]:
        """The protocol, the route-specific sheets and the checks."""
        return (self.protocol_data, self.protocol, *self.barcode_sheets, *self.reports)


@dataclass(frozen=True, slots=True)
class ReadBackPlan:
    """One planned read-back: which designs are read, on which route, and what that takes.

    Parameters
    ----------
    build
        What this run chose: its designs, its archive, its route and its floor.
    designs
        Every design the sheet named, before the floor chose among them.
    validation
        What reading the chosen designs back takes: the wells, the plates and the depth.
    kit
        The barcode file read at planning time, if supplied and used by this route.
    """

    build: Build
    designs: tuple[Design, ...]
    validation: Validation
    kit: Kit | None = None

    @property
    def references(self) -> dict[str, str]:
        """What this run resolved of each set: its source, version, scope, coverage and origin."""
        return reference_facts((self.validation,), self.kit)

    @property
    def archive(self) -> Item:
        """The plate of clonal stock each design is spotted from, which this run only reads."""
        return Item(
            self.build.archive,
            f"one clonal stock a design, {len(self.designs)} of them, sealed and frozen",
            storage="-80 °C glycerol stock",
        )

    def protocol(self) -> Protocol:
        """Return the page someone works through, its three sections labelled."""
        one = self.validation
        stock = marking_stock(one)
        return citing(
            Protocol(
                f"{VALIDATION_TITLE}: {one.route.name}",
                summary=(
                    f"Take {counted(len(one.designs), 'archived design')} to {one.wells} clonal "
                    "wells, "
                    "mark each well so sequencing says which well it came from, and call a pass "
                    "or a fail per well."
                ),
                overview=self._overview(),
                highlights=self._highlights(),
                consumes=(self.archive, *((stock,) if stock else ())),
                produces=(PICKED_PLATE, WELL_CALLS),
                materials=validation_materials(one),
                files=BARCODE_FILES if one.route is ROUTE_LIGATION else (),
                oligos=readback_oligos(one),
                order_sheet=BARCODE_FILES[1] if one.route is ROUTE_LIGATION else "",
                equipment=validation_equipment(one),
                plates=one.plates,
                steps=validation_steps(one),
                sources=dict(SOURCES),
            )
        )

    def chain(self) -> Project:
        """Return the run as a project of one, carrying why it is shaped as it is.

        The run's own checks carry the coverage statement: which of the route's read-back PCRs
        this run could predict a product for, and which input it lacked. A clean run writes it
        too, because a reaction nothing could judge is read off the report and never off the
        absence of one.
        """
        one = readback_coverage(self.validation, self.kit)
        return replace(
            as_project(self.protocol()),
            title=self.build.name,
            background=self._background(),
            checks=(Badge(one.name, one.status, one.detail),),
        )

    def write(self, directory: str | os.PathLike[str]) -> Files:
        """Write the run's data and its page into `directory`.

        The directory is made when it is not there, the files are named by
        `mbio.protocol.render`, and a second run over the same inputs writes the same
        bytes. A run of one protocol is one page, so nothing here is a folder.

        Raises
        ------
        ValueError
            If a check fails. The reports are written and order export stops.
        """
        out = Path(directory)
        pending = _barcode_sheets(self.validation, self.kit)
        project = self.chain()
        reports = write_checks(project, out, references=self.references)
        written = write_run_files(project, out)
        sheets = write_barcode_sheets(pending, out)
        return Files(written.data, written.page, sheets, reports)

    def _overview(self) -> dict[str, str]:
        """Return the facts a reader scans before starting."""
        one = self.validation
        return {
            "Designs": f"{len(one.designs)} of {len(self.designs)} on the sheet",
            "Route": one.route.name,
            "Wells": f"{one.wells} over {counted(len(one.picked), 'picked plate')}",
            "Selection": selected_on(one.selection),
            **self.references,
        }

    def _highlights(self) -> tuple[str, ...]:
        """Return what those facts mean, a sentence each."""
        return (
            "A design is read back as a name and a count of the pieces it was built from, never "
            "as bases, so any clonal stock this lab holds can be read back here.",
            f"The bench is sized from the {counted(len(self.validation.designs), 'design')} read "
            "and not "
            "from the sheet, so a design the floor leaves out costs no well, no plate and no "
            "reagent.",
        )

    def _background(self) -> tuple[Topic, ...]:
        """Return why the run is shaped as it is, a topic at a time."""
        one = self.validation
        floor = (
            "every design on the sheet, which a floor of zero does"
            if one.floor == 0
            else f"every design built from {counted(one.floor, 'fragment')} or more"
        )
        pooled = counted(len(pooled_plates(one)), "plate")
        apart = counted(one.route.plate_axis, "plate")
        return (
            Topic(
                "Which designs are read back",
                (
                    f"This run reads {floor}: {len(one.designs)} of {len(self.designs)}. The "
                    "rest stay polyclonal and are never read one design at a time.",
                    f"Every design is spotted from {self.build.archive}, which this run reads a "
                    "copy of and never changes. A design whose spot grows nothing has no clone "
                    "to read, and is re-transformed before anyone re-synthesises it.",
                ),
            ),
            Topic(
                "How a well is told from the rest",
                (
                    f"The {one.route.name} route marks each well: {one.route.marking}. The other "
                    "route marks the same wells a different way, and the picking, the pass rule "
                    "and the reformat are the same either way.",
                    "A well's marks are worked out from where the well is rather than looked up, "
                    "so a demultiplexer can check an address instead of trusting a file. One "
                    f"axis of the address is the plate: this run pools {pooled}, and the marks "
                    f"tell {apart} apart on one flow cell.",
                    f"A well is called above {one.route.wanted_reads} reads. The other route's "
                    "floor is not a stricter or a looser setting of the same scale, so neither "
                    "number carries over to the other route.",
                ),
            ),
        )


def _kit_for(one: Validation, override: Kit | str | os.PathLike[str] | None = None) -> Kit | None:
    """Resolve the barcode kit only on the route that uses it.

    `override` wins over `KIT_ENV`, which wins over the method's own default, which ships no
    sequence at all.
    """
    if one.route is not ROUTE_LIGATION:
        return None
    if isinstance(override, Kit):
        return override
    named = override if override is not None else os.environ.get(KIT_ENV)
    return read_kit(named) if named else None


def reference_facts(validations: tuple[Validation, ...], kit: Kit | None) -> dict[str, str]:
    """Describe the reference sets each requested route rests on, as this run resolved them."""
    return facts(resolve(validations, kit))


def prepare_barcode_sheets(
    validations: tuple[Validation, ...],
    barcode_kit: Kit | str | os.PathLike[str] | None = None,
) -> tuple[dict[str, str], dict[str, str]]:
    """Return the sheets and the source of their assignments from the same read."""
    ligation = next((one for one in validations if one.route is ROUTE_LIGATION), None)
    kit = _kit_for(ligation, barcode_kit) if ligation else None
    sheets = _barcode_sheets(ligation, kit) if ligation else {}
    return sheets, reference_facts(validations, kit)


def _barcode_sheets(one: Validation, kit: Kit | None) -> dict[str, str]:
    """Use the same kit for the assignments and their source report."""
    if one.route is not ROUTE_LIGATION:
        return {}
    one.check_barcode_capacity()
    return dict(
        zip(BARCODE_FILES, (barcode_assignments(one, kit), readback_primer_order(one)), strict=True)
    )


def write_barcode_sheets(contents: dict[str, str], directory: Path) -> tuple[Path, ...]:
    """Write the checked assignment and primer orders beside the protocol."""
    sheets = []
    for name, content in contents.items():
        path = directory / name
        path.write_text(content, encoding="utf-8")
        sheets.append(path)
    return tuple(sheets)


def plan_dmx(
    build: Build | str | os.PathLike[str],
    *,
    by_fragments: bool = False,
    barcode_kit: Kit | str | os.PathLike[str] | None = None,
) -> ReadBackPlan:
    """Plan the read-back `build` asks for: which designs, on which route, and what that takes.

    Parameters
    ----------
    build
        What this run chooses, or a path to the JSON holding it;
        `synbio.dmx.build.read_build` reads one. It names the designs sheet by path.
    by_fragments
        Whether each fragment count takes barcoding plates of its own, so that a plate is
        pooled and amplified as one fragment count rather than as a mixture of them. A habit of
        the lab running the verb rather than a number this package sourced, which is why it is
        asked for on the command line: `docs/adr/0022-a-lab-habit-goes-in-the-skill.md`.
    barcode_kit
        The 96 barcodes a user holds, or a path to the file holding them;
        `synbio.dmx.kit.read_kit` reads one. Overrides `synbio.dmx.kit.KIT_ENV`, and the
        plan records which copy it read. Only the barcode ligation route marks with them, so
        a run on the other route resolves the same references with one as without.

    Returns
    -------
    ReadBackPlan
        The plan, whose `write` puts the run's data and its page in one directory.

    Raises
    ------
    ValueError
        If the build, its designs sheet or the supplied barcode kit is invalid, or its floor
        reads no design back.

    Examples
    --------
    >>> plan_dmx("build.json").validation.wells  # doctest: +SKIP
    8
    """
    one = build if isinstance(build, Build) else read_build(build)
    designs = read_designs(one.designs)
    sized = validation(
        one.marking_route,
        designs,
        one.validate_from,
        selection=one.selection,
        index_plate=one.index_plate,
        by_fragments=by_fragments,
    )
    if sized is None:
        raise ValueError(
            f"validate_from is {one.validate_from}, and no design on {os.fspath(one.designs)} is "
            f"built from that many fragments: {counted(len(designs), 'design')} read, "
            "none of them back"
        )
    return ReadBackPlan(one, designs, sized, _kit_for(sized, barcode_kit))
