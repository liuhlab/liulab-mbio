"""What the three cheatsheet pages promise: one page a method, every base the package's own.

The pages are generated and never hand-edited. They are character-grid diagrams whose labels are
placed in `ch` units, so an edit to the bases slides every label after it and leaves a page that
still reads correctly — which is why a test that only matched strings would not have caught the
sheet these replace. That sheet printed an internal stuffer two bases longer than the method's.

`scripts/check_examples.py` holds the committed bytes to the builder, under the `docs` CI job.
These are the promises the builder itself makes, and they run in the gate.
"""

from __future__ import annotations

import importlib
import importlib.util
import re
import sys
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from mbio.bench.coverage import plan_coverage
from mbio.bench.pools import OligoLayout
from mbio.enzymes import enzymes
from mbio.io import read_record
from mbio.sequence import reverse_complement
from synbio.dmx.kit import CHAIN
from synbio.dmx.method import (
    ROUTE_INDEX_PCR,
    ROUTE_LIGATION,
    Design,
    Validation,
    readback_reactions,
    validation,
)
from synbio.igga import parts
from synbio.igga.bench import (
    LIGATION_SECONDS,
    SPRI_AFTER_DIGEST,
    SPRI_AFTER_LIGATION,
    RoundBench,
    digest_amount,
    ligation_amounts,
    pool_floor_ng_ul,
    transformation_amount,
)
from synbio.igga.method import IGGA, INTERFACE_OVERHANGS
from synbio.igga.protocols import assembly, creation

from ..html import Node, parse

if TYPE_CHECKING:
    from types import ModuleType

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "scripts"

#: What the retired hand-written sheet printed for the internal stuffer: the prefix and the core
#: with two bases that no record spells. The drift this whole effort exists to stop.
DRIFTED_STUFFER = "AAGTCTTCAGGCCCGGGCAGGAAGACAATTCCTTCC"

PAGES = ("golden-gate.html", "dmx.html", "igga.html")

#: What a row only one marking route runs reaches for, as `synbio.dmx.method` serves it. Each
#: one refuses the other route, so a row tagged for the wrong route is a row nothing can run.
ROUTE_EVIDENCE: dict[str, Callable[[Validation], object]] = {
    "Compress": lambda one: one.compressed,
    "Lyse": lambda one: one.compressed,
    "Mark in lysate": lambda one: one.compressions,
    "Pool and amplify": lambda one: readback_reactions(one),
    "Mark by index PCR": lambda one: one.index,
}


def _load(name: str, path: Path, *, package: bool = False) -> ModuleType:
    """Import one script, or the package beside it, without putting `scripts/` on `sys.path`."""
    found = sys.modules.get(name)
    if found is not None:
        return found
    spec = importlib.util.spec_from_file_location(
        name, path, submodule_search_locations=[str(path.parent)] if package else None
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # Registered before it runs, so a submodule's relative import resolves through `sys.modules`.
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Run the builder once, into a directory of its own."""
    _load("cheatsheet", SCRIPTS / "cheatsheet/__init__.py", package=True)
    script = _load("build_cheatsheets", SCRIPTS / "build_cheatsheets.py")
    out = tmp_path_factory.mktemp("cheatsheet")
    assert script.main(["--out", str(out)]) == 0
    return out


@pytest.fixture(scope="module")
def trees(built: Path) -> dict[str, Node]:
    """Each page, parsed."""
    return {name: parse((built / name).read_text()) for name in PAGES}


@pytest.fixture(scope="module")
def layout(built: Path) -> ModuleType:
    """The module that lays the pages out, loaded as the builder loads it."""
    return importlib.import_module("cheatsheet.pages")


@pytest.fixture(scope="module")
def round_bench() -> RoundBench:
    """One round's amounts: enough to call the step functions the round is made of."""
    return RoundBench(
        1,
        "N",
        destination_digest=digest_amount(("library", 6000)),
        donor_digest=digest_amount(("N part list", 3600), concentration_ng_ul=pool_floor_ng_ul()),
        ligation=ligation_amounts(("library, opened", 5970), ("N part list, released", 400)),
        transformation=transformation_amount(("round 1 ligation", 6370)),
        coverage=plan_coverage((4,), completeness=0.99)[0],
    )


def _bases(tree: Node) -> dict[str, str]:
    """Every run of four or more bases the page draws, to the row it was drawn in.

    The longest run at each place, not every substring of one: a run the package spells carries
    its substrings with it, and a run it does not is what this has to name.
    """
    return {
        run: row.text
        for row in tree.find_all(cls="bases")
        + tree.find_all(cls="seq")
        + tree.find_all(cls="frame")
        for run in re.findall(r"[ACGT]{4,}", row.text)
    }


def _spelled() -> list[str]:
    """Every base-level string the package spells, on either strand."""
    entry = read_record(REPO / "docs/examples/ap1-library/entry-vector.gb")
    layout = OligoLayout(length=350, enzyme=IGGA.entry_enzyme)
    cargo_entry, cargo_scar = INTERFACE_OVERHANGS["cargo"]
    site, spacer = layout.cutter.site, layout.spacer
    written = [
        entry.sequence,
        IGGA.internal_stuffer_prefix + IGGA.internal_stuffer_core,
        IGGA.external_stuffer_5,
        IGGA.external_stuffer_3,
        # What `mbio.bench.pools.build_oligo` writes either side of one fragment's span.
        site + spacer + cargo_entry,
        cargo_scar + reverse_complement(spacer) + reverse_complement(site),
        *CHAIN,
        *(one for pair in INTERFACE_OVERHANGS.values() for one in pair),
        *(one.site for one in enzymes()),
    ]
    complement = str.maketrans("ACGT", "TGCA")
    return [
        spelling
        for one in written
        for spelling in (one, one.translate(complement), reverse_complement(one))
    ]


def test_writes_one_page_a_method(built: Path) -> None:
    assert sorted(one.name for one in built.iterdir()) == sorted(PAGES)
    for name in PAGES:
        assert (built / name).read_text().startswith("<!DOCTYPE html>")


def test_the_internal_stuffer_is_the_methods_own(trees: dict[str, Node]) -> None:
    whole = IGGA.internal_stuffer_prefix + IGGA.internal_stuffer_core
    drawn = {row.text for row in trees["igga.html"].find_all(cls="bases")}
    assert whole in drawn
    assert not any(DRIFTED_STUFFER in row for row in drawn)


def test_every_run_of_bases_is_one_the_package_spells(trees: dict[str, Node]) -> None:
    spelled = _spelled()
    orphans: set[str] = set()
    for name, tree in trees.items():
        drawn = _bases(tree)
        # Every page draws bases, so finding none is this test passing on nothing.
        assert len(drawn) >= 4, name
        orphans |= {
            f"{name}: {run} in {row}"
            for run, row in drawn.items()
            if not any(run in one for one in spelled)
        }
    assert not orphans


def test_each_page_names_its_sources(trees: dict[str, Node]) -> None:
    feet = {name: tree.find_all(cls="pf")[0].text for name, tree in trees.items()}
    assert "Pryor" in feet["golden-gate.html"]
    assert "CC BY 4.0" in feet["golden-gate.html"]
    assert "Qian" in feet["dmx.html"]
    assert "Takacsi-Nagy" in feet["igga.html"]
    assert "CC BY 4.0" in feet["igga.html"]


def test_the_igga_round_ledger_is_the_round_the_protocol_runs(
    layout: ModuleType, round_bench: RoundBench
) -> None:
    """Somebody prints this sheet and follows it, so the round on it is the round that runs.

    It is not one pot. Pooling the two digests with the ligase would leave BsaI and BbsI cutting
    every junction T7 makes, so each row is held to the step `assembly` emits for it rather than
    to prose about the step.
    """
    opened, released = round_bench.ligation
    steps = {
        "digest-cleanup": assembly._digest_cleanup_step(round_bench, opened, released),
        "ligate": assembly._ligation_step(round_bench, opened, released),
        "ligation-cleanup": assembly._ligation_cleanup_step(round_bench),
        "electroporate": assembly._electroporation_step(round_bench),
        "grow": assembly._growth_step(round_bench, "kanamycin"),
    }
    rows = layout.round_rows()
    keys = list(rows)

    assert set(steps) <= set(rows)
    for key, step in steps.items():
        assert step.key == f"round-{round_bench.number}-{key}", key
    # A clean-up ends in a fresh tube, so neither it nor the step after it shares the one before.
    for key in ("digest-cleanup", "ligation-cleanup"):
        for row in (rows[key], rows[keys[keys.index(key) + 1]]):
            assert "same tube" not in row[-1], row
    # The ligation is a hold and not a Golden Gate: the enzymes left with the clean-up before it.
    assert not steps["ligate"].programs
    assert f"{LIGATION_SECONDS // 60} min" in rows["ligate"][3]
    # A cycled program names the two temperatures it alternates; a hold names none.
    assert "°C" not in rows["ligate"][3], rows["ligate"]
    assert f"{SPRI_AFTER_DIGEST:g}" in " ".join(rows["digest-cleanup"])
    assert f"{SPRI_AFTER_LIGATION:g}" in " ".join(rows["ligation-cleanup"])
    # `assembly_program` and its end soak belong outside the rounds, and the round reaches
    # neither. Only one step on this sheet soaks: fragment assembly, which uses BsmBI entry and
    # runs NEB's T4 kit cycling whole. The transfer does not, its tube holding the blunt-refusing
    # ligase in PEG, which the page's own material rule forbids heating.
    assert not hasattr(assembly, "assembly_program")
    assert not [key for key, row in rows.items() if layout.SOAK in " ".join(row)]
    soaked = [
        row[0]
        for row in layout.igga_rows()
        if not isinstance(row, str) and layout.SOAK in " ".join(row)
    ]
    assert soaked == [layout.row_label("Fragment assembly")]


def test_a_dmx_row_only_one_route_runs_names_that_route(layout: ModuleType) -> None:
    """A reader on the other route must not lyse a plate their own route never pours.

    `Validation` already refuses the plates and the reagents of the route a read does not run,
    so each tagged row is held to that refusal rather than to prose about the two routes.
    """
    designs = (Design("one", 4),)
    runs = {route: validation(route, designs, 1) for route in (ROUTE_LIGATION, ROUTE_INDEX_PCR)}
    assert set(layout.ROUTE_ONLY) == set(ROUTE_EVIDENCE)
    for name, reach in ROUTE_EVIDENCE.items():
        runs_on = layout.ROUTE_ONLY[name]
        other = runs[ROUTE_INDEX_PCR if runs_on is ROUTE_LIGATION else ROUTE_LIGATION]
        mine = runs[runs_on]
        assert mine is not None
        assert other is not None
        reach(mine)
        with pytest.raises(ValueError, match=f"only the {runs_on.name} route"):
            reach(other)
        assert runs_on.name in layout.row_label(name), name
    tagged = {
        row[0] for row in layout.dmx_rows() if not isinstance(row, str) and "class='in'" in row[0]
    }
    assert tagged == {layout.row_label(name) for name in layout.ROUTE_ONLY}


def test_the_sequence_row_reads_each_routes_address_space_off_the_route(
    layout: ModuleType,
) -> None:
    """How many plates one flow cell tells apart is the route's number, not a typed one.

    `plate_axis` is what a run is refused past, and the two routes differ, so the row reads
    both off the routes rather than off a count somebody made once.
    """
    rows = {one[0]: one for one in layout.dmx_rows() if not isinstance(one, str)}
    reads = rows[layout.row_label("Sequence")][3]

    assert ROUTE_LIGATION.plate_axis != ROUTE_INDEX_PCR.plate_axis
    assert f"{ROUTE_LIGATION.plate_axis} plates by ligation" in reads
    assert f"{ROUTE_INDEX_PCR.plate_axis} by index PCR" in reads


def test_the_recode_row_names_every_enzyme_a_block_is_held_clear_of(layout: ModuleType) -> None:
    """A block recoded against two enzymes is still refused for carrying any of the others.

    `parts.block_enzymes` holds a block clear of the method's three roles and of what is
    reserved, so the row reads off that tuple instead of naming the two enzymes a round runs.
    """
    held = tuple(one.name for one in parts.block_enzymes(IGGA))
    assert len(held) > 2
    row = next(one for one in layout.igga_rows() if not isinstance(one, str) and "Recode" in one[0])
    for name in held:
        assert name in row[4], name


def test_the_pool_pcr_rows_carry_the_band_that_is_published_and_no_other(
    layout: ModuleType,
) -> None:
    """One of the two pool PCRs has a published cycle count and the other has none.

    The band follows the pool's own length, so it is read off `pool_cycles` rather than typed,
    and only the reaction nobody published a count for says so.
    """
    fewest, most = creation.pool_cycles(layout.facts.OLIGO.length)
    rows = {one[0]: one for one in layout.dmx_rows() if not isinstance(one, str)}
    first = rows[layout.row_label("PCR 1")][3]
    second = rows[layout.row_label("PCR 2")][3]
    assert f"{fewest} to {most}" in first
    assert "nobody" not in first.lower()
    assert f"{fewest} to {most}" not in second
    assert "nobody" in second.lower()


def test_the_transfer_row_uses_the_cargos_overhangs(layout: ModuleType) -> None:
    """The final transfer frees and joins the cargo on its own overhangs, not the outer cassette."""
    row = next(
        one for one in layout.igga_rows() if not isinstance(one, str) and "Transfer" in one[0]
    )
    outcome = row[4]
    assert IGGA.entry_overhang in outcome
    assert IGGA.scar_overhang in outcome
    for outer in INTERFACE_OVERHANGS["working cassette"]:
        assert outer not in outcome


def test_the_dmx_oligo_filler_reflects_screening_and_gc_compensation(
    trees: dict[str, Node],
) -> None:
    """The oligo filler is screened and GC-aimed, never described as genuinely random."""
    text = trees["dmx.html"].text.lower()
    assert "genuinely random" not in text
    assert "random but seeded" not in text
    assert "gc-aimed" in text
    assert "screened" in text
