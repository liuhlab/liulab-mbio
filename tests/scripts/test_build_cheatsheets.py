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
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from mbio.bench.coverage import plan_coverage
from mbio.bench.pools import OligoLayout
from mbio.enzymes import enzymes
from mbio.io import read_record
from mbio.sequence import reverse_complement
from synbio.dmx.kit import CHAIN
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
from synbio.igga.protocols import assembly

from ..html import Node, parse

if TYPE_CHECKING:
    from types import ModuleType

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "scripts"

#: What the retired hand-written sheet printed for the internal stuffer: the prefix and the core
#: with two bases that no record spells. The drift this whole effort exists to stop.
DRIFTED_STUFFER = "AAGTCTTCAGGCCCGGGCAGGAAGACAATTCCTTCC"

PAGES = ("golden-gate.html", "dmx.html", "igga.html")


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
    assert soaked == ["<b>Fragment assembly</b>"]
