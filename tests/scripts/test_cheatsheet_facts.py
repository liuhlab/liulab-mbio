"""The values the cheatsheet pages copy, held to the modules that own them.

`scripts/cheatsheet/facts.py` reads almost every number off the package. A few it copies, because
reading them would widen a public surface for one page builder: the NEB reaction volumes
`mbio.bench.goldengate` keeps private. These tests reach into the private names on purpose, and
fail the moment a copy and its source part.
"""

from __future__ import annotations

import importlib
import importlib.util
import sys
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from mbio.bench import goldengate
from synbio.dmx.method import ROUTE_INDEX_PCR, ROUTE_LIGATION
from synbio.igga.method import IGGA
from synbio.igga.vector import cargo_enzyme

if TYPE_CHECKING:
    from types import ModuleType

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"


@pytest.fixture(scope="module")
def facts() -> ModuleType:
    """The page builder's facts, imported as the builder imports them."""
    if "cheatsheet" not in sys.modules:
        spec = importlib.util.spec_from_file_location(
            "cheatsheet",
            SCRIPTS / "cheatsheet/__init__.py",
            submodule_search_locations=[str(SCRIPTS / "cheatsheet")],
        )
        assert spec is not None
        assert spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        # Registered before it runs, so a submodule's relative import resolves through it.
        sys.modules["cheatsheet"] = module
        spec.loader.exec_module(module)
    return importlib.import_module("cheatsheet.facts")


def test_every_copied_volume_follows_the_one_the_reaction_is_built_from(facts: ModuleType) -> None:
    """The page's volumes are copies, so each drifts the moment the reaction's own changes."""
    assert facts.MASTER_MIX_VOLUMES == goldengate._MASTER_MIX_VOLUMES
    assert facts.KIT_VOLUME_UL == goldengate._KIT_VOLUME_UL
    assert facts.KIT_BUFFER_UL == goldengate._KIT_BUFFER_UL
    assert facts.ACTIVATOR_UL == goldengate._ACTIVATOR_UL
    assert set(facts.NEEDS_ACTIVATOR) == goldengate._NEEDS_ACTIVATOR


def test_each_route_prints_the_depth_it_calls_a_well_at(facts: ModuleType) -> None:
    printed = {row[0]: row for row in facts.ROUTES}
    ligation, index = printed["Barcode ligation"], printed["Index PCR"]
    assert f"above {ROUTE_LIGATION.wanted_reads} reads" in ligation[3]
    assert f"above {ROUTE_INDEX_PCR.wanted_reads} reads" in index[3]
    assert f"{ROUTE_INDEX_PCR.tolerable_reads} to {ROUTE_INDEX_PCR.wanted_reads}" in index[4]


def test_each_route_prints_the_address_space_it_reaches(facts: ModuleType) -> None:
    printed = {row[0]: row for row in facts.ROUTES}
    assert printed["Barcode ligation"][2].endswith(f"= {ROUTE_LIGATION.capacity:,}")
    assert printed["Index PCR"][2].endswith(f"= {ROUTE_INDEX_PCR.capacity:,}")


def test_cargo_candidates_are_only_enzymes_the_transfer_can_actually_pick(
    facts: ModuleType,
) -> None:
    """Only enzymes `cargo_enzyme` can pick on an empty pot may be labelled as transfer candidates.

    `cargo_candidates` includes 3-base cutters such as SapI and BspQI that `cargo_enzyme` always
    rejects against the 4-base interface overhangs.
    """
    eligible = tuple(one.name for one in cargo_enzyme((), scheme=IGGA).search.free)
    assert eligible == facts.CARGO_CANDIDATES
    assert "SapI" not in facts.CARGO_CANDIDATES
    assert "BspQI" not in facts.CARGO_CANDIDATES
