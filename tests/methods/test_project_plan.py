"""The project entry point: the whole AP-1 project from its grouped proteins and nothing else.

A project owner states the proteins. The position groups come off the record names, every dial
off the method, and the lab's standing stock off the directory the proteins sit in, so a run
that means to change one states that one and the export says which. Each stage is then written
into a directory of its own and read there, and the overview links those directories rather than
restating what they say.
"""

import json
from dataclasses import fields
from pathlib import Path

import pytest
from typer.testing import CliRunner

from mbio.checks import worst
from mbio.sequence import SequenceRecord
from mbio.snapgene import write_dna
from synbio.cli import app
from synbio.igga.collection import COLLECTION_FILE, read_collection
from synbio.igga.method import IGGA
from synbio.igga.plan import PARTS_FILE, plan_igga, read_part_lists
from synbio.igga.project import Build
from synbio.igga.vector import entry_cassette
from synbio.project import settings as project_settings
from synbio.project.overview import OVERVIEW_DATA, OVERVIEW_PAGE
from synbio.project.plan import LIBRARY_DIR, SYNTHESIS_DIR, plan_project
from synbio.project.settings import (
    DEFAULTS,
    FROM_PROTEINS,
    LAB_STOCK,
    LIBRARY_ONLY,
    METHOD_DEFAULT,
    OVERRIDE,
    SETTINGS_FILE,
    SYNTHESIS_ONLY,
    resolve,
)

#: The published project: 72 proteins in three groups, and the lab stock kept beside them.
DEMO = Path(__file__).parents[2] / "docs" / "examples" / "ap1-library"
PROTEINS = DEMO / "parts.fasta"

#: What the demo's own run is called and where its ccdB cassette goes, the two things a project
#: states about this library that the method cannot state for it.
NAME = "AP-1 DESynR"
WORKING_SITE = "EGFP"

#: The three groups the record names carry, and how many parts fill each.
GROUPS = {"N": 24, "DBD": 24, "C": 24}


@pytest.fixture(scope="module")
def settings():
    """What the proteins alone resolve, which costs nothing but reading their names."""
    return resolve(PROTEINS)


@pytest.fixture(scope="module")
def planned():
    """The whole AP-1 project as its owner plans it, from the proteins and two statements."""
    return plan_project(PROTEINS, name=NAME, working_site=WORKING_SITE, prices=DEMO / "prices.csv")


@pytest.fixture(scope="module")
def written(planned, tmp_path_factory):
    """That project written out: the directory it went into, and the files it reports."""
    out = tmp_path_factory.mktemp("project")
    return out, planned.write(out)


def test_the_ap1_proteins_alone_resolve_every_setting_the_stages_run_under(settings) -> None:
    lists = read_part_lists(settings.build.parts, settings.positions)

    assert settings.positions == tuple(GROUPS)
    assert {name: len(one) for name, one in zip(GROUPS, lists, strict=True)} == GROUPS
    # Every identifier survives under the group its own name carries.
    for group, one in zip(GROUPS, lists, strict=True):
        assert all(name.startswith(f"{group}_") for name in one), group
    assert sum(len(one) for one in lists) == 72
    # Nothing was stated: every setting came from the method, the proteins or the lab's shelf.
    assert set(settings.origins.values()) == {METHOD_DEFAULT, FROM_PROTEINS, LAB_STOCK}
    assert {key for key, origin in settings.origins.items() if origin == METHOD_DEFAULT} == set(
        DEFAULTS
    )
    # Each stage reads a build naming only what that stage takes.
    assert [key for key in LIBRARY_ONLY if getattr(settings.synthesis, key) is not None] == []
    assert [
        key for key in SYNTHESIS_ONLY if getattr(settings.library, key) not in (None, (), {}, "")
    ] == []


def test_each_stage_build_reads_the_whole_and_differs_in_its_own_keys_alone(settings) -> None:
    whole = settings.build

    # Which keys the published project's stage copies read otherwise, read off the AP-1
    # project itself: the rest of its stage-only keys are at the value nothing names already.
    assert _differing(whole, settings.synthesis) == {"completeness"}
    assert _differing(whole, settings.library) == {
        "parts",
        "primers",
        "carrier",
        "validate_from",
        "routes",
    }


@pytest.mark.parametrize("key", ["vector", "nonesuch"])
def test_a_stage_cannot_drop_a_key_no_build_may_leave_unnamed(settings, key, monkeypatch) -> None:
    monkeypatch.setattr(project_settings, "LIBRARY_ONLY", (*LIBRARY_ONLY, key))

    with pytest.raises(KeyError, match=key):
        _ = settings.synthesis


def _differing(whole: Build, stage: Build) -> set[str]:
    """Which of a build's keys one stage's own copy reads otherwise."""
    return {
        one.name for one in fields(Build) if getattr(whole, one.name) != getattr(stage, one.name)
    }


def test_the_project_plans_both_stages_and_the_overview_says_what_they_say(planned) -> None:
    shown = planned.overview()
    stages = {one["name"]: one for one in shown["stages"]}

    assert planned.parts == GROUPS
    assert len(planned.synthesis.parts) == 72
    assert planned.library.constructs == 24 * 24 * 24
    # The handoff keeps every identifier under its own group.
    collection = planned.synthesis.collection
    assert collection.positions == tuple(GROUPS)
    assert {name: len(collection.grouped(name)) for name in GROUPS} == GROUPS
    # No verdict on the overview is its own: each is read off the stage's own report, and the
    # project's is the worst of them.
    assert shown["name"] == NAME
    assert shown["status"] == planned.status
    assert set(stages) == {"Fragment synthesis", "iGGA"}
    assert [one["directory"] for one in shown["stages"]] == [SYNTHESIS_DIR, LIBRARY_DIR]


def test_the_overview_reads_every_verdict_off_the_report_that_stage_wrote(written) -> None:
    """A stage's row is the worst of its own report's rows, and counts those nothing judged.

    The report carries each protocol's own audit beside the gate's checks, and a verdict taken
    from the gate alone called a stage a pass while its report showed three checks nothing
    could judge.
    """
    out, _ = written
    shown = json.loads((out / OVERVIEW_DATA).read_text(encoding="utf-8"))

    for stage in shown["stages"]:
        report = json.loads((out / stage["directory"] / "checks.json").read_text(encoding="utf-8"))
        held = [row["status"] for row in report["checks"]]
        assert stage["status"] == worst(held), stage["name"]
        assert stage["unevaluated"] == held.count(None), stage["name"]
    # Both stages do carry a check nothing could judge, so the agreement above is about something.
    assert all(one["unevaluated"] for one in shown["stages"])
    assert shown["unevaluated"] == sum(one["unevaluated"] for one in shown["stages"])
    assert shown["status"] == worst(one["status"] for one in shown["stages"])


def test_each_stage_is_written_where_it_is_read_on_its_own(planned, written) -> None:
    out, files = written
    shown = json.loads((out / OVERVIEW_DATA).read_text(encoding="utf-8"))

    assert (out / SETTINGS_FILE).is_file()
    assert (out / OVERVIEW_PAGE).is_file()
    # Everything the overview links is there, so a reader opens one stage and needs nothing else.
    for stage in shown["stages"]:
        for path in stage["links"].values():
            assert (out / path).is_file(), path
    # The order sheet is fragment synthesis's, and the rounds plan no order at all.
    assert (out / SYNTHESIS_DIR / PARTS_FILE).is_file()
    assert (out / SYNTHESIS_DIR / COLLECTION_FILE).is_file()
    assert not (out / LIBRARY_DIR / PARTS_FILE).exists()
    assert set(files.paths) == {one for one in files.paths if one.is_file()}


def test_the_same_collection_plans_the_same_library_through_the_standalone_planner(
    planned, written, settings
) -> None:
    out, _ = written

    alone = plan_igga(
        settings.library,
        collection=out / SYNTHESIS_DIR / COLLECTION_FILE,
        working_site=WORKING_SITE,
    )

    assert str(alone.product.sequence) == str(planned.library.product.sequence)
    assert alone.constructs == planned.library.constructs
    assert alone.status == planned.library.status


def test_an_override_is_exported_beside_the_defaults_it_did_not_replace() -> None:
    stated = resolve(PROTEINS, overrides={"host": "mouse", "validate_from": None, "routes": []})
    shown = stated.exported()

    assert shown["settings"]["host"] == "mouse"
    assert shown["origins"]["host"] == OVERRIDE
    assert shown["origins"]["oligo_length"] == METHOD_DEFAULT
    assert shown["settings"]["oligo_length"] == DEFAULTS["oligo_length"]
    # A setting written as null takes its key away, back to the method naming none.
    assert "validate_from" not in shown["settings"]
    assert shown["settings"]["routes"] == []
    assert stated.build.validate_from is None
    # The export names a file and never the directory it was read from.
    assert shown["settings"]["vector"] == "vector.gb"


#: Three part lists of two members each, named so a record says which group it fills.
LISTS = (
    {"N_a": "MKTAEK", "N_b": "MKTCEK"},
    {"bZIP_a": "WQAFAK", "bZIP_b": "WQAYAK"},
    {"C_a": "MKTHGK", "C_b": "MKTWGK"},
)


def pad(length: int) -> str:
    """`length` bases spelling no site any of the method's enzymes reads."""
    return ("TA" * length)[:length]


def write_stock(directory: Path) -> Path:
    """Write the proteins and the standing stock a project resolves beside them."""
    directory.mkdir(parents=True, exist_ok=True)
    proteins = directory / "parts.fasta"
    proteins.write_text(
        "".join(f">{name}\n{one}\n" for group in LISTS for name, one in group.items()),
        encoding="utf-8",
    )
    write_dna(
        SequenceRecord(
            pad(80) + IGGA.internal_stuffer + pad(80), topology="circular", name="shelf"
        ),
        directory / "vector.dna",
    )
    write_dna(
        SequenceRecord(
            pad(80) + entry_cassette(IGGA).bases + pad(80), topology="circular", name="entry"
        ),
        directory / "entry-vector.dna",
    )
    (directory / "primers.tsv").write_text(
        (DEMO / "primers.tsv").read_text(encoding="utf-8"), encoding="utf-8"
    )
    return proteins


def test_one_command_plans_the_whole_project_and_prints_what_it_wrote(tmp_path) -> None:
    proteins = write_stock(tmp_path / "shelf")
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps({"host": "e-coli-k12", "batch_size": 8}), encoding="utf-8")
    out = tmp_path / "project"

    result = CliRunner().invoke(
        app,
        [
            "project",
            "plan",
            str(proteins),
            "--out",
            str(out),
            "--settings",
            str(settings),
            "--stock",
            str(proteins.parent),
            "--name",
            "shelf library",
            "--prices",
            str(DEMO / "prices.csv"),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "shelf library" in result.output
    exported = json.loads((out / SETTINGS_FILE).read_text(encoding="utf-8"))
    assert exported["settings"]["host"] == "e-coli-k12"
    assert exported["origins"]["host"] == OVERRIDE
    assert exported["origins"]["name"] == OVERRIDE
    assert read_collection(out / SYNTHESIS_DIR / COLLECTION_FILE).positions == ("N", "bZIP", "C")
    assert (out / OVERVIEW_PAGE).is_file()


def test_a_project_whose_shelf_keeps_no_entry_vector_says_which_record_it_wanted(
    tmp_path,
) -> None:
    proteins = write_stock(tmp_path / "shelf")
    (proteins.parent / "entry-vector.dna").unlink()

    result = CliRunner().invoke(
        app, ["project", "plan", str(proteins), "--out", str(tmp_path / "project")]
    )

    assert result.exit_code == 1
    assert "entry_vector" in result.output
    assert "entry-vector.gb" in result.output
