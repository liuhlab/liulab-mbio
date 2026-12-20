"""The `synthesis` verbs: fragment assembly on its own, with validation only when asked.

Fragment synthesis owns the blocks and the cargo clones they make. The library the rounds
build is `igga plan`'s, so nothing here writes a round, a destination vector or a final
transfer, and a reader of the directory this writes needs no library plan to follow it.

`igga-plan` is the same order planned for an iGGA library: it exports the part collection
the rounds start from, and still runs none of them. What that collection travels as is
`igga plan`'s to read, from wherever it has been put.
"""

import json
import re
from pathlib import Path

import pytest
from typer.testing import CliRunner

from mbio.io import read_record
from mbio.protocol import read_project
from mbio.sequence import SequenceRecord
from mbio.snapgene import write_dna
from synbio.cli import app
from synbio.dmx.method import VALIDATION_TITLE
from synbio.igga.collection import COLLECTION_FILE, read_collection
from synbio.igga.method import IGGA
from synbio.igga.protocols.creation import CREATION
from synbio.igga.protocols.run import RECOVERY, SELECTIVE
from synbio.igga.vector import entry_cassette
from synbio.synthesis import plan_synthesis

LISTS = (
    {"N_a": "MKTAEK", "N_b": "MKTCEK"},
    {"bZIP_a": "WQAFAK", "bZIP_b": "WQAYAK"},
    {"C_a": "MKTHGK", "C_b": "MKTWGK"},
)

#: The one primer set this repo ships, which is what lets a build design an oligo pool at all.
PRIMERS = Path(__file__).parents[2] / "docs" / "examples" / "ap1-library" / "primers.tsv"

#: The build every test here plans: three positions of two members, read back from no fragments
#: up on one route, so the validation stage is there to ask for.
BUILD = {
    "name": "shelf",
    "positions": ["N", "bZIP", "C"],
    "parts": "parts.fasta",
    "vector": "vector.dna",
    "entry_vector": "entry-vector.dna",
    "host": "e-coli-k12",
    "oligo_length": 350,
    "batch_size": 96,
    "completeness": 0.99,
    "primers": "primers.tsv",
    "validate_from": 0,
    "routes": ["index PCR"],
    "seed": 7,
}


def plain(text: str) -> str:
    """The output with rich's styling taken off, which splits an option's first dash."""
    return re.sub(r"\x1b\[[0-9;]*m", "", text)


#: What a build names that only fragment synthesis makes something of, so a plan given parts
#: already made is refused for naming any of them.
SYNTHESIS_ONLY = ("primers", "validate_from", "routes")


def write_inputs(directory: Path, *, fragments: bool = True) -> Path:
    """Write the parts FASTA, the vectors, the primer set and the build naming them.

    Without `fragments` the build names nothing only fragment synthesis makes something of --
    no primer set, no read-back floor and no route -- which is the build a plan made from a
    part collection is given.
    """
    (directory / "parts.fasta").write_text(
        "".join(f">{name}\n{protein}\n" for one in LISTS for name, protein in one.items())
    )
    write_dna(
        SequenceRecord("TA" * 100, topology="circular", name="bare"), directory / "vector.dna"
    )
    write_dna(
        SequenceRecord(
            "TA" * 40 + entry_cassette(IGGA).bases + "TA" * 40, topology="circular", name="entry"
        ),
        directory / "entry-vector.dna",
    )
    (directory / "primers.tsv").write_text(PRIMERS.read_text(encoding="utf-8"), encoding="utf-8")
    chooses = (
        BUILD if fragments else {key: BUILD[key] for key in BUILD if key not in SYNTHESIS_ONLY}
    )
    build = directory / "project.json"
    build.write_text(json.dumps(chooses), encoding="utf-8")
    return build


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    """The build file, written once for every test here."""
    return write_inputs(tmp_path_factory.mktemp("synthesis"))


@pytest.fixture(scope="module")
def exported(tmp_path_factory):
    """One `synthesis igga-plan` run: the build it read, and the directory it wrote."""
    directory = tmp_path_factory.mktemp("igga-synthesis")
    build = write_inputs(directory, fragments=False)
    out = directory / "order"
    result = CliRunner().invoke(
        app, ["synthesis", "igga-plan", str(build), "--out", str(out), "--pattern", r"^{position}_"]
    )
    assert result.exit_code == 0, plain(result.output)
    return build, out, result


def run(build: Path, out: Path, *extra: str):
    """Invoke `synthesis plan` over that build."""
    return CliRunner().invoke(app, ["synthesis", "plan", str(build), "--out", str(out), *extra])


def titles(out: Path) -> list[str]:
    """What each protocol the command wrote into `out` is called, in the order it runs."""
    return [one.title for one in read_project(out / "protocol" / "project.json").protocols]


def rows(sheet: Path) -> list[list[str]]:
    """Every row of a tab-separated sheet but its header, each as its own cells."""
    read = sheet.read_text(encoding="utf-8").splitlines()
    return [line.split("\t") for line in read[1:]]


def test_one_command_plans_the_synthesis_and_adds_validation_only_when_asked(build, tmp_path):
    """A synthesis plan reads on its own; the validation stage is there only when requested.

    One run for the wiring of every option -- what the FASTA holds and the pattern the part
    names are read with -- and a second for the one option that changes the stage list.
    """
    out = tmp_path / "synthesis"

    result = run(build, out, "--kind", "protein", "--pattern", r"^{position}_")

    assert result.exit_code == 0, plain(result.output)
    lines = plain(result.output).splitlines()
    assert lines[0].startswith("shelf:")
    assert "6 parts" in lines[0]
    assert "checks pass" in lines[0]
    written = [Path(line) for line in lines[1:] if line.strip()]
    for path in written:
        assert path.is_file()
        assert path.read_bytes()
    names = [path.name for path in written]
    assert "parts.tsv" in names
    assert "entry-vector.dna" in names
    # Nothing a round or the final transfer writes: a synthesis plan needs no library plan.
    assert not {"round-1.dna", "product.dna", "destination.dna", "library-read-primers.tsv"} & set(
        names
    )
    assert titles(out) == ["Cargo ordering and pool preparation", "Fragment assembly"]

    asked = tmp_path / "validated"
    result = run(build, asked, "--validate")

    assert result.exit_code == 0, plain(result.output)
    assert titles(asked) == [
        "Cargo ordering and pool preparation",
        "Fragment assembly",
        f"{VALIDATION_TITLE}: index PCR",
    ]


def test_the_igga_synthesis_command_exports_the_parts_and_plans_no_library(exported):
    """`synthesis igga-plan` writes the handoff into the rounds and runs none of them.

    What it exports is the order itself: the collection carries every block the sheet orders,
    under the name it is ordered as, grouped by the position it fills.
    """
    _, out, result = exported

    names = [Path(line).name for line in plain(result.output).splitlines()[1:] if line.strip()]
    assert COLLECTION_FILE in names
    held = read_collection(out / COLLECTION_FILE)

    assert held.positions == tuple(BUILD["positions"])
    assert [(one.name, one.sequence) for one in held.parts] == [
        (row[0], row[1]) for row in rows(out / "parts.tsv")
    ]
    assert [one.position for one in held.parts] == [row[3] for row in rows(out / "parts.tsv")]
    # No round is opened, no destination retrofitted and nothing moved: that is the library's.
    assert not {"round-1.dna", "product.dna", "destination.dna"} & set(names)
    assert titles(out) == ["Cargo ordering and pool preparation", "Fragment assembly"]


def test_the_exported_collection_plans_the_rounds_from_anywhere_on_disk(exported, tmp_path):
    """The collection alone, copied away from the order, plans the library the parts build.

    It is read from a directory holding nothing else, so nothing the synthesis order wrote is
    within reach: every name, every block and every group comes out of the one file.
    """
    build, out, _ = exported
    elsewhere = tmp_path / "parts-in-hand"
    elsewhere.mkdir()
    file = elsewhere / COLLECTION_FILE
    file.write_bytes((out / COLLECTION_FILE).read_bytes())
    held = read_collection(file)

    library = tmp_path / "library"
    result = CliRunner().invoke(
        app,
        [
            "igga",
            "plan",
            str(build),
            "--out",
            str(library),
            "--collection",
            str(file),
            "--site",
            "100-140",
        ],
    )

    assert result.exit_code == 0, plain(result.output)
    names = [Path(line).name for line in plain(result.output).splitlines()[1:] if line.strip()]
    assert {"round-1.dna", "round-2.dna", "product.dna"} <= set(names)
    # The blocks exist, so this plan orders none and charges no amino acid for them.
    assert not {"parts.tsv", "changes.tsv"} & set(names)
    assert [(row[0], row[1], row[4]) for row in rows(library / "barcodes.tsv")] == [
        (one.name, one.position, one.barcode) for one in held.parts
    ]
    # One member a position is simulated, and the bases it carries are the file's own.
    product = read_record(library / "product.dna").sequence
    for position in held.positions:
        carried = [one for one in held.grouped(position) if one.barcode in product]
        assert len(carried) == 1, position
        assert carried[0].sequence[carried[0].coding.start : carried[0].coding.end] in product


def test_the_stage_counts_its_outgrowths_by_design_and_plates_on_the_entry_vector(build):
    """A stage running no round grows one outgrowth a design, on the vector it closes into.

    Both reagents are the rounds' own, shared with the page that transforms. The rounds say
    what they do per round and plate on the destination; neither reads true where no round
    follows, and the assembly step itself already names the entry vector's plate.
    """
    page = next(one for one in plan_synthesis(build).chain().protocols if one.title == CREATION)
    listed = {one.name: one for one in page.materials}

    assert listed[RECOVERY].amount == "one outgrowth per design"
    assert "entry vector" in listed[SELECTIVE].note
    assert "destination" not in listed[SELECTIVE].note


# The three refusals below fail before anything is designed, so each is its own run. They moved
# here from `igga plan` when that verb stopped reading a parts FASTA: what a name says, what the
# FASTA holds and what a barcode rule allows are all this stage's to refuse now.


def test_a_kind_that_is_neither_protein_nor_dna_is_refused(build, tmp_path):
    result = run(build, tmp_path / "order", "--kind", "rna")

    assert result.exit_code == 1
    assert "--kind is 'protein' or 'dna'" in plain(result.output)


def test_a_name_that_says_no_position_is_refused_naming_it(tmp_path):
    strange = write_inputs(tmp_path)
    (tmp_path / "parts.fasta").write_text(">Q_zero\nMKTAEK\n", encoding="utf-8")

    result = run(strange, tmp_path / "order")

    assert result.exit_code == 1
    assert "'Q_zero' says no position" in plain(result.output)


def test_a_build_the_barcode_frame_rule_refuses_fails_where_it_is_read(tmp_path):
    build = write_inputs(tmp_path)
    build.write_text(json.dumps({**BUILD, "barcode": {"length": 12}}), encoding="utf-8")

    result = run(build, tmp_path / "order")

    assert result.exit_code == 1
    assert "barcode-frame" in plain(result.output)
