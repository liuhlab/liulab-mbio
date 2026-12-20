"""The `synthesis plan` verb: fragment assembly on its own, with validation only when asked.

Fragment synthesis owns the blocks and the cargo clones they make. The library the rounds
build is `igga plan`'s, so nothing here writes a round, a destination vector or a final
transfer, and a reader of the directory this writes needs no library plan to follow it.
"""

import json
import re
from pathlib import Path

import pytest
from typer.testing import CliRunner

from mbio.protocol import read_project
from mbio.sequence import SequenceRecord
from mbio.snapgene import write_dna
from synbio.cli import app
from synbio.dmx.method import VALIDATION_TITLE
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


def write_inputs(directory: Path) -> Path:
    """Write the parts FASTA, the vectors, the primer set and the build naming them."""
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
    build = directory / "project.json"
    build.write_text(json.dumps(BUILD), encoding="utf-8")
    return build


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    """The build file, written once for every test here."""
    return write_inputs(tmp_path_factory.mktemp("synthesis"))


def run(build: Path, out: Path, *extra: str):
    """Invoke `synthesis plan` over that build."""
    return CliRunner().invoke(app, ["synthesis", "plan", str(build), "--out", str(out), *extra])


def titles(out: Path) -> list[str]:
    """What each protocol the command wrote into `out` is called, in the order it runs."""
    return [one.title for one in read_project(out / "protocol" / "project.json").protocols]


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
