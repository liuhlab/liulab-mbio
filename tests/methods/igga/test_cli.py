"""The `igga plan` verb: one command joins parts in hand and prints a summary and the paths.

The verb plans the rounds and the final transfer, and nothing upstream of them, so every run
here hands it a part collection. A run that hands it none plans nothing and says which verb to
type instead; designing the blocks in the first place is `synthesis plan`'s, and
`tests/methods/test_synthesis_cli.py` is where that verb is refused.
"""

import io
import json
import re
import zipfile
from collections.abc import Sequence
from pathlib import Path

import pytest
from typer.testing import CliRunner

from mbio.ligase import RELATIONSHIP_NS, SPREADSHEET_NS
from mbio.protocol import read_project
from mbio.sequence import SequenceRecord
from mbio.snapgene import write_dna
from synbio.cli import app
from synbio.igga.cli import NO_COLLECTION
from synbio.igga.collection import COLLECTION_FILE, write_collection
from synbio.igga.method import IGGA
from synbio.igga.vector import entry_cassette
from synbio.synthesis import plan_synthesis

from ...chains import whole

LISTS = (
    {"N_a": "MKTAEK", "N_b": "MKTCEK"},
    {"bZIP_a": "WQAFAK", "bZIP_b": "WQAYAK"},
    {"C_a": "MKTHGK", "C_b": "MKTWGK"},
)

#: A price record as a user holds one, naming one enzyme a round buys and nothing else. The
#: synthesis order is not on it: these rounds buy no DNA, and a row for one would never be read.
PRICES = """key,item,bands,charge,basis,currency
R3539,BbsI-HF,,5.533,per unit,USD
"""

#: The build every test here plans, as a user writes one. It names no input only fragment
#: synthesis makes something of, because the parts it joins are already made.
BUILD = {
    "name": "pool",
    "positions": ["N", "bZIP", "C"],
    "parts": "parts.fasta",
    "vector": "vector.dna",
    "entry_vector": "entry-vector.dna",
    "host": "e-coli-k12",
    "oligo_length": 350,
    "batch_size": 96,
    "completeness": 0.99,
    "seed": 7,
}


def plain(text: str) -> str:
    """The output with rich's styling taken off, which splits an option's first dash."""
    return re.sub(r"\x1b\[[0-9;]*m", "", text)


def write_inputs(directory: Path, *, working: bool = False) -> Path:
    """Write a parts FASTA, the two vectors a build runs on, and the build naming them.

    The destination carries no stuffer, so the run has to be told where to put one; the DMX
    entry vector carries its own cassette and is taken as it is.

    With `working`, a third vector is written and named as the one the library moves into. It
    carries no ccdB cassette either, so the run has to be told where to put one.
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
    named = {}
    if working:
        write_dna(
            SequenceRecord("TA" * 100, topology="circular", name="stock"), directory / "stock.dna"
        )
        named = {"working_vector": "stock.dna"}
    build = directory / "project.json"
    build.write_text(json.dumps({**BUILD, **named}), encoding="utf-8")
    return build


def collection_beside(build: Path) -> Path:
    """Write the part collection these parts make, which is what the rounds start from.

    Fragment synthesis is what makes one, and these tests are not about that stage, so it is
    made here through its own planner rather than through its verb.
    """
    made = plan_synthesis(build)
    return write_collection(made.collection, build.parent / COLLECTION_FILE)


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    """The build file, written once for every test here."""
    return write_inputs(tmp_path_factory.mktemp("inputs"))


@pytest.fixture(scope="module")
def parts(build) -> Path:
    """The collection beside that build, written once for every test here."""
    return collection_beside(build)


def run(build: Path, out: Path, *extra: str):
    """Invoke `igga plan` over that build, exactly as typed."""
    return CliRunner().invoke(app, ["igga", "plan", str(build), "--out", str(out), *extra])


def joining(build: Path, parts: Path, out: Path, *extra: str):
    """Invoke `igga plan` over that build and the collection it joins."""
    return run(build, out, "--collection", str(parts), *extra)


def one_run(out: Path):
    """Return every protocol the command wrote into `out`, read back as one."""
    return whole(read_project(out / "protocol" / "project.json"))


def test_one_command_plans_the_library_and_prints_the_paths(build, parts, tmp_path):
    out = tmp_path / "library"

    prices = tmp_path / "prices.csv"
    prices.write_text(PRICES, encoding="utf-8")

    # One run for the wiring of every option: the collection the rounds join, the span a stuffer
    # goes at, and the price record the bill is costed against. The rest is the build file's own.
    result = joining(build, parts, out, "--site", "100-140", "--prices", str(prices))

    assert result.exit_code == 0, result.output
    lines = plain(result.output).splitlines()
    assert lines[0].startswith("pool round 3:")
    assert "8 constructs" in lines[0]
    assert "3 rounds" in lines[0]
    assert "checks pass" in lines[0]
    written = [Path(line) for line in lines[1:] if line.strip()]
    # No order sheet and no change table: the blocks exist, and this plan moved no amino acid.
    assert [path.name for path in written] == [
        "barcodes.tsv",
        "destination.dna",
        "entry-vector.dna",
        "round-1.dna",
        "round-2.dna",
        "product.dna",
        "project.json",
        "index.html",
        "01-igga.html",
        "02-final-cargo-ligation.html",
        "reagents.html",
        "references.html",
        "destination-map.html",
        "round-1-map.html",
        "round-2-map.html",
        "product-map.html",
        "library-read-primers.tsv",
        "checks.json",
        "checks.html",
    ]
    for path in written:
        assert path.is_file()
        assert path.read_bytes()
    report = json.loads((out / "checks.json").read_text())
    assert not report["orders_blocked"]
    skipped = next(row for row in report["checks"] if row["name"] == "ligation on-target rate")
    assert skipped["status"] is None
    assert "matrix" in skipped["detail"]
    assert skipped["detail"] in (out / "checks.html").read_text()
    bill = one_run(out).bill
    assert bill is not None
    priced = next(row for row in bill.rows if row.key == "R3539")
    assert priced.charge
    assert bill.currency == "USD"


def test_a_working_vector_carrying_no_cassette_is_planned_from_the_site_named(tmp_path):
    """The build names the backbone; only the command line says where its cassette goes.

    A run of its own, because this build's bare vector donates no cargo and so cannot pass the
    gate the shared one passes.
    """
    out = tmp_path / "library"
    build = write_inputs(tmp_path, working=True)

    result = joining(
        build,
        collection_beside(build),
        out,
        "--site",
        "100-140",
        "--working-site",
        "100-140",
    )

    assert result.exit_code == 1, result.output
    assert "order export" in result.output
    assert {path.name for path in out.iterdir()} == {"checks.json", "checks.html"}
    report = json.loads((out / "checks.json").read_text())
    failed = [row for row in report["checks"] if row["status"] == "fail"]
    assert any("final assembly release" in row["detail"] for row in failed)
    assert "final assembly release" in (out / "checks.html").read_text()


# A ligase matrix as a supplement serves one: several sheets, one per ligase and buffer, so a
# run that names none would answer a question about T7 with T4's numbers. Nothing of such a
# workbook is here -- the two sheet names below label a matrix this file writes.
SHEETS = ("File S6. T4 PEG", "File S7. T7 PEG")


@pytest.fixture(scope="module")
def ligase_matrix(tmp_path_factory) -> Path:
    """A matrix workbook as the user holds one, written once for every test here."""
    path = tmp_path_factory.mktemp("ligase") / "File S1_NAR.xlsx"
    path.write_bytes(_workbook(SHEETS))
    return path


def test_a_ligase_matrix_reports_each_round_on_the_sheet_it_names(
    build, parts, tmp_path, ligase_matrix
):
    out = tmp_path / "library"

    result = joining(
        build,
        parts,
        out,
        "--site",
        "100-140",
        "--ligase-matrix",
        str(ligase_matrix),
        "--ligase-sheet",
        SHEETS[1],
    )

    assert result.exit_code == 0, result.output
    checks = [one for one in one_run(out).checks if "on-target" in one.name]
    assert checks
    assert all(SHEETS[1] in one.detail for one in checks)
    assert SHEETS[0] not in checks[0].detail
    report = json.loads((out / "checks.json").read_text())
    rates = [row["status"] for row in report["checks"] if row["name"] == "ligation on-target rate"]
    assert rates == [checks[0].status]


def test_a_workbook_of_several_sheets_is_refused_until_one_is_named(
    build, parts, tmp_path, ligase_matrix
):
    result = joining(build, parts, tmp_path / "library", "--ligase-matrix", str(ligase_matrix))

    assert result.exit_code == 1
    assert all(name in plain(result.output) for name in SHEETS)


def _workbook(names: Sequence[str]) -> bytes:
    """The three XML parts a workbook needs, one count matrix a sheet and nothing else.

    Each sheet names its own part through a relationship, which is how a supplement writes one.
    """
    parts = [f"xl/worksheets/sheet{number}.xml" for number, _ in enumerate(names, start=1)]
    package = "http://schemas.openxmlformats.org/package/2006/relationships"
    worksheet = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet"
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr(
            "xl/workbook.xml",
            f'<workbook xmlns="{SPREADSHEET_NS[1:-1]}" xmlns:r="{RELATIONSHIP_NS[1:-1]}"><sheets>'
            + "".join(
                f'<sheet name="{name}" sheetId="{number}" r:id="rId{number}"/>'
                for number, name in enumerate(names, start=1)
            )
            + "</sheets></workbook>",
        )
        archive.writestr(
            "xl/_rels/workbook.xml.rels",
            f'<Relationships xmlns="{package}">'
            + "".join(
                f'<Relationship Id="rId{number}" Type="{worksheet}" '
                f'Target="{part.removeprefix("xl/")}"/>'
                for number, part in enumerate(parts, start=1)
            )
            + "</Relationships>",
        )
        archive.writestr(
            "xl/sharedStrings.xml",
            f'<sst xmlns="{SPREADSHEET_NS[1:-1]}">'
            + "".join(f"<si><t>{label}</t></si>" for label in ("Overhang", "AAAA", "TTTT"))
            + "</sst>",
        )
        for number, part in enumerate(parts, start=1):
            archive.writestr(part, _sheet(number))
    return buffer.getvalue()


def _sheet(count: int) -> str:
    """One count matrix: two overhangs, each seen joining the other `count` times."""
    return (
        f'<worksheet xmlns="{SPREADSHEET_NS[1:-1]}"><sheetData>'
        '<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="s"><v>1</v></c>'
        '<c r="C1" t="s"><v>2</v></c></row>'
        f'<row r="2"><c r="A2" t="s"><v>1</v></c><c r="C2"><v>{count}</v></c></row>'
        f'<row r="3"><c r="A3" t="s"><v>2</v></c><c r="B3"><v>{count}</v></c></row>'
        "</sheetData></worksheet>"
    )


def test_the_old_all_in_one_invocation_plans_nothing_and_names_the_verb_it_wants(build, tmp_path):
    """The former whole-run invocation: a build alone, no collection, and no legacy mode left.

    It has to fail where someone can read it, naming both verbs that start from proteins, rather
    than quietly planning the downstream half of a run the typist meant whole.
    """
    out = tmp_path / "library"

    result = run(build, out)

    assert result.exit_code == 1
    said = plain(result.output)
    assert NO_COLLECTION in said
    assert "synbio project plan" in said
    assert "synbio synthesis igga-plan" in said
    # Nothing was planned and nothing was written, so no earlier run's files can pass for this one.
    assert not out.exists()
