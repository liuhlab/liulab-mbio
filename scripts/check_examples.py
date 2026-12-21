#!/usr/bin/env python3
"""Check every published example against the command that writes it.

    pixi run examples-check

Each file under `docs/examples/` is what the command printed on the page that links it writes,
and each page under `docs/cheatsheet/` is what its builder writes. Nothing else holds that
promise, so the code can move and the committed bytes stay behind. This regenerates each one
into a temporary directory and compares the bytes, reporting every difference rather than the
first.

A red run is fixed by running the example's own command and committing what it writes. The
check never writes into the directory it is checking.

The generators are named below rather than discovered. Four of them are scripts rather than
documented commands, and another writes files that `tests/methods/igga/test_gate.py` reads as
its known-good corpus; none of them is reachable by reading a page. Another generator is a line
added here, and an example that grows a file fails here until `writes` names it. That is the
check working: knowing what a command writes without running it is what no discovery rule can
do.

A generator is fed repository paths, so one reading another's committed output reads whatever
is committed there. Were that the whole story it would reproduce a stale input's stale output
and pass. So such a generator names that input in `reads`, and a run that has not already shown
the input fresh refuses to judge the generator at all. Order is what earns the judgement: the
maps come after the plan that writes the record they draw, the Gateway plan after the script
that builds the two vectors it reads, and the AP-1 plan and figures after both vector scripts.

This is a step of the `docs` CI job and not of `pixi run check`, so the gate pays nothing for
the seconds the example commands take.
"""

from __future__ import annotations

import json
import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

# The stamp a PDF is judged on is the one its builder wrote, so the digest is read off the
# builder rather than spelled again here, where the two could drift apart unnoticed.
from build_cheatsheet_pdfs import digest

REPO = Path(__file__).resolve().parents[1]
PUC19 = "docs/examples/pUC19-GFP"
AP1 = "docs/examples/ap1-library"
LIBRARY = "docs/examples/ap1-library/igga"
READBACK = "docs/examples/ap1-readback"
GATEWAY = "docs/examples/gateway"
DESIGN = "docs/examples/design"

#: The GFP protein the codon optimisation example writes, read off `tests/data/GFP.dna`. It goes
#: on the command line because that is where the verb takes a sequence.
GFP_PROTEIN = (
    "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKRHDFF"
    "KSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIR"
    "HNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
)

#: Stands in a command for the directory that run writes into. Each command below is otherwise
#: the one its example's page prints, so the two can be read against each other.
OUT = "<out>"

#: The iGGA enzymes each AP-1 map names: two cut sites each but SrfI's, so the unique cutters a
#: map draws by default leave out the ones the method turns on.
METHOD_ENZYMES = "--enzyme BbsI --enzyme BsaI --enzyme PmeI --enzyme SrfI"


@dataclass(frozen=True)
class Generator:
    """One command set that writes part of a published example, and the files it owns."""

    what: str
    directory: Path
    commands: tuple[str, ...]
    #: What the commands write, named from `directory`.
    writes: tuple[str, ...]
    #: What they read, named from the repository root. One that another generator writes is
    #: what makes this one wait for it, which is the ordering rule below.
    reads: tuple[str, ...] = ()


GENERATORS: tuple[Generator, ...] = (
    Generator(
        what="the pUC19-GFP Golden Gate plan",
        directory=REPO / PUC19,
        commands=(
            f"mbio cloning goldengate plan tests/data/pUC19.dna tests/data/GFP.dna --out {OUT}",
        ),
        writes=(
            "gfp-amplicon-map.html",
            "gfp-amplicon.dna",
            "primers.tsv",
            "product-map.html",
            "product.dna",
            "protocol.html",
            "protocol.json",
            "puc19-backbone-amplicon-map.html",
            "puc19-backbone-amplicon.dna",
        ),
    ),
    Generator(
        what="the iGGA destination, the DMX entry vector and its orderable region",
        directory=REPO / AP1,
        commands=(
            f"python scripts/build_dmx_vector.py --out {OUT}/vector.gb "
            f"--entry-out {OUT}/entry-vector.gb --region-out {OUT}/entry-region.gb",
        ),
        writes=("entry-region.gb", "entry-vector.gb", "vector.gb"),
    ),
    Generator(
        what="the domesticated working vector and its protocol",
        directory=REPO / AP1,
        commands=(f"python scripts/build_working_vector.py --out {OUT}",),
        writes=(
            "working-vector-domestication.html",
            "working-vector-domestication.json",
            "working-vector.gb",
        ),
    ),
    Generator(
        what="the AP-1 project plan",
        directory=REPO / AP1,
        commands=(
            f"synbio project plan {AP1}/parts.fasta --out {OUT} "
            f"--settings {AP1}/overrides.json --working-site EGFP --prices {AP1}/prices.csv",
        ),
        reads=(
            f"{AP1}/carrier.gb",
            f"{AP1}/entry-vector.gb",
            f"{AP1}/overrides.json",
            f"{AP1}/parts.fasta",
            f"{AP1}/prices.csv",
            f"{AP1}/primers.tsv",
            f"{AP1}/vector.gb",
            f"{AP1}/working-vector.gb",
        ),
        writes=(
            "igga/barcodes.tsv",
            "igga/checks.html",
            "igga/checks.json",
            "igga/destination.dna",
            "igga/entry-vector.dna",
            "igga/library-read-primers.tsv",
            "igga/product.dna",
            "igga/protocol/01-igga.html",
            "igga/protocol/02-final-cargo-ligation.html",
            "igga/protocol/destination-map.html",
            "igga/protocol/index.html",
            "igga/protocol/product-map.html",
            "igga/protocol/project.json",
            "igga/protocol/reagents.html",
            "igga/protocol/references.html",
            "igga/protocol/round-1-map.html",
            "igga/protocol/round-2-map.html",
            "igga/round-1.dna",
            "igga/round-2.dna",
            "igga/working-vector-ccdb.dna",
            "overview.html",
            "overview.json",
            "settings.json",
            "synthesis/barcodes.tsv",
            "synthesis/changes.tsv",
            "synthesis/checks.html",
            "synthesis/checks.json",
            "synthesis/dmx-barcode-assignments.tsv",
            "synthesis/dmx-readback-primers.tsv",
            "synthesis/entry-vector.dna",
            "synthesis/oligo.dna",
            "synthesis/parts.json",
            "synthesis/parts.tsv",
            "synthesis/pool-primers.tsv",
            "synthesis/pool.tsv",
            "synthesis/protocol/01-part-carrier.html",
            "synthesis/protocol/02-primer-plates.html",
            "synthesis/protocol/03-cargo-ordering-and-pool-preparation.html",
            "synthesis/protocol/04-fragment-assembly.html",
            "synthesis/protocol/05-dmx-validation-barcode-ligation.html",
            "synthesis/protocol/05-dmx-validation-index-pcr.html",
            "synthesis/protocol/entry-vector-map.html",
            "synthesis/protocol/index.html",
            "synthesis/protocol/oligo-map.html",
            "synthesis/protocol/project.json",
            "synthesis/protocol/reagents.html",
            "synthesis/protocol/references.html",
        ),
    ),
    Generator(
        what="the AP-1 figures",
        directory=REPO / AP1,
        commands=(
            f"mbio plot map {AP1}/vector.gb {METHOD_ENZYMES} -o {OUT}/vector-map.pdf",
            f"mbio plot map {LIBRARY}/round-1.dna {METHOD_ENZYMES} -o {OUT}/round-1-map.pdf",
            f"mbio plot map {LIBRARY}/round-2.dna {METHOD_ENZYMES} -o {OUT}/round-2-map.pdf",
            f"mbio plot map {LIBRARY}/product.dna {METHOD_ENZYMES} -o {OUT}/product-map.pdf",
            f"mbio plot map {LIBRARY}/product.dna "
            f"--region 1368..1442 --sequence-view -o {OUT}/barcode-block.pdf",
        ),
        reads=(
            f"{LIBRARY}/product.dna",
            f"{LIBRARY}/round-1.dna",
            f"{LIBRARY}/round-2.dna",
            f"{AP1}/vector.gb",
        ),
        writes=(
            "barcode-block.pdf",
            "product-map.pdf",
            "round-1-map.pdf",
            "round-2-map.pdf",
            "vector-map.pdf",
        ),
    ),
    Generator(
        what="AP-1 DMX validation",
        directory=REPO / READBACK,
        commands=(f"synbio dmx plan {READBACK}/build.json --out {OUT}",),
        reads=(f"{READBACK}/build.json", f"{READBACK}/designs.tsv"),
        writes=("checks.html", "checks.json", "protocol.html", "protocol.json"),
    ),
    Generator(
        what="the pUC19-GFP Gibson plan",
        directory=REPO / PUC19 / "gibson",
        commands=(f"mbio cloning gibson plan tests/data/pUC19.dna tests/data/GFP.dna --out {OUT}",),
        writes=("primers.tsv", "product-map.html", "product.dna", "protocol.html", "protocol.json"),
    ),
    Generator(
        what="the pUC19-GFP restriction and ligation plan",
        directory=REPO / PUC19 / "restriction",
        commands=(
            f"mbio cloning restriction plan tests/data/pUC19.dna tests/data/GFP.dna --out {OUT}",
        ),
        writes=("primers.tsv", "product-map.html", "product.dna", "protocol.html", "protocol.json"),
    ),
    Generator(
        what="the Gateway donor and destination",
        directory=REPO / GATEWAY,
        commands=(f"python scripts/build_gateway_records.py --out {OUT}",),
        writes=("destination.gb", "donor.gb"),
    ),
    Generator(
        what="the Gateway BP and LR plan",
        directory=REPO / GATEWAY,
        commands=(
            f"mbio cloning gateway plan tests/data/GFP.dna {GATEWAY}/destination.gb "
            f"--donor {GATEWAY}/donor.gb --amplify --out {OUT}",
        ),
        reads=(f"{GATEWAY}/destination.gb", f"{GATEWAY}/donor.gb"),
        writes=(
            "entry-clone-map.html",
            "entry-clone.dna",
            "primers.tsv",
            "product-map.html",
            "product.dna",
            "protocol.html",
            "protocol.json",
        ),
    ),
    Generator(
        what="the pUC19 primer pair",
        directory=REPO / DESIGN,
        commands=(f"mbio primers design tests/data/pUC19.dna --region 20..340 --out {OUT}",),
        writes=("primers.tsv",),
    ),
    Generator(
        what="the 24-barcode set",
        directory=REPO / DESIGN,
        commands=(
            f"mbio barcode-design 24 --length 11 --scar AGCG "
            f"--forbid BsaI --forbid BbsI --out {OUT}",
        ),
        writes=("barcodes.tsv", "checks.tsv"),
    ),
    Generator(
        what="the codon-optimised GFP",
        directory=REPO / DESIGN,
        commands=(
            f"mbio codon-optimize --kind protein --host e-coli-k12 "
            f"--forbid BsaI --forbid NdeI --forbid NcoI --name GFP --out {OUT} {GFP_PROTEIN}",
        ),
        writes=("coding-sequence.dna", "codon-changes.tsv"),
    ),
    Generator(
        what="the pUC19-GFP maps",
        directory=REPO / PUC19,
        commands=(
            f"mbio plot map tests/data/pUC19.dna -o {OUT}/puc19-map.pdf",
            f"mbio plot map {PUC19}/product.dna --region GFP -o {OUT}/product-insert.pdf",
            # The page the plan's figure opens to, which the plan writes too: one command shown on
            # the maps page is proved to make the same bytes.
            f"mbio plot map {PUC19}/product.dna --enzyme BbsI -o {OUT}/product-map.html",
        ),
        reads=(f"{PUC19}/product.dna",),
        writes=("product-insert.pdf", "product-map.html", "puc19-map.pdf"),
    ),
    Generator(
        what="the three bench cheatsheet pages",
        directory=REPO / "docs/cheatsheet",
        commands=(f"python scripts/build_cheatsheets.py --out {OUT}",),
        reads=(
            f"{AP1}/entry-vector.gb",
            "src/mbio/data/enzymes.json",
            "src/mbio/data/ligation_fidelity.json",
        ),
        writes=("dmx.html", "golden-gate.html", "igga.html"),
    ),
    Generator(
        what="the pUC19-GFP consensus, and the verification page it makes",
        directory=REPO / PUC19 / "verification",
        commands=(
            f"python scripts/build_example_consensus.py --out {OUT}/consensus.fasta",
            "python scripts/build_example_verification.py "
            f"--result {OUT}/consensus.fasta --out {OUT}/verification.html",
        ),
        reads=(f"{PUC19}/product.dna",),
        writes=("consensus.fasta", "verification.html"),
    ),
)


#: The one artefact here whose bytes cannot be compared. A PDF does not reproduce across
#: machines whose fonts differ, which is why `scripts/build_cheatsheet_pdfs.py` is not a
#: generator above. What can be compared is which page each committed PDF came from: that
#: script stamps the page's digest, and the whole of the staleness this misses is a PDF
#: rendered from a page that has since changed.
PDF_SOURCES = REPO / "docs/cheatsheet/pdf-sources.json"


def stale_pdfs() -> list[str]:
    """Return a line for every cheatsheet PDF no longer rendered from the page beside it."""
    if not PDF_SOURCES.exists():
        return [f"{_said(PDF_SOURCES)}: no such file — run scripts/build_cheatsheet_pdfs.py"]
    stamped: dict[str, str] = json.loads(PDF_SOURCES.read_text(encoding="utf-8"))
    pages = sorted(PDF_SOURCES.parent.glob("*.html"))
    reported = []
    for page in pages:
        pdf = page.with_suffix(".pdf")
        found = stamped.get(pdf.name)
        if not pdf.exists():
            reported.append(f"{_said(pdf)}: the page has no PDF beside it")
        elif found is None:
            reported.append(f"{_said(pdf)}: rendered from no page this file names")
        elif found != digest(page):
            reported.append(f"{_said(pdf)}: rendered from an older {page.name}")
    named = {one.with_suffix(".pdf").name for one in pages}
    reported += [
        f"{_said(PDF_SOURCES.parent / name)}: stamped here, and no page writes it"
        for name in sorted(set(stamped) - named)
    ]
    return reported


def run(generator: Generator, into: Path) -> list[str]:
    """Run every command of `generator`, returning what each one that failed printed."""
    failures = []
    for command in generator.commands:
        spelled = [part.replace(OUT, str(into)) for part in shlex.split(command)]
        # `python` means this interpreter, so a script runs in the environment the check runs in.
        spelled[:1] = [sys.executable if spelled[0] == "python" else spelled[0]]
        done = subprocess.run(spelled, cwd=REPO, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            printed = (done.stderr or done.stdout).strip()
            failures.append(f"`{command}` exited {done.returncode}: {printed}")
    return failures


def compare(generator: Generator, into: Path) -> list[tuple[str, str]]:
    """Return the path and the reason for every file `generator` no longer writes as committed."""
    differences = []
    for name in generator.writes:
        fresh, committed = into / name, generator.directory / name
        if not fresh.exists():
            differences.append((_said(committed), "the command wrote no such file"))
        elif not committed.exists():
            differences.append((_said(committed), "written by the command, not committed"))
        elif fresh.read_bytes() != committed.read_bytes():
            differences.append((_said(committed), "the command writes other bytes"))
    for found in sorted(one for one in into.rglob("*") if one.is_file()):
        if str(found.relative_to(into)) not in generator.writes:
            differences.append(
                (
                    _said(generator.directory / found.relative_to(into)),
                    "written by the command, and this check does not name it",
                )
            )
    return differences


def owned(generator: Generator) -> list[str]:
    """Return the repository path of every file `generator` writes."""
    return [_said(generator.directory / name) for name in generator.writes]


def unproven(generator: Generator, fresh: frozenset[str]) -> list[str]:
    """Return each input of `generator` another generator writes and this run has not proven.

    A generator reads repository paths, so it inherits whatever staleness its input carries:
    its own bytes matching says nothing until that input has been shown fresh in this run.
    Whether the input comes earlier and drifted, or later and so has not run, the answer is
    the same — this run cannot judge the generator.
    """
    return [one for one in generator.reads if one in MADE_HERE and one not in fresh]


def _said(path: Path) -> str:
    """Spell a path the way a reader standing in the repository would type it."""
    return str(path.relative_to(REPO))


#: Every published file a generator writes, so one reading it knows to wait for the run to
#: prove it rather than trusting what is committed there.
MADE_HERE = frozenset(one for generator in GENERATORS for one in owned(generator))


def main() -> int:
    """Check every generator and the PDFs, print all of them, and fail if anything drifted."""
    failing = 0
    # One line a generator, and one more for the cheatsheet PDFs, which no generator writes.
    checks = len(GENERATORS) + 1
    fresh: set[str] = set()
    for generator in GENERATORS:
        waiting = unproven(generator, frozenset(fresh))
        if waiting:
            reported = [f"{one}: read here, and this run has not shown it fresh" for one in waiting]
        else:
            with TemporaryDirectory() as made:
                into = Path(made)
                broken = run(generator, into)
                drift = [] if broken else compare(generator, into)
            reported = broken or [f"{one}: {why}" for one, why in drift]
            if not broken:
                fresh.update(set(owned(generator)) - {one for one, _ in drift})
        if reported:
            failing += 1
            print(f"DRIFTED    {generator.what}")
            for line in reported:
                print(f"           {line}")
        else:
            print(f"ok         {generator.what}, {len(generator.writes)} files")
    stale = stale_pdfs()
    if stale:
        failing += 1
        print("DRIFTED    the cheatsheet PDFs, against the pages they were rendered from")
        for line in stale:
            print(f"           {line}")
    else:
        print("ok         the cheatsheet PDFs came from the pages beside them")
    if failing:
        print(
            f"\n{failing} of {checks} checks no longer stand on what is committed. "
            "Run each one's own command, in the order this file lists them, and commit what it "
            "writes.",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
