"""The `synthesis` verbs, mounted on the package command line.

Two verbs plan the one order. `plan` ends at the clonal stock each block makes; `igga-plan`
plans the same blocks as the parts of an iGGA library and exports the part collection its
rounds start from, so the two share every option and differ in that one file.
"""

from pathlib import Path
from typing import Annotated

import typer

from mbio.bench.prices import PRICES_ENV
from mbio.checks import counted
from mbio.cloning.cli import plan_command
from synbio.igga.cli import read_kind
from synbio.igga.plan import NAME_PATTERN
from synbio.synthesis.plan import SynthesisPlan, plan_synthesis

app = typer.Typer(
    help="Plan the fragments a method orders, and the clones they make.", no_args_is_help=True
)

#: The build file, the one argument either verb takes.
BuildFile = Annotated[
    Path,
    typer.Argument(
        exists=True,
        dir_okay=False,
        readable=True,
        help="The build, as JSON: the positions, the parts and vector files, and the dials.",
    ),
]

#: Where the outputs go. Required, because nothing here writes beside the build.
OutDirectory = Annotated[
    Path, typer.Option("--out", "-o", file_okay=False, help="Directory to write the outputs into.")
]

#: Whether the designs are read back as well, which the build's own floor and routes then size.
Validate = Annotated[
    bool,
    typer.Option(
        "--validate",
        help="Read the designs back as well, on the routes and from the floor the build "
        "names. Without it the plan stops at the cargo clones.",
    ),
]

#: What the parts FASTA holds, and how a record's name says which list it belongs to.
Kind = Annotated[str, typer.Option("--kind", help="What the parts FASTA holds: protein or dna.")]
Pattern = Annotated[
    str, typer.Option("--pattern", help="Regex matching a record name, {position} for a position.")
]

#: The price record the bill is costed against, where the user holds one.
Prices = Annotated[
    Path | None,
    typer.Option(
        "--prices",
        envvar=PRICES_ENV,
        exists=True,
        dir_okay=False,
        readable=True,
        help="A banded price record you hold (.csv), to cost the order's bill. The "
        "quantities compute without one; the money is then a hole.",
    ),
]


@app.command()
def plan(
    build: BuildFile,
    out: OutDirectory,
    validate: Validate = False,
    kind: Kind = "protein",
    pattern: Pattern = NAME_PATTERN,
    prices: Prices = None,
) -> None:
    """Plan the fragments BUILD asks for, and write their sheets and protocol into OUT."""
    plan_command(
        lambda: plan_synthesis(
            build,
            validate=validate,
            kind=read_kind(kind),
            pattern=pattern,
            prices=prices,
        ),
        out,
        _summary,
    )


@app.command()
def igga_plan(
    build: BuildFile,
    out: OutDirectory,
    validate: Validate = False,
    kind: Kind = "protein",
    pattern: Pattern = NAME_PATTERN,
    prices: Prices = None,
) -> None:
    """Plan the fragments an iGGA library takes, and write them and their collection into OUT.

    The order is the one `plan` writes, under the requirements iGGA puts on a part. Beside it
    goes `parts.json`, the collection `igga plan --collection` reads to plan the rounds. No
    round is planned here: the collection is the handoff, and it travels on its own.
    """
    plan_command(
        lambda: plan_synthesis(
            build,
            validate=validate,
            handoff=True,
            kind=read_kind(kind),
            pattern=pattern,
            prices=prices,
        ),
        out,
        _summary,
    )


def _summary(made: SynthesisPlan) -> str:
    """Report the order in one line: what is synthesised, what it closes into, and its verdict."""
    read_back = ", ".join(one.route.name for one in made.validations) if made.validations else "no"
    return (
        f"{made.name}: {counted(len(made.parts), 'part')} in "
        f"{counted(len(made.part_lists), 'list')}, entry overhangs "
        f"{', '.join(made.standard.entry_overhangs)}, scar {made.standard.scar_overhang}, "
        f"{counted(made.standard.cost, 'amino acid change')}, {read_back} read-back, "
        f"checks {made.status}"
    )
