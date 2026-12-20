"""The `synthesis` verbs, mounted on the package command line."""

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


@app.command()
def plan(
    build: Annotated[
        Path,
        typer.Argument(
            exists=True,
            dir_okay=False,
            readable=True,
            help="The build, as JSON: the positions, the parts and vector files, and the dials.",
        ),
    ],
    out: Annotated[
        Path,
        typer.Option("--out", "-o", file_okay=False, help="Directory to write the outputs into."),
    ],
    validate: Annotated[
        bool,
        typer.Option(
            "--validate",
            help="Read the designs back as well, on the routes and from the floor the build "
            "names. Without it the plan stops at the cargo clones.",
        ),
    ] = False,
    kind: Annotated[
        str, typer.Option("--kind", help="What the parts FASTA holds: protein or dna.")
    ] = "protein",
    pattern: Annotated[
        str,
        typer.Option("--pattern", help="Regex matching a record name, {position} for a position."),
    ] = NAME_PATTERN,
    prices: Annotated[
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
    ] = None,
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
