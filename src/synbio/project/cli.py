"""The `project` verb, mounted on the package command line.

One verb plans the whole project from its proteins. Every stage it plans has a verb of its own,
and this one is what resolves what those stages are run under.
"""

from pathlib import Path
from typing import Annotated

import typer

from mbio.bench.prices import PRICES_ENV
from mbio.checks import counted
from mbio.cloning.cli import plan_command
from synbio.igga.cli import read_site
from synbio.project.plan import ProjectPlan, plan_project

app = typer.Typer(
    help="Plan a whole project from the proteins it starts with.", no_args_is_help=True
)


@app.command()
def plan(
    proteins: Annotated[
        Path,
        typer.Argument(
            exists=True,
            dir_okay=False,
            readable=True,
            help="The proteins, as FASTA: every part, each record named for the position group "
            "it fills and then for itself, the two parted by an underscore.",
        ),
    ],
    out: Annotated[
        Path,
        typer.Option("--out", "-o", file_okay=False, help="Directory to write the project into."),
    ],
    settings: Annotated[
        Path | None,
        typer.Option(
            "--settings",
            exists=True,
            dir_okay=False,
            readable=True,
            help="What this run states instead of the method's own value (.json), under the "
            "build's key names. A setting written as null takes its key away.",
        ),
    ] = None,
    stock: Annotated[
        Path | None,
        typer.Option(
            "--stock",
            exists=True,
            file_okay=False,
            readable=True,
            help="The directory the lab keeps its standing records in. The proteins' own "
            "directory where this names none.",
        ),
    ] = None,
    name: Annotated[
        str, typer.Option("--name", help="What this project is called, on every page it writes.")
    ] = "",
    prices: Annotated[
        Path | None,
        typer.Option(
            "--prices",
            envvar=PRICES_ENV,
            exists=True,
            dir_okay=False,
            readable=True,
            help="A banded price record you hold (.csv), to cost each stage's bill. The "
            "quantities compute without one; the money is then a hole.",
        ),
    ] = None,
    site: Annotated[
        str,
        typer.Option(
            "--site",
            help="Feature name, or START-END, to put an internal stuffer at where the "
            "destination vector carries none.",
        ),
    ] = "",
    working_site: Annotated[
        str,
        typer.Option(
            "--working-site",
            help="Feature name, or START-END, to put the ccdB cassette at where the working "
            "vector carries none.",
        ),
    ] = "",
) -> None:
    """Plan the project PROTEINS starts, and write its stages and overview into OUT."""
    plan_command(
        lambda: plan_project(
            proteins,
            settings=settings,
            stock=stock,
            name=name,
            prices=prices,
            site=read_site(site),
            working_site=read_site(working_site),
        ),
        out,
        _summary,
    )


def _summary(made: ProjectPlan) -> str:
    """Report the project in one line: what it starts from, what it plans, and its verdict."""
    groups = ", ".join(f"{name} {count}" for name, count in made.parts.items())
    return (
        f"{made.name}: {groups}, {counted(len(made.synthesis.parts), 'block')} to order, "
        f"{counted(made.library.constructs, 'construct')} in "
        f"{counted(len(made.library.rounds), 'round')}, checks {made.status}"
    )
