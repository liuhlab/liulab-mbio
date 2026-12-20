"""The `cloning` group, and the spine every method's plan verb follows.

One cloning method is one sub-app under this group, mounted by `mbio.cli`, so
`cloning --help` lists the methods this package supports and nothing else. `plan_command` is
what each of those verbs repeats: call the planner, write what it planned, turn a refusal into
an error line and exit 1, then print one summary line and one line per file written, and
`read_orientations` and `read_site` are the options several methods spell the same way.
A method supplies its own options and its own summary.

The library pipeline is not a cloning method -- `docs/adr/0004-library-rounds.md` says why --
but its verb is that same spine, so it uses this module too.
"""

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Annotated

import typer

from mbio.cloning.plan import Orientation, Planned, Site

app = typer.Typer(help="Plan a cloning experiment, one command per method.", no_args_is_help=True)

#: The clean-up kit option, written once because every method's clean-up step is the same one.
CleanupKit = Annotated[
    str,
    typer.Option(
        "--cleanup-kit",
        help="Spin-column kit the protocol names, by catalogue number or by name.",
    ),
]


def plan_command[Plan: Planned](
    planner: Callable[[], Plan], out: Path, summary: Callable[[Plan], str]
) -> None:
    """Run `planner`, write what it planned into `out`, then report the plan and its files.

    The options a verb read are `planner` arguments, so reading one, planning and writing all
    refuse the same way: a `KeyError` or `ValueError` from any of them becomes one error line
    on stderr and exit 1.
    """
    try:
        made = planner()
        written = made.write(out)
    except (KeyError, ValueError) as error:
        typer.echo(f"error: {error}", err=True)
        raise typer.Exit(1) from error
    typer.echo(summary(made))
    for path in written.paths:
        typer.echo(str(path))


def read_orientations(given: Sequence[str] | None, count: int) -> tuple[Orientation, ...]:
    """Read one orientation per insert, spreading a single value over them all.

    Raises
    ------
    ValueError
        If a value is neither ``forward`` nor ``reverse``, or there is more than one and not
        one per insert.
    """
    values = list(given) if given else ["forward"]
    if len(values) == 1:
        values = values * count
    if len(values) != count:
        raise ValueError(f"--orientation given {len(values)} times for {count} insert(s)")
    return tuple(_orientation(text) for text in values)


def read_site(text: str) -> Site:
    """Read the insertion site a verb was given: nothing, a feature name, or a START-END span.

    Examples
    --------
    >>> read_site("120-180")
    (120, 180)
    """
    if not text:
        return None
    start, sep, end = text.partition("-")
    if sep and start.strip().isdigit() and end.strip().isdigit():
        return int(start), int(end)
    return text


def _orientation(text: str) -> Orientation:
    """Read the orientation, refusing anything else.

    Raises
    ------
    ValueError
        If it is neither ``forward`` nor ``reverse``.
    """
    if text == "forward":
        return "forward"
    if text == "reverse":
        return "reverse"
    raise ValueError(f"orientation is 'forward' or 'reverse', got {text!r}")
