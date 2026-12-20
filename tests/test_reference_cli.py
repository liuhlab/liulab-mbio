"""The published commands: every verb the two apps mount, and the entry point each page names.

A verb is read off `docs/reference/cli.md` from every line of a fenced ``bash`` block starting
``pixi run``: drop those two words, keep the tokens up to the first one beginning with ``-``,
and drop the capitalised placeholders among them. The page is written so that rule finds every
verb it documents, so a verb added or renamed in the app fails here until the page follows.
"""

import re
from pathlib import Path

import typer

from mbio.cli import app as mbio_app
from synbio.cli import app as synbio_app

PAGE = Path(__file__).resolve().parents[1] / "docs" / "reference" / "cli.md"


def _mounted(app: typer.Typer, prefix: tuple[str, ...]) -> set[str]:
    """Every verb `app` mounts, read off typer itself rather than off anything it renders."""
    found = {
        " ".join((*prefix, one.name or _spelled(one.callback))) for one in app.registered_commands
    }
    for group in app.registered_groups:
        inner = group.typer_instance
        if inner is not None:
            found |= _mounted(inner, (*prefix, group.name or inner.info.name or ""))
    return found


def _spelled(callback: object) -> str:
    """What typer calls a command whose name it takes from its callback."""
    return getattr(callback, "__name__", "").replace("_", "-")


def _listed(text: str) -> set[str]:
    """Every verb the page shows, by the rule this module's docstring states."""
    found: set[str] = set()
    shell = False
    for line in text.splitlines():
        if line.startswith("```"):
            shell = line.strip() == "```bash"
        elif shell and line.split()[:2] == ["pixi", "run"]:
            words = line.split()[2:]
            said = words[: next((at for at, one in enumerate(words) if one.startswith("-")), None)]
            found.add(" ".join(one for one in said if not one.isupper()))
    return found


def test_the_command_line_page_lists_every_verb_the_apps_mount() -> None:
    mounted = _mounted(mbio_app, ("mbio",)) | _mounted(synbio_app, ("synbio",))
    listed = _listed(PAGE.read_text(encoding="utf-8"))
    assert listed == mounted, (
        f"on the page and not in the app: {sorted(listed - mounted)}; "
        f"in the app and not on the page: {sorted(mounted - listed)}"
    )


#: Every published page and skill that prints a command someone types. A reader who starts at
#: the wrong verb gets the downstream half of a run they meant whole, so the guide, the worked
#: example and the two skills are checked here beside the command line page itself.
PRINTED = (
    "README.md",
    "docs/two-packages.md",
    "docs/projects/index.md",
    "docs/projects/starting-points.md",
    "docs/projects/igga.md",
    "docs/projects/dmx.md",
    "docs/reference/cli.md",
    "skills/protein-assembly/SKILL.md",
    "skills/dmx-readback/SKILL.md",
)

#: Where the worked AP-1 example starts: the proteins, through the project entry point. The page
#: prints this command and `scripts/check_examples.py` runs it, so the two cannot drift apart.
EXAMPLE = "synbio project plan docs/examples/ap1-library/parts.fasta"


def _typed(text: str) -> list[str]:
    """Every command a page prints: each line of a fenced ``bash`` block, continuations joined,
    and each inline code span beginning with a command of either app.

    A span naming a verb and no option, such as ``synbio igga plan`` in a sentence about it, is a
    command with nothing to run: the caller tells the two apart by what the command carries.
    """
    found: list[str] = []
    shell = False
    pending = ""
    for line in text.splitlines():
        if line.startswith("```"):
            shell = line.strip() == "```bash"
        elif shell:
            pending += " " + line.removesuffix("\\")
            if not line.rstrip().endswith("\\"):
                found.append(pending.strip())
                pending = ""
        else:
            found += [
                one
                for one in re.findall(r"`([^`]+)`", line)
                if one.startswith(("mbio ", "synbio ", "pixi run "))
            ]
    return found


def test_every_published_library_command_names_the_entry_point_that_plans_it() -> None:
    """`igga plan` joins parts in hand, so no page sends a whole run through it.

    The acceptance this pins is that the published example and the guide name the right starting
    point. A page printing the former all-in-one invocation would send a reader to a verb that
    now refuses them, which is worse than the silent narrower plan it replaced.
    """
    repo = PAGE.parents[2]
    for name in PRINTED:
        for command in _typed((repo / name).read_text(encoding="utf-8")):
            if "igga plan" not in command or "igga-plan" in command or "--out" not in command:
                continue
            assert "--collection" in command, f"{name}: {command}"
    assert EXAMPLE in (repo / "docs" / "projects" / "igga.md").read_text(encoding="utf-8")
