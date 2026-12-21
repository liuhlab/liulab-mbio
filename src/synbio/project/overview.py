"""One project as the page that links its stages, and the same facts as data beside it.

A project writes each stage into a directory of its own, and each of those is read on its own:
the stage's protocol, its checks and its sheets are all there, and nothing in it points up. The
overview is what points down. It names every stage in the order the bench works through them,
says what each one planned and how it was judged, and links the stage's own report rather than
restating it, so the overview and the stage can never disagree about a verdict.

Nothing is computed here. Every figure comes off the stage plans themselves, and every verdict
off the very rows the stage's own check report is written from, which is what makes the
agreement structural rather than copied. A verdict carries the count of checks nothing could
judge beside it, because a worst-of-the-rest alone reads as though everything was judged.
"""

import json
import os
from collections.abc import Mapping, Sequence
from dataclasses import KW_ONLY, dataclass
from html import escape
from pathlib import Path
from typing import Any

from mbio.checks import Status, worst
from mbio.protocol.render import NO_VERDICT

#: What one overview file is written as, so a reader knows what it is holding.
OVERVIEW_FORMAT = "liulab-mbio/project-overview/2"

#: What the overview is called in a project directory, as data and as the page beside it.
OVERVIEW_DATA = "overview.json"
OVERVIEW_PAGE = "overview.html"


@dataclass(frozen=True, slots=True)
class Stage:
    """One stage of a project, as the overview links it.

    Parameters
    ----------
    name
        What the stage is called, in the method's own words.
    directory
        Where the stage was written, relative to the project directory. Everything the stage
        planned is in it, so a reader opens that one directory and needs nothing above it.
    summary
        What the stage planned, in one line.
    status
        The worst verdict of any check the stage's own report carries, or ``None`` where it
        carries none at all.
    unevaluated
        How many of those checks carry no verdict, so a page saying a stage passed also says
        how much of it nothing could judge.
    links
        What a reader opens, each a path relative to the project directory: the stage's own
        report, its protocol, and the handoff where it wrote one.
    """

    name: str
    _: KW_ONLY
    directory: str
    summary: str
    status: Status | None
    unevaluated: int = 0
    links: Mapping[str, str]


def overview_of(
    name: str, positions: Sequence[str], parts: Mapping[str, int], stages: Sequence[Stage]
) -> dict[str, object]:
    """Return one project's overview as the data its page is rendered from.

    Parameters
    ----------
    name
        What the project is called.
    positions
        The position groups, in the order the rounds fill them.
    parts
        How many parts fill each of those groups.
    stages
        Every stage, in the order the bench works through them.
    """
    return {
        "format": OVERVIEW_FORMAT,
        "name": name,
        "status": worst(one.status for one in stages),
        "unevaluated": sum(one.unevaluated for one in stages),
        "positions": list(positions),
        "parts": dict(parts),
        "stages": [
            {
                "name": one.name,
                "directory": one.directory,
                "summary": one.summary,
                "status": one.status,
                "unevaluated": one.unevaluated,
                "links": dict(one.links),
            }
            for one in stages
        ],
    }


def overview_text(data: Mapping[str, Any]) -> str:
    """Return one overview as the JSON a reader anywhere on disk takes."""
    return json.dumps(dict(data), ensure_ascii=False, indent=2) + "\n"


def overview_html(data: Mapping[str, Any]) -> str:
    """Return one overview as a page: the project, its groups, and a row a stage."""
    stages = [one for one in data.get("stages", []) if isinstance(one, Mapping)]
    parts = data.get("parts")
    groups = (
        ", ".join(f"{escape(key)} {value}" for key, value in parts.items())
        if isinstance(parts, Mapping)
        else ""
    )
    rows = "".join(
        "<tr>"
        f"<td>{escape(str(one['name']))}</td>"
        f"<td>{_verdict(one['status'], one.get('unevaluated'))}</td>"
        f"<td>{escape(str(one['summary']))}</td>"
        f"<td>{_links(one)}</td>"
        "</tr>\n"
        for one in stages
    )
    return (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        f"<title>{escape(str(data.get('name') or 'Project'))}</title>\n"
        "<style>body{font:1rem/1.5 system-ui;margin:2rem}table{border-collapse:collapse}"
        "th,td{padding:.5rem;border-bottom:1px solid #ccc;text-align:left;vertical-align:top}"
        "td:nth-child(2){white-space:nowrap;font-weight:bold}</style>\n"
        f"<h1>{escape(str(data.get('name') or 'Project'))}</h1>\n"
        f"<p>Parts by position: {groups or 'none'}. "
        f"Checks {_verdict(data.get('status'), data.get('unevaluated'))}.</p>\n"
        "<p>Each stage below was written into a directory of its own and is read on its own. "
        "Every verdict here is read off the stage's own report, which says what each check "
        "was and which of them nothing could judge.</p>\n"
        "<table><thead><tr><th>Stage</th><th>Checks</th><th>What it planned</th><th>Read</th>"
        f"</tr></thead><tbody>\n{rows}</tbody></table></html>\n"
    )


def write_overview(data: Mapping[str, Any], directory: str | os.PathLike[str]) -> tuple[Path, Path]:
    """Write the overview into `directory`, as data and as the page rendered from it."""
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    stored = out / OVERVIEW_DATA
    stored.write_text(overview_text(data), encoding="utf-8")
    page = out / OVERVIEW_PAGE
    page.write_text(overview_html(data), encoding="utf-8")
    return stored, page


def _verdict(status: object, unevaluated: object = 0) -> str:
    """One verdict as the page prints it, an absent one never reading as a pass.

    A verdict stands beside the count of checks nothing judged, where there are any, so a
    reader of a passing row sees what the row rests on. Both are upper-cased, as the stage's
    own check report writes them.
    """
    unjudged = NO_VERDICT.upper()
    if not status:
        return unjudged
    judged = escape(str(status).upper())
    held = unevaluated if isinstance(unevaluated, int) else 0
    return f"{judged}, {held} {unjudged}" if held else judged


def _links(stage: Mapping[str, Any]) -> str:
    """Every file one stage's row opens, each under the name the stage gives it."""
    links = stage.get("links")
    if not isinstance(links, Mapping):
        return ""
    return ", ".join(
        f'<a href="{escape(str(path))}">{escape(str(name))}</a>' for name, path in links.items()
    )
