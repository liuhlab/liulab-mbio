"""Report a project's checks before any order can be written."""

import json
from collections.abc import Mapping
from html import escape
from pathlib import Path

from mbio.protocol.model import Check, Project


def _row(scope: str, check: Check) -> dict[str, str | None]:
    detail = check.detail
    if check.status is None and not detail.strip():
        detail = "No verdict or reason was supplied."
    return {
        "scope": scope,
        "name": check.name,
        "status": check.status,
        "state": check.status.upper() if check.status else "NOT EVALUATED",
        "detail": detail,
    }


def write_checks(
    project: Project,
    directory: Path,
    *,
    references: Mapping[str, str] | None = None,
) -> tuple[Path, ...]:
    """Write the project and protocol checks as JSON and HTML before exporting orders.

    Every run writes both reports, a clean one included: a check nothing could judge is read
    off the page, never off the absence of a page.

    Raises
    ------
    ValueError
        After writing both reports if a check failed. An unevaluated check keeps a null status.
    """
    rows = [
        _row(part.title, check)
        for part in (project, *project.protocols)
        for check in (*part.checks, *part.audit())
    ]
    failures = [row for row in rows if row["status"] == "fail"]
    blocked = bool(failures)
    directory.mkdir(parents=True, exist_ok=True)
    data = directory / "checks.json"
    page = directory / "checks.html"
    report: dict[str, object] = {"title": project.title, "orders_blocked": blocked, "checks": rows}
    summary = ""
    if references:
        report["references"] = dict(references)
        summary = (
            "<dl>"
            + "".join(
                f"<dt>{escape(name)}</dt><dd>{escape(value)}</dd>"
                for name, value in references.items()
            )
            + "</dl>"
        )
    data.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    body = "".join(
        "<tr>"
        + "".join(
            f"<td>{escape(row[key] or '')}</td>" for key in ("scope", "name", "state", "detail")
        )
        + "</tr>\n"
        for row in rows
    )
    warning = "Any existing order files are from an earlier run."
    notice = f"<p><strong>Orders blocked.</strong> {warning}</p>" if blocked else ""
    page.write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>Checks</title>\n'
        "<style>body{font:1rem/1.5 system-ui;margin:2rem}table{border-collapse:collapse}"
        "th,td{padding:.5rem;border-bottom:1px solid #ccc;text-align:left;vertical-align:top}"
        "td:nth-child(3){white-space:nowrap;font-weight:bold}</style>\n"
        f"<h1>{escape(project.title)} checks</h1>{notice}{summary}\n"
        "<table><thead><tr><th>Scope</th><th>Check</th><th>Result</th><th>Detail</th></tr>"
        f"</thead><tbody>\n{body}</tbody></table></html>\n",
        encoding="utf-8",
    )
    if blocked:
        cause = failures[0]["detail"] or failures[0]["name"]
        raise ValueError(f"FAIL blocks order export. {cause}. {warning} See {page} and {data}.")
    return data, page
