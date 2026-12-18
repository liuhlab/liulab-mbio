#!/usr/bin/env python3
"""Render every bench cheatsheet page in `docs/cheatsheet/` to a PDF beside it.

    pixi run python scripts/build_cheatsheet_pdfs.py [--out DIR] [--chrome PATH]

Headless Chrome does the rendering, because a page is a character-grid diagram laid out in `ch`
units under an `@page` rule, and a browser is what honours those. Chrome is not a dependency of
this package: install it, or point `--chrome` or `$CHROME` at it.

**The HTML is canonical, a PDF is derived.** `scripts/build_cheatsheets.py` writes the pages and
`pixi run examples-check` holds their bytes; nothing checks a PDF, because a PDF does not
reproduce byte for byte across machines whose fonts differ. A committed PDF is a convenience for
whoever prints the sheet, so regenerate it after the page changes and look at what came out.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

#: Where the pages are, and where their PDFs go.
OUT = REPO / "docs/cheatsheet"

#: Where Chrome usually is, per platform, tried in order when nothing names it.
CANDIDATES = (
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "google-chrome",
    "google-chrome-stable",
    "chromium",
)

#: How long Chrome may let a page settle, in milliseconds of its own virtual clock.
SETTLE_MS = 10_000


def chrome() -> str:
    """Return the Chrome to render with, from `$CHROME` or the usual places."""
    named = os.environ.get("CHROME")
    if named:
        return named
    for candidate in CANDIDATES:
        found = shutil.which(candidate)
        if found:
            return found
    raise SystemExit(
        "no Chrome found: install Google Chrome or Chromium, or set $CHROME to its path"
    )


def render(page: Path, pdf: Path, browser: str) -> None:
    """Render one page to `pdf`, raising if Chrome fails or writes nothing."""
    with tempfile.TemporaryDirectory(prefix="cheatsheet-chrome-") as profile:
        result = subprocess.run(
            [
                browser,
                "--headless=new",
                "--disable-gpu",
                "--no-first-run",
                "--no-default-browser-check",
                f"--user-data-dir={profile}",
                f"--virtual-time-budget={SETTLE_MS}",
                "--no-pdf-header-footer",
                f"--print-to-pdf={pdf}",
                page.as_uri(),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
    if result.returncode != 0:
        raise SystemExit(f"{page.name}: Chrome exited {result.returncode}\n{result.stderr}")
    if not pdf.exists() or pdf.stat().st_size == 0:
        raise SystemExit(f"{page.name}: Chrome wrote no PDF\n{result.stderr}")


def write(out: Path, browser: str | None = None) -> list[Path]:
    """Render every page in `out` to a PDF of the same stem, and return what was written."""
    browser = browser or chrome()
    written: list[Path] = []
    for page in sorted(out.glob("*.html")):
        pdf = page.with_suffix(".pdf")
        render(page, pdf, browser)
        written.append(pdf)
    return written


def main(argv: list[str] | None = None) -> int:
    """Render every page, printing each PDF's path and size."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT, help="the directory the pages are in")
    parser.add_argument("--chrome", help="the browser to render with")
    args = parser.parse_args(argv)
    for path in write(args.out, args.chrome):
        print(f"{path}: {path.stat().st_size:,} bytes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
