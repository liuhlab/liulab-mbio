#!/usr/bin/env python3
"""Render every bench cheatsheet page in `docs/cheatsheet/` to a PDF beside it.

    pixi run python scripts/build_cheatsheet_pdfs.py [--out DIR] [--chrome PATH]

Headless Chrome does the rendering, because a page is a character-grid diagram laid out in `ch`
units under an `@page` rule, and a browser is what honours those. Chrome is not a dependency of
this package: install it, or point `--chrome` or `$CHROME` at it.

**The HTML is canonical, a PDF is derived.** `scripts/build_cheatsheets.py` writes the pages and
`pixi run examples-check` holds their bytes; no PDF's bytes are checked, because a PDF does not
reproduce byte for byte across machines whose fonts differ. A committed PDF is a convenience for
whoever prints the sheet, so regenerate it after the page changes and look at what came out.

Each page is also measured as it renders, and a sheet hiding any of its own content stops the
build. The measurement belongs here and not in CI: these pages embed no font, so the stack
resolves per machine and the same bytes overflow by different amounts on different ones. Here it
runs on the machine whose fonts the sheet is printed with.

What *is* checked is that the PDF came from the page beside it. Each run records the digest of
the page it rendered in `SOURCES`, and `examples-check` recomputes those digests. That says the
sheet someone prints is the sheet the repository holds, without comparing a byte of either PDF.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections.abc import Sequence
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

#: Where the pages are, and where their PDFs go.
OUT = REPO / "docs/cheatsheet"

#: The printable bench cheatsheet pages that have a PDF rendered beside them. Other HTML tools
#: in `OUT` (such as interactive calculators) are not single-sheet printables and carry no PDF.
PAGES: tuple[str, ...] = ("dmx.html", "golden-gate.html", "igga.html")

#: Which page each committed PDF was rendered from, by the page's digest. Written here and read
#: by `scripts/check_examples.py`, which is the one place that judges a committed artefact.
SOURCES = "pdf-sources.json"


def digest(page: Path) -> str:
    """Return the page's content digest, which is what a PDF beside it is stamped with."""
    return hashlib.sha256(page.read_bytes()).hexdigest()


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


def launch(browser: str, page: Path, *flags: str) -> subprocess.CompletedProcess[str]:
    """Run headless Chrome on one page, in a profile of its own, and return what it did."""
    with tempfile.TemporaryDirectory(prefix="cheatsheet-chrome-") as profile:
        return subprocess.run(
            [
                browser,
                "--headless=new",
                "--disable-gpu",
                "--no-first-run",
                "--no-default-browser-check",
                f"--user-data-dir={profile}",
                f"--virtual-time-budget={SETTLE_MS}",
                *flags,
                page.as_uri(),
            ],
            capture_output=True,
            text=True,
            check=False,
        )


def render(page: Path, pdf: Path, browser: str) -> None:
    """Render one page to `pdf`, raising if Chrome fails or writes nothing."""
    result = launch(browser, page, "--no-pdf-header-footer", f"--print-to-pdf={pdf}")
    if result.returncode != 0:
        raise SystemExit(f"{page.name}: Chrome exited {result.returncode}\n{result.stderr}")
    if not pdf.exists() or pdf.stat().st_size == 0:
        raise SystemExit(f"{page.name}: Chrome wrote no PDF\n{result.stderr}")


#: The walk that finds a clip, run in the page itself: every box that can hide its own content,
#: and how many pixels of it are hidden. Measuring the page box says nothing — it is
#: `overflow:hidden` round a footer pinned by `margin-top:auto`, so it is always exactly as tall
#: as the paper. What loses rows is a box one level in, such as the card a ledger fills.
CLIP_WALK = """<script>
(function () {
  var clipped = [];
  var boxes = document.querySelectorAll('*');
  for (var i = 0; i < boxes.length; i++) {
    var box = boxes[i];
    if (getComputedStyle(box).overflowY === 'visible') continue;
    var hidden = box.scrollHeight - box.clientHeight;
    if (hidden <= 0) continue;
    var where = box.tagName.toLowerCase();
    if (box.className) where += '.' + box.className.trim().replace(/\\s+/g, '.');
    clipped.push([where, hidden]);
  }
  document.title = 'CLIP' + JSON.stringify(clipped);
})();
</script>"""

#: Where the walk leaves its answer, read back out of the dumped DOM.
CLIP_ANSWER = re.compile(r"CLIP(\[.*?\])</title>", re.DOTALL)


def overflows(page: Path, browser: str) -> list[tuple[str, int]]:
    """Return every box on the rendered page that hides part of its content, with the pixels.

    The walk is run on a copy carrying it, so the committed page is measured as it stands. A
    page is self-contained, so the copy renders the same anywhere.
    """
    with tempfile.TemporaryDirectory(prefix="cheatsheet-clip-") as work:
        probe = Path(work) / page.name
        text = page.read_text(encoding="utf-8")
        probe.write_text(text.replace("</body>", CLIP_WALK + "</body>"), encoding="utf-8")
        result = launch(browser, probe, "--dump-dom")
    if result.returncode != 0:
        raise SystemExit(f"{page.name}: Chrome exited {result.returncode}\n{result.stderr}")
    answer = CLIP_ANSWER.search(result.stdout)
    if answer is None:
        raise SystemExit(f"{page.name}: the clip walk did not run\n{result.stderr}")
    return [(where, hidden) for where, hidden in json.loads(answer.group(1))]


def fits(page: Path, clipped: Sequence[tuple[str, int]]) -> None:
    """Raise unless the page shows all of itself, naming each box and the pixels it hides.

    A sheet that overflows still renders and still looks finished, so a reader at the bench has
    no cue that the last rows are gone. This is the cue.
    """
    if not clipped:
        return
    lost = ", ".join(f"{where} hides {hidden} px" for where, hidden in clipped)
    raise SystemExit(
        f"{page.name}: the sheet does not fit its page — {lost}. "
        "Shorten the page, or give the box the room."
    )


def write(out: Path, browser: str | None = None) -> list[Path]:
    """Render every page in `out` to a PDF of the same stem, and return what was written.

    The last file written is `SOURCES`, naming the page each PDF came from. Every page is
    rendered, so the manifest is the whole truth about the directory rather than an update to
    whatever stood there before.
    """
    browser = browser or chrome()
    written: list[Path] = []
    stamped: dict[str, str] = {}
    for name in PAGES:
        page = out / name
        if not page.exists():
            continue
        pdf = page.with_suffix(".pdf")
        render(page, pdf, browser)
        fits(page, overflows(page, browser))
        stamped[pdf.name] = digest(page)
        written.append(pdf)
    manifest = out / SOURCES
    manifest.write_text(json.dumps(stamped, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    written.append(manifest)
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
