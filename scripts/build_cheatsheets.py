#!/usr/bin/env python3
"""Build the three bench cheatsheet pages: Golden Gate, DMX and iGGA.

    pixi run python scripts/build_cheatsheets.py [--out DIR]

One A4 landscape sheet a method, written to `docs/cheatsheet/`. Every base on them is read off
the package — `synbio.igga.method.IGGA`, the DMX barcode kit, the shipped enzyme and fidelity
data, and the DMX entry vector record — so a page cannot drift from the method the way the
hand-written sheet these replace did: it printed an internal stuffer two bases longer than the
method's own, and nothing read both.

The pages are generated and never hand-edited, and that is not only to stop a sequence drifting.
They are character-grid diagrams whose labels are placed in `ch` units, so an edit to a bases row
slides every label after it on a diagram that still reads correctly. `pixi run examples-check`
holds the committed bytes to this script.

A page carries its own style sheet and no script, and prints as one sheet. Rendering it to PDF
is a separate step, and a PDF rendered on a Mac is not the one Linux renders: the fonts differ.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from cheatsheet.pages import pages

REPO = Path(__file__).resolve().parents[1]

#: Where the pages go: the site source, under the nav entries that publish them.
OUT = REPO / "docs/cheatsheet"


def write(out: Path) -> list[Path]:
    """Write every page into `out`, and return what was written."""
    out.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for name, document in pages().items():
        path = out / name
        path.write_text(document, encoding="utf-8")
        written.append(path)
    return written


def main(argv: list[str] | None = None) -> int:
    """Write the three pages, printing each one's path and size."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT, help="the directory they go in")
    args = parser.parse_args(argv)
    for path in write(args.out):
        print(f"{path}: {len(path.read_text(encoding='utf-8')):,} characters")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
