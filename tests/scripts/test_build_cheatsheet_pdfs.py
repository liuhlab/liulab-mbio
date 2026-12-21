"""What the PDF builder refuses to render past: a sheet that hides part of itself.

The measuring half needs Chrome, which is no dependency of this package, so the judgement is
split off from it and tested on a measurement rather than on a browser.
"""

import importlib.util
import sys
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).resolve().parents[2]


def _script() -> ModuleType:
    found = sys.modules.get("build_cheatsheet_pdfs")
    if found is not None:
        return found
    spec = importlib.util.spec_from_file_location(
        "build_cheatsheet_pdfs", REPO / "scripts/build_cheatsheet_pdfs.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # Registered before it runs, as the sibling script importing its digest also expects.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_a_sheet_that_hides_its_own_content_is_refused_by_page_and_pixels() -> None:
    """A clipped sheet renders and looks finished, so only the build can say it lost rows.

    The message has to carry both halves: which page to open, and how much has to go to fit.
    """
    script = _script()
    page = Path("docs/cheatsheet/igga.html")

    with pytest.raises(SystemExit) as refused:
        script.fits(page, [("div.card.fill", 16)])

    said = str(refused.value)
    assert "igga.html" in said
    assert "16" in said
    assert script.fits(page, []) is None
