"""Conformance rule 17, this repo's own: an agent document against the cap its key declares.

The rule exists because vale could not do it. Vale's markdown scoping reads a table as zero
words, so the file-level count it made was a count of the prose alone — #662 found a 2,250-word
`AGENTS.md` measured at 999 against a cap of 1,000. These tests hold the two halves of the
replacement: what the counter counts, and that the rule reads its caps off the declaration
rather than off a number in the code.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

if TYPE_CHECKING:
    from types import ModuleType

REPO = Path(__file__).resolve().parents[2]


def _conformance() -> ModuleType:
    spec = importlib.util.spec_from_file_location("conformance", REPO / "scripts/conformance.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _tree(root: Path, files: dict[str, str]) -> None:
    """A git tree capping `docs/agents/` at ten words and leaving `docs/research/` uncapped."""
    files = {
        "pyproject.toml": '[project]\nname = "example"\n\n'
        '[tool.liulab.agent-docs]\n"docs/agents/" = 10\n"docs/research/" = false\n',
        **files,
    }
    for rel, text in files.items():
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    subprocess.run(["git", "-C", str(root), "add", "."], check=True)


@pytest.fixture(scope="module")
def conformance() -> ModuleType:
    return _conformance()


def test_a_table_costs_the_cap_every_word_and_a_code_fence_costs_none(
    conformance: ModuleType,
) -> None:
    """The whole reason the cap left vale: a table is prose an agent reads and pays for."""
    table = "| Fact | Where it lives |\n| --- | --- |\n| what the code does | a test pins it |\n"
    assert conformance._document_words(table) == 12

    # The delimiter row spells no word. Counted, its dashes would charge this table two more.
    assert conformance._document_words("| --- | :-- |\n") == 0

    # A fence is a command to run or a record to copy. Cutting prose does not shorten it, so
    # counting it would cap the wrong thing — and the words inside are nobody's prose.
    fenced = "One two three.\n\n```bash\npixi run check --with every flag there is\n```\n"
    assert conformance._document_words(fenced) == 3

    # Front matter is metadata a reader never sees. Every ADR here opens with three lines of it.
    assert conformance._document_words("---\nsearch:\n  exclude: true\n---\n\nOne two.\n") == 2

    # A heading's words count; its hashes are punctuation.
    assert conformance._document_words("## Two words\n") == 2


def test_rule_17_fires_with_the_cap_its_own_key_declares(
    conformance: ModuleType, tmp_path: Path
) -> None:
    _tree(
        tmp_path,
        {
            # Nine words of prose, and two more in a table, which takes it over the ten-word
            # cap. Under vale this document measured nine and passed.
            "docs/agents/long.md": "One two three four five six seven eight nine.\n\n"
            "| Ten | Eleven |\n| --- | --- |\n",
            "docs/research/long.md": "This note is uncapped and runs to many more words than ten.\n",
        },
    )
    result = conformance.rule_agent_doc_length(conformance.load(tmp_path))

    assert len(result.problems) == 1
    what, *rest = result.problems[0].splitlines()
    assert what == "docs/agents/long.md is 11 words, over the 10 its `docs/agents/` key declares"
    assert "[tool.liulab.agent-docs]" in rest[-1]


def test_rule_17_reads_false_as_uncapped_and_not_as_a_cap_of_zero(
    conformance: ModuleType, tmp_path: Path
) -> None:
    """`bool` is an `int` in Python, so `false` arrives as zero unless the rule says otherwise.

    The table spells uncapped as `false`. Read as a number it is a cap of nothing, which would
    fail every research note in the repo and divide by zero on the way.
    """
    _tree(tmp_path, {"docs/research/note.md": "A note of several words, uncapped.\n"})
    result = conformance.rule_agent_doc_length(conformance.load(tmp_path))

    assert not result.problems
    assert result.notes == ["0 capped document(s) under 1 key(s)"]
