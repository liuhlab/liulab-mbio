---
search:
  exclude: true
---

# The agent-document word cap counts the whole file, and conformance counts it

A cap on an agent-facing document counts **every word a reader pays for**: prose, tables and
headings. Fenced code, front matter and a table's `| --- |` row are not words anyone wrote to be
read, and are skipped. `[tool.liulab.agent-docs]` declares the number per key and conformance
rule 17 enforces it. Vale holds no cap.

## Why

Vale's markdown scoping reads a table as zero words rather than as fewer. `AGENTS.md` measured
999 against a cap of 1,000 while holding 2,250, so the cap had held that file to nothing: half
of it cost nothing to add, and the half that counted was squeezed to make room. A reference page
built mostly of tables sat near a cap it was nowhere near, and `wc -w` and the gate disagreed by
more than twice.

No `formula` repairs this. The variables a `metric` rule combines are computed after scoping, so
the words are gone before the arithmetic starts. Enforcing the cap where it can see the file
means enforcing it outside vale, and conformance already counts words for `CONTEXT.md`'s
per-entry cap.

The numbers split by what a document is for. `AGENTS.md` and a `SKILL.md` are instructions, read
before acting, where short is the point. `docs/agents/*` is reference, consulted once something
is already underway, where a table is the right form and the instruction cap punishes it.

## Considered options

- **Keep the caps in vale and accept table blindness.** This is what was in place, and #662 is
  what it cost: one agent document grew to 2.25 times its cap with a green gate, and every
  defect the retro swept was written under it.
- **Hold 500 and 1,000 with tables counted.** Measured, those numbers failed 14 of the
  documents already in the repo — 9 of 26 ADRs and 5 of 13 skill documents — by 9 to 14%, with
  both medians just under the cap. CLAUDE.md's restraint rule settles it: a cap shown to fire on
  correct work is evidence, and a third of the corpus failing on the first day is a gate that
  gets waived rather than obeyed. Raising the two to 600 and 1,200 is the measurement, not a
  softening.
- **One cap for every agent document.** A single number either lets instructions sprawl or
  forbids a reference page the tables it is made of.
- **Count code fences too.** A fence is a command to run or a record to copy. Cutting prose does
  not shorten it, so the only way to answer such a cap is to delete an example.

## Consequences

`wc -w` is close but counts fences, so it over-reads a page with examples; `pixi run
conformance` is the answer. A cap failure now reports beside every other conformance problem
rather than in a step of its own, and raising a cap is a one-line diff in `pyproject.toml`
instead of in `styles/Lab/`. It is still a dial, and still not to be turned because a document
ran long.

A table is no longer free, so a page can no longer answer a cap by moving prose into rows —
which is what the old rule rewarded.

Rule 3 keeps the part of the old pairing still vale's: every section names every Lab rule
explicitly, so accumulation cannot leave a file checked by nothing.
