# liulab-mbio

Molecular biology design tools for DNA sequences, enzymes, primers and cloning. Six pipelines
plan an experiment end to end: a vector and its inserts joined by any of the four methods under
`cloning/`; a barcoded combinatorial library built from lists of proteins in rounds; and a
read-back of designs a lab holds. Each writes a bench protocol someone can follow, and the five
that design DNA pick the enzymes and simulate the product. Repo-local skills call them.
Distribution name **`liulab-mbio`**, import names **`mbio`** and **`synbio`**.

Every module, what it owns, the layout, the toolchain and the commands:
`docs/agents/architecture.md`. This file is the five judgements that page cannot make for you.

## 1. Which package a module belongs to

One distribution ships both, at one version. `synbio` holds each named method's pipelines:
**synbio imports mbio; mbio imports synbio nowhere.** Which side a module is on: could a
different method use it unchanged? If yes it is mbio's; if it encodes one method's choices it is
synbio's.

Worked, both ways. A BsaI site reads the same whoever cuts it, so `sites` is mbio's. Which
overhang set iGGA fixes is that method's choice, so `igga/standard` is synbio's. Judge the
content, not the caller: only `igga/` imports `bench/coverage`, and it is mbio's anyway, because
any method building a library in rounds sizes a round the same way. Conformance rule 14 checks
the direction; this half is yours.

## 2. Coordinates, the easiest thing to get wrong

Every module is 0-based and half-open, and a span across the origin of a circular record ends
past the record's length. Read `docs/adr/0001-coordinates.md` before touching a span. File
formats convert at their own boundary and nowhere else.

## 3. DMX is DMX, and iGGA is iGGA

The two methods are **compatible, and not one method**: DMX makes one part in one well and
proves it right, iGGA concatenates validated parts into a library. They have been written as one
more than once.

| | DMX | iGGA |
| --- | --- | --- |
| Cuts with | BsmBI, the entry enzyme | BbsI opens the destination, BsaI frees the part |
| Ligase | T4 | T7 |
| Stops an empty clone | ccdB, which leaves on the entry cut | no counter-selection **in a round**: PmeI and SrfI cut what must not survive, and T7 joins no blunt end. The final transfer is the exception and does use ccdB |
| PmeI and SrfI | no part in it | the whole of its selection |

Two hand-offs join them, both one-way: a loaded DMX entry vector is iGGA's donor, and DMX's part
carrier (BsmBI) is the step an iGGA chain opens with. In code, `synbio.igga` imports
`synbio.dmx.carrier` and nothing else of DMX's; **DMX imports iGGA nowhere.**

Attribute each requirement to the method that needs it, not to the package the check lives in.
Of the four rules `igga.gate.check_entry_vector` enforces, 1 and 3 are DMX's own — a cargo going
in, and a well being marked — and only 2 and 4 are iGGA's requirements on a DMX plasmid. Rule 3
sits in iGGA's gate because DMX's own types cannot express it, which is a code-placement fact and
not an ownership one. `docs/reference/dmx-vectors.md` is the whole comparison, and
`tests/methods/igga/test_ap1_demo.py` pins the split on every planned page.

## 4. Restraint

Generalizable, lightweight, uncustomized — in that order, and ahead of thorough.

Every gate, lint rule and cap is paid by everyone who works here afterwards. They arrive one at
a time, each reasonable alone, and nothing measures the sum. Before adding one: does it
generalize, what is the total someone must already satisfy, and would a narrower rule do?

**A measurement outranks a hypothesis.** When a rule is shown to fire on correct work, that is
evidence; a defect it might also catch is not. Removing one that misfires is a contribution.

## 5. Where a fact lives

A docstring says what a thing does and what it promises. A comment says why a line is
surprising. Neither is a notebook, and nothing checks either, so the rule is on you. **Do not
record** measurements (true once, on one machine), the environment (hostnames, paths, versions),
implementation detail a reader can see, or history (what a previous version did, which ticket
decided it).

Where a fact has to survive, it has a home that is checked:

| The fact | Where it lives |
| --- | --- |
| What the code does | a test pins it |
| A decision and its trade-off | an ADR |
| Vocabulary | `CONTEXT.md` |
| What is still open | an issue |
| A measurement | nowhere — delete it |

**A DNA sequence carries no licence.** An MTA or UBMTA governs a plasmid, never its bases. Never
weigh one when choosing a sequence, and never hold a sequence outside the package for it.

## The gate

`pixi run check` must be green before you commit: `lint` and `fmt-check` (ruff), `typecheck`
(pyright), `vale` and `markdownlint`, `conformance`, and `test`. It reports **all** failures —
read to the bottom before fixing anything. The docs build is a separate CI step.

Merge through a pull request: CI runs only there, on the merge commit.

## Read next

| When | Read |
| --- | --- |
| Before changing code | `CONTEXT.md`, then any ADR covering the area |
| Finding a module, a command or the layout | `docs/agents/architecture.md` |
| Writing or moving a test, or a green run turning red in CI alone | `docs/agents/testing.md`, then the test-time traps in `docs/agents/architecture.md` |
| Recording vocabulary or a decision | `docs/agents/domain.md` |
| Filing or working an issue | `docs/agents/issue-tracker.md` |
| Labelling someone else's issue | `docs/agents/triage-labels.md` |
| Writing anything | `docs/agents/writing.md` — the caps are lower than you expect, and this file is subject to one |
| Looking for evidence already gathered | `docs/research/index.md` |
| Editing or re-rendering a protocol | the `build-protocol` skill, and `docs/adr/0002-editable-protocols.md` for why one is editable |
