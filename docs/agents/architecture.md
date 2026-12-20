---
search:
  exclude: true
---

# Architecture

Every module of both packages, and where each one's output goes. `AGENTS.md` carries the
boundary rule that decides which package a module belongs to; this page is the inventory it
sends you to.

## The layers

One direction, bottom to top — nothing lower imports anything higher.

| Layer | Modules | What it owns |
| --- | --- | --- |
| model | `sequence`, `checks` | `SequenceRecord`, `Feature`, `Segment`, `Primer`, the coordinate rule; `Check`, its status and the worst-of rule |
| files | `io`, `snapgene`, `edits`, `jsonfile` | reading and writing records; editing spans, and carrying what a record annotates into another one; reading a hand-written JSON file, and refusing what is wrong with it |
| biology | `enzymes`, `sites`, `codons`, `translate`, `barcodes`, `overhangs`, `ligase`, `reaction`, `split` | shipped enzyme data, cut sites, domestication; reverse translation, whole-sequence codon choice, and whether a span reads in frame without a stop; distance-separated barcode sets and how far apart one stands; whether two cut ends anneal, the rules an overhang set is held to, its ligation fidelity, and a ligase profile the user holds; one tube, each molecule's role in it and the enzymes acting; where to cut a cargo too long to synthesise |
| plot | `plot/` | every drawing's one way into liulab-molviz: `converter`, a record and a drawing's options in molviz's format; `drawing`, every call into molviz: a record drawn as a map, and a still drawing a page inlines with the faces it draws in; `cli`, the `plot` verbs |
| primers | `primers/` | `polymerase`: Tm, Ta and its PCR profile; `thresholds` and their wording; `placement`, `evaluation`, `design`; `specificity`, every amplicon a pair makes across one tube of templates; `genome`, which runs `ipcr` |
| verification | `verification/` | holding a clone's sequencing results against its record: `result`, the one type every route hands over; `trace`, a Sanger trace read into one, and its four channels; `align`, one result laid on the record; `judge`, `verify`, a verdict per region and per result, and every disagreement placed, and `regions`, the junctions a plan tagged and the inserts between them; `converter`, a verification in molviz's format, and what it names each result and disagreement; `page`, one clone's verification as a page; `cli`, `sequence-verify` |
| protocol | `protocol/` | `model`, read from and written to JSON, `figures`, a named figure a step shows, `converter`, a figure, gel and plate in molviz's formats, `render`, the HTML page, and `report`, the checks in JSON and HTML |
| bench | `bench/` | what any pipeline shares: `amounts`, `reactions`, `pcr`, `gels`, `validation`, `inactivation`, `phenotype`, `oligos`, `readback`, `steps`; `plates`, the format parameter and the moves between wells; `materials`, a material's own parameters, rules and cautions keyed by catalogue number; `prices`, a price record the user holds and the bill it makes. Three are imported by module, not re-exported: `goldengate`, NEB's enzymes, reaction and cycling; `coverage`, the colonies a library round takes; `pools`, an oligo pool as a vendor takes it |
| pipeline | `cloning/` | `plan`, what every cloning plan writes and how it is judged; `goldengate/`: `design`, `assembly`, `oligos`, `steps`, joined by its own `plan`, its reaction and cycling being `bench/goldengate`'s; `gibson/`: those modules plus `bench`, where `design` chooses each junction's overlap and lays out a stitched part's and a bridging oligo, and `bench` holds each assembly product's own numbers; `restriction/`: the same again, plus `digest`, `amplify`, `ligation` and `verdicts`, where `design` chooses the enzyme pair; `gateway/`: `att`, the site sequences and the arithmetic a junction follows, then `design` for the attB tail and its PCR, `recombination` for one reaction on two records, `checks`, `oligos`, `bench` and `steps` |
| pipeline | `synbio.dmx/` | DMX, standing beside `igga/` and taking any cargo: `method`, the two marking routes, a well's derived address, each route's depth floor and the pass rule; `kit`, the barcode kit a user holds; `carrier`, one part a well in its own plasmid, which ends in no library; `build`, what one run chooses; `steps`; and `plan`, its way in |
| pipeline | `synbio.igga/` | `method`, the one method as code; `project`, what one build chooses; `gate`, which judges a finished design reaction by reaction in the method's own words; then `standard`, `parts`, `cargo`, `vector`, `stages`, `rounds`, `reads`, `bench`, `figures`, and `protocols/`, one module a protocol of the run, ordered by `chain` and joined by `plan` |
| pipeline | `synbio.project/` | the project entry point: `settings`, which resolves the method's dials, the groups the record names carry and the lab's standing stock, and hands each stage a build naming only its own keys; `overview`, the page linking the stage directories; `plan`, its way in |
| command line | `cli`, and each feature's own `cli` | the verbs: each package's root app mounts one sub-app per feature it holds, or the one verb a feature's line is, as `sequence-verify`; `cloning/cli` one per method and the spine they share |

Each pipeline has one way in. `plan_assembly`, `plan_gibson` and `plan_restriction` each write
four files and their maps: the product, the primer sheet, `protocol.json` and the
`protocol.html` rendered from it; `plan_assembly` adds each amplicon, and `plan_gateway` the
entry clone where it planned a BP reaction.
`synbio.igga.plan_igga` reports checks first. A failure stops export there. Otherwise
it writes the synthesis order sheet, the barcode and amino-acid change
tables, a record per round, destination and DMX entry vectors, the product, maps and a
`protocol` folder: the run as a chain of protocols, one page each. Given a part collection it
writes the rounds alone, and neither order sheet nor change table; that is the only shape the
`igga plan` verb takes, and `synbio.synthesis.plan_synthesis` writes the order. `synbio.dmx.plan_dmx` writes
one page with reference details. `synbio.project.plan_project` writes the resolved settings, a directory a stage and one overview linking them; each stage is what that stage's own verb writes. Barcode ligation adds two sheets. The method
is code and one build's choices are a file: `docs/adr/0010-method-in-code.md` draws that
line. A pipeline's protocol is data an agent may edit and render again, never a place to
invent a number the package computes: `build-protocol` says how, `docs/adr/0002-editable-protocols.md` why.
A subpackage re-exports its own way in, for callers outside it. Inside the package, import a
name from the module that owns it; the top-level `__init__.py` re-exports only `__version__`,
and `Check`, `Junction`, `Part` and `Files` each mean different things in different modules.

Package data is in `src/mbio/data/`. Each file is rebuilt by a script in `scripts/` and
sourced in a note under `docs/research/`. Never hand-edit one, and ship nothing whose licence
forbids it — a ligase matrix is read from a copy the user holds. A file a shipped artefact is
built from is an input, not a reference document: it is tracked, converted to a text format, in
`tests/data/`, with its provenance in the research note.

## Layout

```text
src/mbio/          the general package
src/synbio/        the lab's own named methods
tests/             pytest, mirroring src/
docs/              the published site; docs/adr/, docs/agents/ and docs/research/ are agent-facing
skills/            repo-local agent skills
scripts/           the gate runner, and the cheatsheet and package-data builders
reference_docs/    reference material downloaded for a method — papers, manuals; git-ignored
CONTEXT.md         the glossary — the words this repo uses
```

`reference_docs/` is yours to use: download what a method's research needs. Leave it sorted
into subdirectories, each method's with a README listing every file and its source, and no
temporary files. `reference_docs/README.md` says how.

## Toolchain

`pyproject.toml` is the source of truth for all four: read it rather than this list.

- **pixi** only. Never bare pip, uv, or conda. It holds the dependencies, environments and tasks.
- **Python 3.13**, declared by `requires-python` and the pixi pin. Write the version anywhere
  else and `conformance` holds that copy to the floor.
- **hatchling + hatch-vcs**. The version comes from the newest git tag, CalVer `vYYYY.M.PATCH`.
  Never hand-edit a version.
- Platforms `osx-arm64` and `linux-64`. `ipcr` comes from bioconda and is a pixi dependency only.

## Commands

`pixi run --list` is the live list. These are the ones worth knowing by heart:

| What | Command |
| --- | --- |
| the gate | `pixi run check` |
| one test | `pixi run test -- tests/test_sites.py::test_name` |
| the docs | `pixi install -e docs`, then `pixi run docs-build` |
| a plan, any of the four cloning methods | `pixi run mbio cloning METHOD plan VECTOR INSERT --out DIR` |
| a clone's sequencing checked | `pixi run mbio sequence-verify PRODUCT RESULT...` |
| a read-back plan | `pixi run synbio dmx plan BUILD --out DIR` |
| a library from parts in hand | `pixi run synbio igga plan BUILD --out DIR --collection PARTS` |
| a fragment-synthesis order | `pixi run synbio synthesis plan BUILD --out DIR` |
| a whole project | `pixi run synbio project plan PROTEINS --out DIR` |
| the skills | `python skills/install.py --target all`, and `--check` |

## Test-time traps

Four things about how the suite runs, each of which has cost someone a green run:

- **`--doctest-modules` runs every `Examples` block in `src/` as a test.** An example that
  downloads, shells out or reads a large file wants `# doctest: +SKIP` on each such line.
- **`filterwarnings = ["error"]`.** Each tolerated warning gets a targeted entry in
  `pyproject.toml` with a comment saying why. Never a blanket ignore.
- **`src/` is collected**, so every module is imported at test time: keep a heavy import inside
  the function that needs it.
- **A substring of `--help` output is not a substring of the help.** Typer prints it through
  rich, which styles an option's first dash on its own, in CI but not under `ssh`. Reproduce CI
  with `FORCE_COLOR=1`, and strip the styling before you assert.
