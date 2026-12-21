---
name: protein-assembly
description: >-
  Build a barcoded combinatorial library from lists of protein or DNA sequences by iterative
  Golden Gate with `synbio`: design every part's synthesis block, choose the overhang
  standard that costs the proteins fewest amino acids, draw a barcode for each part, accept or
  retrofit the destination vector, simulate every round, size each round's colonies for the
  completeness asked for, and write an interactive HTML bench protocol covering all the rounds. Use
  when someone wants every combination of two or more lists of protein domains as a real plasmid
  library, a combinatorial or multiplexed assembly in rounds, a synthesis order sheet for a
  domain library, or asks how many colonies a library round needs.
---

# Protein library assembly

Never invent a block, a barcode, an overhang, an amount or a colony count: `synbio.igga` works
each one out and checks it, and nothing checks a number you made up.

## Run it

```bash
pixi run synbio project plan parts.fasta --out ap1/ --settings overrides.json
```

That is the whole run from the proteins alone. Ask for no dial the method sets: the record names
carry the positions, and `vector`, `entry-vector`, `working-vector`, `carrier` and `primers` are
read under those names from the folder the proteins sit in. `--settings` states only what the lab
measured and no method value covers — `primer_plates`, `bands`, `linkage_fidelity`,
`final_assembly` — plus `name`. Copy
[the AP-1 run](../../docs/examples/ap1-library/overrides.json); `settings.json` says where every
value came from.

It writes `synthesis/` and `igga/`, each readable on its own. The first runs
**Fragment assembly**, putting one design in each DMX entry vector, then optional
**DMX validation**, testing a sample of each picked culture; the second runs **iGGA**, which
uses the original passing cultures to build the library. `synthesis/parts.json` is the **part
collection** that passes between them.

Either half runs alone, from a build file naming `positions`, `host`, `oligo_length`,
`batch_size`, `completeness`, `parts`, `vector`, `entry_vector` and the optional keys above.
`synbio synthesis plan BUILD --out DIR` orders the fragments, `--validate` reads them back;
`synbio igga plan BUILD --out DIR --collection parts.json` joins parts already made, designs
nothing, and refuses a run naming no collection.

The entry vector is a shape and not one molecule: ask the user which one their lab holds, on any
marker. The method owns the region around its cut sites and nothing else, not the marker and not
a base of the backbone — `docs/adr/0026-the-dmx-entry-vector-is-a-specification.md` holds the
four principles. A lab holding none orders
[the default region](../../docs/examples/ap1-library/entry-region.gb), 653 bases, and puts it in
a backbone.

The method's own overhangs, enzymes and stuffers are code and not build keys
(`docs/adr/0010-method-in-code.md`): never ask the user for them.

`parts.fasta` holds every part list in one file, each record's name saying which position it
fills — `N_ATF2`, `bZIP_JUN`, `C_VP64`.

`reserved_extra` names any further enzyme a step outside the rounds cuts the cargo with. The
**carrier** is not one: its enzyme is the method's own and already reserved, so do not ask about
it. What is open is a last transfer into a working vector the user chose. `reserved_extra`
**adds** to the method's own list, and every block is held clear of the union — ask only about
that transfer, and leave the key out where nothing cuts there.

Files land under a folder a stage, and `docs/reference/cli.md` lists each one. Each stage's
`protocol/project.json` is the draft behind its pages, yours to edit through `build-protocol`.
`pool.tsv` and `pool-primers.tsv` appear only where a primer set is named, and the blocks are
then not ordered. The same inputs write the same bytes.

## Price, and the figures

`--prices prices.csv` costs the bill from a price record the user holds; the package ships none,
and an unpriced row carries a hole rather than a guess. Ask for their record, never for a
number; without it the quantities still compute.

Draw each record the run wrote with `plot-map`. The gel and the plate layout are in the pages.

## What the counts change

- **One round a position.** Each round appends one part list to every member at once, so three
  lists of 24 are three rounds and 13,824 constructs, not 13,824 syntheses.
- **The primer-plate amounts are the user's.** `primer_plates` takes `nanomoles` and
  `stock_um`; nothing publishes them, so ask. Left out, the primers are ordered with the pool
  and no plate protocol is written. Not what a well holds: that follows the reactions it feeds.
- **Constructs multiply, and so does the colony count.** `completeness` has no default: ask the
  user what chance of missing a member they accept. Every round is sized separately — one short
  of its floor loses members no later round puts back.
- **The overhang standard is charged to the proteins.** One standard serves the whole library, so
  a junction forces terminal residues on every member either side. Show the user `changes.tsv`
  before they order.
- **More positions means more overhangs from one set**, so a long build is likelier to refuse.

## What each vector has to be

- **Every position enters on one overhang, `AGGA`**, the method's own. Order is set by which part
  list a round takes, not at synthesis, and
  `docs/adr/0024-one-entry-overhang-every-position.md` records what that costs in protein.
- **A vector already carrying an internal stuffer keeps the stuffer it has**, respelt to `AGGA`
  where it spells another overhang, and checked again.
- **A vector carrying none is retrofitted** at the `--site` you name. `plan.destination.edit` says
  what the insertion changed; report it as an edit rather than handing over a new file silently.
- **The entry vector is judged, never retrofitted.** A cassette cannot be put into an arbitrary
  backbone and make one, so the plan reads its shape and reports what fails. A build naming one no
  cargo can enter still plans every round, with `entry cassette` failed.

## From Python

```python
from synbio.project import plan_project

plan = plan_project("parts.fasta", settings="overrides.json")
plan.status  # "pass", "warn" or "fail" over both stages
plan.write("ap1/")
```

`plan.library` is the rounds, `plan.synthesis` the order, `plan.settings.origins` where each
setting came from. On the library, `rounds` is each round's simulated product and its verdicts,
and `standard.changes`, `parts`, `coverage` and `bench` the amino acids moved, the blocks, the
colonies and the tube.

## Before you hand it over

Read each stage's `checks.html` or `checks.json` first, or `overview.html`, which carries the
worse verdict. If a check fails, report the failure and the paths to both reports. Stop there.
Never present an earlier order as this run's output. For each `NOT EVALUATED` result, give the
reason the report lists.

Open each stage's `protocol/index.html` and read the pages back, as `build-protocol` asks. Then tell the user
what the design chose and what it cost: the amino acids changed, the construct count, the colonies
each round needs, whether their vector was retrofitted, and what the gate said about their entry
vector. Name every check that warned.

## When it refuses

It raises rather than guessing, and the message names the cause:

- **A record's name says no position, or says two.** Rename it, or pass `--pattern`.
- **No overhang standard fits.** Every candidate was refused at some junction; fewer positions
  is the fix.
- **A part spells a site no synonymous change can remove.** The part would cut itself; changing
  the protein is the user's call.
- **A part list is larger than its barcodes allow.** A longer barcode, or a dial turned off —
  `barcode-design` owns that call.
- **The vector reads an enzyme site outside its stuffer.** A round would cut the backbone.
- **The entry vector releases nothing.** Without the releasing pair there is no span to load a part
  into. Other entry vector faults can leave a finished plan with a failed check. A failed
  check blocks order export.

## The neighbouring skills

`barcode-design` owns barcode rules, `codon-optimize` one coding sequence for a host, and
`primer-design` every primer question this plan does not already answer — it designs the two
library read pairs itself. `build-protocol` owns the pages: a step this plan did not anticipate
is an edit to that stage's `protocol/project.json`, rendered again. A change to what the plan
computes — the vector, the host or the completeness — goes back through `project plan`.
