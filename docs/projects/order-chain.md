# A real order, end to end

Each project page plans one run. This lab's pilot order is the only place where every stage runs
as one chain, from a list of proteins to the files a supplier is sent. That order lives in a
repository of its own, beside this one. Nothing here points at it and no command here writes it,
so this page says what it does, and which entry point in this package each of its stages calls.

Read it for either of two reasons. You want to see the hand-offs between fragment assembly, DMX
validation and iGGA in a build somebody spends money on. Or you are about to keep an order of
your own, and want the rules that keep one honest.

## It runs one layer below the commands

The order is a script. It calls `synbio.igga.plan_igga` once, with no part collection, and that
one call designs the parts, orders them, reads them back and builds the library.

No command does that. `synbio igga plan` needs `--collection` now, and plans the downstream half
alone. [Where to start](starting-points.md) says which verb writes what. So the order is not what
the commands on this site produce. It sits one layer below them, on a call the four verbs no
longer offer.

The design is the same design. The enzymes, the overhangs, the barcodes and the splits are this
package's, and only the way in differs.

## The chain, stage by stage

| Stage | What it leaves | What it calls here |
| --- | --- | --- |
| Read this package | nothing | `git`, on a checkout of this repository. It refuses a tree with uncommitted work, and refuses an input that has fallen behind the worked example |
| Plan the library | the whole plan, in a staging folder deleted at the end | `synbio.igga.plan_igga`, once. It prints the gate's verdict |
| The entry vector | the region to order as one fragment, and the plasmid it belongs in | `mbio.io.read_record`, and this package's own GenBank writer, so each record keeps its features and colours |
| The barcode kit | one annotated record per well barcode | `synbio.dmx.kit.read_kit` |
| The parts | each block, its barcode, the residues the standard moved, and the block sitting in its entry vector | `synbio.igga.vector.loaded_donor` |
| The synthesis pieces | the oligo pool, and a few oligos written out with every stretch labelled | `synbio.igga.cargo.ORTHOGONAL_SPLIT` and `PRIMER_LENGTH`, laid out on `mbio.bench.pools` |
| The primers | one sheet per role | `synbio.dmx.kit.DMX0` and `DMX7`, re-derived on every run and refused if they disagree with the kit |
| The bench pages | one page a stage, with the reagents, the maps and the way in | the protocol folder `plan_igga` writes |
| The simulated records | what each round is predicted to make | the records that plan carries |
| The order folder | the files to send, gathered by supplier | nothing. Every file in it is a copy |
| The provenance file | the commit it read, every input, and every file the run wrote | nothing |

That third column is the trace, and it reads both ways. Improve a split, a barcode rule or a
primer here, and the stage that names it is the stage the order gains it at. Start from a file in
the order instead, and the same column says which code wrote it.

## The two hand-offs, in one build

Three stages run in order. **Fragment assembly** loads one design into a DMX entry plasmid. **DMX
validation** reads a sample of each picked clone back, well by well. **iGGA** joins the parts from
the original cultures into the library. The order's bench pages follow that order, one page a
sitting.

Two things pass between them, and each travels one way.

The first is a loaded entry plasmid. The part stage writes one per part, and that plasmid is what
a round frees the part from. What DMX validation calls a checked well is what iGGA calls a donor.

The second is the carrier, the plasmid one part waits in until a round wants it. The carrier
belongs to DMX, which seats each part in one on the entry enzyme. Preparing it is the protocol an
iGGA chain opens with, so the rounds start from a step DMX owns.

Neither hand-off runs backwards. iGGA reads what DMX validation produced, and nothing in DMX
validation reads iGGA. [The vectors built from DMX0001](../reference/dmx-vectors.md) says which
requirement belongs to which method, and why one plasmid has to satisfy both.

## What keeps it reproducible

Three rules, each one checked on every run rather than trusted.

- The builder refuses to run against a checkout with uncommitted work. The commit it records
  therefore describes the bases it wrote.
- Seven of its inputs are copies of files in the worked AP-1 example. The builder reads each one
  out of this repository at the recorded commit and refuses if any copy has fallen behind. Its
  other inputs are the pilot's own and track nothing here.
- A second script reads only what the run wrote. It re-derives each property from the sequences,
  shares no code with the builder beyond this package, and fails where a file the manifest names
  has gone missing or changed. That is what catches a file left over from an earlier run before
  anyone orders it.
- A file the manifest does not name is reported, not refused. Somebody's draft, a vendor quote or
  a note may sit beside a built order, and refusing one only teaches people to keep their work
  where the check cannot see it.

The gathered order folder is copies and nothing else. Correct a file where it was derived and
build again. A file edited in place there would be overwritten on the next run, and would
disagree with its own recorded hash until then.

## Why this page carries no numbers

You will find no part count here, no library size, no oligo length and no price. The order sits
outside this repository, so no check in `pixi run check` can read it, and a number copied onto
this page would go stale the first time the order is rebuilt with nothing to notice. The order's
provenance file holds the run's numbers, hashed as that run wrote them. Read them there.

Prices need the same care. The order carries list prices read on particular days, and says to
read every row again on the day you order. A list price is a reference, never what an order costs.

## Keep your own order in its own repository

An order is one lab's: its prices, its vendors, its proteins and what sits on its shelf. This
package ships the method and one worked example, and neither should carry what a single lab buys.
So keep yours beside the package rather than inside it, and give it these properties.

1. One script writes all of it, from inputs it never rewrites.
2. The script records the package commit it read, and refuses to run against uncommitted work.
3. Every input copied from the worked example is tracked back to it, and a stale copy stops the
   build before any design is made.
4. A second script checks the result from the sequences alone, and fails where anything the run
   wrote has gone missing or changed.
5. What you send a supplier is a folder of copies, gathered by supplier, so nothing has to be
   hunted for.

Start from [where to start](starting-points.md) and run the verbs. The AP-1 run on the
[iGGA](igga.md) page is this method at a size you can read in an afternoon, and every file it
wrote is published here. Copy those files to begin, then replace every price and every measured
number with your own.
