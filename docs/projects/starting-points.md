# Where to start

Four starting points, four verbs. Pick by what you hold today, not by what the run ends with.

| What you hold | What to run | What comes out |
| --- | --- | --- |
| proteins, grouped by position, and nothing else | `synbio project plan PROTEINS.fasta --out DIR` | the whole run: the settings it resolved, a folder per stage, and one overview linking them |
| proteins, and you want the fragments only | `synbio synthesis plan BUILD --out DIR` | the blocks to order and the clone each one makes. `--validate` reads them back as well |
| designs you already hold, to read back | `synbio dmx plan BUILD --out DIR` | one page that marks, sequences and calls every well, from a list of names and piece counts |
| parts already made, whoever made them | `synbio igga plan BUILD --out DIR --collection parts.json` | the rounds and the final transfer. No order of any kind |

Every verb writes a check report, and a failed check blocks the order and leaves the report in
place. [The command line](../reference/cli.md) lists each verb's options.

## The two halves of a library

A library run has an upstream half and a downstream half, and either can be run alone.

Upstream is **fragment synthesis**: design each part, order it, grow one clone of it, and read
that clone back. Downstream is **iGGA**: join those parts round by round and move the finished
library into a working vector.

What travels between them is a **part collection**, a single `parts.json`. It holds each part's
name, its group, its bases and its barcode, and it names no other file at all. So the two halves
need not run on the same day, on the same machine or by the same person.

`synbio synthesis igga-plan BUILD --out DIR` is `synthesis plan` with that file written beside
the order. Hand the file on, and `synbio igga plan BUILD --out DIR --collection parts.json`
plans the same rounds the whole project would have planned. Running the project is the two
verbs in one step, under settings it resolved for you.

## If you ran the old command

The all-in-one `igga plan` used to design the parts, order them, read them back and build the
library, all from one build file. It now does the downstream half alone, and it needs
`--collection`. Typed without one it plans nothing and names the verb you want.

| What you used it for | What to run now |
| --- | --- |
| the whole run, from proteins | `synbio project plan PROTEINS.fasta --out DIR`. Drop the build file: the record names carry the groups, the method sets the dials, and the lab's own records are read from the folder the proteins sit in. State what you mean to change in a settings file |
| the order sheet and the oligo pool | `synbio synthesis plan BUILD --out DIR`. The same build file, and the same blocks |
| reading each design back before the rounds | `synbio synthesis plan BUILD --out DIR --validate`, or `synbio dmx plan` on its own for designs you already hold |
| the rounds and the final transfer | `synbio synthesis igga-plan BUILD --out DIR` once, then `synbio igga plan BUILD --out DIR --collection DIR/parts.json` |

Your old build file still works at `synthesis plan` unchanged. The build the rounds read is a
narrower one: no primer set, carrier, read-back floor or route, because those are the other
half's, and naming one is refused. `project plan` writes both, one per stage, and says in
`settings.json` where every value came from.

Two things do not change. The design is the same design: both halves reserve the same enzymes
and draw every barcode from the same seed, so one build orders the same DNA whichever verb you
type. And no command brings the old behaviour back. There is no flag for it, and `igga plan`
without `--collection` plans nothing at all.

One thing does stay, out of reach of the command line. `plan_igga`, the Python function the verb
calls, still does the whole old job when it is called with no part collection: it designs the
parts from proteins, orders them and builds the library. It stays because the published example's
tests and the lab's pilot order still call it. Nothing you can type reaches it, and new work
belongs at one of the four verbs above.
