# Projects

A project is protocols run in order, each handed what the ones before it produced. It is built
on the methods this site already describes. One file goes in and the bench pages come out: a
folder of them for a library built in rounds, one page where the whole run is a single
procedure. The molecules, the enzymes and the order are fixed in code; the file holds only what
this run chooses.

A library run has more than one way in, because people arrive at it holding different things.
[Where to start](starting-points.md) maps each starting point to its verb, and says what to run
now if you used to run the old all-in-one command.

[A real order, end to end](order-chain.md) follows this lab's own pilot order through every
stage, and names the entry point here that each stage calls. That order is a guide and not a
third project: it lives in a repository of its own, and no command on this site writes it.

## What earns a page

A project earns a page when it has a pipeline entry that writes files someone takes to the
bench. Nothing else belongs here. A technique with no entry of its own belongs under
[Methods](../methods/index.md), and a run with no files to hand over is a lab notebook entry.
So this section holds two project pages and the two guides above, and it will not grow quietly.

## The two

| Project | What it is for | What runs it |
| --- | --- | --- |
| [iGGA](igga.md) | joining lists of proteins into every combination, as one plasmid library, each part barcoded so sequencing says what a member carries | `pixi run synbio project plan PROTEINS --out DIR` |
| [DMX](dmx.md) | reading a plate of picked wells back, so every well is named rather than assumed | `pixi run synbio dmx plan BUILD --out DIR` |

Both run under `synbio`, which comes with the same install as `mbio`. Each page runs its own
worked example and links every file that run wrote.
