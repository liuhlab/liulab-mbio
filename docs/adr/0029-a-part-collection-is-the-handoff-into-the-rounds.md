---
search:
  exclude: true
---

# A part collection is the handoff into the rounds, and carries only the parts

A lab whose parts came from anywhere plans the iterative assembly and the final transfer from
one JSON file. `synbio.igga.collection.PartCollection` holds, per part, its name, the position
group it fills, the block as synthesised, its barcode, where its own coding bases lie in that
block, and what the product reads there. The file names no other file, so it is read from
wherever it sits and never from the directory a synthesis order was exported into.

## What it does not carry, and why

Three things cross from design into assembly. The collection carries none of them.

| Crossing | Where it comes from instead |
| --- | --- |
| The **DMX entry vector**, which `_donors` loads each part into so a round has something to cut | the build names it, as the plasmid stock it is |
| The **working vector**, whose cargo enzyme is reserved before any block is designed | the build names it, and the gate judges the supplied blocks against it |
| The **overhang standard** | the method, for the entry overhang and the cloning scar; the rest is not re-derived |

A vector is stock, and holding parts says nothing about which backbone this library ends in.
Putting either in the collection would make one file the handoff **and** the build.

The standard is the real trade-off. One entry overhang serves every position
([ADR 0024](0024-one-entry-overhang-every-position.md)) and the cloning scar is the method's, so
`PartCollection.standard` spells both from the scheme alone. What the standard charged the
proteins — the amino acids a junction moved, wild type beside synthesised — is read off the
proteins the synthesis side started from, and a collection from any source has neither those
proteins nor that bookkeeping. **So a supplied plan reports no amino-acid change and writes no
change table.** It also writes no order sheet and bills no block: the DNA exists, and a bill is
what this run spends. `igga.chain.ordered` drops the ordering and the cargo protocols, and the
plate of parts becomes one more thing the bench holds before the first round.

## The reservation is checked, not recorded

Blocks designed without the working vector's cargo enzyme reserved would disagree with blocks
designed with it. The collection records no reservation. `gate.check_cargo` already holds every
released cargo against `build.reserved_enzymes`, so a collection designed under a weaker
reservation **fails `cargo sites`** on the build that names the vector. A recorded reservation
would add a second rule saying what that check already says.

## Considered options

- **Carry the standard, the vectors and the reservations.** The collection then reproduces every
  page byte for byte, and it is a build in all but name: two files that must agree, and no lab
  with parts from a vendor can write one.
- **Re-derive the standard from the parts' proteins.** `Part.protein` is what the product reads
  at that part, junctions included — not the protein it was. Costing a standard against it would
  report changes against the synthesised sequence, which is zero by construction.
- **Export it as a sheet beside `parts.tsv`.** Five fields fit a row; the coding span and the
  protein do not, and a sheet invites reading the directory around it.

## Consequences

A build planned with a collection still names the parts FASTA, the host and the two pool dials
it no longer reads. Re-cutting which keys a build requires belongs to the command migration, not
here. A build that names `primers`, `carrier`, `validate_from` or `routes` beside a collection is
refused: those make fragments, and this plan makes none.
