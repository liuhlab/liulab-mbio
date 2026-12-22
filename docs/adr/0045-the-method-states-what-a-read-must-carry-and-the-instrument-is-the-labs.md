---
search:
  exclude: true
---

# The method states what a read must carry, and the instrument is the lab's

`synbio.igga.reads` designs three read pairs and gives each a `Platform` of `long read` or
`short read`. The field's own docstring calls it a requirement — what the read has to carry in
one molecule — but the protocol writer renders it as a purchase: an equipment row reading
`Short-read sequencer`, and an instruction ending `as a short read`.

That claim is not the method's to make, and the repository already disagrees with itself about
it. `docs/research/synthesis-and-assembly.md` records as an undocumented departure that both
library reads move to nanopore, "the reason is equipment, not biology", while the emitted
equipment list asks for a short-read sequencer. A nanopore reads the 134 bp representation
amplicon.

## Decision

**The method states what each read must carry and names no instrument.** `Platform` is deleted.
The equipment list names the span instead — a sequencer that reads a 1,197 bp amplicon in one
read — which is a requirement a reader checks their own machine against.

**No library prep is named for any designed read, and that stands as a hole.** Which prep a lab
runs follows from the sequencer it owns, and the method cannot see it. The hole is `lab`, as
`PLT1` and `H31` are, and `docs/adr/0017-a-plan-finishes-with-its-unfillable-holes.md` is the
pattern.

The hole covers all three reads. The one prep this repository names, the ONT kit on DMX's
barcode-ligation route, belongs to that route and not to these reads.

## Considered options

- **Name the prep: tailed primers, or a kit.** Both follow from the instrument, so both need the
  constant this decision refuses. The repository has refused an unsourced bench number before
  (#267, #295, #299, #305), most recently in ADR 0044.
- **Document the nanopore departure rather than strike it.** There is no departure once the
  method names no instrument. The line goes.
- **Put the hole in `mbio`, covering DMX's index-PCR route too.** The sentence reads the same for
  both, but no `mbio` module owns a designed read, and taking DMX in would make its hard-coded
  kit this decision's business. Filed apart instead.
- **Rename `Platform` rather than delete it.** Its only two readers are the two renderings this
  decision removes, and `amplicon_length` carries the fact already.

## Consequences

Every protocol that designs library reads ends with one more hole open, so its holes check reads
`no verdict` rather than `pass`. The AP-1 example ships that way, and its pinned counts move.

`ReadPair` no longer says what it is on its own: a reader goes to `amplicon_length`. The primer
sheet loses its `platform` column.

Two methods carry near-identical prep holes until someone reconciles them.
