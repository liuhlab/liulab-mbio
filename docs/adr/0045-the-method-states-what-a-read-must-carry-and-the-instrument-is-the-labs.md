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

**No library prep is named for any amplicon read, and that stands as a shared `mbio` hole,
`SEQ1`.** Which prep a lab runs follows from the sequencer it owns, and no method sees it. The
hole is `lab`, as `PLT1` and `H31` are, and
`docs/adr/0017-a-plan-finishes-with-its-unfillable-holes.md` is the pattern.

## Amendment: DMX follows the same rule, and `SEQ1` replaces `H35`

DMX's barcode-ligation route had hard-coded ONT's `SQK-LSK114` kit, its 200 fmol input and
`FLO-MIN114`, while its sibling index-PCR route named no prep at all — an artefact of when each
route was written, not a difference in the literature, where both papers ran `SQK-LSK114`
without restating end prep or adapter ligation. Both DMX routes now end on `_sequencing_step`
and carry `mbio.bench.steps.library_prep` (`SEQ1`), which also replaces iGGA's `H35` (retired).
Standalone DMX has no design lengths, so its equipment row stays `"A sequencer, and a
demultiplexer that can check an address"`.

## Considered options

- **Name the prep: tailed primers, or a kit.** Both follow from the instrument, so both need the
  constant this decision refuses. The repository has refused an unsourced bench number before
  (#267, #295, #299, #305), most recently in ADR 0044.
- **Keep `SQK-LSK114` on DMX barcode ligation, or add it to both DMX routes.** Keeps a vendor
  kit on one route without its end-prep steps, or extends that lock-in across DMX.
- **Document the nanopore departure rather than strike it.** There is no departure once the
  method names no instrument. The line goes.
- **Rename `Platform` rather than delete it.** Its only two readers are the two renderings this
  decision removes, and `amplicon_length` carries the fact already.

## Consequences

Every protocol that sequences library or read-back amplicons ends with `SEQ1` open, so its holes
check reads `no verdict` rather than `pass`. The AP-1 library and read-back examples ship that
way, and their pinned counts move.

`ReadPair` no longer says what it is on its own: a reader goes to `amplicon_length`. The primer
sheet loses its `platform` column. One shared `mbio` hole serves every method.
