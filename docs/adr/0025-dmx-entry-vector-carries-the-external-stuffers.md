---
search:
  exclude: true
---

# The DMX entry vector carries iGGA's external stuffers, and a part is synthesised without them

DMX0001's cassette gains two PmeI sites, outboard of the BsaI pair it already carries. That is the
whole change, and the lab orders the vector rather than editing the parent. A loaded entry vector is
then an iGGA donor, so a part is ordered as `AGGA`-coding-stuffer-barcode-`TTCC`. The vector spells
25 bases of each 29-base external stuffer, so every row of the order sheet drops 50 bases.

## Why

DMX is synthesis and validation: a cargo enters by BsmBI, those sites leave with ccdB, and the
validated clone stays put. An iGGA part is a cargo like any other, so the donor iGGA wants is what
DMX hands back — if it spells the stuffers.

DMX0001 is already `BsaI-AGGA-BsmBI-…ccdB…-BsmBI-TTCC-BsaI`. Both pairs cut at the same two
positions, so the nesting is the vector's own design: BsmBI is spent on entry, BsaI survives it.
Adding the blunt pair outboard completes the external stuffer the part no longer carries.

## Where the 5' site goes

Upstream of the RBS, in the 14-base spacer below the lac operator — not before the start codon,
where the earlier rebuild put it.

| Placement | RBS to start | New enzyme sites |
| --- | --- | --- |
| Before the start codon | 7 to 15 bases | none |
| Upstream of the RBS | unchanged | none |

The cassette's ATG is in frame with ccdB 126 bases downstream and ccdB has no RBS of its own, so
that spacing bears on how hard the counter-selection bites. The earlier rebuild deleted ccdB and so
never faced it.

## Considered options

- **Keep the stuffers on the block.** Orders 50 bases a part that the vector spells, and leaves
  BsaI in synthesised DNA.
- **A separate stuffer-supplying backbone.** A third record to keep in step, for bases DMX0001 can
  hold.
- **Replace ccdB with the internal stuffer**, as the earlier rebuild did. That makes a destination,
  not a donor: it admits no generic cargo, its BsmBI pair having left with ccdB.

The vector is a shape and not one molecule:
`docs/adr/0026-the-dmx-entry-vector-is-a-specification.md` records the principles any plasmid
serving as one must satisfy.

## What this does not change

The iGGA donor digest uses BsaI and PmeI; the parent's one SrfI site leaves with ccdB. The DMX
stock has a separate BbsI-free requirement for downstream Golden Gate compatibility (ADR 0026).
Nothing rests on a marker either: donor and
destination both carry KanR, and what keeps a non-product off the plate is the selection below, not
a resistance gene.

## Consequences

Donor and destination stop sharing a word and a record. `plan.py` set the donor backbones to the
destination outright — defensible while one overhang meant one backbone served both, and now a donor
read as a destination. The glossary retires **block vector** for the two names.

iGGA's lack of counter-selection stops being an open question. The blunt enzymes are the selection:
PmeI shreds the donor backbone and re-cuts it if it re-ligates, SrfI does the same to the excised
stuffer core. A round runs no soak, and the destination that never opened is cut by the chopper
already in its digest rather than by anything aimed at it:
`docs/research/dmx-destination.md` §6. Only the released part and
the opened destination end in `AGGA` and `TTCC`, so the only circle they form is the product.

Recoding every cargo against BsaI stays mandatory: moving the stuffers changes where a releasing
site is synthesised, never what the enzyme cuts.
