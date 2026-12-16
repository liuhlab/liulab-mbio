---
search:
  exclude: true
---

# The DMX entry vector carries iGGA's external stuffers, and a part is synthesised without them

Two PmeI sites go into DMX0001, outboard of the BsaI pair it already carries. That is the whole
change to the vector. A loaded entry vector is then an iGGA donor, so a part is ordered as
`AGGA`-coding-stuffer-barcode-`TTCC` and the 58 bases of external stuffer are never synthesised.

## Why

DMX is synthesis and validation. A cargo enters by BsmBI, those sites leave with ccdB, and the
validated clone stays put. An iGGA part is a cargo like any other, so the donor iGGA wants is what
DMX already hands back — if it spells the stuffers.

DMX0001 is already `BsaI-AGGA-BsmBI-…ccdB…-BsmBI-TTCC-BsaI`. Both pairs cut at the same two
positions and give up the same 430 bp piece, so the nesting is the vector's own design: BsmBI is
spent on entry, BsaI survives it. Adding the blunt pair outboard completes the external stuffer the
part no longer carries.

## Where the 5' site goes

Upstream of the RBS, in the 14-base spacer below the lac operator — not immediately before the start
codon, where the earlier rebuild put it.

| Placement | RBS to start | New enzyme sites |
| --- | --- | --- |
| Before the start codon | 7 to 15 bases | none |
| Upstream of the RBS | unchanged | none |

The cassette's ATG is in frame with ccdB 126 bases downstream and ccdB has no RBS of its own, so
that spacing bears on how hard the counter-selection bites. The earlier rebuild deleted ccdB and so
never faced it.

## Considered options

- **Keep the stuffers on the block.** Orders 58 bases a part that the vector spells, and leaves
  BsaI in synthesised DNA.
- **A separate stuffer-supplying backbone.** A third record to build and keep in step, for bases
  DMX0001 can hold.
- **Replace ccdB with the internal stuffer**, as the earlier rebuild did. That makes a destination,
  not a donor: it admits no generic cargo, its BsmBI pair having left with ccdB.

## What this does not change

No domestication and no marker swap. The donor is only ever cut by BsaI and PmeI; its BbsI sites sit
far down the backbone, its one SrfI site leaves with ccdB, and AmpR against the destination's KanR
keeps an escaped donor off the plate.

## Consequences

Donor and destination stop sharing a word and a record. `plan.py` set the donor backbones to the
destination outright — defensible while one overhang meant one backbone served both, and now a donor
read as a destination. The glossary retires **block vector** for **DMX entry vector** and
**destination vector**.

iGGA's lack of counter-selection stops being an open question. The blunt enzymes are the selection:
PmeI shreds the donor backbone and re-cuts it if it re-ligates, SrfI does the same to the excised
stuffer core, and the 60 °C soak digests destination that never opened. Only the released part and
the opened destination end in `AGGA` and `TTCC`, so the only circle they form is the product.

Recoding every cargo against BsaI stays mandatory: moving the stuffers changes where a releasing
site is synthesised, never what the enzyme cuts.
