---
search:
  exclude: true
---

# A barcode is judged in the molecule it sits in, on whichever side something joins it

`BarcodeRules` takes `flank`, what the barcode is joined to on its 5' side and on its 3' side,
either of which may be none. The site rule and the homopolymer cap read that pair, so
`design_barcodes` **rejects** a candidate the junction spoils instead of handing it back. `scar`
is unchanged and still reads the cloning scar on both sides, which is the barcode-block layout.

## The junction is checked in the draw, not left to the caller

A barcode is only ever read joined to something. The block layout was the only join the rules
could express, so a mark sitting against an index primer's annealing region was drawn under
`scar=""` and its one junction went unseen. Measured over 1,920 marks this package drew itself,
three spelled an enzyme site once joined, about 1 in 640, and 3 of 20 sets carried one — a mark
the chain that reads it cuts, a well that cannot be assigned, and nothing downstream saying why.

**That is not a new cap on correct work.** It is the existing site rule reading one side of the
molecule, and the rate is measured rather than supposed. Leaving the junction to a post-draw
check keeps `mbio.barcodes` as it is and puts reject-and-redraw — which `design_barcodes` already
does — in every caller. The first caller forgot it, and the forgetting is what was measured.

## It belongs to `mbio`, and it is not a scar

Any method can join a barcode to fixed bases on one side: an adapter, a constant region, a
primer's annealing region. Nothing in the pair encodes one method's choices, so it is mbio's,
beside the rule it mends.

A flank is nonetheless a different animal from a cloning scar, and `CONTEXT.md` keeps them
apart: no ligation leaves it, it is not repeated, and no construct reads codons through it. So a
flank is given with no scar and with `phase=None`, both refused where they are written. The stop
rule therefore does not cross a flank's junction; nothing has measured one that should.

A site lying wholly inside a flank is **passed over**. A flank is a stretch of someone else's
molecule, tens of bases long, and a site it carries alone is one no barcode put there and none
can take away. Reporting it would refuse every candidate — a rule firing on correct work.

## Considered options

- **A post-draw check and documentation only.** Above: the obligation lands on each caller.
- **`scar` as a pair.** One parameter, but it would file an annealing region under a word
  `CONTEXT.md` defines as the bases a ligation leaves, and the frame invariants it carries are
  the block's.
- **A `--flank` option on `mbio barcodes`.** Deferred, not refused. It excludes `--scar`, so the
  one CLI run that exercises every option's wiring would become two, and no CLI caller is
  measured. Add it with the first one.

## Consequences

`flank` defaults to `None`, which reads as the scar on both sides, so every existing call draws
the set it drew before. The skill asks what the barcode is joined to before it accepts
`scar=""`. Three marks are pinned as a regression, and a 96-mark draw given the reverse
annealing region now returns none of them.
