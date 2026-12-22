---
search:
  exclude: true
---

# Filler compensates a GC-rich cargo

`mbio.bench.pools.pad_bases` drew filler blind to the cargo beside it, up to 193 of an AP-1
oligo's 350 bases. It is the one stretch nobody designed, and the only one still free once the
codon table and the split are held. Twenty of the 131 oligos sat over the 65% ceiling.

## Decision

**Draw the filler at the composition that brings the whole oligo to `GC_CEILING`, clamped
twice: never under `mbio.sites.SPACER_GC_FLOOR`, and never over `UNBIASED_GC`, which is what a
draw preferring no base spells.** Filler then cools a rich molecule and never enriches a
balanced one. The caller that holds the cargo computes the aim; `pad_bases` takes a composition
and screens, caps and seeds the draw as before. Both figures are read from where they already
live, so neither is restated here and both move with their source.

Measured on AP-1: 20 oligos over the ceiling fall to **6**, the pool spanning 51.1% to 68.0%
where it spanned 49.7% to 72.9%. Two of the six carry pads of 6 and 12 bases, too few at any
composition; the other four reach the floor first.

## Why this is not the band #717 refused

`docs/adr/0042-filler-is-screened-for-what-cuts-it.md` refused a fixed 25-75% band on the
filler, and that refusal stands. A band is read against the filler alone, so it binds where a
uniform draw never goes and is never reached on the long pads that could move the molecule. An
aim computed from the cargo is reachable by construction, being derived from the bases it has
to offset, and it bites hardest where the molecule is richest.

## The floor is a precedent, not a source

`sites` spells 25% for a primer-tail spacer, a rule about a tail a vendor will synthesise.
Nothing sources a low-end composition for filler.

The one low-end figure the repo does source, Aird et al. 2011's tenfold depletion under 12%
whole-amplicon GC in section 6 of `docs/research/barcode-design.md`, never binds here:
compensation bottoms out at 51.1% whole-oligo GC, four times that figure. What a floor holds
back is not low GC but a long AT-only stretch inside a balanced molecule, which section 6's
windows of 11 to 47 bases do not cover. So the floor is the package's own precedent, taken for
its restraint over an unfloored draw that clears four more oligos and multiplies the longest
AT-only stretch sevenfold.

## Consequences

The clamps are counted in whole bases, one base being 0.3 points of a 350 nt oligo and enough
to carry it over the ceiling it was aimed at. A floor a pad's length does not divide lands on
the nearer whole base under it, so six pads sit a fraction under 25% and the leanest spells 1
base of 6. Rounding that end up would hold the floor exactly and cost an oligo: a 6-base pad
would carry 2 and cross, taking six over the ceiling to seven.

The aim is not a bound: where the screen shuts the preferred pair out of a position the draw
takes the other, so a pad can land a base either side of its aim. None of the 131 AP-1 pads sits
above half, against 54 of 131 under the uniform draw.

Every filler moves, here and again where the per-block draw key was repaired, so an earlier
sheet's order is not reproduced. A block's fragments mostly stop sharing one filler, the aim
being each fragment's own: 98 of 98 nested pairs within a block fall to 8, those left sharing
a pad length and a clamp. That answers #723 rather than waiting on it.
