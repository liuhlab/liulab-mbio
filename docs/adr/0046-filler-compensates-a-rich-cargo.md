---
search:
  exclude: true
---

# Filler compensates a GC-rich cargo

`mbio.bench.pools.pad_bases` drew filler blind to the cargo beside it, uniformly over four
bases, for up to 193 of an AP-1 oligo's 350. It is the one stretch of the molecule nobody
designed, and the only one still free once the codon table and the split are both held. Twenty
of the 131 shipped oligos sat over the 65% ceiling the pool is read against.

## Decision

**Draw the filler at the composition that brings the whole oligo to `GC_CEILING`, clamped
twice: never under `mbio.sites.SPACER_GC_FLOOR`, and never over `UNBIASED_GC`, which is what a
draw preferring no base spells.** Filler then cools a rich molecule and never enriches a
balanced one. The caller that holds the cargo computes the aim; `pad_bases` takes a composition
and screens, caps and seeds the draw exactly as before.

Both figures are read from where they already live, the ceiling from `pools` and the floor from
the spacer rule in `sites`, so neither is restated here and both move with their source.

Measured on the AP-1 example: 20 oligos over the ceiling fall to **6**, and the pool spans
51.1% to 68.0% where it spanned 49.7% to 72.9%. Two of the six carry pads of 6 and 12 bases and
cannot balance their cargo at any composition; the other four reach the floor first.

## Why this is not the band #717 refused

`docs/adr/0042-filler-is-screened-for-what-cuts-it.md` refused a fixed 25-75% band on the
filler, and that refusal stands. A band is read against the filler alone, so it binds where a
uniform draw never goes and is never reached on the long pads that could move the molecule. An
aim computed from the cargo is the opposite: it is reachable by construction, being derived
from the very bases it has to offset, and it bites hardest where the molecule is richest.

## The floor is a precedent, not a source

`sites` spells 25% for a primer-tail spacer, a rule about a tail a vendor will synthesise and a
primer that anneals. Nothing sources a low-end composition for filler.

The one low-end figure the repo does source, Aird et al. 2011's tenfold depletion under 12%
whole-amplicon GC in section 6 of `docs/research/barcode-design.md`, never binds here:
compensation bottoms out at 51.1% whole-oligo GC on the shipped pool, four times that figure.
What a floor holds back is not low GC but a long AT-only stretch inside a balanced molecule,
which section 6's windows of 11 to 47 bases do not cover. So the floor is the package's own
precedent, borrowed for its restraint over an unfloored draw that clears four more oligos and
multiplies the longest AT-only stretch sevenfold.

## Consequences

The clamps are counted in whole bases. One base is 0.3 points of a 350 nt oligo, enough to
carry an oligo over the ceiling it was aimed at, and a floor that a pad's length does not
divide lands on the nearer whole base under it: the leanest shipped pad spells 1 base of 6.

The aim is not a bound. Where the screen shuts the preferred pair out of a position the draw
takes the other, so a pad can land a base either side of its aim. One shipped pad of 131 sits
above half at 51.9%, against 54 of 131 under the uniform draw.

Every filler moves, here and again where the per-block draw key was repaired, so an order
placed from an earlier sheet is not reproduced by this one. One shared filler can no longer
serve a whole block, the aim being each fragment's own, which answers #723 rather than waiting
on it.
