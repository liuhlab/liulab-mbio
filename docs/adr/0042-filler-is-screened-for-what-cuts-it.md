---
search:
  exclude: true
---

# Filler is screened for what cuts it

**Amended by `docs/adr/0046-filler-compensates-a-rich-cargo.md`.** The filler is now drawn at a composition computed from the cargo, which takes the twenty oligos below to six. The refusal of a fixed band stands, and the counts here are what was measured when this was decided.

`mbio.bench.pools.pad_bases` draws the padding that holds every oligo of a pool to one length.
In the AP-1 example that padding runs to 193 of 350 bases, more than half of what is ordered,
and it is the only stretch of the molecule nobody designed.

It was screened against one enzyme, because iGGA passed `build.reserved_enzymes` and that is
the cutter freeing the fragment. Over the 120 distinct fillers of the example, 17 carried a
site of an enzyme the method cuts with elsewhere and 3 carried a homopolymer run over five.

## Decision

**Screen the filler against every enzyme the block is screened against**, which is
`synbio.igga.parts.block_enzymes`: the method's internal, external and blunt enzymes, and what
the build reserves. The filler is then held to what the cargo beside it is held to, and the
whole-oligo backstop in `_check`, inert while `avoid` held the cutter alone, goes live.
Measured: 17 fillers of 120 fall to 3, and those 3 spell PaqCI and SapI, which no tube of this
method holds.

**Cap homopolymer runs at five**, the joins included, so a run the filler finishes against its
flanks is refused as well. Measured: 3 fillers of 120 fall to 0.

## Why no GC band

The package bands primer-tail spacers at 25% to 75% GC, and the proposal was to band the filler
the same way. Section 6 of `docs/research/barcode-design.md` settles what such a band would have
to act on: the GC that biases a PCR is the whole molecule's, not a window inside it.

Measured on the filler itself, 500 draws a length:

| Pad | Draws outside 25-75% | Whole-oligo GC the draw can move |
| --- | --- | --- |
| 6 | 21.6% | 1.7 points |
| 34 | 0.4% | 4.6 points |
| 58 | 0% | 6.6 points |
| 190 | 0% | 11.4 points |

The band binds only where it cannot matter and is never reached where it could: a uniform draw
over 58 bases or more never leaves it. A tighter band would reach the long fillers, and it would
still be controlling the smaller term. The cargo already spreads whole-oligo GC from 49.7% to
72.9% across the example, and the band does not close that: drawn at its 25% floor, the pad on
the richest oligo still leaves it at 68.1%, over the 65% `docs/adr/0043-whole-oligo-gc-warns.md`
reads it against.

## Consequences

Twenty of the 131 AP-1 oligos sit above 65% GC, where Aird et al. 2011 measured hundredfold
depletion. That is the cargo's doing, this decision does not reach it, and #724 holds it.

Changing the draw changes the bases ordered. Only the positions the new rules reject move, so 50
of 131 oligos changed and 74 bases in all, and `synthesis/pool.tsv` is the only committed example
file that moved. An order placed from an earlier version is not reproduced by this one.

The run cap is `mbio`'s, with `max_homopolymer` as its dial: a cap on a padded oligo reads the
same whoever is padding. Which enzymes to name is the method's, and iGGA names them.
