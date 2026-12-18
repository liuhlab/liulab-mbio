---
search:
  exclude: true
---

# A donor is judged on what its digest frees, not on a count of cuts

`gate._cutting` held every molecule of a round to two cuts, and `gate._ligation` held every tube to
two overhangs. Both counts refused a correct donor, so both now read what the digest leaves:

- A **donor** passes where one freed piece carries the entry overhang at one end and the cloning
  scar at the other. That piece is the cargo the ligation takes.
- A **ligation** passes where the method's own pair of overhangs is present and no end in the tube
  anneals to another, itself included.
- A **destination** keeps the count. It holds everything outside the piece it gives up, so a third
  cut falls in the backbone that has to receive the part.

## Why

DMX0001 reads three BsaI sites, the third inside `AmpR` at 1664. The shipped entry vector reads two
only because the marker swap takes `AmpR` out, which is one backbone's arithmetic and not a rule.
A lab keeping `AmpR` holds a 5,855-base entry vector with three.

Measured on a donor built on it, BsaI frees the 124-base cargo on `AGGA`/`TTCC` and splits the
backbone into 875 and 4,550 bases on `ACCG`. That overhang is neither overhang a part carries nor
the reverse complement of either, so the two backbone halves rejoin each other and nothing else,
and PmeI chops them in the same tube. The molecule passed every principle an entry vector is held
to and was then refused twice, by `donor releases` on the cut count and by `ends distinguishable`
on the third overhang. `docs/research/dmx-destination.md` §5.6 holds the measurement.

CLAUDE.md's restraint rule decides it. A rule shown to fire on correct work is evidence against the
rule, and a defect it might also catch is not evidence for it.

## What the new rule still refuses

A releasing site inside the cargo, which is the failure that matters. No fragment then carries both
overhangs, so no piece holds the whole design between the barcodes and the amplicon barcode
ligation reads cannot form full length. Issue #629 measured the fragments: one added site turns
802 and 5,359 bases into 67, 735 and 5,359, and nothing in that well holds the design. Recoding
every cargo against the external enzyme stays mandatory.

## Considered options

- **Domesticate the third site away.** It is the lab's own plasmid and the site does no harm. The
  destination's rebuild gets the change free with its marker swap; a lab's own entry vector would
  need a new molecule for a rule, not for a reaction.
- **Count three instead of two.** The count would then fire on the shipped record, and on any
  backbone with a fourth.
- **Drop the ligation count without replacing it.** A tube presenting one overhang and not the
  other would pass, and nothing else says the scar is missing. Hence the pair test.

## Consequences

`CUTS` now covers destinations alone, and `_cutting` reads a pool's role to pick its rule. The two
rules differ because the molecules do: a destination keeps its backbone and a donor's is what the
tube throws away. `donor_cassette` already said so and the gate now agrees with it.

A lab holding unmodified AmpR DMX0001, plus two PmeI sites, plans every round.
