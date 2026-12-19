---
search:
  exclude: true
---

# A donor is judged on what its digest frees, not on a count of cuts

`gate._cutting` held every molecule of a round to two cuts, and the count refused a correct donor.
Both rules now read the tube as it is set up:

- A **donor** passes where one freed piece carries the entry overhang at one end and the cloning
  scar at the other. That piece is the cargo the ligation takes.
- A **ligation** passes where the ends meeting in the tube are those same two and nothing besides,
  and where no end anneals to another, itself included.
- A **destination** keeps the count. It holds everything outside the piece it gives up, so a third
  cut splits what has to receive the part.

## Why

DMX0001 reads three BsaI sites, the third inside `AmpR`. The shipped entry vector reads two only
because the marker swap takes `AmpR` out. Measured on a donor built on the parent, BsaI frees the
124-base cargo on `AGGA`/`TTCC` and splits the backbone into 875 and 4,550 bases on `ACCG`. That
molecule passed the entry-vector checks in use at the time and was refused twice.
`docs/research/dmx-destination.md` §5.6 holds the measurement.

**The tube was under-modelled, not the rule.** A round's release digest is BsaI with PmeI, always,
and `library_reactions` named BsaI alone. PmeI leaves each backbone half blunt at one end,
`mbio.sites.released` drops a fragment blunt at either end, and the ends in that tube then read
`AGGA` and `TTCC` with no `ACCG` among them. So a `Pool` names every enzyme its digest ran, and the
ligation keeps its count.

## What the rules still refuse

A releasing site inside the cargo, which is the failure that matters. No fragment then carries both
overhangs, so the amplicon barcode ligation reads cannot form full length and nothing in that well
holds the design. Issue #629 measured the fragments. Recoding every cargo against the external
enzyme stays mandatory.

A destination whose scar overhang is moved with its recognition site left where it was. Its count
reads two, so the third end in the ligation is the only thing saying the part has nowhere to go.

## Considered options

- **Keep the loosened ligation**, asking only that the method's pair be present. It passes the
  AmpR donor and also passes the moved destination above, which nothing else looks at.
- **Domesticate the third site away.** The site does no harm, and a lab's own entry vector would
  need a new molecule for a rule rather than for a reaction.
- **Count three cuts instead of two.** It would then fire on the shipped record, and on any
  backbone with a fourth.

## Consequences

`CUTS` covers destinations alone, and a destination's count is read on the internal enzyme by
itself. Its tube runs SrfI too, and under the pair even a clean entry vector reads four sites.

**Generating a page does not make its claims true.** `scripts/cheatsheet` read `END_SOAK_CELSIUS`
off the package and printed it on a row of the iGGA round, which runs no soak. A page's reaction
layout is now held to the step functions by a test, as its bases are held to the records.

An AmpR entry vector can retain the third BsaI site if the digest frees intact cargo with the
expected ends. The empty vector must also meet the separate BbsI-free stock requirement in
[ADR 0026](0026-the-dmx-entry-vector-is-a-specification.md).
