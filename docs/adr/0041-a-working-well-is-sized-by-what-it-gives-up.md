---
search:
  exclude: true
---

# A working well is sized by what the run draws out of it

A working plate was poured at one volume a well, and the run drew on its wells at wildly
different rates: an inner primer serves one reaction, a batch forward serves its own PCR1 and
every PCR2 of its batch. The two numbers were unrelated, so the busy well ran dry mid-plate
while the rest finished nearly full, and nothing said so until the bench.

So a well is made up to what the run takes out of it. `mbio.bench.plates.working_well_ul` is
the arithmetic: the draw, at the excess a shared volume is already made at, and the build no
longer states a volume at all. One number removed beats one check added — a plate that cannot
run short has nothing left to check for.

**The excess is the one the package already has.** `MIX_OVERAGE` names what a master mix is
scaled by; a well giving up a volume is the same problem, so it reads that number rather than
choosing a second. Nothing here publishes a pipetting loss, and guessing one would be a
measurement with no home.

**A well is floored where its dilution stops being pipettable.** At a tenth of the stock, a
well giving up one reaction's 2.5 µL would take a quarter of a microlitre of stock, which
nobody measures out. `LEAST_PIPETTED_UL` is a microlitre of stock, and a well under it is
filled to where its carry reaches that. The surplus is diluent, on a plate thrown away after
one run.

## Considered options

- **Keep the constant and check the draw against it.** The issue's own smaller alternative. It
  turns a bench failure into a planning failure, which is better, but it leaves the author of
  every build guessing a volume and everyone afterwards paying for the check.
- **Raise the constant to cover the busiest well.** One number again, sized for the worst
  case: on the AP-1 pool, 73 of 74 wells would be poured at eighty times what they give up.
- **Carry no floor.** Honest about the arithmetic and unusable at the bench: the page would
  ask for a stock carry of 0.28 µL.

## Consequences

The plate's volumes are no longer one number, so a page prints the spread, labels each well of
the map it differs on, and moves a volume a well rather than stamping one. `compact` takes one
volume or one per source for that reason.

A build that stated `working_ul` is refused by name. Nothing else about the plates moved: the
concentrations, the format and the copies are still the lab's own, because nothing publishes
them.
