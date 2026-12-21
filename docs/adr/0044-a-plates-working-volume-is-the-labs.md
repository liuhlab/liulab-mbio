---
search:
  exclude: true
---

# A plate's working volume is the lab's, so the fullest well stands as a hole

`docs/adr/0041-a-working-well-is-sized-by-what-it-gives-up.md` sizes a well by what the run
draws out of it. That removed the well running dry and left the other end of the range
unguarded: `mbio.bench.plates.working_well_ul` has a floor and no ceiling, so a plan can ask
for a volume no well of the plate holds. On the AP-1 example the batch forward well is made up
to **201 µL**, and a 220-block run reaches about 206 µL.

A plate format has a working volume. `FORMATS` is where it would hang, and what it carries is
the rows and columns — the well count says nothing about depth, and a PCR plate, a deep-well
block and a 384 differ by severalfold at the same count. Which one is on the bench is the one
thing the method cannot see.

## Decision

**The step that pours the working plates carries a hole, `PLT1`, naming the largest volume the
run asks of any well.** No capacity is invented for any format, nothing is capped, and no check
is added. A reader compares one number against the plate in front of them, which is the
comparison nobody but they can make.

The hole is `lab`: it waits on a shelf, as `H31` waits on a working vector and `IDX1` on a
primer plate. `docs/adr/0017-a-plan-finishes-with-its-unfillable-holes.md` is the pattern, and
this is one more hole of the kind a finished plan is allowed to end with.

It stands on every run, not only a large one, because a threshold for raising it would be the
capacity this repo has no source for. A run whose fullest well is 10 µL still prints the 10,
and that reader is done in a glance.

## Considered options

- **Ship a working volume per format and refuse a well that exceeds it.** It is the better
  answer, and it needs a number nobody here has a source for. The repo has refused an unsourced
  bench number four times before (#267, #295, #299, #305), and a plate's depth is bought, not
  derived.
- **Cap the derived volume at the busiest well a format is assumed to hold.** The same invented
  number, spent on changing a volume rather than on reporting one, and it would make the plan
  pour less than the run draws — the defect ADR 0041 removed.
- **Carry the hole on the protocol rather than the step.** The volumes are printed by the step
  that fills the wells, and a hole is read where its number would have stood.

## Consequences

Every protocol that lays out primer plates ends with one hole open, so its holes check reads
`no verdict` rather than `pass`. The AP-1 example ships that way, and the count is pinned in
`tests/methods/igga/test_ap1_demo.py`.

Nothing about the sizing moved: `working_well_ul`, `LEAST_PIPETTED_UL` and ADR 0041 are
untouched.

The hole is `mbio`'s, beside `FORMATS`. What one well of a plate holds reads the same whoever
is pouring it, so no method owns it, and a format that one day gains a sourced capacity closes
this hole for every method at once.
