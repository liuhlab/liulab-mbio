---
search:
  exclude: true
---

# An unreadable backbone leaves the blunt sites unjudged

Principle 5 asks that a blunt site sit outboard of each releasing cut, inside the window the
primers that read a well leave clear. The window is measured from those primers. A backbone
neither primer binds offers no window, so there is nothing to measure.

`check_entry_vector` used to drop the check there. It returned four judgements instead of five,
all passing, and no reader could tell the fifth had gone unasked.

That is how a lab moving the entry region onto a backbone of its own got a clean verdict on a
vector with no promoter driving its counter-selection and no read-back at all. The region a lab
orders ran between the two blunt sites, and the promoter and both primer windows sit outside
it. Issue #709 is the span; this is the verdict.

## The decision

The check runs on every record. A record neither primer binds is reported **not judged**: a
`Check` with no status, carrying the reason. The verdict is always five judgements long.

Nothing changes where a primer binds. One primer binding and the other not still fails, because
that is a vector half a read-back reaches, not one it does not reach at all.

## Considered options

- **Fail instead.** Every entry vector would then have to carry one lab's two primer sequences.
  ADR 0026 says the entry vector is a specification and the backbone is the lab's own, so this
  narrows the specification to the default instance. It also fails vectors whose blunt sites are
  correctly placed, which rule 4 of `CLAUDE.md` counts as evidence against a rule.
- **Judge the blunt sites without the primers.** Outboard of a releasing cut, with no outer
  bound, is satisfied by a site anywhere in the backbone. A check that cannot fail is the defect
  again under another name.
- **Leave the skip and document it.** The verdict is what a lab reads, and a count of passes is
  what it believes. A page saying otherwise is not where the fact lives.

## Consequences

A `fail` blocks an order export and `None` does not, so an unreadable backbone still plans and
still orders. What it no longer does is claim the principle held. The badge reads `not judged`,
the detail names the primers, and the lab can decide whether its backbone needs the windows.

The aggregate verdict is unchanged: `worst_of` passes over a check with no status, so the row
appearing is the whole of the effect. `Check.value` is a `float`, so the row carries `0` where
the truth is "not counted" — the detail says which, and widening that type is a change to every
check rather than this one.

The default entry vector carries both, so the shipped example is judged on all five.
