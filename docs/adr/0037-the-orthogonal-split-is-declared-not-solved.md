---
search:
  exclude: true
---

# The orthogonal split is declared on the sheet, not solved per build

`read_primers` takes the role of each primer from a `role` column the sheet must carry, spelled
as `ORTHOGONAL_SPLIT` names it. The counts stay 96, 35 and 34, and no code chooses which of the
165 primers plays which role: the user's sheet says, and a role given more or fewer than its
allotment is refused.

## Why a column and not a row number

The allotment used to be positional — the first 96 rows inner, the next 35 forward, the last 34
outer — and the sheet governed by that rule stated it nowhere. Sorting the file re-roled every
primer in the build silently. The sheet beside the pool already carried a `role` column with
these same strings, so one side of the pipeline treated a role as a fact and the other as an
inference from line numbers.

The roles may interleave. Which rows carry a role is the sheet's to say; the order inside one
role is the seating, so the inner primers are read out as one plate of PCR2.

## Why the planner does not choose

The tempting next step is to let `design_pool` pick the roles itself, since the set is mutually
orthogonal and any partition of it amplifies. Three things argue against it.

**The plate.** 96 inner primers is exactly one plate of PCR2, and that is why the number is 96.
A build choosing its own 96 out of 165 scatters them, so no standing plate serves two builds and
every run is cherry-picked.

**What one sequence doing one job buys.** Fixed roles mean a pool carried over from an earlier
build cannot prime in a configuration this build has not checked, because the sequence that was
a batch primer there is a batch primer here. Nothing in this package sees two pools at once, so
no gate would replace that property once it is spent.

**The repair it offers is for a failure nobody has measured.** Reassignment would let a build
route around a primer that mis-primes on its own payloads — which is real, because orthogonality
is pairwise among the 165 and says nothing about them against the ordered blocks. But ADR 0031's
`check_pool` measures exactly that per build, and on AP-1 it found 393 binding sites, every one
intended, and no unintended amplicon. A solver would be weight paid against a hypothesis.

## Considered options

- **Keep the positional rule and document it.** The document is not what a `sort` reads.
- **Accept both, the column where present.** Two paths forever, and the silent re-roling
  survives in the fallback, which is the defect the column was added to remove.
- **Let a build declare its own counts.** 35 × 34 is 1,190 batches of 96, over 114,000 blocks
  against the 72 AP-1 orders. Nothing is near the ceiling, so the flexibility has no claimant.
- **Solve the assignment per build**, as above.

## Consequences

A sheet written for the old reader is refused, naming the column it lacks. The roles become
vocabulary rather than arithmetic, so `CONTEXT.md` defines them. And the specificity question
stays where ADR 0031 put it: a pool is judged amplicon by amplicon after the roles are fixed,
never by choosing roles to make the judgement pass.
