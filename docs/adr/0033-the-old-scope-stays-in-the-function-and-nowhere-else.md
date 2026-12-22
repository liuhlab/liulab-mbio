---
search:
  exclude: true
---

# The all-in-one scope stays in `plan_igga` and nowhere a user can type

`igga plan` now joins parts that are already made, and refuses a run that names no collection.
`synbio.igga.plan.plan_igga` called with no collection still does the whole former job: it reads
the parts FASTA, designs every block, orders it, reads the designs back and builds the library.
No verb, option or environment variable reaches that branch.

It stays for two reasons: the published example's tests, and the out-of-repo pilot order below.
`tests/methods/igga/test_ap1_demo.py` is written against one
module-scoped plan of the published AP-1 example, and that plan is this call. Deleting the branch
deletes the coverage of every page, sheet, figure and badge the example ships, and moving those
tests to `plan_project` would rewrite every one of them against a planner whose own tests cover
the planning rather than the example's output.

**So the scope is reachable from Python and not from the command line, and the migration guide
says so.** #680 puts a permanent compatibility mode out of scope; this is not one. A user has no
way to ask for the old behaviour, and nobody reading `docs/projects/starting-points.md` is sent
to it.

## Considered options

- **Delete the branch and rewrite the demo against `plan_project`.** The honest end state. It is
  a whole-file rewrite for no change a user can see, which is why it did not ride along with the
  command migration.
- **Keep a flag that restores the old command.** What #680 ruled out. Two scopes on one verb is
  the thing the four starting points replaced.
- **Say nothing and let the function stand.** What shipped first, and the migration guide then
  read `nothing is kept for compatibility`, which was false of the Python surface.

## Consequences

The cost is one branch of one planner that no command exercises, so a change to it is caught by
the demo's tests and by nothing a user runs.

**The deletion is conditional, and `docs/adr/0040-the-pilot-order-lives-outside-this-repository.md`
is why.** The lab's pilot order is built on this call, and this package cannot see that build. So
the two halves come apart: the demo rewrite onto `plan_project` may land whenever those tests are
next touched, and the branch itself goes only once the order has moved onto the verbs. This ADR
first read that whoever rewrote the tests deleted the branch with them, which ADR 0040 then made
unsafe.

Nothing in `pixi run check` reports when the condition is met, so whoever moves the order closes
this.
