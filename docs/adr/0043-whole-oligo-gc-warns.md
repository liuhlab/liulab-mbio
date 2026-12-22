---
search:
  exclude: true
---

# A rich oligo warns, and the order still exports

**Amended by `docs/adr/0046-filler-compensates-a-rich-cargo.md`.** The compensating draw called uncosted below was since designed and measured: six oligos cross the ceiling, not twenty. The verdict stands, and the counts here are what was measured when this was decided.

`mbio.bench.pools` reports a pool's count, its length band, the headroom to that band and its
uniformity spread, and reported no composition at all. Aird et al. 2011 measured ten cycles of a
standard library amplification depleting a locus over 65% GC to about a hundredth of a mid-GC
one, and its own conclusion is that the predictor is the whole fragment's composition rather
than a window inside it. Section 6 of `docs/research/barcode-design.md` carries both findings.

Measured on the AP-1 example as it ships: 131 oligos spanning **49.7% to 72.9%** whole-oligo GC,
**20 of them over 65%**, the richest `N_MAF_f3` at 72.9%.

## Decision

**The pool sheet carries each oligo's whole-molecule GC, and one check reads it against 65%. A
member over the ceiling warns; it never fails.** The check names every oligo that crosses, so a
reader acts on names rather than on a count.

A `fail` blocks export in `mbio.protocol.report.write_checks`, which would refuse to write the
example's own pool sheet. What sets an oligo's GC is the codon table and the split, and #724
settled that neither moves for composition. That leaves the filler, which
`docs/adr/0042-filler-is-screened-for-what-cuts-it.md` holds: the richest oligo, `N_MAF_f3`,
pads 58 of its 350 bases. A pad drawn at the 25% floor `mbio.sites` already spells leaves that
oligo at 68.1%, over the ceiling; a pad of A and T alone would reach 64.0%, under it. So no band
the package uses clears the worst oligo, and only a filler biased below every one of them
could — a compensating draw nobody has designed or costed. A gate reachable only by unwritten
code is a rule that fires on correct work, which `AGENTS.md` section 4 counts as evidence
against the rule.

The verdict is also softer than the source reads. Aird et al. measured Phusion HF under
Illumina's own thermocycling, where this pool runs Q5 on a vendor's amplification protocol —
`H29` already stands open for that gap — and the same paper found the flat range widening to
13-84% GC on its slowest ramp. The cost is representation, not correctness: a rich member comes
back under-represented, and the library round that follows is sized by colony count in
`mbio.bench.coverage`.

## Considered options

- **Fail.** Refused above: it blocks the shipped example's own export, and no design change in
  scope clears it.
- **A verdict of `None`, reporting the figure and judging nothing.** `mbio.checks.Check`
  reserves `None` for a measurement no sourced threshold judges. A threshold is sourced here, so
  a silent badge would under-report what is known.
- **Band the oligo's GC and redesign over it.** That is the codon choice and the split, both
  ruled out of #724's scope and neither costed. Report first; a measurement of what a
  composition term buys is what would reopen them.

## Consequences

The AP-1 example ships at `warn` and its overview says so. That is the check working, and the
number is pinned in `tests/methods/igga/test_ap1_demo.py` so a change to the codon table, the
split or the filler moves a test rather than passing unseen.

The ceiling is `mbio`'s: what share of an ordered molecule is G or C reads the same whoever
ordered it. Which pool is judged on it is the method's, and `synbio.igga.gate` says so for
iGGA's.

`pool.tsv` gains a `gc` column. An order placed from an earlier sheet is unchanged — no base
moved.
