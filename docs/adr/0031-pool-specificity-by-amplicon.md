---
search:
  exclude: true
---

# A pool is judged amplicon by amplicon, and only a perfect match proves one

`synbio.igga.gate.check_pool` judges every amplification an oligo pool is pulled apart by: one
PCR1 a batch, on the whole ordered pool, and one PCR2 a block, on its own batch and nothing else.
Each tube carries two checks, `unintended amplicons` and `intended amplicons`, so a pair that
amplifies a block it was not allotted and a pair that amplifies nothing on its own both fail, and
`plan_igga` writes no order sheet after a failure. `mbio.primers.specificity` holds the search:
any method pooling oligos asks this same question, and which tube holds which template is iGGA's.

## An amplicon is its template and both endpoints

Not its length. An unintended amplicon the size of an intended one is still a different
amplicon, and only equality of template and both endpoints says otherwise. A binding site is not
an amplicon either: the sites of both primers are pooled on each template and paired, as
`amplicon_sizes` pairs them, so a site with nothing facing it downstream reports nothing and a
site one primer faces alone reports what one primer alone would make.

## Only a perfect match proves one

The search allows no mismatch by default. `find_binding_sites` then answers it, and every
amplicon it returns is carried by bases that are there. Allowing mismatches instead predicts an
amplicon the thermodynamics make plausible, which warns and never fails.

**That default is a measurement, not caution.** The near-match search runs primer3 for each
candidate and costs roughly four times the whole AP-1 plan when every primer meets every oligo of
the pool. The exact search costs a fraction of it, because a template that holds neither
orientation of a primer's 3'-terminal 15 bases holds no site at all and is passed over before
anything is looked for. On AP-1 that screen settles 9,301 of 9,694 pairings outright and leaves
393 to look at, and the whole check costs under a tenth of the plan it is part of (#689).

The same measurement says what the check does not cost anybody: AP-1 carries 393 binding sites,
every one of them intended, and not one unintended amplicon. A gate that fires on correct work
is evidence against the gate, and this one was shown not to before it was committed.

## Considered options

- **Grade an unintended amplicon as the genome check does**, which warns.
  `thresholds.off_target_amplicons` is a warning because a genome is not a design: nobody chose
  its other loci. Every template here was ordered on purpose, so an unintended amplicon is a
  defect in the order, and letting it warn would let the sheet export.
- **Search near matches too, and fail only on the exact ones.** The warnings are the same, the
  plan costs five times what it costs now, and no near-match amplicon has yet been measured in
  any pool this package has written.
- **Judge a pool by the length of what each tube makes.** A gel reads lengths, which is why the
  tempting check is a length check. It cannot see an unintended amplicon the size of an intended
  one, which is the defect #689 reports.

## Consequences

Three things stay out of reach. A near-match amplicon is found only where a caller asks for one,
so the pipeline reports none. A partial match shortens an exact site, so a perfect search and a
near-match search place an endpoint differently and their amplicons do not compare. And nothing
here reads a secondary structure, a polymerase or a cycle count: an amplicon this says a tube
makes is one the bases allow, not one anybody has run.
