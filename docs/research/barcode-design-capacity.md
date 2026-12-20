---
search:
  exclude: true
---

# Can 96 marks be drawn at Sequence-Levenshtein 3? Capacity, by length and by rule

Research note for issue #703, under #312. It closes the first open gap of
`docs/research/route-b-index-set.md` §7 — *"whether 96 marks can be drawn at
Sequence-Levenshtein 3 at all, at 8 or 10 nt"* — which #702 left open after measuring every
published index set against `MIN_DISTANCE` and finding that **every one of them failed**.

Everything below was measured or read on **2026-12-20**.

## The short answer

**Yes, at both lengths, and with room to spare.** `design_barcodes` drew 96 marks at
`distance=3` under Sequence-Levenshtein at 8 nt and at 10 nt on **100 of 100 seeds at each
length**, in about a tenth of a second a draw. It drew **192** marks — the number Route B
actually wants — on 100 of 100 seeds at each length too.

**So no rule has to move, and #702's repair question stays live.** The published sets fail
`MIN_DISTANCE` because they were not designed to it, not because the space is too small to
hold a set that meets it. Of the three outcomes #703 named, the one that follows is **a
designed set is possible**.

**The literature agrees, firsthand and independently.** Buschmann and Bystrykh's own
supplementary Table S1 gives the size of a Sequence-Levenshtein code at minimum distance 3 as
**188 at 8 nt** and **2,123 at 10 nt**, under chemical filters stricter than this package's.
188 and 2,123 are both over 96. That is worth more than any number of seeds, because it does
not depend on this package's construction at all (§4).

**The one wall inside the grid measured is 8 nt at distance 4**, where the draw reaches 27 to
36 marks of the 96 asked for and the distance rule is what rejects the candidates (§5).

## How to read this note

| Claim | Standing |
| --- | --- |
| Every feasibility, capacity and frontier number | **measured here** with `mbio.barcodes`, on this machine, on the date above |
| Table S1's code sizes, the construction behind them, the correction guarantee | **firsthand** — the paper's own supplement PDF, fetched by plain `curl` from Europe PMC and read |
| That 96 cannot be drawn under some rule | **never claimed.** A failed draw is a bound on what this algorithm found at these seeds. §1 says why that is not a proof of nonexistence |

**Nothing in this note changes a rule.** `MIN_DISTANCE`, `MAX_HOMOPOLYMER` and the
`BarcodeRules` defaults are as they were. §8 says what the measurement implies for them and
leaves the decision where it belongs.

## 1. What was measured, and the one thing it cannot say

`mbio.barcodes.design_barcodes(count, rules, seed=...)` with

```python
BarcodeRules(
    length,
    phase=None,                                           # nothing translates an index
    forbidden=("BsaI", "BsmBI", "BbsI", "PmeI", "SrfI"),  # the chain's enzymes
    distance=3,
    metric="sequence-levenshtein",
)
```

`max_homopolymer` is its default 5 except where §5 varies it, `gc_band` is `None` as it
always is, and `scar` is `""` — which matters, and §7 is the cost of it.

**`design_barcodes` is a seeded greedy draw, not a solver.** It draws candidates from the
whole space in a seeded random order, keeps one when it passes every filter and stands far
enough from every mark already kept, and raises `SpaceExhaustedError` after `_TRIES = 4096`
consecutive rejections. Three consequences govern every number below.

- **A failure is a bound, not a proof.** It says this algorithm found no further mark from
  this seed inside 4,096 tries. It does not say no such set exists. Where a cell below fails,
  it is reported as a count reached and a seed spread, never as an impossibility.
- **A success is a proof, for that cell.** The drawn set exists and was checked: every
  96-mark set drawn at seeds 0, 1 and 7, at both lengths, was re-read by `check_barcodes`
  under the rules it was drawn to and returned **zero problems**, with 96 distinct marks. A
  positive result needs no seed spread to be true; the spread below says how *reliably* it is
  reached, which is a different and smaller question.
- **Greedy order matters, so the seed is varied.** 100 seeds per cell in §2, §5 and §6; 10 in
  §3, where each draw runs to exhaustion and costs about 20 s.

## 2. Feasibility: 96 marks at 8 nt and at 10 nt

100 seeds, 0 to 99, at each length. Every other rule as §1 states it.

| Marks asked for | Length | Seeds | Drew the full set | Marks found, min to max | Seconds, all 100 seeds |
| --- | --- | --- | --- | --- | --- |
| 96 | 8 nt | 100 | **100** | 96 to 96 | 10.2 |
| 96 | 10 nt | 100 | **100** | 96 to 96 | 6.7 |
| 192 | 8 nt | 100 | **100** | 192 to 192 | 184.1 |
| 192 | 10 nt | 100 | **100** | 192 to 192 | 28.3 |

**There is no seed spread to report, because there were no failures.** Every seed drew the
full set at both sizes and both lengths. That is the finding: the question #703 asked is not
close at 96, and it is not close at 192 either.

192 at 8 nt is the one row that is working for it — 1.8 s a draw against 0.1 s for 96, because
the draw is then taking most of what the 8-mer space holds (§3). 192 at 10 nt costs 0.28 s.

## 3. How much headroom: capacity at 8 nt

Where 96 succeeds there is no "largest set reachable" to report, so this is the same question
turned around: ask for ten million and see where the draw stops. Ten seeds, 8 nt, distance 3,
Sequence-Levenshtein, every other rule as §1.

| Seeds | Marks reached, min | Median | Max | Seconds a draw |
| --- | --- | --- | --- | --- |
| 10 | **240** | 257 | **270** | 12 to 26 |

The `SpaceExhaustedError` names the same rule every time, and the proportions barely move
across seeds. At seed 0: *the distance rule (at least 3 edits within a part list) rejected
47123, the forbidden sites (BsaI, BsmBI, BbsI, PmeI, SrfI) rejected 216, the homopolymer cap
(no run over 5) rejected 111.* **The distance rule rejects over 99% of what is rejected**; the
enzyme sites and the homopolymer cap together account for well under 1%. The composition
filters are not what bounds this space — the packing is.

**So 96 marks sit at about 37% of what the 8-mer space yields this draw, and 192 at about
75%.** That is the honest measure of Route B's margin at 8 nt: real, but not large. At 10 nt
there is no margin question — see the next line.

**Capacity at 10 nt was not measured this way, and the reason is cost, not principle.** A draw
to exhaustion at 10 nt scans thousands of kept marks for each of 4,096 final misses, which is
hours of pure Python on this machine. Two numbers already bound it from outside, and they
agree: `barcode-design.md` §10.3's exact walk over the whole 10-mer space found **2,818**
codewords at Sequence-Levenshtein 3 under site-freedom and a run cap of 5, and Table S1 of the
source paper gives **2,123** under stricter chemistry (§4). Either is more than twenty times
96.

## 4. The literature bound, which outranks every seed

**Buschmann, T. and Bystrykh, L.V. (2013)**, *Levenshtein error-correcting barcodes for
multiplexed DNA sequencing*, BMC Bioinformatics 14:272, Additional file 1, **Table S1, "Sizes
of Sequence-Levenshtein Codes"**. Read 2026-12-20 from the supplement PDF
`1471-2105-14-272-S1.pdf`, fetched by plain `curl` from Europe PMC's
`webservices/rest/PMC3853030/supplementaryFiles`. This is the paper the package's metric is
taken from, so it is the right authority and it was already in `barcode-design.md`'s sources —
its supplement had not been read.

Their table, as printed, `n\d` against minimum Sequence-Levenshtein distance:

| Barcode length | d = 3 | d = 5 |
| --- | --- | --- |
| 4 | 5 | 1 |
| 5 | 13 | 2 |
| 6 | 27 | 3 |
| 7 | 77 | 5 |
| **8** | **188** | 8 |
| 9 | 612 | 17 |
| **10** | **2123** | 40 |
| 11 | 5714 | 90 |
| 12 | 20887 | 232 |
| 13 | - | (554) |
| 14 | - | (1583) |

The caption: *"Sizes of Sequence-Levenshtein Codes Code sets were filtered for
biological/chemical eligibilty (c.f. Methods). We did not formally analyse or simulate
barcodes of length n=13nt or n=14nt."* The main text states the 8 nt row in words — *"For
codewords of length 8nt, 4 8 = 65536 possible combinations of DNA bases can be generated. Of
those, 14600 met the required chemical properties as described in the Methods section.
Finally, with the Sequence-Levenshtein distance a maximum barcode set of 188 elements for the
correction of one error in DNA context could be generated."*

**Read it with four qualifications, all of which the paper itself supplies.**

- **d = 3 is the right column.** Their guarantee is *"codes based on this distance can correct
  k substitutions and indels in DNA context if their minimum distance is at least d SL min = 2
  ∗ k + 1"*, so d = 3 is one corrected error — the same distance this package calls 3 under
  the same metric, implemented from the same definition.
- **Their filters are stricter than ours, which makes the bound stronger.** Methods: barcodes
  were excluded for *"GC-content of less than 40% or more than 60%, perfect
  self-complementation, or more than two sequential repetitions of the same base"*. That left
  **14,600 of 65,536** 8-mers eligible. This package imposes no GC band at all and caps runs
  at 5, so its eligible pool is far larger. A set of 188 found inside the small pool is a
  lower bound on what exists inside the large one.
- **188 is a heuristic result, not a maximum, despite the word.** They say so: exhaustive
  search is *"prohibitively inefficient"*, so *"we generated codes heuristically with a
  so-called greedy closure evolutionary algorithm"* — a lexicographic walk from a seed, with
  an evolutionary search over seeds *"to find the seed giving the best, i.e. largest code
  set"*. That is the same family of construction as this package's, better optimised.
- **A lower bound is exactly what the question needs.** 96 ≤ 188 and 96 ≤ 2,123, and every
  subset of a code at minimum distance 3 is itself at minimum distance 3. So a 96-mark set at
  Sequence-Levenshtein 3 **exists** at 8 nt and at 10 nt, independent of anything measured
  here.

One discrepancy, recorded and immaterial: the main text gives 20,894 barcodes at 12 nt where
Table S1 gives 20,887. Neither number is near 96.

**What no source gives is an upper bound.** Nothing read here states a sphere-packing or other
ceiling for Sequence-Levenshtein codes, and the DNABarcodes vignette gives none either. So
"96 is reachable" is settled from below by three independent constructions, and "how much
larger a set could be" is not settled at all.

## 5. The frontier: distance, length and the homopolymer cap, one at a time

96 marks, 100 seeds a cell, 36 cells. Each row varies one thing from the baseline of §1.
"Drew 96" counts seeds of 100 that returned the full set.

| Metric | Length | Distance | `max_homopolymer` | Drew 96 | Marks found |
| --- | --- | --- | --- | --- | --- |
| Sequence-Levenshtein | 8 | 2 | 5 | 100/100 | 96 |
| Sequence-Levenshtein | 8 | 2 | None | 100/100 | 96 |
| Sequence-Levenshtein | 8 | **3** | 5 | **100/100** | 96 |
| Sequence-Levenshtein | 8 | **3** | None | **100/100** | 96 |
| Sequence-Levenshtein | 8 | **4** | 5 | **0/100** | **27 to 35** |
| Sequence-Levenshtein | 8 | **4** | None | **0/100** | **27 to 36** |
| Sequence-Levenshtein | 10 | 2 | 5 | 100/100 | 96 |
| Sequence-Levenshtein | 10 | 2 | None | 100/100 | 96 |
| Sequence-Levenshtein | 10 | **3** | 5 | **100/100** | 96 |
| Sequence-Levenshtein | 10 | **3** | None | **100/100** | 96 |
| Sequence-Levenshtein | 10 | 4 | 5 | 100/100 | 96 |
| Sequence-Levenshtein | 10 | 4 | None | 100/100 | 96 |
| Sequence-Levenshtein | 12 | 2, 3, 4 | 5 | 100/100 each | 96 |
| Sequence-Levenshtein | 12 | 2, 3, 4 | None | 100/100 each | 96 |
| Hamming | 8, 10, 12 | 2, 3, 4 | 5 | 100/100, every cell | 96 |
| Hamming | 8, 10, 12 | 2, 3, 4 | None | 100/100, every cell | 96 |

**Three things fall out, and the third is the useful one.**

**The only wall is 8 nt at Sequence-Levenshtein 4.** 27 to 36 marks of 96, on every one of 100
seeds. The error blames the distance rule — *the distance rule (at least 4 edits within a part
list) rejected 9354, the forbidden sites rejected 37, the homopolymer cap rejected 24* — and
Table S1 says the same thing from outside: the d = 5 column is 8 marks at 8 nt, so the 8-mer
space genuinely runs out between one corrected error and two. One base more clears it: 10 nt
at distance 4 drew 96 on every seed.

**Distance 3 is nowhere near the wall at any length measured.** 8, 10 and 12 nt all drew 96 on
every seed, and the two lengths Route B might order are the two easiest.

**The homopolymer cap costs nothing at this size.** Every pair of rows that differ only in
`max_homopolymer` is identical in outcome, and in the failing cell the cap changes the count
reached by at most one mark. That is `barcode-design.md` §7's finding — *"the homopolymer cap
is free"* — reproduced at a second length and a second size. **It is not evidence the cap does
anything**, only that it costs nothing here.

## 6. Hamming beside Sequence-Levenshtein

The same 18 cells under `metric="hamming"`, in the lower half of §5's table. **Every one drew
96 on every one of 100 seeds**, 8 nt at distance 4 included — the only cell the indel-aware
metric could not fill.

So at the size and lengths this question is about, **choosing the indel-aware metric costs
nothing that was asked for.** The two metrics separate only at 8 nt and distance 4, which is
not a rule anyone proposed. The factor of about four between them is real and measured in
`barcode-design.md` §10.3 — 975 Hamming codewords against 272 Sequence-Levenshtein at 8 nt by
an exact walk — but a factor of four on 272 is still far above 96.

That is worth stating plainly because §4 of `route-b-index-primers.md` turns on indels: the
cheaper metric buys nothing here, and the more protective one is free. Nothing in this note
argues for Hamming.

## 7. What these draws do not check: the junction with the annealing region

Route B's primer is `mark — annealing region`, so a mark's 3' end sits against the annealing
region's 5' end and the two can spell an enzyme site that neither carries alone. #702 measured
exactly this: NEB's `AAGGAGAC` is clean by itself and completes a BsmBI site across the
junction with the reverse annealing region, whose first base is `G`.

**`design_barcodes` as called here does not see that junction.** `scar=""`, and `BarcodeRules`
places a scar on *both* sides of a barcode, which is the barcode-block layout and not this
one. So the junction has to be checked after the draw, as #702 checked the vendor sets.

Measured: the 96-mark sets from seeds 0 to 9, at each length, with
`find_sites(mark + annealing_region)` against the five enzymes and both LevSeq annealing
regions.

| Length | Sets drawn | Marks | Marks completing a site across the junction |
| --- | --- | --- | --- |
| 8 nt | 10 | 960 | **2** — `AGTGAGAC` (seed 4) and `TCGCCCGG` (seed 7), both at the reverse region |
| 10 nt | 10 | 960 | **1** — `TTTGGGAGAC` (seed 9), the reverse region |

Both failure shapes are the reverse region's doing: it begins `GCCCC`, so a mark ending
`GAGAC` completes BsmBI and a mark ending `GCCCGG` completes SrfI. **Three sets of twenty
carried one bad mark**, so a set drawn and shipped without the junction check has roughly a
one-in-seven chance of carrying one. The rate per mark is about 1 in 640.

This is a real gap between what `design_barcodes` promises and what Route B needs, and **#704
closed it the second way**: `BarcodeRules` takes `flank`, what a barcode is joined to on each
side, and the site rule reads it, so a draw given the reverse annealing region rejects such a
mark instead of handing it back. `docs/adr/0036-a-barcode-is-judged-in-the-molecule-it-sits-in.md`
holds the decision. The three marks above are pinned as its regression test.

**The sets in the table were drawn before that, under rules that saw no junction**, so the
counts measure the gap rather than current practice. Repeating the measurement now means
passing the annealing region as `flank=("", ...)`, and the three marks are then never drawn.
A draw given a flank is a different draw: one seed still returns one set, but not the set that
seed returned without it.

## 8. What follows, and what does not

**Of the three outcomes #703 named, the second holds: a designed set is possible.** It is
possible at 8 nt and at 10 nt, at 96 marks and at 192, on every seed tried, and the literature
says a set exists at both lengths independent of this package's algorithm.

**The rule does not have to move, and this note is not evidence that it should.** CLAUDE.md §4
says a rule shown to fire on correct work is evidence against itself, and #702 did show
`MIN_DISTANCE` firing on every published index set. This note is the other half of that test,
and it cuts the other way: the rule is satisfiable at both lengths with room to spare, so the
published sets fail it because they were designed to a different standard — an Illumina index
read with its own decoder — and not because the rule asks for something the space cannot give.
A rule that no correct design could meet would be a cap worth removing. This one is met by
every design drawn here.

**What this does not settle is which set a bench orders.** Three things stand between this
measurement and that decision, and none is in scope here: whether Illumina Set A's 7 bad pairs
can be repaired by substitution (#702's gap 2), whether a designed set's loss of vendor
traceability is worth its distance guarantee, and what the junction check in §7 does to either.
A designed set now has a measured case; it does not yet have a decision.

## Open gaps

- **No upper bound was found for a Sequence-Levenshtein code at any length** (§4). Every
  number in this note and in the literature is a lower bound from a construction. How much
  bigger than 272 the 8-mer space really is, nobody read here says.
- **Capacity at 10 nt was not measured with `design_barcodes`** (§3): hours of pure Python for
  a number two other constructions already bound well above 96. Unmeasured, not estimated.
- ~~**The junction with the annealing region is checked after the draw, not during it**~~
  **Closed by #704** (§7): `BarcodeRules` grew `flank`, and the draw refuses what the junction
  spoils.
- **Nothing here measures a real read.** `barcode-design.md`'s open gap is unchanged: the
  metric is chosen for an error model, and no measurement in this package says how often a
  real nanopore read of a Route B amplicon loses a base.
- **The frontier varies three dials, not every dial.** `gc_band` was left `None` throughout
  and `phase` left `None`, which is right for an index nothing translates and says nothing
  about a barcode a construct reads in frame.
- **Seeds 0 to 99 are not a sample of all seeds.** 100 is enough to say a cell is reliably
  reachable and not enough to say a cell is unreachable; §1 is the standing caveat.

## Sources

- Buschmann, T. and Bystrykh, L.V. (2013) Levenshtein error-correcting barcodes for
  multiplexed DNA sequencing. *BMC Bioinformatics* 14, 272.
  [doi:10.1186/1471-2105-14-272](https://doi.org/10.1186/1471-2105-14-272). Read 2026-12-20:
  the full text as XML and Additional file 1 (`1471-2105-14-272-S1.pdf`, Table S1, Table S2,
  Figure S1), both fetched by plain `curl` from Europe PMC under
  `www.ebi.ac.uk/europepmc/webservices/rest/PMC3853030/`. The publisher's own page redirects
  to a login; the Europe PMC copy is the open-access deposit of the same article. All quotes
  above are from these two files.
- `docs/research/barcode-design.md` (#58, #72) for `MIN_DISTANCE`, the metric and its
  implementation, the exact-walk capacities at 8 and 10 nt, and the homopolymer cap's cost.
- `docs/research/route-b-index-set.md` (#702) for the measurement of every published index set
  against these rules, the junction defect this note reproduces, and the licence position.
- `docs/research/route-b-index-primers.md` (#312) for Route B's primer layout and the two
  LevSeq annealing regions used in §7.
- DNABarcodes vignette (Bioconductor, page dated 24 November 2026), read 2026-12-20: checked
  for a code-size table and it has none. Its only relevant figures are a length-5
  Sequence-Levenshtein set of 12 — which matches Table S1's row — and 2,126 at length 10 from
  its evolutionary heuristic, at a distance the page does not state. Not relied on.
