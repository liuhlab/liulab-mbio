---
search:
  exclude: true
---

# What a DMX cheatsheet page may print: the split, the primers, the two PCRs and the read-back

Research note for issue #630. The page is asked to carry three things — the oligo-pool block
layout and its length budget, the two-round PCR separation, and the read-back steps with their
depth floors. Each fact below carries its source and a verdict on who owns it.

## How to read this note

Three verdicts, and no fourth:

| Verdict | Means |
| --- | --- |
| **computed** | the package derives it from the build's own inputs; the page prints what a run produced |
| **note** | a research note holds it, read from a primary document; the page prints it with that citation |
| **nobody** | the documents were searched and state nothing. It does not go on the page |

**Dates.** The code and the research notes named here were read on **2026-12-16**. Every
primary document keeps the read date the note that holds it records — `reference_docs/` is
git-ignored and holds only its README in this clone, so no primary document was opened for this
note. Where a quotation appears below it is quoted from the note that already carries it, not
re-read from the source.

**One premise of #630 is wrong and one is incomplete.** 350 is not Twist's Multiplexed Gene
Fragments length (section 1.3), and `dmx0`/`dmx7` are not what amplifies the barcoded pool
(section 3.4).

## 1. The block layout and its length budget

### 1.1 Where the cap lives: a Build field, and everything else derived from it

**Verdict: a `Build` field, and nothing in the method.** `Build.oligo_length` is a required
field of `synbio.igga.project.Build` with no default — `read_build` raises naming it among the
missing when a build file omits it, and `_check_numbers` refuses a value at or below zero. It is
"how long one synthesised oligo of the pool may be", which is the whole oligo and not the
fragment.

There is **no fragment-length cap anywhere**. The fragment budget is derived in two steps:

1. `synbio.igga.cargo.design_pool` builds
   `OligoLayout(build.oligo_length, enzyme=SYNTHESIS_ENZYME, primers=len(ORTHOGONAL_SPLIT),
   primer_length=PRIMER_LENGTH)`, so the overhead is a function of the method's constants:
   `3 × 20 + 2 × (6 + 1) = 74` nt (`OligoLayout.overhead`).
2. `OligoLayout.budget` hands `mbio.split.split_cargo` a `Budget(oligo_length, 74)`, whose
   `span` is `oligo_length − 74`: "the most of the cargo one oligo carries, overhangs included".

The floor on a fragment is derived too. `Budget.minimum` defaults to `None`, and
`Budget.floor(4)` then takes `shortest_fragment(4) = 2 × 4 + 1 = 9` nt — whose docstring says
plainly that **"Nothing published sets a floor on a Golden Gate fragment, so this is the
package's own arithmetic"**. A caller who wants a longer floor sets `Budget.minimum`; no build
field reaches it.

| Fact | Value | Who owns it |
| --- | --- | --- |
| Oligo length | the build's own, required, no default | **computed** — `Build.oligo_length` |
| Oligo overhead | 74 nt at this method's constants | **computed** — `OligoLayout.overhead` |
| Templated span per oligo | `oligo_length − 74` | **computed** — `Budget.span` |
| Shortest fragment | 9 nt for a 4 nt overhang | **computed**, and the package says so itself |
| A published fragment floor | — | **nobody** |

The three method constants the overhead is built from are `synbio.igga.method.SYNTHESIS_ENZYME`
= `"BsmBI"`, `cargo.PRIMER_LENGTH` = 20, and `len(ORTHOGONAL_SPLIT)` = 3. `BsmBI` is `CGTCTC`,
top cut 7, so `OligoLayout.__post_init__` holds the spacer to `7 − 6 = 1` base, and
`SPACER = "A"`.

### 1.2 The layout the code produces, element by element

`mbio.bench.pools.OligoLayout`'s own docstring states it, and `build_oligo` assembles exactly
that string. Read 5' to 3' on the strand the oligo is ordered as:

| # | Element | Length | Where it comes from |
| --- | --- | --- | --- |
| 1 | P1 batch forward primer site | 20 nt | `forward[batch % len(forward)]`, written as given |
| 2 | `CGTCTC` | 6 nt | `layout.cutter.site` — BsmBI, facing inward |
| 3 | `A` | 1 nt | `layout.spacer`, the one base BsmBI cuts past its site |
| 4 | the span | ≤ `oligo_length − 74` | the cargo fragment, **its 4 nt overhang at each end included** |
| 5 | `T` | 1 nt | `reverse_complement(spacer)` |
| 6 | `GAGACG` | 6 nt | `reverse_complement(site)` — the second BsmBI, facing the other way |
| 7 | filler | whatever is left | `pad_bases`, seeded and screened |
| 8 | reverse complement of the P2 gene reverse site | 20 nt | `inner[place]` |
| 9 | reverse complement of the P3 batch outer site | 20 nt | `outer[batch % len(outer)]` |

So the ask's `P1-BsmBI-DMX_left_4bp-GOI-DMX_right_4bp-BsmBI-RandomStuffer-P2-P3` is right in
order and wrong in three details the page has to fix:

- **The two 1 nt spacers are missing from it.** They are not optional padding; the layout refuses
  a spacer that does not reach the enzyme's cut.
- **The two 4 bp overhangs are inside the span, not beside it.** `cargo_record` cuts the block
  back to "the overhang the part enters on through the cloning scar", and `design_pool` then
  passes `reserved=(cargo[:4], cargo[-4:])`. They are the cargo's own first and last four bases,
  which is why `ap1-demo-project.md` §4.2 insists an overhang is "4 nt of the part rather than
  overhead".
- **Only the first and last fragment of a block carry them.** A block in *n* pieces has *n − 1*
  internal junctions whose four bases the split chose on ligation fidelity, and an internal
  overhang belongs to the two fragments it joins. `sum(span) = L + 4(n − 1)`
  (`ap1-demo-project.md` §4.2; `mbio.split`'s module docstring states the same identity).

**Which four bases the outermost two are: `AGGA` and `TTCC`** — the method's cargo interface.
`synbio.igga.method.INTERFACE_OVERHANGS["cargo"] == ("AGGA", "TTCC")`, read off `IGGA`'s own
external stuffers and checked at import by `_check_interface`. They are the same two overhangs
the DMX vector's BsmBI cut leaves (`dmx-destination.md` §1, measured on DMX0001:
"`BsmBI 362-792 (430 bp) AGGA/TTCC`"). So "DMX_left_4bp" is `AGGA` and "DMX_right_4bp" is `TTCC`,
and they are the same four bases in the oligo, in the entry vector and at the head of the
barcode chain. **Verdict: computed**, and cross-checked against a measured record.

### 1.3 Where 350 comes from — Twist Oligo Pools, not Multiplexed Gene Fragments

**Verdict: note, and #630's guess is wrong.** 350 is the top of Twist's **Oligo Pools** length
range. `synthesis-and-assembly.md` §3 records, of the two Twist Oligo Pools documents held:
both "give only '20–350 nucleotides' and state no spread".
`oligo-pool-pcr-cycles.md` carries the same range beside the product, "**Oligo Pool** — 20–350
nt, single-stranded, delivered at femtomole levels", and its comparison row sets the two products
side by side: Multiplexed Gene Fragments arrive "double-stranded, 301–500 bp, ≥200 ng", oligo
pools "single-stranded, 20–350 nt, femtomole levels".

Multiplexed Gene Fragments matter here only as the product whose rule **does not** apply. The
15% length-spread gate is theirs, quoted verbatim in `synthesis-and-assembly.md` §3 from their
design guidelines: "The shortest fragment in your pool must be no more than 15% shorter than the
longest fragment." The same section states the finding that follows: "**No vendor publishes a
length-spread rule for an ssDNA oligo pool at all.**"

350 is also a price-band edge. `ap1-demo-project.md` §4.5 records the 301–350 nt band and §9.2
the consequence: "350 is the top of its price band, so the length cannot drift upward without
crossing a tier." `pool_item` reports that as headroom and nothing optimises it — `pools.py`'s
module docstring: "Price steers nothing here."

### 1.4 Default, or whatever the build names

**The page prints what the build names.** There is no default to print: `oligo_length` is a
required field, and `ap1-demo-project.md` §9.2 settles the status of 350 itself — "**Why 350 and
not 300: the lab changed it.** This is a build decision and not a method constant". The same
note's §4.4 adds the reason the number is not arbitrary for that build: at 350 no AP-1 block
exceeds five fragments where one needs six at 300, and "any oligo of **307 nt or more** holds
every part to five fragments".

So, for the page: print the build's own length, and if a worked example is wanted, print 350 as
**the AP-1 demo build's** length with Twist's 20–350 nt range beside it as the vendor ceiling it
sits at. Printing "350 bp default" would state as a method constant a number the method does not
hold, and would also print bp where the product is single-stranded and measured in nt.

### 1.5 The random stuffer: what it is and why it is there

**Verdict: computed, with a sourced reason.** `pad_bases` draws
`oligo_length − (20 + 6 + 1 + len(span) + 1 + 6 + 20 + 20)` bases from a seeded
`random.Random(seed)`, base by base, refusing any base that completes a reserved recognition
site or an orthogonal primer sequence in the context it lands in — including a motif the join
with its neighbours spells. `build_oligo` then reads the finished oligo once more as a whole and
refuses one carrying more than its two designed BsmBI sites, or any site "its span did not
carry". The enzymes screened against are `build.reserved_enzymes`, which is the method's own
`BsmBI` plus whatever the build adds, and a build "adds and never replaces".

Why it is there, in two parts:

- **A vendor synthesises a pool at one length.** `pools.py`'s opening line says the oligo "needs
  … filler, because a vendor synthesises a pool at one length and holds every member to a narrow
  band around it."
- **Padding to one length is the lab's rule, argued against a floor that did not apply.**
  `ap1-demo-project.md` §9.2 is explicit: "Not the vendor's 15% uniformity rule: that belongs to
  Multiplexed Gene Fragments, a different product … Only its justification was borrowed." The
  live reason is Freschlin's lost replicates, which is what the screen is for.

Where it sits: "Filler sits between the 3' BsmBI recognition site and P2, outboard of the cut, so
it never enters the product" (§9.2), which is element 7 above.

**The published picture of this is Lund 2024 Figure 2A**, as `figure-sources.md` records:
four oligo layouts drawn as coloured bars, each reading `Barcode 1` | `BsaI` |
`Fragment sequence` | `BsaI` | and then `Barcode 2` and `Stuffer` in the two possible orders,
labelled "200 nt outside", "200 nt full", "300 nt outside" and "300 nt full", with `Barcode 2`
printed upside down to show it lies on the other strand. The Baker diagram omits the stuffer
entirely; Lund's figure is where it appears.

## 2. The two-round PCR

### 2.1 P1, P2 and P3 against the code's role names — the mapping the page labels

**Verdict: computed, and the code already names the roles in the ask's own letters.**
`synbio.igga.method.ORTHOGONAL_SPLIT` is:

```python
ORTHOGONAL_SPLIT: tuple[tuple[str, int], ...] = (
    ("P2 gene reverse", 96),
    ("P1 batch forward", 35),
    ("P3 batch outer", 34),
)
```

`cargo._allot` destructures that tuple in order as `inner, forward, outer`, so:

| The ask | The code's role name | The role string | Count | What it indexes |
| --- | --- | --- | --- | --- |
| P1 | `forward` | `"P1 batch forward"` | 35 | the batch, shared by both rounds |
| P2 | `inner` | `"P2 gene reverse"` | 96 | one block inside its batch |
| P3 | `outer` | `"P3 batch outer"` | 34 | the batch, with P1 |

The two rounds follow from `design_pool`'s own assignment, `head = (forward[...],)` and
`tail = (inner[place], outer[...])`:

- **Round 1, PCR1 = P1 + P3 = `forward` + `outer`.** `PoolPlan.batches` returns one `Batch` per
  distinct `(forward, outer)` pair, documented as "the pair PCR1 pulls the whole batch out of the
  pool by". It is read back off the oligos rather than worked out again, "so a batch here and an
  oligo on the sheet cannot disagree".
- **Round 2, PCR2 = P1 + P2 = `forward` + `inner`.** `PoolPlan.inner_pairs` is "Each pair PCR2
  pulls one block out of its batch by: the batch forward, the block inner".

165 primers in all, and `_check_batch` refuses a `batch_size` above 96 because "one batch is
exactly one plate of PCR2".

The published diagram agrees, and `figure-sources.md` §1 describes it row by row from
`long_fragment_GGA/Baker Lab Strategy.png`: row 1 "PCR1 is therefore the outer pair, `Primer 1`
with `Primer 3`, and its product still carries the `Primer 2` site"; row 2 "the same forward
arrow over `Primer 1`, but the reverse arrow now sits under `Primer 2` … `Primer 3` is drawn but
unused"; row 3 the Golden Gate, where "the `Primer 3` box is gone, consumed by PCR2" and "A thick
red vertical tick sits at each boundary between a primer box and the fragment: the Type IIS cuts,
inboard of both primer sites."

**Provenance: unpublished.** `figure-sources.md`'s *Where a source is thin* records it as such —
"`Baker Lab Strategy.png` is the only description of it we hold", "no published sequence for the
two universal flanking primers, and no source text beyond that image and `dmx/jason_email.md`",
"Qian 2026 does not document the scheme", and "nothing in `reference_docs/` would close it,
because the scheme appears to be unpublished." The correspondence is quoted with permission. The
page must label the scheme as the Baker lab's, unpublished, and cite no paper for it.

### 2.2 Where the primer sequences are allotted from

**Verdict: note for the set, computed for the split, and the sequences are the user's file.**

The set is Subramanian, Russ and Ranganathan 2018, *Synth. Biol.* **3**, ysx008,
[doi:10.1093/synbio/ysx008](https://doi.org/10.1093/synbio/ysx008). `synthesis-and-assembly.md`
cites **Supplementary Table 1** (the primers and their keep or drop calls) and **Supplementary
Table 2** (the cross-talk matrix) — so the sequences are Table 1's and Table 2 is the
orthogonality evidence, not a second source of sequences.
`synthesis-and-assembly-materials.md` inventories it as "185 primers of 20 nt, 165 of them in the
orthogonal set".

Two things the page should carry with it:

- **The set's size is contested and the repo uses 165.** "the supplement keeps 165 rows, the
  abstract says 166" (`synthesis-and-assembly.md` §6.3; `ap1-demo-project.md` §9.3 repeats it and
  lists it among that build's open items). The 96 / 35 / 34 split is over the 165 held.
- **The package ships no sequence.** `cargo.read_primers` reads a two-column `name`/`sequence`
  tab-separated sheet the user holds, in role order, and `Build.primers` is the path to it:
  "Without one no oligo can be written, because the sites are templated on it."

**The split across the three roles is ours, not Subramanian's** — `synthesis-and-assembly.md`
lists "The split of that set across the three roles" under *Subramanian et al. — ours*. 96 is the
only one of the three with a reason: it "makes one batch exactly one plate of PCR2". **Verdict on
35 and 34 specifically: nobody** — "An even three-way split was supported by nothing", and the
same section notes the set "is **not yet ordered**, so the split is an order specification".

### 2.3 Why two rounds rather than one — what each round separates

**Verdict: note.** Each round drops the complexity of the tube by one level, and the levels are
the only thing published about it. `figure-sources.md` §1, from the diagram's own captions:

- Row 1, PCR1: "All fragments for 96 genes per well / hundreds oligos per well".
- Row 2, PCR2: "All fragments for single gene per well / ~1-8 oligos per well".

and the reading: "The outer pair pulls a whole 96-gene subpool out of the chip; the inner pair,
sharing the same forward primer, pulls one gene out of that subpool … The well's complexity falls
from hundreds of oligos to one to eight between the two PCRs, which is the whole point of the
second reaction."

So: **round 1 separates batch from pool; round 2 separates one block from its batch.** One round
cannot do both, because every fragment of one block shares one primer pair — a single
amplification off the whole pool would hand the assembly every block's fragments at once.

What the second round buys is paid for in reactions rather than primers:
`figure-sources.md` records the cost from the `long_fragment_GGA` README as "N + 1 reactions per
96 genes, bought in exchange for a primer inventory that stops growing with the library."

The scale anchors — "hundreds" and "~1-8" — are that library's, not a rule.
`ap1-demo-project.md` §9.4 derives this build's: one PCR1 holding 152 pieces, then 72 PCR2
reactions. Both are computed per run from the split.

### 2.4 The BsmBI cut into the entry vector

**Verdict: computed, on both sides of the junction.** Both BsmBI sites on the oligo face inward,
so "the cuts fall at the span's two ends and the filler is outboard of the 3' one"
(`OligoLayout`). The primer sites therefore leave with the cut and never enter the product —
`figure-sources.md`: "Because both Type IIS cuts lie inboard of the primer sites, the primer
sites leave with the cut and the fragments join without them."

The vector side is measured. `dmx-destination.md` §1 reports DMX0001 as 5,839 bp circular with
BsmBI at 367 R and 785 F, and "Both enzymes give up the same piece: `BsaI 362-792 (430 bp)
AGGA/TTCC`, and `BsmBI 362-792 (430 bp) AGGA/TTCC`", measured with `mbio.sites` rather than read
off the map. `figure-sources.md` §2, describing Qian 2026 Supplementary Fig. 4 at base level,
says the same from the paper's side: "BsmBI opens it for pool entry, on `AGGA` and `TTCC` … ccdB
kills anything that keeps the cassette, so an empty vector never reaches a colony." The gene
lands in frame between a fixed N-terminal `MGSQG` and a C-terminal `GSDHW`, a His tag and a stop.

One caution for a page that draws the overhangs: DMX0002 "carries the same cassette on the
opposite strand, so its cut ends read `GGAA` and `TCCT` — the same two overhangs seen from the
other side".

### 2.5 What nobody states about the two PCRs

| Fact | Status |
| --- | --- |
| PCR1 cycle count for this lab's polymerase | **nobody** — `Build.pcr1_cycles` has no default, "nobody published either, so a build stating neither prints the band Twist gives for another polymerase and no PCR2 count at all" |
| PCR2 cycle count | **nobody**, same field, same reason |
| The vendor's band, which is what a build with no count prints | **note** — 12–14 cycles at 151–350 nt, 10–12 at 100–150, 6–10 at 20–100, from the two Twist guides (`oligo-pool-pcr-cycles.md` §2) |
| The two universal flanking primers' sequences | **nobody** for the Baker scheme, per the gap above |

## 3. The read-back steps, in order

### 3.1 From the GOI in the DMX entry vector to ONT reads

`synbio.dmx.steps.validation_steps` writes these, three sections — "Array and pick", "Mark every
well", "Call the wells" — with the route's own marking in the middle. The numbers are
`synbio.dmx.method`'s, and the method module cites `Qian SI` beside each. The barcode ligation
route, which is the one the ticket's chain describes:

| # | Step | Vessel | Parallel or sequential |
| --- | --- | --- | --- |
| 1 | Array each design as its own spot on a 25 cm BioAssay plate; grow overnight at 37 °C on the vector's own drug | a new plate; "The archive is untouched: this reads a copy of it" | parallel across designs, one spot each; about 2,500 colonies a plate |
| 2 | Pick 4 colonies a design into 60 µL low-salt LB in 384-well plates with the QPix XE picker; fill one quarter of a plate before starting the next; grow overnight at 37 °C | new plates, one well a colony — these stay as the stock | parallel across wells, sequential by quarter-plate |
| 3 | Invert the picked plates 30 min, then move 2 µL of each well into a 1536-well plate with the ECHO 525 | **different plate**; 4 picked plates to 1, a 2 µL aliquot of 60 µL | parallel across wells; sequential plate by plate |
| 4 | Seal with foil, vacuum-bag, hold at 98 °C for 30 min, cool, unbag, peel | **same plate and same well as step 3** | parallel: one bath, one plate |
| 5 | Add one barcode from each of the 4 kit groups by the well's own address, make up to 3.5 µL, seal, spin, run the program | **same well again** — the lysate is the template | parallel across all wells of the plate |
| 6 | Pool each barcoding plate into its own reservoir by inverting and spinning at 200 × g; clean up across 2 miniprep columns; amplify each cleaned pool with the kit's own flanking primer pairs, one reaction a pair; gel-extract and pool | **a different vessel, and the wells stop being separate here** | the three amplicon reactions are parallel separate tubes, then pooled |
| 7 | Sequence the pool on ONT | a different vessel again | one flow cell carries 24 plates' worth of address space |
| 8 | Demultiplex by address, call a consensus a well, compare base for base with that well's design, reformat compacting out failures | computational | per well |

Volumes and instruments for 3 to 6 are `bench-numbers.md` Day 4.1, read from Qian SI: 2 µL of
culture a well; ECHO 525; 30-minute inversion; Axygen foil `Fisher #PCR-AS-600` then a
vacuum-sealed bag; 98 °C for 30 minutes; 2 ng of each of the four UMIs, 8 ng total, in 0.5 µL;
0.5 µL water; a 0.5 µL mastermix of 0.4 µL 10× T4 ligase buffer, 1.2 U BsaI-HFv2 and 40 U
Salt-T4 DNA ligase; **3.5 µL** a well; pooling by inverting and spinning at 200 × g; and "two
columns per 1536-well plate, because one saturates". All **note**, all one document.

The counts are **computed**: `Validation.wells` is designs × colonies, `Validation.picked`,
`compressed`, `compressions` and `pooled` lay out the plates and the moves, and
`Validation.groups` optionally gives each fragment count its own plates. Which designs are read
at all is `validated(designs, floor)` against `Build.validate_from`, which has no default:
"`mbio.bench.readback.clean_colony_chance` gives a design's chance of a clean colony, not the
chance worth paying to check."

**The index PCR route replaces steps 3 to 6** with: move 1 µL of each well into its 96-well
index plate, one quarter of a picked plate a pass; add 7 µL of master mix and 2 µL of the pair
the well's address names, for 10 µL a well; cycle 35 times — 10 touching down from 68 to 63.5 °C
at 0.5 °C a cycle, then 25 at 68 °C, 2 min extension; then pool each index plate on its own and
clean it up. `route-b-index-pcr.md` §2 holds those, read from LevSeq SI.

### 3.2 Where the design meets the barcode vectors, and in what — not in bacteria

**Verdict: note, and the answer is no.** It happens **in heat-lysed bacterial lysate, in vitro**,
on a throwaway 2 µL aliquot of the well's culture. The whole of
`synthesis-and-assembly-barcode-kit.md`'s closing section is on this point: "Barcoding happens in
heat-lysed cell lysate on a throwaway aliquot, and the product is PCR-amplified for sequencing,
so a barcoded molecule never has to grow. The culture in the well is the stock and is untouched."
`synthesis-and-assembly.md` §3 lists the same thing among what the design inherits from Qian:
"Barcoding in heat-lysed lysate on a throwaway aliquot, so a barcoded molecule never grows."

No transformation, no colony and no selection follows it. The next thing that happens to the
molecule is a PCR.

**Five pieces join, in one 3.5 µL well.** `dmx.method.barcode_ligation_pieces()` returns
`GROUPS + 1 = 5`, and its docstring says why: "A well holds one colony's lysate, so its design is
a single closed plasmid however many fragments built it, and that plasmid is the piece shutting
the circle the kit's barcodes chain across." The enzyme is
`dmx.method.LIGATION_ENZYME = "BsaI"` — one of the three jobs the kit's BsaI does on the DMX
vector, which the barcode-kit note lists as plate barcoding, releasing cargo as an iGGA donor,
and releasing cargo into the working vector.

**The address is derived, never looked up.** `ROUTE_LIGATION` has
`well_axes=(24, 24, 24)` and `plate_axis=24`: three groups name the well and the fourth goes
across the whole plate from a reservoir, giving `wells_per_plate` 13,824 against the 1,536 a
compressed plate needs. **Computed.**

### 3.3 Which four bases join what to what

`synbio.dmx.kit.CHAIN = ("AGGA", "GTTC", "CCTT", "TCAG", "TTCC")`, "read on the strand the cargo
reads on, so the four barcodes assemble in one order and none can be left out". The
barcode-kit note draws it:

```text
AGGA ── BC1 ── GTTC ── BC2 ── CCTT ── BC3 ── TCAG ── BC4 ── TTCC
```

Element by element, with the design closing the circle:

| Overhang | Joins | Owner |
| --- | --- | --- |
| `AGGA` | the design's 5' end to group 1's barcode | the method's cargo interface, shared with the vector's own BsmBI cut |
| `GTTC` | group 1 to group 2 | the kit's |
| `CCTT` | group 2 to group 3 | the kit's |
| `TCAG` | group 3 to group 4 | the kit's |
| `TTCC` | group 4 back to the design's 3' end | the method's cargo interface |

`_check_kit` enforces the adjacency on any file a user supplies: one overhang pair per group
across all 24 members, and group *n*'s 3' overhang equal to group *n+1*'s 5'.

**Two cautions the page has to carry.** First, strand: the barcode-kit note records that measured
against the four depositor maps on 2026-10-06 "the map strand runs the other way,
`TTCC`-BC4-`TCAG`-BC3-`CCTT`-BC2-`GTTC`-BC1-`AGGA`, and the extracted table is the reverse
complement of the map … any statement of the chain has to say which strand it means." The code
says so too, and `_check_kit` is checked strand-agnostically. Second, each barcode is 97 bp with
one layout, `GGTCTCA [oh5] [25 nt constant] [25 nt UMI] [25 nt constant] [oh3] CGAGACC`, all 96
UMIs distinct — and the sequences are **not shipped**: `read_kit` reads a copy the user holds, or
`LIULAB_SYNBIO_DMX_BARCODES` names one.

### 3.4 How the pool is amplified, and which primers do it

**Verdict: note, and #630's premise needs correcting.** The amplification is **three separate
reactions with the three published DMX primer pairs**, not a single `dmx0`/`dmx7` reaction.
`bench-numbers.md` Day 4.1, from Qian SI: "25 µL, one per primer pair (DMX1/2, DMX3/4, DMX5/6),
run separately", 12.5 µL 2× KAPA HiFi HotStart Ready Mix, 1.25 µL of each primer at 10 µM, 20 ng
of purified template, "95 °C 3 min; **10 cycles** of 98 °C 20 s / 65 °C 15 s / 72 °C 40 s; 72 °C
1 min; 4 °C hold", then 1% agarose, bands cut with Zymoclean, eluted in 9 µL and pooled, and
Qubit dsDNA HS. The step text in `dmx/steps.py` says the same in bench words: "Amplify each
cleaned pool with the barcode kit's own flanking primer pairs, one reaction a pair", with the
reason as a note — "Each pair starts at a different barcode, so every amplicon still carries the
design and all four barcodes."

Why three rather than one: the barcode-kit note's amplicon table. Each pair enters the same
circle at a different rotation, so each amplicon carries the design plus all four UMIs —
`2-3-4-dmx7-design-dmx0-1`, `3-4-dmx7-design-dmx0-1-2`, `4-dmx7-design-dmx0-1-2-3`.

**What `dmx0` and `dmx7` actually are.** They are the two constants flanking the design inside
every one of those amplicons — group 4's 3' constant and the reverse complement of group 1's 5'
constant, "which exist only after barcoding because they come from the barcodes"
(`dmx.kit`). `DMX7 = "ATCGGTGACGGCGATTCTCACATTT"` reads forward into the design and
`DMX0 = "TTTGATACGCAGGAAGATGGCCCAC"` reverse into it; both 25 nt, 48% and 52% GC, 70.7 and
71.5 °C in Q5 buffer. **The names are the paper's and the sequences are ours by derivation** —
"The paper publishes no sequence for either, so a mismatch against the authors' intent would show
as a failed amplification, not a wrong result." A page may name them as the flanking primers and
must not present them as Qian's published sequences, nor as the pair that amplifies the pool.

The ONT read-out itself, from Qian SI Day 4.2 by way of `bench-numbers.md`: 200 fmol of the
pooled amplicons, Ligation Sequencing Kit V14 `SQK-LSK114`, MinION R10.4.1 `FLO-MIN114`, or a
Flongle `FLO-FLG114` for a small library; everything between input and loading is "according to
the manufacturer's protocol" and **not restated by Qian**. Basecalling is Dorado 0.9.1,
super-accuracy. **Reads per flow cell to budget: nobody** — "no public ONT page gives an output
figure for a flow cell."

### 3.5 The two depth floors, in the words their notes record

**Barcode ligation — 150 reads.** `bench-numbers.md` Stage 3, Day 4.2, row "Reads per well to
call a pass, Route A": *"consensus called only where depth is above 150 — Qian's, a
consensus-calling cutoff that the method page reads as the floor ('What counts as a pass')"*,
sourced to *Qian SI, "Generation of consensus sequences"*. The code carries it as
`ROUTE_LIGATION.wanted_reads = 150` with `tolerable_reads = None`, and its own docstring is
careful about what the number is: "Qian publishes a consensus depth above 150 … so neither route
calls a well landing exactly on it. A build may raise it." A well is called **above** 150, and
this route has **no warn band**.

**Index PCR — 20 wanted, 10 tolerable.** `bench-numbers.md` records it as "above 20 wanted, above
10 tolerable", sourced to the LevSeq SI checklist and `route-b-index-pcr.md` §6, which holds the
quotations: the per-well quality checklist requires *"Alignment Count: Must be >20 for each
well"*; the article recommends 20 reads *"as strand bias may impact calling accuracy"* and warns
below 20; Figure S1E puts the bottom at *"at less than 10 reads we can't detect true positives"*,
with variants detected at >99% with 10 reads up to a 20% sequencing error rate in simulation.
`route-b-index-pcr.md` §6 also records that the boundary at exactly 20 was contested and settled:
"**the SI governs** … So a well at exactly 20 is called and warns", and "**10 is inside the
tolerated band**". The code is `ROUTE_INDEX_PCR.wanted_reads = 20`, `tolerable_reads = 10`, and
`depth_check` gives no verdict below 10, warns from 10 up to 20, and passes above 20.

**The page must not frame these as strict versus lenient.** `bench-numbers.md` states it
directly: "**The two depth floors in the table above are not a strict-versus-lenient pair.** Both
were read on the same ONT kit and flow cell — SQK-LSK114 on FLO-MIN114 — so the platform is not
what separates them. What does: 150 is a consensus-calling parameter in Qian's pipeline and 20 is
a criterion on a human QC checklist; Qian counts reads surviving a Q15 and 400-1000 bp filter
after a 10-cycle high-fidelity amplification of a pooled plate, while LevSeq counts alignments
from a 35-cycle Taq reaction run in each well; and LevSeq's lower mark is simulated."

Three things about the floors that are **nobody's**: how 150 was arrived at ("Nothing published
says how 150 was arrived at"); the depth either published run actually achieved ("neither paper
reports the depth its own run achieved"); and, for index PCR, LevSeq's second criterion, a mean
error below 10%, which `ROUTE_INDEX_PCR`'s comment names as a hole this package does not judge —
"a well reaches this package as a read count and a consensus call."

### 3.6 One disagreement a page must not paper over

The barcode ligation step's **cycling in the package is not Qian's**. Qian SI Day 4.1 gives
"37 °C 60 min; 60 °C 5 min; 4 °C hold" — isothermal, which is the whole of the route's
instrument-count argument in `route-choice.md` §2.1 ("barcode ligation sits at 37 °C for an hour
and then 60 °C for five minutes, so a whole 1536-well plate marks in one incubator"). But
`barcode_ligation_program()` returns `mbio.bench.goldengate.assembly_program` for BsaI at five
fragments, which is **30 cycles of 37 °C 60 s / 16 °C 60 s, then a 60 °C end soak**, cited to the
ligase master mix's own protocol.

Both are sourced, and the cycling is a chosen departure, recorded in `bench-numbers.md` (Day 4.1)
and stated by the step's own note, which cites Qian. A cheatsheet claiming the route needs no
thermocycler while printing a 30-cycle program would be wrong on its face. No page claims it: the
step prints the cycled program with Qian's hold beside it, each cited to the document it is read
from, the route comparison gives the no-thermocycler advantage to the published route, and the
equipment a run asks for names a thermocycler taking the 1536-well plate.

## Numbers that must not go on the page

| Number | Why not |
| --- | --- |
| "350 bp default" | no default exists, the product is measured in nt, and 350 is a build's choice at a vendor ceiling |
| Twist's 15% length-spread rule | a Multiplexed Gene Fragments rule; no vendor publishes one for an ssDNA oligo pool |
| Any PCR1 or PCR2 cycle count presented as the method's | **nobody**; a build states its own or the page prints Twist's band for another polymerase |
| A fragment-length floor presented as published | the 9 nt floor is the package's own arithmetic and says so |
| A published sequence for the Baker scheme's flanking primers | **nobody** |
| `dmx0`/`dmx7` as Qian's published sequences, or as what amplifies the pool | the names are the paper's, the sequences are ours by derivation, and the pool is amplified by DMX1/2, DMX3/4, DMX5/6 |
| Reads per flow cell | **nobody**; no public ONT page gives one |
| Either depth floor as "strict" or "lenient" | the two notes both refuse that framing |
| Qian Fig. 4c's 93 / 70 / 92% Sankey shares | a measurement of one run of 4,608 wells; `figure-sources.md` — "a Sankey with no numbers behind it is decoration" |

## Sources

Read on **2026-12-16** in this repository, at `fc22e7e`:

- `src/mbio/split.py` — `Budget`, `shortest_fragment`, `fewest_pieces`, `split_cargo`.
- `src/mbio/bench/pools.py` — `OligoLayout`, `SPACER`, `pad_bases`, `build_oligo`, `pool_item`.
- `src/synbio/igga/cargo.py` — `design_pool`, `cargo_record`, `read_primers`, `_allot`,
  `PoolPlan.batches`, `PoolPlan.inner_pairs`, `PRIMER_LENGTH`.
- `src/synbio/igga/method.py` — `SYNTHESIS_ENZYME`, `ORTHOGONAL_SPLIT`, `INTERFACE_OVERHANGS`,
  `IGGA`.
- `src/synbio/igga/project.py` — `Build` and its field documentation.
- `src/synbio/dmx/kit.py` — `CHAIN`, `DMX0`, `DMX7`, `read_kit`, `_check_kit`.
- `src/synbio/dmx/method.py` — `Route`, `ROUTE_LIGATION`, `ROUTE_INDEX_PCR`, `depth_check`,
  `Validation`, `LIGATION_ENZYME`, `barcode_ligation_pieces`, `barcode_ligation_program`, and the
  Day 4.1 and LevSeq constants.
- `src/synbio/dmx/steps.py` — `validation_steps` and the step text both routes print.
- `src/mbio/bench/goldengate.py` — `assembly_program`.
- `src/mbio/data/enzymes.json` — BsaI `GGTCTC` and BsmBI `CGTCTC`, top cut 7, overhang 4.

Research notes this one rests on, each carrying its own read dates for the primary documents:

- `docs/research/figure-sources.md` — the Baker diagram row by row, Lund 2024 Figure 2A, Qian
  2026 Supplementary Fig. 4 and Fig. 4, and the record that the three-primer scheme is
  unpublished.
- `docs/research/synthesis-and-assembly.md` — what each source contributes, the Twist product
  bands and the 15% rule's scope, the Subramanian set and the 165/166 discrepancy, the
  three-primer architecture as inherited.
- `docs/research/ap1-demo-project.md` — §4.2 the 74 nt overhead and the span arithmetic, §4.3 the
  fragment counts, §4.5 the price bands, §9.1 the oligo layout, §9.2 the padding rule and why
  350, §9.3 the 96/35/34 split.
- `docs/research/oligo-pool-pcr-cycles.md` — the two Twist guides, the 20–350 nt range, the cycle
  bands, and the Oligo Pool against Multiplexed Gene Fragments comparison.
- `docs/research/synthesis-and-assembly-barcode-kit.md` — the 96 barcodes, the chain and its
  strand caveat, the group-to-primer mapping, `dmx0`/`dmx7`, the three amplicon pairs, and the
  lysate point.
- `docs/research/dmx-destination.md` — DMX0001 measured, the `AGGA`/`TTCC` cargo piece, the
  rebuild.
- `docs/research/bench-numbers.md` — Stage 3, Days 3, 4.1 and 4.2: picking, compression, lysis,
  the lysate reaction, the three amplicon PCRs, the ONT read-out, and both depth floors.
- `docs/research/route-b-index-pcr.md` — §2 the per-well index PCR, §6 the depth floor and the
  boundary at 20.
- `docs/research/route-choice.md` — §2.1 the instrument-count argument, §4 the two floors
  compared.
- `docs/research/synthesis-and-assembly-departures.md`,
  `docs/research/synthesis-and-assembly-materials.md` — D10 and the orthogonal set's inventory.

Primary documents cited through those notes:

- Qian, Z. et al. Accelerating protein design by scaling experimental characterization.
  *Nat. Commun.* **17**, 9945 (2026).
  [doi:10.1038/s41467-026-76740-9](https://doi.org/10.1038/s41467-026-76740-9).
- Long, Y. et al. LevSeq: rapid generation of sequence-function data for directed evolution and
  machine learning. *ACS Synth. Biol.* **14** (1), 230-238 (2025).
  [doi:10.1021/acssynbio.4c00625](https://doi.org/10.1021/acssynbio.4c00625).
- Lund, S., Potapov, V., Johnson, S. R., Buss, J. & Tanner, N. A. *ACS Synth. Biol.* **13**,
  745-751 (2024). [doi:10.1021/acssynbio.3c00694](https://doi.org/10.1021/acssynbio.3c00694).
  Figures 1 and 2A.
- Subramanian, S. K., Russ, W. P. & Ranganathan, R. A set of experimentally validated, mutually
  orthogonal primers for combinatorially specifying genetic components. *Synth. Biol.* **3**,
  ysx008 (2018). [doi:10.1093/synbio/ysx008](https://doi.org/10.1093/synbio/ysx008),
  Supplementary Table 1 (the primers and their keep or drop calls) and Supplementary Table 2
  (the cross-talk matrix).
- Takacsi-Nagy, O. et al. *Cell* **189**, 1-20 (2026).
  [doi:10.1016/j.cell.2026.07.054](https://doi.org/10.1016/j.cell.2026.07.054). Figure S1A.
- The Baker lab's three-primer diagram and the correspondence behind it: unpublished, held under
  `reference_docs/` and quoted with permission. No paper documents the scheme.
