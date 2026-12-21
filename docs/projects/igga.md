# iGGA: a barcoded combinatorial library

Iterative Golden Gate appends one list of parts a round, so a few dozen proteins become
thousands of plasmids. Each part carries an 11 bp barcode at its junction, so sequencing a
member says which protein sits at every position. One command designs the synthesis order,
draws the barcodes, simulates the rounds, sizes the colonies each round needs and writes the
bench protocol.

The run below starts from the proteins. If you hold parts someone has already made, or want the
fragments on their own, [where to start](starting-points.md) says which verb to type instead.

[The iGGA cheatsheet](../cheatsheet/igga.html) is one A4 sheet to print and keep at the bench:
one round as a ledger of reactions, the three stuffers at base level, and how the barcode block
reads.

## When to use it

- Two or more lists of protein or DNA parts, and you want every combination as a plasmid.
- You want a member read back from sequencing alone, with nothing to look up.
- The library is too large to build member by member.

Use [Golden Gate assembly](../methods/golden-gate.md) for one defined construct instead, and
[DMX](dmx.md) to read picked wells back.

## What you need

The proteins, and nothing else that is yours to write. Their record names carry the groups, the
method sets every dial, and the records this lab keeps on its own shelf are read from the folder
the proteins sit in. A **project** is the chain of protocols; a **build** is one run's choices,
and the project works one out for each of its two stages. The run below uses files that ship
with the repo. Copy them to start one of your own.

| Input | What it is |
| --- | --- |
| [parts.fasta](../examples/ap1-library/parts.fasta) | 72 proteins, 24 for each of the N, DBD and C positions. The name says the position; no overhang, stuffer, barcode or codon is given |
| [overrides.json](../examples/ap1-library/overrides.json) | the four things this lab measured on its own bench, which no method value can stand in for: the two primer-plate volumes, the vendor's price bands, the linkage fidelity and the vector mass the last tube takes |
| [vector.gb](../examples/ap1-library/vector.gb), [carrier.gb](../examples/ap1-library/carrier.gb) | the destination the first round opens, and the plasmid each part is seated in. Leave the carrier off the shelf and nothing is seated, which is what a lab holding its parts wants |
| [working-vector.gb](../examples/ap1-library/working-vector.gb) | the backbone the finished library ends in. Swap in your own and name a site in it |
| [primers.tsv](../examples/ap1-library/primers.tsv), [prices.csv](../examples/ap1-library/prices.csv) | the orthogonal primer set the pool is amplified by, and what this lab pays for each thing the run buys. Replace every price row with your own quote |

Each shelf record is read under the name the method gives it: `vector`, `entry-vector`,
`working-vector`, `carrier` and `primers`. The first two are needed; the rest leave a hole where
the lab keeps none.

## Run it

```bash
pixi run synbio project plan docs/examples/ap1-library/parts.fasta --out ap1/ \
  --settings docs/examples/ap1-library/overrides.json \
  --working-site EGFP --prices docs/examples/ap1-library/prices.csv
```

`--working-site` says where the ccdB cassette goes in a backbone carrying none; `--prices`
points at the price list this lab holds. The run states its design in one line, then every
file:

```text
AP-1 DESynR: N 24, DBD 24, C 24, 72 blocks to order, 13,824 constructs in 3 rounds, checks pass
ap1/settings.json
ap1/synthesis/parts.tsv
ap1/synthesis/barcodes.tsv
ap1/synthesis/changes.tsv
ap1/synthesis/entry-vector.dna
ap1/synthesis/protocol/project.json
ap1/synthesis/protocol/index.html
ap1/synthesis/protocol/01-part-carrier.html
ap1/synthesis/protocol/02-primer-plates.html
ap1/synthesis/protocol/03-cargo-ordering-and-pool-preparation.html
ap1/synthesis/protocol/04-fragment-assembly.html
ap1/synthesis/protocol/05-dmx-validation-barcode-ligation.html
ap1/synthesis/protocol/05-dmx-validation-index-pcr.html
ap1/synthesis/protocol/reagents.html
ap1/synthesis/protocol/references.html
ap1/synthesis/protocol/oligo-map.html
ap1/synthesis/protocol/entry-vector-map.html
ap1/synthesis/pool.tsv
ap1/synthesis/pool-primers.tsv
ap1/synthesis/oligo.dna
ap1/synthesis/dmx-barcode-assignments.tsv
ap1/synthesis/dmx-readback-primers.tsv
ap1/synthesis/checks.json
ap1/synthesis/checks.html
ap1/synthesis/parts.json
ap1/igga/barcodes.tsv
ap1/igga/destination.dna
ap1/igga/entry-vector.dna
ap1/igga/round-1.dna
ap1/igga/round-2.dna
ap1/igga/product.dna
ap1/igga/working-vector-ccdb.dna
ap1/igga/protocol/project.json
ap1/igga/protocol/index.html
ap1/igga/protocol/01-igga.html
ap1/igga/protocol/02-final-cargo-ligation.html
ap1/igga/protocol/reagents.html
ap1/igga/protocol/references.html
ap1/igga/protocol/destination-map.html
ap1/igga/protocol/round-1-map.html
ap1/igga/protocol/round-2-map.html
ap1/igga/protocol/product-map.html
ap1/igga/library-read-primers.tsv
ap1/igga/checks.json
ap1/igga/checks.html
ap1/overview.json
ap1/overview.html
```

Two folders, and each stands alone. `synthesis/` is everything up to one clone a design;
`igga/` is the rounds and the move into a working vector. Neither names a file in the other, so
you can mail one of them to whoever runs that half. What passes between them is
`synthesis/parts.json`, the **part collection**; [where to start](starting-points.md) says how to
run either half on its own.

Read that line first. 72 parts in three lists make 13,824 constructs. Every list enters on the
same `AGGA` overhang and every part leaves the same `TTCC` scar, which is what lets one vector
hold every block and lets you swap the order of the domains. What you pay for it is the 48 part
ends `changes.tsv` lists, 50 substituted residues between them.

A round opens the library with BbsI and releases one part list with BsaI, in separate tubes,
then ligates, electroporates and preps the result as the next round's destination. A 34 bp
internal stuffer is kept each round, which is what lets the next round open the product; a
capping block ends the chain instead. The 41 bp barcode block reads in reverse of the round
order.

The last round needs 195,386 colonies for a 0.99 chance that none of its 13,824 products is
missing, 14 times its products. That is **library coverage**: colonies against distinct
products, not sequencing depth. A round below its floor loses members no later round puts back.

The run ends by moving the library into a working vector, where an application gets it. The
plan reads that backbone's cargo enzyme first, then keeps every block clear of it: an enzyme a
block spells cannot be the one that admits the library.

## What it wrote

The run's own three files come first. [settings.json](../examples/ap1-library/settings.json)
lists every setting it resolved beside where each came from, and
[overview.html](../examples/ap1-library/overview.html) names both stages, what each planned, how
each was judged, and links into its folder. Every verdict there is the stage's own.

Fragment synthesis wrote these.

| File | What it is |
| --- | --- |
| [synthesis/parts.tsv](../examples/ap1-library/synthesis/parts.tsv) | the synthesis order sheet: 72 blocks, 83 to 1,099 bases, each with its barcode on the same row |
| [synthesis/pool.tsv](../examples/ap1-library/synthesis/pool.tsv), [synthesis/pool-primers.tsv](../examples/ap1-library/synthesis/pool-primers.tsv), [synthesis/oligo.dna](../examples/ap1-library/synthesis/oligo.dna) | the oligo pool those blocks are synthesised as, 131 oligos every one 350 nt; the 74 primers that pull batches out of it; and one oligo drawn with its three primers |
| [synthesis/changes.tsv](../examples/ap1-library/synthesis/changes.tsv) | every amino acid the overhang standard moved, wild type beside synthesised |
| [synthesis/entry-vector.dna](../examples/ap1-library/synthesis/entry-vector.dna) | the DMX entry vector every position's blocks close into, 3,163 bases, one for the whole run. A lab can put the [653-base entry region](../examples/ap1-library/entry-region.gb) on its own BbsI-free backbone. [The vectors built from DMX0001](../reference/dmx-vectors.md) gives the stock requirements and compares both plasmids with their parent |
| [synthesis/parts.json](../examples/ap1-library/synthesis/parts.json) | the part collection: every part, its group, its bases and its barcode. This is the file the rounds start from, and it names no other |

The rounds wrote these.

| File | What it is |
| --- | --- |
| [igga/barcodes.tsv](../examples/ap1-library/igga/barcodes.tsv) | which barcode names which part, and where it sits. This is what turns a read back into a list of parts |
| [igga/round-1.dna](../examples/ap1-library/igga/round-1.dna), [igga/round-2.dna](../examples/ap1-library/igga/round-2.dna) | one annotated record a round. Opens in SnapGene |
| [igga/product.dna](../examples/ap1-library/igga/product.dna) | one member of the library, 6,435 bases, before the move into the working vector. The product is the plasmid; an assembly product is a kit |
| [igga/destination.dna](../examples/ap1-library/igga/destination.dna) | the vector a round opens, 5,393 bases, with whatever the retrofit changed in it |
| [igga/working-vector-ccdb.dna](../examples/ap1-library/igga/working-vector-ccdb.dna) | the backbone with a ccdB cassette put in at `--working-site`, 10,284 bases: what the last sitting opens |
| [igga/library-read-primers.tsv](../examples/ap1-library/igga/library-read-primers.tsv) | the pairs that read linkage and representation back, with each amplicon |
| [igga/protocol/round-1-map.html](../examples/ap1-library/igga/protocol/round-1-map.html) and one like it for each record a figure draws | that record as a map you can explore, which the figure on the protocol page opens |

Each stage keeps its bench pages under its own `protocol/`, with `project.json`, the whole chain
as data: [fragment synthesis](../examples/ap1-library/synthesis/protocol/index.html) and
[the rounds](../examples/ap1-library/igga/protocol/index.html). There is no order sheet under
`igga/`, because by then the DNA exists.

Each name links to what that run wrote, published here unedited. Nothing is typed by hand, so
the same inputs always write the same bytes. Change a setting and run the command again to
change the design. To change what a page says, edit the chain's own data file and render it
again:

```bash
pixi run mbio protocol render ap1/igga/protocol/project.json
```

Figures, drawn by `mbio plot map`:

| Figure | What it draws |
| --- | --- |
| [vector-map.pdf](../examples/ap1-library/vector-map.pdf) | the destination the first round opens |
| [round-1-map.pdf](../examples/ap1-library/round-1-map.pdf), [round-2-map.pdf](../examples/ap1-library/round-2-map.pdf) | what each round leaves |
| [product-map.pdf](../examples/ap1-library/product-map.pdf) | one finished member, with the four enzymes this method uses labelled |
| [barcode-block.pdf](../examples/ap1-library/barcode-block.pdf) | the 41 bp barcode block and the stuffer ahead of it, every base shown |

## What the bench works through

Each stage's `protocol/` folder lists its bench pages in order. **Fragment assembly** makes one
DMX entry plasmid per design. **DMX validation** picks colonies and checks a sample of each
culture. Both belong to the first stage. **iGGA** builds the combinatorial library from those
parts, and is the second. The AP-1 example uses the original cultures of the clones that passed
DMX validation.

| Page | Handed | Leaves |
| --- | --- | --- |
| [Part carrier](../examples/ap1-library/synthesis/protocol/01-part-carrier.html) | the 72 parts | one carrier plasmid a part, one part a well |
| [Primer plates](../examples/ap1-library/synthesis/protocol/02-primer-plates.html) | nothing yet | a primer stock plate, and a working copy |
| [Cargo ordering and pool preparation](../examples/ap1-library/synthesis/protocol/03-cargo-ordering-and-pool-preparation.html) | nothing yet | the oligo pool |
| [Fragment assembly](../examples/ap1-library/synthesis/protocol/04-fragment-assembly.html) | the pool, the working primer plate, and the DMX entry vector | candidate colonies on the original plates, plus a frozen stock per design |
| [DMX validation: barcode ligation](../examples/ap1-library/synthesis/protocol/05-dmx-validation-barcode-ligation.html) | the original selective plates and the DMX barcode kit | clonal wells, and a call for each |
| [DMX validation: index PCR](../examples/ap1-library/synthesis/protocol/05-dmx-validation-index-pcr.html) | the original selective plates and the index primer plate | clonal wells, and a call for each |
| [iGGA](../examples/ap1-library/igga/protocol/01-igga.html) | the carrier plate, the original picked cultures, and their DMX calls | the library after round 3 |
| [Final cargo ligation](../examples/ap1-library/igga/protocol/02-final-cargo-ligation.html) | the library after round 3 | the library in a working vector |

[DMX validation](dmx.md) has one page per route. Pick one route for a run. Each stage's way in
([fragment synthesis](../examples/ap1-library/synthesis/protocol/index.html),
[the rounds](../examples/ap1-library/igga/protocol/index.html)) draws that stage's chain, lists
its checks, names every number with no source and schedules it. Each page names the one before
and after it, so you can mail one to whoever runs that sitting.

## Before you order

Read each stage's check report
([fragment synthesis](../examples/ap1-library/synthesis/checks.html),
[the rounds](../examples/ap1-library/igga/checks.html)), or
[the overview](../examples/ap1-library/overview.html), which carries the worse of the two. Each
`NOT EVALUATED` row explains what the plan could not check. Every report is written on a clean
run too. If a check fails, the command writes that stage's report and its JSON data, then stops
before any order. Order files left in that folder belong to a previous run.

- Read the way in, then every page of the chain.
- If the supplier delivers a block on a plasmid, ask for a carrier backbone with no BsaI,
  BsmBI, or BbsI recognition sites outside the ordered insert. This avoids extra cuts in later
  Golden Gate digests.
- Replace this run's measured numbers with yours: completeness, barcode rules, linkage fidelity
  and final assembly. [settings.json](../examples/ap1-library/settings.json) says which of them
  came from the method and which this run stated.
- Decide that each residue change in `changes.tsv` is harmless in your proteins.
- Check each round's colony floor against the cells and cuvettes you hold.
- Re-price every row against your own vendors; a **band** here is a price band, not a gel
  band.

## Tips and troubleshooting

**Your backbone carries Type IIS sites.** The
[working vector](../examples/ap1-library/working-vector.gb) here is not the file Addgene sends.
Addgene 171123 reads six BsaI and two BsmBI sites and a round would cut every one, so all eight
came out first. Two sit in TAR, the stem-loop at each end of the viral genome, which has to
fold to work: removing a site there changes a shape the virus needs. **Whether it still packages
is open** — the one published backbone carrying that change reports no titre. Measure it.

**A round comes up short of colonies.** Plate a dilution of every round beside a no-donor
control, and subtract the control. The round's page does that sum for you: type both counts and
the dilution into its expected result and it says whether the net clears the floor. Run the
round again rather than carrying on: members lost in one round are missing from all of them
after it.

**A part's protein comes back changed.** A junction spells whole codons, so the overhang
decides the residues either side of it. The planner scores every candidate set across all the
parts and keeps the cheapest, so a change in `changes.tsv` is one no other set avoided.

## Where the numbers come from

Some of this run's settings are **this lab's own answers, not the method's**: its linkage
fidelity of 0.9, the 75 ng of working vector its last tube takes, the two primer-plate volumes,
and the vendor's price bands. Nothing publishes any of them, so the method offers no value to
fall back on and `overrides.json` states each one.
[settings.json](../examples/ap1-library/settings.json) then says, setting by setting, whether it
came from the method, the proteins, the lab's shelf or this run. The run states no cargo mass,
because cargo is never pipetted — the whole release goes in, so the digest fixes how much meets
the vector. The pages label each stated figure as this run's own. Copy the file without
replacing them and you carry someone else's settings.

Volumes, units, times and temperatures are cited step by step inside each page, and
`references.html` lists every document the stage cites. Where nothing publishes a number the
page prints a hole, not a guess, at the bench and in the bill alike. Round fidelity is measured
ligation data — see
[how fidelity is predicted](../reference/ligation-fidelity.md). A **barcode** names a library
part here, where a barcode-kit member marks a well;
[barcode sets](../methods/barcodes.md) says how a set is drawn.

`pixi run synbio project plan --help` lists the rest: where to read the lab's shelf from, what
to call the run, and where a stuffer or cassette goes. `pixi run synbio igga plan --help` adds
reading a ligase matrix you hold.

## References

| Source | What it gives |
| --- | --- |
| Takacsi-Nagy, O. et al. (2026) Synthetic transcription factors designed by domain recombination enhance CAR T cell antitumor function. *Cell* 189, 1-20. [doi:10.1016/j.cell.2026.07.054](https://doi.org/10.1016/j.cell.2026.07.054) | Assembly in rounds, the internal stuffer and the 11 bp barcode length. The 72 AP-1 domains above were read from its Table S1 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and translated back to protein; the DNA here is this package's own |
| Lund, S., Potapov, V., Johnson, S. R., Buss, J. and Tanner, N. A. (2024) Highly parallelized construction of DNA from low-cost oligonucleotide mixtures using Data-optimized Assembly Design and Golden Gate. *ACS Synth. Biol.* 13, 745-751 | Building each part from a cheap oligo pool: the fragment split and its overhangs |
| Subramanian, S. K., Russ, W. P. and Ranganathan, R. (2018) A set of experimentally validated, mutually orthogonal primers for combinatorially specifying genetic components. *Synth. Biol.* 3, ysx008 | The orthogonal primers the pool is amplified by |
| Clarke, L. and Carbon, J. (1976) A colony bank containing synthetic ColE1 hybrid plasmids representative of the entire E. coli genome. *Cell* 9, 91-99 | The colonies a round needs to hold every member |
| Qian, Z. et al. (2026) Accelerating protein design by scaling experimental characterization. *Nat. Commun.* [doi:10.1038/s41467-026-76740-9](https://doi.org/10.1038/s41467-026-76740-9) | The vector each part is built in, and the barcode kit that marks its wells |
