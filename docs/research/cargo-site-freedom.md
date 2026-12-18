---
search:
  exclude: true
---

# Which enzymes a cargo must be free of, and which tube decides it

Research note for issue #629. It tests one premise: that moving iGGA's external stuffers into
the block vector — the rebuilt DMX vector a cargo is cloned into — means "we do not have the
issue of BsaI inside GOI". The premise is wrong, and the reason is that the stuffers were never
where the problem was. Everything below was measured or retrieved on **2026-12-16**.

## The short answer

Moving the stuffers into the vector removes **the stuffers' own sites from the DNA that is
ordered**, and nothing else. It does not remove a BsaI site native to the coding sequence, and
it cannot: BsaI has three jobs on that molecule, and every one of them is done by the vector's
own sites, cutting in a tube the cargo is in.

- BsaI **releases the cargo from its block vector** so a round can take it, and the released
  piece has to be one piece. A native site inside it is a third cut, and the part arrives in two
  halves.
- BsaI **releases the finished library** into its working vector, on the same two sites.
- BsaI **marks the well** in barcode ligation, which runs in lysate on the whole design plasmid.
  The design has to be the one piece that shuts the barcode chain's circle.

Those are the three jobs `docs/research/synthesis-and-assembly-barcode-kit.md` already names, and
the point of that paragraph was that they do not conflict. None of them stops being BsaI's
because the recognition site moved from the block into the backbone.

So synonymous recoding against BsaI is mandatory for every cargo, whatever the vector carries.
`synbio.igga.parts` already does it unasked, and already refuses a cargo where no synonymous
codon removes the site. The departure note said this before the vector change was proposed:
`docs/research/synthesis-and-assembly-departures.md` D6, "Our cargo must be clear of five
enzymes", lists BsaI first and names the reason — "BsmBI puts it into the DMX vector, BsaI takes
it out".

## How to read this note

Measurements were made by running the package over the committed example corpus in
`docs/examples/ap1-library/`, which holds the block vector and the designed blocks of the worked
build. Coordinates are the package's own: 0-based and half-open. A claim read from code names
its module; a claim read from a paper names the section or figure; and where nobody states
something, this note says so rather than filling the gap.

| Read | Works | Used for |
| --- | --- | --- |
| `docs/examples/ap1-library/block-vector-1.dna`, read by `mbio.io.read_record` | yes | every site coordinate, and the release simulation |
| `docs/examples/ap1-library/parts.tsv`, the worked build's blocks | yes | the cargo the simulation puts in that vector |
| Qian 2026, main text and Methods from PMC (PMC13586242) | yes | what the DMX paper designs out of a cargo |
| Qian 2026, Supplementary Information PDF | yes | Supplementary Fig. 4's architecture, Tables 1, 3 and 4 |
| `nature.com/articles/s41467-026-76740-9` | no | redirects to a sign-in page; PMC was read instead |
| Takacsi-Nagy 2026, the published article | no | `cell.com` and `sciencedirect.com` return HTTP 403, and it is in neither PMC nor Europe PMC |
| Takacsi-Nagy, the authors' bioRxiv preprint and its Table S1 | yes | the enzyme roles, the absent statement, and the sites measured in their own sequences |
| `docs/research/protein-library-assembly.md`, this repository's reading of the published Figure S1A | yes | the published version of the same architecture and the same swap |

## 1. Every tube, and the enzyme acting in it

One run of the library pipeline, in the order the bench works through it. "Shares a tube" is the
point: an enzyme reaches a cargo only where the cargo and the enzyme are in the same vessel.

| Step | The tube holds | Acting | A cargo site here |
| --- | --- | --- | --- |
| Part carrier seating | linearised `pCR-Blunt II-TOPO`, one part | topoisomerase I; no restriction enzyme | nothing is cut, but BsmBI releases the part later |
| PCR1, PCR2 | the oligo pool, its primers | polymerase only | nothing is cut |
| Block vector opening | the block vector alone, cleaned up after | BbsI + SrfI | the cargo is not in this tube yet |
| Cargo assembly | that block's PCR2 pieces, the opened block vector, ligase | **BsmBI** | cuts the cargo, in the tube that builds it |
| Barcode ligation (route A) | one well's lysate, four kit plasmids, ligase, 30 cycles | **BsaI** | cuts the finished design, in lysate |
| Index PCR (route B) | one well's culture, one barcoded primer pair | polymerase only | nothing is cut |
| Round N opening | the library built so far, cleaned up after | BbsI + SrfI | cuts the library, cargo and all |
| Round N release | that position's donor plasmids, cleaned up after | **BsaI** + PmeI | cuts the donor, cargo and all |
| Round N ligation | both cleaned digests, T7 ligase | ligase only | nothing is cut |
| Final release | the library prep, stage one of one tube | **BsaI** + the blunt chopper | cuts the library, cargo and all |
| Final opening and ligation | the same tube after a heat kill, plus the working vector | the **cargo enzyme**, chosen per working vector | cuts the cargo |

Which of these share a tube:

- **A round's two digests do not.** They run apart and are SPRI-cleaned apart, and the ligation
  is a third tube holding no restriction enzyme (`synbio.igga.protocols.assembly`, the open,
  release, clean-up and ligation steps). That is what lets one molecule keep BbsI sites through a
  BsaI digest, which is D2's design.
- **Within one digest, the Type IIS enzyme and its blunt chopper do.** The chopper goes in an
  hour after the first enzyme, with no heat kill before the beads — the method's own procedure,
  and `H23` of `synbio.igga.stages` records that nobody has published it.
- **The final release and the final ligation share one tube,** staged: the releasing enzymes are
  heat-killed and nothing is purified before the working vector goes in
  (`synbio.igga.protocols.final`).
- **Barcode ligation is one tube per well**: lysate, barcodes, water and mastermix to 3.5 µL
  (`synbio.dmx.method`, Qian SI Day 4.1).

## 2. Measured: what one native BsaI site does

Run over the worked build's own molecules. The design plasmid is the block vector
`DMX-iGGA` with the `N_JUN` cargo in place of the piece BsaI releases, which is what cargo
creation hands to read-back. The mutant is the same cargo with `GGTCTCA` written over seven bases
60 into the cargo, which is inside its coding bases.

Measured on the block vector as it ships:

| Enzyme | Sites |
| --- | --- |
| BsaI | 2 — 363 forward, 409 reverse |
| BbsI | 2 — 376 reverse, 392 forward |
| BsmBI | 0 |
| SrfI | 1 — 383 |
| PmeI | 2 — 350, 437 |

Measured on the two design plasmids, both 6,161 bp:

| | BsaI sites | What a BsaI digest leaves |
| --- | --- | --- |
| clean design | 2, at 363 and 1177 | 802 bp `AGGA`/`TTCC`, and 5,359 bp `TTCC`/`AGGA` |
| one cargo BsaI site | 3, at 363, 430 and 1177 | 67 bp `AGGA`/`GAGA`, 735 bp `GAGA`/`TTCC`, and 5,359 bp `TTCC`/`AGGA` |

**No piece carries both ends.** The barcode chain runs `AGGA`-BC1-`GTTC`-BC2-`CCTT`-BC3-`TCAG`-
BC4-`TTCC` (`docs/research/synthesis-and-assembly-barcode-kit.md`), and it closes its circle
through one piece carrying `AGGA` at one end and `TTCC` at the other. With the cargo cut, no
such piece exists, so no molecule in that well carries the whole design between the barcodes and
the `dmx7`-design-`dmx0` amplicon cannot form full length. The same two halves are what a round's
release digest would hand the ligation, so the part goes in as a fragment or not at all.

The gate says so in its own words. `synbio.igga.gate._cutting`, given that plasmid as a round's
donor:

```text
clean:                    pass — BsaI cuts 1 donor of round 1 release, each in 2 places
with a cargo BsaI site:   fail — BsaI leaves 1 of 1 donor of round 1 release uncut in the
                                 2 places this method cuts them
```

**The two halves can re-ligate, and that does not rescue the design.** Both carry `GAGA`, the
overhangs of one cut, so they anneal to each other — and joining them restores the recognition
site, which BsaI reads again on the next of the ligation's 30 cycles. That is the mechanism every
Golden Gate reaction rests on, and it is inferred here rather than measured: **nobody has
published what share of an intact design survives a barcode ligation run on a cargo carrying a
third site.**

## 3. What the sources do about cargo sites

### Qian 2026, the DMX paper

One sentence in the paper constrains the cargo, and it names one enzyme. Methods, "DNA fragment
generation": codon optimisation runs DNA Chisel on an objective that, among other things,
"avoids BsaI restriction endonuclease recognition sites". That is synonymous recoding in
substance; the paper never calls it domestication. The words *domestication*, *recode*,
*synonymous* and *stuffer* appear nowhere in the main text or the Supplementary Information.

Three things follow, each worth carrying:

- **The SI drops the clause.** Its own step-by-step version of the same step — "Gene fragment
  sequence design and ordering" — says the script optimises for the target organism and "removes
  alternative start sites where possible", and says nothing about BsaI.
- **No BsmBI or PaqCI constraint on a cargo is stated anywhere**, although the DMX route enters
  the pool library by BsmBI and releases the gene by BsaI. There is no library-design Methods
  section at all; the DMX methods begin at amplification from the oligo pool.
- **What happens to a design whose site survives is answered by the deposited code, not by the
  paper.** `JB/JohnBercow.py` in `github.com/bwicky/SAPP_DMX` re-checks the reverse-translated
  DNA against `avoid_seq` and, where a site is still there, skips the design with an error rather
  than trying a second strategy. `avoid_seq` holds only the one chosen enzyme. Treat that as
  code, not as a claim the paper makes.

The one explicit, long site-exclusion list in the paper is about the **barcodes**, not the cargo:
the 25 bp UMIs are filtered for pairwise Hamming distance above 5, no homopolymer over 4 bp, and
absence of twenty named restriction sites, BsaI and BsmBI among them (Methods, "DMX barcode
design").

**The architecture is nested, and that is what the figure shows.** Supplementary Fig. 4's caption
reads: "BsmBI enzyme is used to clone GOI library into the DMX vector. BsaI enzyme can be used for
barcoding as well as swapping GOI with AGGA/TTCC overhangs into other SAPP entry vectors." The
annotated sequence under it puts an inward-facing BsmBI pair around the ccdB cassette and a BsaI
pair outside the `AGGA`/`TTCC` overhangs:

```text
BsaI →  [ AGGA | ← BsmBI | ccdB | BsmBI → | TTCC ]  ← BsaI
```

The BsmBI pair is **consumed** when the library enters — the insert's BsmBI sites come in on the
PCR primers, not on the synthesised oligo (SI step 1.1; Supplementary Table 4). The BsaI pair
**survives**, which is exactly why one enzyme does both the lysate barcoding and the later
release. Supplementary Table 1 names both deposited plasmids that way,
`M-BsaI_AGGA_BsmBI-promoter-ccdb-BsmBI_TTCC_BsaI_his-W__AMPR`, and records that every SAPP vector
"are compatible with BsaI using AGGA/TTCC overhangs". Fig. 4b's caption says the same in prose:
"multi-use vector cloning for pool entry (BsmBI), barcoding (BsaI), and GOI excision (BsaI)".

This is the paper agreeing with this note's conclusion from the other direction. A cargo in that
vector is cut by BsaI twice over, for two different purposes, and the sites doing the cutting are
the vector's. The paper designs BsaI out of the cargo and says nothing about the two enzymes it
does not design out.

**No stuffer stands between the cargo-release sites.** The word never appears. The only filler in
the paper sits outside the BsaI sites on the ordered eBlock, to clear IDT's 300 bp minimum
("random filler sequences are added to the outer parts"); the only thing between the entry sites
is the ccdB cassette, and its stated job is counter-selection, not spacing.

### Takacsi-Nagy 2026, the iGGA paper

**The published text could not be read this time.** `cell.com` and `sciencedirect.com` return
HTTP 403 to an automated fetch, and the article is in neither PMC nor Europe PMC, although
Unpaywall and OpenAlex both record it as hybrid open access under CC BY with the publisher's page
as the only location. What was read instead is the authors' own preprint, bioRxiv
2024.11.06.622344, in full, with its Supplementary Table 1 and its figure images. Its METHOD
DETAILS heading is the same, "DNA Constructs and HDR Templates", and its Extended Data Fig. 1a is
the architecture schematic. The repository's own earlier reading of the **published** Figure S1A
and `mmc1.pdf` is in `docs/research/protein-library-assembly.md`; this section says which claim
rests on which version.

**Nothing in the paper requires the insert to be free of a site.** The preprint's whole text was
searched for *domestication*, *recognition*, *cut site*, *silent*, *synonymous*, *recode*, *free
of*, *absent* and *remove*: there is no such statement. The two sentences that do modify a
sequence are about something else. The domains were "codon optimized, commercially synthesized
(Twist Bioscience)" with no purpose stated for the optimisation (METHOD DETAILS, "Pooled
Cloning"); and the one to two amino acids a domain gives up are there "to standardize the four-bp
overhangs" (Extended Data Fig. 1a legend), which is the overhang standard this package costs in
`igga.standard`, not site removal. **Nobody states what happens to a domain carrying an internal
BsaI or BbsI site.** There is no fallback, no second enzyme and no dropped design.

**Their constructs are nonetheless site-free, which is a measurement and not a claim they make.**
Measured over the deposited sequences on 2026-12-16: all 72 domain coding sequences carry zero
`GGTCTC`/`GAGACC`, zero `GAAGAC`/`GTCTTC`, zero `GCCCGGGC` and zero `GTTTAAAC`, and the 6,143 bp
annotated CAR vector carries two BsaI sites and one SrfI site, all inside its internal stuffer,
and no BbsI or PmeI site anywhere. That agrees with what this repository measured from the
published Table S1 and recorded in `synthesis-and-assembly-departures.md` D6 — 23,103 bp of
domains carrying zero BbsI, BsaI, SrfI and PmeI, against 11 BsmBI and 15 PaqCI it never had to
remove. Two readings, two versions of the paper, same answer: **the method assumes clean parts
and never says so.**

**The donor and destination enzymes are swapped in the text, and the figure is right.** The
figure puts BbsI and PmeI on the donor's external stuffers and BsaI and SrfI on the destination's
internal stuffer; the methods sentence gives the domain pools BsaI and SrfI and "the destination
backbone plasmids were digested with BbsI and PmeI". The preprint's sequences settle it the same
way the published ones did: the destination CAR vector holds no BbsI or PmeI site at all, so the
sentence cannot be executed as written. `protein-library-assembly.md` already carries the verdict
for the published version; this is independent confirmation from the preprint, with the caveat
that the published METHOD DETAILS was not re-read word for word this time.

**Their barcoding runs no enzyme of its own.** The barcode rides with the domain and is appended
by the same cut and ligate, separated by the constant `AGCG` cloning scar, and the retained
internal stuffer carries the Illumina Read 1 primer that reads the barcodes out (METHOD DETAILS,
"T Cell Screening"). Nothing is ever cut in lysate on a finished clone. That is the difference
that matters here: plate barcoding is Qian's enzyme job, not theirs, and it is the third job this
method's BsaI does.

**Their stuffers do stand between the cargo-release sites, and ours do not.** That is the whole
of the departure. Their 5' and 3' external stuffers — `GTTTAAACACATTCAGCGAAGACGGCTCC` and
`AGCGATGTCTTCACTCAGCGAGTTTAAAC` on the N domain — are synthesised on every block and carry the
BbsI site that releases the cargo and the PmeI site that shreds the remnant. Ours carry the same
two roles in the vector (D4 and D5). **The departure moves where the releasing site is
synthesised. It does not move what the releasing enzyme cuts.**

## 4. The table a page has to print

Every enzyme a cargo must be free of, the reaction that forces it, and whether the package checks
it. "Outside its own stuffer" is implied throughout: the method's sites belong on the stuffers
and the vector, and a cargo is what lies between them.

| Enzyme | Forced by | In whose tube |
| --- | --- | --- |
| **BsaI** | the round's release digest; the final release; barcode ligation in lysate | the donor block vector; the library prep; one well's lysate |
| **BsmBI** | cargo assembly, which cuts each oligo back to its fragment; releasing a part from its carrier | the assembly well; the carrier |
| **BbsI** | the round's opening digest, which cuts the library the cargo is already in | the destination |
| **SrfI** | the same tube — the chopper that shreds the excised internal stuffer | the destination |
| **PmeI** | the release digest's chopper, which strips the donor backbone | the donor |
| **the cargo enzyme** | the final transfer, which opens the working vector while the freed cargo sits in the same tube | the final tube's second stage |

**The sixth one is not a fixed enzyme.** `igga.vector.cargo_enzyme` searches it per working vector
among `BbsI, BsaI, BspQI, PaqCI, SapI` — measured, the Golden Gate enzymes this package ships a
protocol for, less its last resort `BtgZI` and less anything reading a reserved site. `plan_igga`
reads it off the working vector alone and then adds it to the build's reserved list, with the
comment that says why: "Every block has to be free of the cargo enzyme, so it is read off the
working vector alone." So the cargo is not held to a sixth site by luck — the enzyme is chosen
first, then designed out.

Two freedoms that are not about enzymes, and belong beside them on the same page:

- A cargo must give the **primers that read a well** nowhere to bind, or that well hands its read
  a second priming site (`gate.check_cargo`'s "well primers" check;
  `docs/research/route-b-index-primers.md` §2.7).
- A cargo another part follows is **whole codons**; the one that ends the chain is one base past
  them (`gate.check_cargo`'s "cargo frame" check).

## 5. Where the package enforces this, and where it does not

| Where | What it does |
| --- | --- |
| `igga.parts.design_parts` | calls `mbio.sites.domesticate` over `_enzymes(scheme, reserved)` — BbsI, BsaI, SrfI, PmeI, BsmBI — on every block before it is a block. A coding sequence the build was given is kept as given, and only a forbidden site moves a codon |
| `igga.parts._check_sites` | refuses a block spelling any site the stuffers do not put there. `SiteNotRemovableError` where it lies in the coding bases, naming the part and the site; a plain `ValueError` where it lies in the barcode or a junction |
| `igga.gate._cutting` | fails any molecule of a reaction's pools not cut in exactly `CUTS = 2` places, which is where a cargo BsaI site surfaces as a reaction failure |
| `igga.gate.check_cargo` | checks a released cargo against `build.reserved_enzymes` only — BsmBI, plus the cargo enzyme where the build names a working vector, plus whatever the build reserved itself. A cargo BsaI site is **not** caught here, by design: a reserved enzyme cuts the cargo in a tube of its own, where no cut count would show it |
| `synbio.dmx`, read-back | **nothing**. `Design` is a name and a fragment count, and `judge_well` compares called bases to designed bases without looking for a site. A cargo with a native BsaI site reaches the barcoding plate unremarked |
| `synbio.dmx.carrier` | the one place in `dmx` that reads sequence: it requires an inward-facing BsmBI pair around the part and a carrier free of BsmBI |

So the enforcement is real but it lives entirely on the iGGA side, and it is reached only by a
cargo the package designed. A design handed straight to read-back — the thing `plan_dmx` plans —
is never checked against an enzyme at all. **If DMX should refuse a cargo on sequence grounds,
that is a change to make deliberately and not here**: the issue says to leave a pointer, and this
is it. The check that would do it already exists next door, as `gate.check_cargo` with the
releasing enzyme added to the enzymes it reads.

## 6. What nobody states

- What share of a design survives a barcode ligation whose cargo carries a third BsaI site.
  Section 2's mechanism is inferred from the cycling, not measured by anyone.
- Why Qian's SI drops the BsaI clause its own Methods section carries. Neither version is marked
  as superseding the other.
- Whether a cargo must be clear of BsmBI or PaqCI in the published DMX route. The route cuts with
  both BsmBI and BsaI and the paper designs out only BsaI.
- What Takacsi-Nagy's method does with a domain carrying an internal site. Their 72 domains carry
  none, measured twice from their own tables, and the paper never says how that came about.
- Whether the published Cell text still carries the donor-destination swap word for word. The
  repository read it once, in `protein-library-assembly.md`; it could not be re-read this time.

## Sources

- Qian, Z.; Milles, L. F.; Wicky, B. I. M.; Ragotte, R. J. et al. Accelerating protein design by
  scaling experimental characterization. *Nat. Commun.* **2026**, *17*, 9945.
  [doi:10.1038/s41467-026-76740-9](https://doi.org/10.1038/s41467-026-76740-9). Main text and
  Methods read from PubMed Central (PMC13586242) as JATS XML; the Supplementary Information PDF
  read from Springer's static content host; Fig. 4 read as the published image. Methods sections
  "DNA fragment generation", "Cloning", "Cloning into DMX vector", "DMX barcode design"; Fig. 4b;
  Supplementary Fig. 4; Supplementary Tables 1, 3 and 4. Read 2026-12-16.
- Wicky, B. I. M. et al. *SAPP_DMX*, the code deposited under the paper's Code availability
  statement, `github.com/bwicky/SAPP_DMX`, files `JB/JohnBercow.py` and `JB/domesticator.py`.
  Read 2026-12-16.
- Takacsi-Nagy, O. et al. Synthetic transcription factors designed by domain recombination
  enhance CAR T cell antitumor function. *Cell* **2026**, *189*, 6024-6043.e10.
  [doi:10.1016/j.cell.2026.07.054](https://doi.org/10.1016/j.cell.2026.07.054). CC BY 4.0. The
  published article could not be fetched on 2026-12-16; the pagination above is Crossref's and
  PubMed's (PMID 42617595), where this repository's older notes cite the in-press "189, 1-20".
- The same authors' preprint: Evolutionarily guided transcription factor design programs novel T
  cell states. *bioRxiv* 2024.11.06.622344, posted 2024-11-08, one version.
  [doi:10.1101/2024.11.06.622344](https://doi.org/10.1101/2024.11.06.622344). Read in full on
  2026-12-16, with its Supplementary Table 1 and the Extended Data Fig. 1a image. METHOD DETAILS,
  "DNA Constructs and HDR Templates" — subsections "Pooled Cloning" and "Arrayed Cloning" — and
  "T Cell Screening". The sites in their domains and in their CAR vector were measured from
  Supplementary Table 1 on 2026-12-16.
- `docs/research/synthesis-and-assembly-barcode-kit.md` for the kit's layout, the chain of four
  overhangs, and BsaI's three jobs on the DMX vector.
- `docs/research/synthesis-and-assembly-departures.md`, D1, D4, D5 and D6: which enzyme took
  which role, why a block carries no external stuffers, why PmeI sits in the vector, and the
  five-enzyme rule this note tests.
- `docs/research/protein-library-assembly.md` for the published Figure S1A, the published METHOD
  DETAILS, and the verdict on the swap that this note confirms from the preprint.
- `docs/research/dmx-destination.md` for the rebuilt vector's sites and what the rebuild kept.
- `docs/research/route-b-index-primers.md` §2.7 for the well primers a cargo must not carry.
- `docs/examples/ap1-library/block-vector-1.dna` and `parts.tsv`, the committed example corpus.
  Measured 2026-12-16 with `mbio.io.read_record`, `mbio.sites.find_sites`,
  `mbio.sites.released` and `synbio.igga.gate._cutting`.
