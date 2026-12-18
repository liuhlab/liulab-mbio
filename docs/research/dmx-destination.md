---
search:
  exclude: true
---

# The two vectors rebuilt from DMX0001

What `scripts/build_dmx_vector.py` does to DMX0001, why each step is there, and what each
result measures. `docs/reference/dmx-vectors.md` is the published summary of the
same comparison, written for a reader who is about to order one.

One parent, two records: the **destination vector** a round opens (§2, §3) and
the **DMX entry vector** a validated part is held on (§5). Written for #358, which is #331
absorbing #334 and #353; #374 added the marker swap of §2.3, and #632 the entry vector. Every
number below was produced by running the script; none was typed in from somewhere else.

## 1. The parent

`reference_docs/synthesis_and_assembly/dmx/addgene/addgene-plasmid-247434-sequence-494299.dna`
— DMX0001, Addgene 247434, the depositor's own map, **5,839 bp circular**. The provenance table
in `docs/research/synthesis-and-assembly.md` §7 records the download. DMX0002 (Addgene 247435,
5,842 bp) sits beside it and measures the same way; the rebuild uses the first.

Measured with `mbio.sites`, not read off the map:

| | sites |
| --- | --- |
| BsaI | 3 — 355 F, 797 R, 1664 R (inside AmpR) |
| BsmBI | 2 — 367 R, 785 F |
| BbsI | 4 — 4130 F, 4490 F, 4878 R, 5217 R |
| PaqCI | 0 |
| PmeI | 0 |
| SrfI | 1 — 557 F, inside ccdB |

Both enzymes give up the same piece: `BsaI 362-792 (430 bp) AGGA/TTCC`, and
`BsmBI 362-792 (430 bp) AGGA/TTCC`. Those are the method's own cargo overhangs, which is what
makes the parent a destination already — and what lets the script find the cassette by digesting
rather than by a coordinate.

## 2. The five steps

### 2.1 The parent's cassette becomes the method's internal stuffer

`vector.released_cargo` reads the 430 bp piece off a BsaI digest, and `edits.replace` puts the
method's 34-base internal stuffer there. The parent's own BsaI sites at 355 and 797 are **kept**:
they are what releases the cargo at the end, and under the tube model of
`docs/adr/0014-one-record-one-tube.md` a destination carries them outboard on purpose.

The parent's BsmBI sites lay inside the replaced piece, so both go with it, and so does the ccdB
cassette and its SrfI site. The SrfI the result reads is the internal stuffer's own.

*The method page's step 2 says the rebuild keeps the ccdB cassette. It cannot: the piece a round
gives up is 34 bases, and ccdB is 306. A round needs no toxin: §6 gives the three blunt and
thermal mechanisms that leave the product as the only circle, which is what closes the question
this paragraph used to leave open.*

### 2.2 A blunt site goes outboard of each releasing cut

The method asks for one PmeI site between each BsaI cut and the primer that reads a well, and no
more. The script inserts `GTTTAAAC` 12 bases before the cassette and 33 bases after it, locating
both off the cassette it has just read rather than off a coordinate.

The 5' offset is this record's own, and `CASSETTE_BLUNT_BEFORE` is what the script calls it. It
lands in the seven bases between the ribosome binding site and the start codon, stretching that
spacing from 7 bases to 15. The entry vector cannot afford that and puts its own 5' site
upstream of the binding site instead (§5.1); this record can, because it keeps no ccdB and
nothing reads its start codon.

`gate._flanks` computes those clear windows off the record — each primer's footprint and the
releasing cut it faces bound them — and on the result they are **277..363 and 416..503**, with
the two sites at 350 and 437 inside them. What holds the offsets honest is
`gate.check_entry_vector`, on §5's own record: #646 found this rule stated against the enzymes
that cut a donor and asked of a round's destination, which no round opens on BsaI, so the
destination is now judged on the blunt site inside the piece it gives up instead.

This closes the "Where the added PmeI sites go" decision, which recorded that there is no free
space on one parent without sacrificing an annotated tag. There is. `6xHis` ends at 432 on the
rebuilt record and the right-hand window runs to 503, so a site at 437 sacrifices nothing. The
worry came from inserting immediately outboard of the BsaI site; the rule only asks for a site
between that cut and the primer's footprint, which leaves 87 bases to choose from.

### 2.3 AmpR leaves, KanR arrives, and the third BsaI site goes with them

Departure D11 forces this step. The final transfer moves cargo out of this vector and into a
working vector that is AmpR or CarbR, so the two must not share a marker. The marker is read as
well as plated: `igga.stages.selection_for` names the drug off the record's own marker, so an
AmpR destination would plate every round on the carbenicillin D11 says does not carry over.

**What goes in.** The `NeoR/KanR` of `pCR-Blunt II-TOPO`, in the same reference directory —
the Zero Blunt TOPO carrier, whose guide `bench-numbers.md` already sources this method's
50 µg/mL kanamycin from. Measured off that map and the bases under it: `[1236, 2031)` forward,
**795 bp**, `ATG` to `TGA`, no internal stop, and **no site of any of the six method enzymes**
in either orientation.

**Where it starts and ends.** Exactly where the parent's `AmpR` coding sequence did: `[1144,
2005)` on the record as the three steps above leave it, which is DMX0001's `[1524, 2385)`
carried through them. Both ends are a boundary one of the two deposited maps already draws, so
this step chooses no coordinate of its own.

**Which promoter drives it.** DMX0001's own. The parent draws `AmpR promoter` at `[2385, 2490)`
butted against the coding sequence it drives, and the end of it is the native *bla* ribosome
binding site: `AATATTGAAAAAGGAAGAGT` reads straight into `ATGAGTATTCAA`. Only the reading frame
behind that changes, so the new start codon keeps the old one's spacing from the binding site
and nothing is claimed about expression that the parent was not already carrying. The feature
is renamed `KanR promoter`, because a map that still said `AmpR` on a kanamycin vector is the
confusion this step exists to remove.

**Which orientation.** The parent's. `AmpR` reads on the reverse strand, so the coding sequence
goes in reverse-complemented and reads on the reverse strand under the promoter already pointing
at it. The script takes the strand off the feature it replaces rather than naming one, so the
step holds on DMX0002 too, whose `AmpR` reads forward.

**What it takes with it.** The parent's third BsaI site, at 1664, is the only site of any method
enzyme in the whole of `[1524, 2490)`, so the swap removes it. The synonymous codon that used to
stand in for the swap is no longer changed, and `domesticate` is left with nothing to do for
BsaI. The four parental BbsI sites — 4130, 4490, 4878 and 5217 — all lie outside the swapped
span, so the swap does not touch them and the next step still has all four to clear.

### 2.4 BbsI leaves the backbone

Four parental sites. Two (4878, 5217 on the parent; 4432, 4771 after the edits above) lie inside
`lacI`, and `mbio.sites.domesticate` takes both away with one synonymous codon each,
`GAC` to `GAT`.

The other two (4130, 4490 on the parent; 3684, 4044 after) lie in **no annotated feature at
all** — backbone between `rop` and `lacI`. `domesticate` reports such a site and leaves it,
because changing it changes what the record spells and no method decides that on its own. Here
the script decides it, and says so: one base each, `G` to `A` at 3684 and at 4044. It reads the
site left to right and A, C, G, T in turn and takes the first change that removes the site
without spelling a new site of any method enzyme, so the same parent gives the same record.

## 3. What the result measures

**5,393 bp circular**, named `DMX-iGGA`.

| | sites |
| --- | --- |
| BsaI | 2 — 363 F, 409 R |
| BsmBI | 0 |
| BbsI | 2 — 376 R, 392 F |
| PaqCI | 0 |
| PmeI | 2 — 350 F, 437 F |
| SrfI | 1 — 383 F |

- `BbsI digest` → 370-400 (30 bp) AGGA/TTCC: what a round opens it on.
- `BsaI digest` → 370-404 (34 bp) AGGA/TTCC, so `vector.released_cargo` is `Segment(370, 404)`.
- `KanR` is at `[1144, 1939)` reverse, with `KanR promoter` at `[1939, 2044)` reverse behind it.
- `bench.phenotype.selection_marker` reads that `KanR`, `stages.selection_for` names
  **50 µg/mL kanamycin** for it, and `stages.holes_for` raises no `H22`.
- `vector.destination_vector` takes it as it stands, with its outboard BsaI and PmeI.
- `gate.check_dmx_vector` passes with one blunt site, "inside 371 .. 400, the piece the DMX vector
  gives up": the SrfI at 383, inside the 30 bases BbsI excises. The two PmeI sites are the
  donor's chopper and no round cuts on them, so nothing asks where they sit (#646).
- `gate._read_by_a_well_primer` is `True`: both LevSeq primers bind, at 245 F and 883 R on the
  parent, flanking the cassette.

Every one of these reproduces the numbers #331's resolution comment predicted.

## 4. Why the record ships

The rebuilt vector is a plasmid the lab builds, not one that is deposited anywhere. The parents
are deposited and are already held. A DNA sequence carries no licence, so none was weighed —
an MTA or a UBMTA governs a plasmid, never its bases. #287 settled the same include-or-not for
the ccdB cassette and decided that synbio ships the method's own DNA, with the input vector
staying a build input. This record is the method's own molecule by that test, and it ships as
the worked example's destination, written by the script rather than by hand.

The default entry vector of §5 ships for the same reason and on the same terms, as one instance
of a specification and not as the only molecule the method takes.

## 5. The DMX entry vector

A round runs on two molecules, not one. The destination above is opened by BbsI and SrfI and
takes a part in. The part itself is held on a **DMX entry vector**, which BsaI and PmeI
release it from. `docs/adr/0025-dmx-entry-vector-carries-the-external-stuffers.md` records what
the vector carries, `docs/adr/0026-the-dmx-entry-vector-is-a-specification.md` the principles any
plasmid serving as one satisfies, and
`docs/adr/0027-a-donor-is-judged-on-what-the-digest-frees.md` the rule change §5.6 measures.

### 5.1 The method owns the region around the cut sites, not the plasmid

What the method requires is the region between and including the two blunt sites. The
backbone outside it is the lab's own, as the working vector, the ligase matrix and the barcode
kit already are. The lab will make many entry vectors on many markers, so "the DMX entry vector"
names a shape and not a record. §5.5 holds the orderable span, and this section holds the
synthetic cassette the package composes, which is a different length and a different thing.

`vector.entry_cassette` pins the shape, beside the three cassettes that were already there:

```text
external stuffer 5'          entry pair, inward, round ccdB          external stuffer 3'
PmeI  spacer  BsaI ▸ AGGA  ◂ BsmBI    ccdB, 306 bases    BsmBI ▸  TTCC ◂ BsaI  spacer  PmeI
```

**378 bases.** Measured on it: BsmBI at 30 R and 342 F, BsaI at 18 F and 354 R, PmeI at 0 and
370, one SrfI at 116 inside ccdB, no BbsI and no PaqCI. Put in a circle, both pairs cut in the
same two places and give up the same **324 bp** piece on AGGA/TTCC, which is the nesting
DMX0001 already carries: BsmBI is spent on entry, BsaI survives it.

The arms are the method's own external stuffers, unchanged — `GTTTAAACACATTCAGCGGGTCTCAAGGA`
and `TTCCTGAGACCCGCTGAATGTGTTTAAAC`. That is the whole of change 3: those two 29-base stuffers
are what the vector spells, so a part is ordered without them. A row of the sheet drops 50 bases
and not 58, because the entry overhang `AGGA` and the scar `TTCC` stay on the cargo. §7.1 measures
it.

**This cassette is not a thing to order.** It is 378 synthetic bases with no leader, no start
codon, no ribosome binding site and no tag. The 527-base span §5.5 measures is what a vendor is
sent. A lab that orders these 378 bases expecting a default entry vector gets a dead plasmid.

### 5.2 A vector is judged on shape, never on bases

`gate.check_entry_vector` is the four principles as code, each read off a digest or off the
record's own primer footprints, so a lab that orders its own backbone passes on the same terms as
the default:

| Count | What it reads |
| --- | --- |
| `entry cassette` | the entry enzyme gives up one piece on the entry overhang and the cloning scar, and reads no site outside it |
| `donor release` | the external enzyme frees that same piece, so a loaded vector is a donor |
| `barcode chain` | the pair it frees on is the pair the kit's barcode chain closes on, or barcode ligation marks nothing |
| `blunt sites` | one blunt site outboard of each releasing cut, inside the windows the primers that read a well leave clear, and at least one in each window |

It takes the method and not a build: no choice a build makes bears on a vector's shape.

Two things the principles do not state. The **marker is free**, and the consequence of a shared one
is in §5.4. The enzymes of the round's other tube never act on this molecule, so they may read it
anywhere: the default record carries four BbsI sites and plans every round.

A **count of releasing sites is not one of them.** `donor releases` reads what the digest frees and
`ends distinguishable` reads which ends can be told apart, because both counted before and both
refused a correct molecule. §5.6 measures it.

### 5.3 The default record

`entry_vector` writes one: DMX0001's own entry region, the marker swapped to kanamycin by
§2.3's step, and the two blunt sites put in. It is the default, one conforming instance and not
the only molecule that passes.

**The 5' site goes upstream of the ribosome binding site.** The parent leaves a 14-base spacer,
`CCTCTAGAAATAAT` at `[307, 321)`, between the end of its `lac operator` and the start of its
`RBS`, and the script halves it: `CCTCTAG`, `GTTTAAAC`, `AAATAAT`. `BLUNT_BEFORE` is 7 and is
counted back from the binding site.

The destination's own placement is unavailable here. It lands in the seven bases between the
binding site and the start codon, and that codon is in frame with ccdB 126 bases downstream
with no binding site of its own — so the spacing is what the toxin's expression rides on.
Measured on the result: the start codon still sits 7 bases past the binding site, where the
destination's placement puts it 15.

**The 3' site goes past the 6xHis tag**, at `BLUNT_AFTER`, the same 33 bases past the cassette
the destination uses. It falls inside the parent's own stop codon and respells it: `TGG TAA` at
`[828, 834)` becomes `TGG TAG`, the `G` being the blunt site's first base, so the tag still
terminates. `mbio.translate.translate` reads `W*` either way. Every placement inside the spacer
was measured clean of all seven enzymes, so halving the spacer is a choice and not the only one
open.

**5,789 bp circular**, named `DMX-entry`.

| | sites |
| --- | --- |
| BsaI | 2 — 363 F, 805 R |
| BsmBI | 2 — 375 R, 793 F |
| BbsI | 4 — 4080 F, 4440 F, 4828 R, 5167 R |
| PaqCI | 0 |
| PmeI | 2 — 314 F, 833 F |
| SrfI | 1 — 565 F, inside the cassette |

- Both pairs cut at 370 and 800, giving up the same 430 bp piece on AGGA/TTCC, as both pairs
  cut at 362 and 792 on the parent.
- `gate.check_entry_vector` passes all four principles: 430 for the entry cassette, the donor
  release and the barcode chain alike, and two blunt sites "in 277 .. 363 or 812 .. 899".
- `gate._read_by_a_well_primer` is `True`: the LevSeq primers bind at 245 F and 899 R, flanking
  the cassette.
- `KanR` is at `[1540, 2335)` reverse, with `KanR promoter` at `[2335, 2440)` reverse behind it,
  and `bench.phenotype.selection_marker` reads it.
- The parent's four BbsI sites are carried through to 4080, 4440, 4828 and 5167. Nothing
  domesticates them: no tube this record is cut in holds BbsI, and all four lie outside the
  cassette, so no released part carries one but its own stuffer's.

- Every element §5.5 draws on the region is drawn on the plasmid too, in its own coordinates:
  both releasing and both entry sites, SrfI, the two overhangs, the start codon, the ccdB leader
  and the stop. `entry_region` now carries them in rather than drawing its own, so a map of the
  plasmid and a map of the region name the same things, and a SnapGene file of either shows the
  method's own parts beside the parent's.

The entry vector keeps the parent's own ccdB payload rather than §5.1's canonical spelling: the
payload holds ccdB 126 bases past the backbone's start codon and in frame with it, where the
canonical arms carry no start codon of their own.

**The 6xHis tag is in frame with that start codon on a loaded vector.** An earlier reading of this
section said it was not and could not be; that was measured on the empty record and is wrong about
a loaded one. The tag opens at 810 and the codon at 359, so 451 bases separate them — but 441 of
those are the ccdB payload, which leaves with the cut. What survives is 11 bases of vector 5' of
the entry overhang and 10 between the cloning scar and the tag, 21 in all, and 21 is seven whole
codons. The tag therefore reads exactly when `gate.check_cargo`'s own cargo length is divisible by
three, which is what that check already demands of a cargo another part follows. The old reading
and this one are the same arithmetic: a cargo of `C` bases, counted from the first base of the
entry overhang, leaves `C - 4` between the overhangs, so `C ≡ 0 (mod 3)` and a body `≡ 2 (mod 3)`
say one thing.

Measured by inserting each of `parts.tsv`'s 72 parts into the record and translating from 359:

| Parts | Reads the tag | Why |
| --- | --- | --- |
| 44, every N and DBD part but four | yes | `MGSQG` … `SGD-HHHHHH-W`, then the stop at 831 |
| 24 C parts | no | these end a chain, so `check_cargo` holds them one base past whole codons |
| `N_MAFF`, `N_MAFG`, `DBD_ATF6`, `DBD_FOSL1` | no | the barcode spells a stop in this frame |

The 24 are the method working: no tag on this vector can read both a chain-ending block and the
parts before it, and a lab that wants one on every well puts it on the part. The four are a defect
in the barcode rules and not in the plasmid. `BarcodeRules.phase` takes one frame,
`barcode_phase(IGGA)` is 1, and the entry vector reads the same 11-base barcode at phase 0 — each
of the four starts at part index 226 or 787, a whole number of codons from 359. `DBD_ATF6` carries
`TAAGCCTATGT`, which spells `TAA` at phase 0 and no stop at phase 1. Issue #664 widens the rule to
both frames; nothing in iGGA reads the tag either way.

### 5.4 The marker is free, and a shared one costs a safeguard

§7.6 holds the measurement and the consequence. Nothing in the principles names a marker, and the
default shares the destination's.

### 5.5 The DMX entry region, which is what a lab orders

`entry_region` writes `entry-region.gb`: the span that makes a plasmid an entry vector, drawn
element by element. **527 bases linear**, `[314, 841)` of the default record, named
`DMX-entry-region`.

Three readings exist and only one is orderable:

| Reading | Span | Length | What it builds |
| --- | --- | --- | --- |
| whole sites | `[314, 841)` | 527 | an entry vector |
| between the blunt cuts | `[318, 837)` | 519 | a plasmid with no blunt site |
| between the sites | `[322, 833)` | 511 | the same, 8 bases shorter |

A vendor returns what it is sent, and PmeI cuts inside its own site, so only the whole-site
reading rebuilds the two sites principle 4 asks for. Do not confuse any of the three with §5.1's
378-base `entry_cassette`, which is a synthetic shape and not DNA to order.

Measured on it, every coordinate 314 less than the record's own: PmeI at `[0, 8)` and `[519, 527)`,
BsaI at `[49, 55)` forward and `[491, 497)` reverse, BsmBI at `[61, 67)` reverse and `[479, 485)`
forward, one SrfI at `[251, 259)` inside ccdB, and no BbsI or PaqCI at all. Both pairs cut at 56
and 486 and give up the same 430 bases on AGGA/TTCC.

Two overlaps make the span fragile to edit, and `entry_region` draws both so a map shows them:

- The stop codon `TAG` at `[517, 520)` shares its last base with the 3' PmeI site at `[519, 527)`.
  Move the blunt site and the tag stops terminating.
- The 3' BsaI site at `[491, 497)` covers the 6xHis tag's first base at 496.

The 104 bases at `[67, 171)` carried no feature on the parent's map. They read in the start
codon's frame into ccdB, and the record now draws them as `ccdB leader`.

### 5.6 A count of releasing sites refused the molecule the lab holds

DMX0001 reads three BsaI sites: 355 forward, 797 reverse, and 1664 reverse inside `AmpR`. The
default record reads two because the marker swap takes `AmpR` out, which is this backbone's
arithmetic and not a principle. A lab keeping AmpR holds a 5,855-base entry vector with three.

Measured on a donor built on that AmpR record, BsaI frees three pieces:

| Span | Length | Ends |
| --- | --- | --- |
| `[370, 494)` | 124 | AGGA / TTCC |
| `[494, 1369)` | 875 | TTCC / ACCG |
| `[1369, 5919)` | 4550 | ACCG / AGGA |

`ACCG` is neither overhang a part carries nor the reverse complement of either, so the two
backbone halves rejoin each other and nothing else, and the cargo comes out whole. The molecule
passed all four principles and was then refused twice:

- `gate._cutting` counted cuts against `CUTS = 2`, and reported "BsaI leaves 1 of 1 donor of round
  1 release uncut in the 2 places this method cuts them".
- `gate._ligation` counted the ends in the tube against the two the method joins on, and the
  third end `ACCG` made three.

Both now read what the digest leaves. A donor passes where one freed piece carries the entry
overhang at one end and the scar at the other. The ligation keeps its count, the tube naming the
pair that cuts the donor: `BsaI` with `PmeI` beside it leaves the two backbone halves blunt at
one end, `ACCG` goes with them, and the ends meeting in the tube read `AGGA` and `TTCC` alone.
The destination keeps its count too, holding everything outside the piece it gives up.

## 6. iGGA runs no counter-selection, by design

The blunt enzymes are the selection, and they do not reach every species. After a round the
only `AGGA`/`TTCC` ends in the tube belong to the released part and the opened destination, so
the only *new* circle they can form is the product. That says nothing about a circle that was
never opened, which the third row below takes up:

| Non-product species | What removes it |
| --- | --- |
| Donor backbone | PmeI cuts it either side of the part in the release tube, leaving blunt ends that take no `AGGA`/`TTCC` end |
| Excised internal stuffer core | SrfI cuts the 30-base core in the tube it leaves, so it cannot drop back into the destination |
| Destination that never opened | **nothing aimed at it, and SrfI by accident.** The circle still holds the internal stuffer core, and the chopper aimed at that core is in the internal enzyme's own digest, so an unopened destination is cut once and leaves the tube linear on blunt ends the ligase refuses. Nothing was designed to catch it and the effect is partial, so the round is still judged by subtraction: `stages.titre_plates` gives every round a dilution and a no-donor control, and what the control plates is whatever escaped both enzymes |

Three corrections this table used to carry. **The third row used to read "nothing in a round"**,
and the chopper already in that digest was missed: #662 found it, ADR 0025 had reached for the
same effect by the wrong mechanism, and
`tests/methods/igga/test_method.py::test_a_destination_the_internal_enzyme_never_opened_is_cut_in_that_same_tube`
now pins it. **A round runs no end soak**: `protocols/assembly`
builds each round as two 37 °C digests, a clean-up, and a room-temperature ligation hold.
`END_SOAK_CELSIUS` reaches `assembly_program`, which the cargo assembly and the final transfer
run and a round does not. The cargo assembly is DMX's chemistry and not a round's — Type IIS in,
T4 ligase, ccdB — and a round cannot borrow its mix, T4 joining the blunt ends the choppers leave — `docs/adr/0027` records the same finding against the cheatsheet
and `tests/scripts/test_build_cheatsheets.py` pins it. **A re-cut of a re-ligated junction is
not available either**, PmeI and SrfI leaving with the clean-up before the ligation, so each
chopper acts in its own digest and nowhere else. `gate.check_entry_vector`'s docstring carried
the soak too, and now says what the blunt sites do alone.

ccdB would be redundant, which is why the method spends two blunt enzymes instead of carrying a
toxin into every round. The toxin's own job is in DMX, not in a round: it counter-selects a well
whose cargo did not go in, and BsmBI takes it out when one does.

## 7. Two molecules, two tubes: what the de-merge moved

Before this, `plan_igga` set the build's donor backbones to the destination outright — one
record stood in both tubes, written out once as `block-vector-1.dna`. That is gone. A build now
names its entry vector like any other stock (`entry_vector` in `project.json`, required), and
the plan reads it, judges its shape and loads each part onto it.

`vector.loaded_donor` makes one donor: the entry vector with a cargo where the cassette was.
A fragment's right overhang is counted with the piece that follows it, so the cargo's trailing
cloning scar and the vector's own are the same four bases and go in once.

### 7.1 The ordered DNA shrinks by the two stuffers

The sheet now carries the cargo alone. Measured on the AP-1 demo, 72 rows either way:

| | before | after |
| --- | --- | --- |
| `parts.tsv` block length | 133 to 1,149 | 83 to 1,099 |

That is 50 bases off every row. Each 29-base external stuffer costs 25, not 29: the entry
overhang `AGGA` and the cloning scar `TTCC` stay on the cargo, because a fragment's overhang is
counted with the piece it joins. Two independent measurements agree. The row lengths above differ
by 50 at both ends, and `N_JUN` goes from 852 to 802 bases with `N_JUNB` from 900 to 850, interiors
byte-identical. Nothing else in the design moved: `pool.tsv` (131 oligos, every one 350 nt), `oligo.dna`, `barcodes.tsv`, `changes.tsv`,
`round-1.dna`, `round-2.dna` and `product.dna` (6,435 bp) are byte-identical, and the bill still
totals 3,130.59. The oligo route already split the cargo and not the block, which is why only
the route that orders a block whole changes — the defect this closes.

### 7.2 What a round weighs

A donor is a plasmid now, so the donor digest weighs one:

| Round 1 | before | after |
| --- | --- | --- |
| donor digest | 563 bp, the mean block | 5,918 bp, that block on the backbone |
| released fragment | 559 bp | 559 bp |

5,918 is 5,789 less the 430-base cassette plus the mean block less the shared scar. The released
fragment is unchanged, which is the point: the same part comes off, from a bigger molecule.

### 7.3 The cargo assembly opens its own vector with its own enzyme

`protocols/creation`'s assembly step opened the destination with BbsI and SrfI, the digest a
round opens the library with. It now opens the entry vector with BsmBI, the digest that admits a
cargo, and runs no blunt chopper: the counter-selection leaves with the enzyme's own sites, so a
vector that closed on no cargo is a vector that was never cut. The step weighs 5,359 bp of
opened backbone, `DMX-entry, opened`, in NEB's E1602 table. BsmBI is bought on the reagent list
now, beside the four a round already names.

The rounds no longer take that vector. `Assembly` is handed the archive plate, or the clonal
wells a read-back left, and the **destination vector** — one molecule each way round.

### 7.4 Every run writes the creation page

A block ordered whole used to go straight into round 1's release digest, because the vendor
shipped it with its own external stuffers. It has none now, so it cannot be released until it
sits on the entry vector, and the page that puts it there has to run on both routes. `Creation`
is therefore unconditional: with a pool it is the two PCRs and the assembly; without one it is
the assembly alone, one piece a well, and nothing else changes. The AP-1 demo has a pool, so its
own chain is the same eight pages it was.

That is the whole of the defect: the oligo route already split the cargo and left the stuffers
to the vector, and the route that ordered a block whole did not.

### 7.5 Files

| | before | after |
| --- | --- | --- |
| the vector a round opens | — | `destination.dna`, 5,393 bp |
| the vector a part is released from | `block-vector-1.dna` (the destination) | `entry-vector.dna`, 5,789 bp |
| maps beside the protocol | `block-vector-1-map.html` | `destination-map.html`, `entry-vector-map.html` |

The destination's record is now written for every build, not only one with an oligo pool, so the
round-1 ligation figure links the record it is drawn over either way.

### 7.6 Both molecules carry KanR

The destination and the default entry vector are both selected on kanamycin, each by §2.3's own
marker swap: `entry_vector` runs the same `_marked` step the destination's rebuild does. Departure
D11 forces it on both, the final transfer moving cargo into an AmpR or CarbR working vector.

Issue #628 recorded that AmpR on the donor against KanR on the destination keeps an escaped donor
off the plate. **That is no longer true of the default pair.** No marker tells the two apart. What
does the work is §6's table, which is PmeI on the donor backbone, SrfI on the excised stuffer core,
and the 60 °C end soak. None of it rests on a marker.

The principles say nothing about a marker, which is the point: a lab's own entry vector may carry
any, and the one it carries changes nothing the method relies on. `gate._blunt_sites` now refuses a
backbone with no blunt site beside a releasing cut, which is the part of §6's table the vector
itself has to supply.
