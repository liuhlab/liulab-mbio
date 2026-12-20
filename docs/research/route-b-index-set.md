---
search:
  exclude: true
---

# Route B's 192 index marks: the document, and every mark read against it

Research note for issue #702, under #312. It closes the first open gap of
`docs/research/route-b-index-primers.md` §8 — *"whether an E6440 set really holds 96 distinct i7
and 96 distinct i5"* — and the answer differs from the inference §5 drew. Everything below was
retrieved or measured on **2026-12-20**.

## The short answer

**An authoritative document exists, and it is Illumina's, not NEB's.** *Illumina Adapter
Sequences*, document **1000000002694 v22**, September 2025, tabulates four sets of 96 unique dual
index pairs. Each set holds **96 distinct i7 and 96 distinct i5 10 nt sequences**, every one
printed in both orientations, with no login. That is the thing `Reference.source` wants.

**NEB's E6440 family does not hold 192 marks, and this is where §5 was wrong.** Read well by
well, a 96-pair set is built from **96 distinct 8-mers, not 192**. The i7 column and the i5
forward column of one set are the *same 96 sequences*, permuted across the plate: index `S762`
and index `S562` are one 8-mer, `TTACCGAC`, in the i7 slot of well A1 and the i5 slot of well A7.
Each set holds 96 distinct i7 *IDs* and 96 distinct i5 *IDs* over 96 sequences, which is not what
"96 distinct on each side" was taken to mean.

**Every candidate still fails this package's distance rule, and the two differ by an order of
magnitude.** Measured with `mbio.barcodes` at `MIN_DISTANCE = 3` under Sequence-Levenshtein: an
Illumina 96-mark side breaks **2 to 11 pairs**; a NEB one breaks **92 to 113**. Length is why —
10 nt against 8. Neither reaches 3, so neither can be ordered as published without a decision
about what to drop.

## How to read this note

| Claim | Standing |
| --- | --- |
| The NEB tables, their structure, every ID and every sequence | **firsthand** — two NEB manuals, fetched by plain `curl`, read as text |
| The orientation rule for i5 and for i7 | **firsthand**, from two vendors independently |
| The Illumina tables | **firsthand pages, delegated retrieval.** A subagent of this session fetched them; the saved HTML was re-parsed and every relation re-checked here. Not read from a summary, but not fetched by the hand that counted |
| Every distance, every enzyme site, every count | **measured** by `mbio.barcodes` and `mbio.sites` |

## 1. Licence, and one claim §1 did not anticipate

`route-b-index-primers.md` §1 governs: **a sequence may be used, a document may not be
mirrored.** No manual, no PDF and no transcription of a table is committed here. The sequences
named below are single facts, each the subject of a finding, re-entered by hand.

**Illumina asserts more than copyright on the document.** Page 2 of 1000000002694 v22 reads, in
part: *"The oligonucleotides are proprietary to Illumina. Their manufacture, use, and sequence
information are protected by intellectual property"*, and *"Your permission to copy or
distribute sequence information is limited to within your institution"*, with publication
permitted under the notice *"Oligonucleotide sequences © 2025 Illumina, Inc. All rights
reserved."*

That is a claim over the **sequence information**, not over a plasmid. `AGENTS.md`'s rule — *"an
MTA or UBMTA governs a plasmid, never its bases"* — answers a different question, and §1's own
line is about mirroring a document. **This note does not resolve it**, because it does not have
to: nothing is shipped either way, and a confirmed set stays user-held data as Route A's kit is.
It is recorded because the question will arrive the first time someone proposes shipping the
table, and because the tracker is public. It is an open gap below.

## 2. The two documents

### 2.1 Illumina, and why it is the citable one

**Illumina, *Illumina Adapter Sequences*, document # 1000000002694 v22, September 2025.** Served
without a login at `support-docs.illumina.com/SHARE/AdapterSequences/Content/`, as plain HTML
tables, and as one PDF at the same path. Pages read: `Illumina-UDIndexes.htm` (Sets A to D, plus
a 48-row LT table) and `IDTIllumina-UDIndexes.htm` (Plates A to D).

Three things make it stronger than NEB's.

**Both indices, both orientations.** The columns are `i7 Bases in Adapter`, `i7 Bases for Sample
Sheet`, `i5 Bases in Adapter`, `i5 Bases for Sample Sheet in Forward Orientation`, and
`i5 Bases for Sample Sheet in Reverse Complement Orientation`. NEB prints i7 in one orientation
only; Illumina prints the oligo orientation outright, for both sides.

**The two sides are mostly different sequences.** In Set A the i7 pool and the i5 pool overlap in
**16 of 96** sequences, so the set supplies 176 distinct 10-mers. Sets B, C and D overlap in 30,
13 and 8. None is NEB's single reused pool.

**10 nt, uniformly** — stated on the page, *"The index adapters are 10 bases long, instead of the
typical eight bases"*, and measured true in every column of every row.

**Cite the document and the page, never the directory.** `support-docs.illumina.com/SHARE/
AdapterSequences/` itself now returns HTTP 404; `route-b-index-primers.md` §3.2 read it on
2026-10-06, so it has gone in the interval. The `Content/<page>.htm` paths serve.

### 2.2 NEB, read in full and kept for the comparison

**New England Biolabs, *NEBNext Multiplex Oligos for Illumina (96 Unique Dual Index Primer Pairs
Sets 1–5)*, instruction manual Version 11.0_6/26**, for NEB E6440S/L, E6442S/L,
E6444S/L, E6446S/L and E6448S/L.

Tables 3.1 to 3.5, pages 14 to 28: 480 rows, each with the well position,
both index IDs, the i7 read and the i5 read in both orientations.

**A second NEB manual prints four of the five sets and agrees row for row.** *Unique Dual Index
UMI Adaptors DNA Sets 1–4*, Version 4.0_6/26 (E7395S/L, E7874S/L, E7876S/L, E7878S/L), Tables
3.1 to 3.4. All **384 rows are identical** — well, both IDs, the i7 read and both i5
orientations. The index pool is NEB's, not one kit's.

**The edition is load-bearing.** Revision 10.1 (1/26), in the manual's own history, is a *"well
position product number update"*: which index ID sits in which well changed one revision before
the one read here. A source for this set that names no edition is not usable.

`neb.com` HTML still refuses an automated client. Four filename guesses returned HTTP 403 with an
HTML body; only the full multi-product filename under `neb.com/-/media/nebus/files/manuals/`
serves. §3.2's finding holds unchanged.

## 3. A printed index is sometimes a read, not an oligo

This is the orientation trap, and it is the one that would assign a well to the wrong design.

NEB's **tube** kits print the whole molecule beside its expected read, so the relation can be
measured rather than assumed. From *Dual Index Primers Set 1*, Version 6.0_6/24 (E7600S), pages
11 and 12, all 20 primers:

- **i5, 8 of 8.** The *forward strand workflow* column **is** the 8-mer as the oligo spells it
  5'→3'. The i501 primer carries `AATGATACGGCGACCACCGAGATCTACAC`, then `TATAGCCT`, then
  `ACACTCTTTCCCTACACGACGCTCTTCCGATC*T`; the printed columns are `TATAGCCT` and `AGGCTATA`.
- **i7, 12 of 12.** The single *expected i7 index read* column is the **reverse complement** of
  the 8-mer the oligo spells. The i701 primer carries `CAAGCAGAAGACGGCATACGAGAT`, then
  `CGAGTAAT`, then `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T`; the printed read is `ATTACTCG`.

**Illumina confirms the same rule independently, and prints both columns.** Its pages give the
context as `CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGG` and
`AATGATACGGCGACCACCGAGATCTACAC[i5]TCGTCGGCAGCGTC` — the same P7 and P5 prefixes NEB's tube
primers carry. Across all **822 rows** of the two UD pages: `revcomp(i7 in adapter)` equals
`i7 for sample sheet` in every row, `i5 in adapter` equals `i5 forward orientation` in every row,
and `revcomp(i5 forward)` equals `i5 reverse complement` in every row. Zero violations of any of
the three.

So **an i7 row and an i5 row printing the same 8-mer describe oligos that are reverse complements
of each other.** A mark copied from NEB's i7 column into a Route B primer is the reverse
complement of the oligo NEB ships under that ID.

For Route B that costs nothing in function — there is no P5, no P7 and no index read, and
software reads the mark out of the amplicon (§4 of the earlier note). It costs traceability.
**Record the sequence and the orientation it was taken in, never the ID alone.**

## 4. Every mark, confirmed

| What was checked | Result |
| --- | --- |
| NEB rows parsed and checked | 480, five tables of 96 |
| NEB rows read by eye against the printed table | **192 in full** — all of Set 1 (E6440) and Set 2 (E6442) — and 67 more spot-read across Sets 3 to 5 |
| Illumina rows parsed and checked | 822 across the two UD pages; 384 of them the Sets A to D proper |
| Illumina rows read by eye | **96 in full** — all of Set A |
| Well positions, NEB | A1 to H12 complete in all five sets, no duplicate |
| Index length | NEB 8 nt, Illumina 10 nt, every column, every row |
| Distinct i7 and distinct i5 sequences, per set | 96 and 96 in both vendors — **but NEB's are the same 96** |
| NEB `i7` ID *n* and `i5` ID *n* carry one sequence | 96 of 96, in all five sets |
| i7 and i5 pools overlap, per set | NEB **96 of 96**; Illumina 16, 30, 13 and 8 of 96 |
| The reverse-complement columns | exact, in 480 of 480 NEB rows and 822 of 822 Illumina rows |
| Cross-set sequence overlap, NEB | none; 480 distinct 8-mers across the five sets |
| NEB manual against the E7395-family manual | 384 of 384 rows identical |

**Nothing disagreed with `route-b-index-primers.md` except its §5 inference**, which this note
corrects. Its one quoted claim about the plate manuals — that they tabulate the index and nothing
else — held. Its reading of Illumina's table as 60 pairs was an undercount of a 384-pair table,
not an error.

## 5. The package's own rules, run

`mbio.barcodes.check_barcodes` at `BarcodeRules(length, phase=None, forbidden=("BsaI", "BsmBI",
"BbsI", "PmeI", "SrfI"), distance=3)`, and `mbio.sites.find_sites` across the junction with each
LevSeq annealing region. **Each side is judged on its own**, because a forward mark is told apart
from other forward marks and the annealing region resolves which end a read came from.

| 96 marks | Sequence-Levenshtein | Hamming | Pairs under 3 | Enzyme sites |
| --- | --- | --- | --- | --- |
| Illumina Set A i7 | 2 | 3 | **2** | 0 |
| Illumina Set A i5 | 2 | 3 | **5** | 0 |
| Illumina Set B i7 / i5 | 2 | 3 | 3 / 6 | 0 |
| Illumina Set C i7 / i5 | 1 | 3 | 9 / 11 | 0 / 1 |
| Illumina Set D i7 / i5 | 2 | 3 | 7 / 10 | 2 / 2 |
| NEB Set 1 (E6440) | 2 | 3 | 113 | 0 |
| NEB Set 2 (E6442) | 1 | **2** | 92 | 0 |
| NEB Sets 3, 4, 5 | 2 | 3 | 94, 96, 97 | 2, 0, 2 |

**Illumina Set A is the best-placed candidate by a wide margin**: 2 bad pairs on the forward side
and 5 on the reverse, none spelling a site. NEB's best set breaks 113 pairs. Whether a 96-mark
side can be repaired by substitution rather than by dropping to 94 and 91 is design work this
note does not do.

Two findings are worth naming on their own.

**NEB Set 2 does not reach Hamming 3.** `AAGCGACT` and `ACACGACT` stand 2 mismatches apart, and
`CACTGTAG` and `CACCTGTA` 1 edit. Hamming 3 is the separation an Illumina-compatible index set is
assumed to be designed for; one published set is not.

**Five NEB marks of 480 spell an enzyme site, and one of them is clean on its own.**
`AGAGACGG` and `ATCGTCTC` (BsmBI), `GAGACCAA` (BsaI) and `AGAAGACC` (BbsI) spell a site
unaided, all in Sets 3 and 5. `AAGGAGAC`, Set 2 well D4, spells nothing alone but completes a
BsmBI site **across the junction** with the reverse annealing region, whose first base is `G`.
That is the junction check earning its place: the mark is clean and the primer is not.

**One more defect, specific to building 192 marks from one NEB plate.** Taking the oligo
orientations as §3 gives them, a 96-well plate supplies 96 sequences and their 96 reverse
complements. For Sets 2 to 5 that is 192 distinct 8-mers; for **Set 1 it is 190**, because
`CTTAGGAC` (S749/S565) and `GTCCTAAG` (S770/S540) are exact reverse complements of one another.
Either way the union stands 1 edit apart, worse than the set alone.

## 6. What this means for `INDEX_PRIMERS`

A document is confirmed; a *set* is not chosen. The two are different, and ADR 0030 turns on the
second.

A `Source` naming Illumina 1000000002694 v22 would tell a reviewer that the method's 192 marks
rest on that document. They do not. No published set reaches `MIN_DISTANCE` as it stands, the
choice between dropping marks and substituting them is unmade, and which marks a lab buys is
still the bench decision §7 left open. Naming the document would be the misreading ADR 0030
refuses — *"a reviewer reading `NEBNext E6440` beside a plan would take the set as established"*.

**So `source` stays `None`, and now for a measured reason rather than an absent one.** The
`Unknown` is no longer a gap in the evidence. It is the finding: the published index sets this
method could draw on do not meet the method's own separation rule, and the 24 nt ONT set LevSeq
uses remains the only source designed for the error model Route B reads under.

## 7. Open gaps

- **Illumina's claim over the sequence information** (§1). Unresolved, and it decides nothing
  today because nothing ships. It decides whether a confirmed set may ever be committed.
- **Whether 96 marks can be drawn at Sequence-Levenshtein 3 at all, at 8 or 10 nt.** Not asked
  here. `design_barcodes` answers it directly, and the answer decides whether a published set is
  worth the traceability it buys.
- **Whether Illumina Set A can be repaired by substitution.** 7 bad pairs over two sides, against
  a pool of 384. Arithmetic says yes; nothing here measured it.
- **The ONT native barcode terms**, unchanged from §8. Still the gap that matters most.
- **The price of 192 plate oligos**, unchanged from §8. Procurement, not evidence.
- **The Illumina pages were fetched by a delegated agent, not by the hand that counted.** The
  saved HTML was re-parsed here and every relation re-checked, and the vendor's own PDF agrees
  with the HTML, but no one in this session fetched the bytes.

## Sources

- Illumina, *Illumina Adapter Sequences*, document # 1000000002694 v22, September 2025. Pages
  `Content/Illumina-UDIndexes.htm`, `Content/IDTIllumina-UDIndexes.htm` and `Content/Overview.htm`
  under `support-docs.illumina.com/SHARE/AdapterSequences/`, and the PDF at the same path. Read
  2026-12-20, no login. The directory itself returns HTTP 404.
- New England Biolabs, *NEBNext Multiplex Oligos for Illumina (96 Unique Dual Index Primer Pairs
  Sets 1–5)*, instruction manual Version 11.0_6/26, NEB E6440S/L, E6442S/L, E6444S/L,
  E6446S/L, E6448S/L, Tables 3.1–3.5. Read 2026-12-20, plain `curl` from
  `neb.com/-/media/nebus/files/manuals/`.
- New England Biolabs, *NEBNext Multiplex Oligos for Illumina (Unique Dual Index UMI Adaptors DNA
  Sets 1–4)*, instruction manual Version 4.0_6/26, NEB E7395S/L, E7874S/L, E7876S/L,
  E7878S/L, Tables 3.1–3.4. Read 2026-12-20, same path.
- New England Biolabs, *NEBNext Multiplex Oligos for Illumina (Dual Index Primers Set 1)*,
  instruction manual Version 6.0_6/24, NEB E7600S, pages 11–12. Read 2026-12-20, same path.
- `docs/research/route-b-index-primers.md` (#312) for the annealing regions, the licence verdict,
  the platform argument and the inventory this note tests.
- `docs/research/barcode-design.md` for the distance rules a mark set is held to.
- `docs/adr/0030-a-reference-default-is-its-provenance.md` for why a null source is deliberate.
