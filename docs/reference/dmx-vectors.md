# The vectors built from DMX0001

Two plasmids are built from one deposited parent, **DMX0001**,
[Addgene 247434](https://www.addgene.org/247434/). They belong to two different methods, and the
whole design only makes sense if the two are kept apart.

| | DMX | iGGA |
| --- | --- | --- |
| What it does | Makes one part, in one well, and proves it is right | Joins validated parts into every combination, round by round |
| Its plasmid | the **DMX entry vector** | the **destination vector** |
| Cut with | BsmBI, a Type IIS enzyme | BbsI opens the destination; BsaI frees the part from a loaded entry vector |
| Joined with | T4 ligase | T7 ligase |
| What stops an empty clone growing | **ccdB**. It leaves with the cut, so a vector that took nothing in still carries it and gives no colonies | **Nothing like it in a round.** PmeI and SrfI cut what should not survive, and T7 ligase cannot put a blunt end back together. The final transfer is the exception: it goes into a working vector fitted with a ccdB cassette, and that step does run a counter-selection |
| PmeI and SrfI | **no part in it at all** | the whole of its selection |

The two meet at exactly one point. A validated part sits in its entry vector, and iGGA takes that
loaded plasmid as its donor. Everything on the entry vector that DMX itself has no use for is
there for that hand-off.

A few words used below:

| Word | What it means |
| --- | --- |
| Type IIS enzyme | An enzyme that cuts beside its own recognition sequence, not inside it. The four bases it leaves are yours to choose. BsaI, BsmBI and BbsI are the three used here |
| Overhang | The four-base single-stranded end such a cut leaves. Two pieces of DNA join only where their overhangs pair |
| Blunt cutter | PmeI and SrfI cut straight across both strands and leave no overhang at all |
| ccdB | A gene whose product kills ordinary *E. coli*. A plasmid still carrying it gives no colonies, so it weeds out vector that took no insert |
| AGGA and TTCC | The two overhangs every cargo carries, one at each end |

## The three plasmids side by side

Every number here was measured from the files, not copied from a map.

| | DMX0001 (parent) | DMX entry vector | iGGA destination |
| --- | --- | --- | --- |
| Length | 5,839 bp | 5,789 bp | 5,393 bp |
| Marker | AmpR (ampicillin) | KanR (kanamycin) | KanR (kanamycin) |
| BsaI sites | 3 | 2 | 2 |
| BsmBI sites | 2 | 2 | 0 |
| BbsI sites | 4, all in the backbone | 4, all in the backbone | 2, both inside the spacer |
| PmeI sites | 0 | 2 | 2 |
| SrfI sites | 1 (inside ccdB) | 1 (inside ccdB) | 1 (inside the spacer) |
| ccdB | yes | yes | no |
| What a cut frees | 430 bp, AGGA/TTCC | the loaded part, AGGA/TTCC | the 30-base spacer, AGGA/TTCC |

The parent is a good starting point for both. Its two Type IIS pairs sit nested, one inside the
other, around the ccdB it carries, and both pairs cut at the same two places and leave AGGA and
TTCC — exactly the overhangs the parts carry. A cargo enters by the inner pair and takes the ccdB
away with it; the outer pair survives, and can free the part again later.

## The DMX entry vector: two changes

| # | Change | Why |
| --- | --- | --- |
| 1 | AmpR is replaced by KanR, and the parent's third BsaI site goes with it | The library ends up in an ampicillin backbone, and the two must not share a marker. That third site sat inside AmpR, so the swap removes it for free |
| 2 | A PmeI site goes in ahead of the ribosome binding site, and a second past the 6xHis tag | **Not for DMX.** DMX never cuts this plasmid with PmeI. They are there so that a loaded entry vector can be handed to iGGA, which needs a blunt cut outside each of the two sites that free the part |

Nothing else changed, and nothing was taken out. DMX's own chemistry is the parent's: BsmBI
admits the cargo, T4 ligase joins it, and the ccdB that leaves with the cut is what keeps an
empty vector from growing. No blunt cutter is involved in any of it.

Two things follow, and both are worth saying out loud:

- **The SrfI site inside ccdB is not needed.** It came with the parent and it leaves with the
  ccdB the moment a cargo goes in. DMX has no use for it, and iGGA does not reach it either.
- **The ordering desk gains the most.** Because the plasmid spells 25 bases of the 29-base pad at
  each end, every synthesised part is 50 bases shorter. Measured on the worked example: none of
  the 72 parts carries a site for BsaI, the enzyme that frees it later.

### One entry vector, not the only one

The lab will build more, on whatever marker and backbone it holds. What is fixed is the region
around the cut sites — 527 bases, blunt site through blunt site — and nothing else: not the
length, not the marker, not a base of the backbone. Four rules decide whether a plasmid can
serve, and they do not all belong to one method:

1. A cargo enters by the inner enzyme pair, facing inward around the piece they take out.
2. The outer pair frees that same piece again.
3. The pair it frees on is the pair the barcode chain closes on.
4. A blunt site sits outside each freeing cut, clear of the primers that read a well.

Rules 1 and 3 are **DMX's own**: a cargo going in, and a well being marked by barcode ligation,
which runs on the same pair the outer enzyme frees. DMX cannot ask for rule 3 itself — it takes a
design as a name and a fragment count — so the check lives on iGGA's side of the code while the
requirement stays DMX's. Rules 2 and 4 are **iGGA's requirements on a DMX plasmid**: no DMX step
cuts the blunt sites rule 4 asks for.

Each rule reads a simulated digest and never the bases, so **ccdB itself is not required by the
rules**: a plasmid with inert filler in its place passes all four. It is required by DMX, which
is a different matter — without it, nothing stops an empty well growing. Rule 4 is only asked
where a primer that reads a well binds the plasmid, since there is no window to judge a blunt
site against otherwise.

The file that ships is the default instance on one chosen backbone:
[entry-vector.dna](../examples/ap1-library/entry-vector.dna) to open in SnapGene,
[entry-vector.gb](../examples/ap1-library/entry-vector.gb) as plain text, and
[entry-region.gb](../examples/ap1-library/entry-region.gb) for the 527 bases alone, which is what
a lab orders. A lab naming its own plasmid is held to the four rules and to nothing else.

## The iGGA destination: four changes

| # | Change | Why |
| --- | --- | --- |
| 1 | The parent's 430 bp insert, **ccdB and all**, is swapped for a 34-base spacer | A round has to give that span up to a part. A BbsI cut frees 30 of those bases, with a four-base overhang left at each end. The two BsaI sites outside the span stay: they free the finished library at the end of the run |
| 2 | A PmeI site goes in on each side, just outside those two BsaI sites | For the end of the run. When the finished library is cut out, PmeI strips the spent backbone of the ends that would let it take its own cargo back |
| 3 | AmpR is replaced by KanR, and the parent's third BsaI site goes with it | Same reason as on the entry vector, and the same free removal |
| 4 | All four of the parent's BbsI sites are silenced, a base each: two without changing the protein they sit in, two in DNA that codes for nothing | A round opens this plasmid with BbsI, and the only sites it may cut are the two inside the new spacer. Any other would be cut as well |

**Giving up ccdB is what makes PmeI and SrfI necessary.** A round has no toxin, so three things
stand in its place:

- The spent donor backbone is cut by PmeI in the same tube that frees the part, so the two pads
  left behind are blunt at the cut.
- The 30-base spacer that comes out of the destination carries an SrfI site, so it is chopped in
  the tube it leaves and cannot drop back in.
- **T7 ligase is the third, and it is why the first two work.** T7 joins no blunt end in this
  reaction, so nothing the choppers leave can re-circularise. A blunt-joining ligase such as T4
  would undo the whole scheme — which is why a round must not use the enzyme mix DMX uses.

[vector.gb](../examples/ap1-library/vector.gb) is the destination the worked example runs on.

## Does it all hold up?

Four claims are measured on the files, one is reasoning nobody has tested at the bench, and
three points are open.

| Claim | Standing |
| --- | --- |
| Both plasmids give up their piece on AGGA and TTCC | **Measured** from a simulated digest of each file |
| The blunt sites sit clear of the primers that read a well | **Measured** on the files, from the primer footprints |
| No part carries a site the enzyme that frees it cuts | **Measured**: no BsaI site in any of the 72 parts. Each part does carry two BbsI sites, which is the spacer it hands on, by design |
| The tag reads on a validated clone whose cargo is whole codons | **Measured** on the 72 loaded donors: 48 read `HHHHHH`, and the 24 that end a chain cannot |
| A round leaves the wanted product as the only new circle | **Reasoned, not measured.** Nobody has counted colonies with and without the blunt cutters |

**DMX's own selection is the straightforward half.** ccdB is a published counter-selection doing
the job it was made for, and the cargo goes in by one Type IIS pair with the toxin leaving on the
same cut. There is nothing clever to go wrong.

**iGGA's half rests on the ligase.** The argument is sound and every piece of it is in the
files, but it is reasoning, not a colony count. One gap is worth stating: a destination that
never opened at all is still a circle, carries no toxin, and transforms. Nothing in a round
removes it. That is why every round plates a no-donor control, so the background can be
subtracted before the round is judged against its colony floor.

One measured point and three open ones on the plasmids themselves:

**The 6xHis tag reads on every block but the one that ends a chain.** Once a cargo goes in, 21
bases of the vector stand in the reading path, the start codon among them: 11 from that codon to
the cargo and 10 from the cargo to the tag. A whole number of codons, so a cargo of whole codons
leaves the tag in frame, and 48 of the worked example's 72 blocks read `HHHHHH`. The other 24 end
a chain, and the method holds those one base past whole codons, so no tag on this vector can read
both them and the rest. Nothing in iGGA needs the tag, and nothing but the arithmetic puts it in
frame — but a barcode is held clear of stops in the frame this vector reads it in as well as the
library's, so a validated clone's read is not cut short by the barcode in front of the tag.

**Both plasmids carry kanamycin resistance.** An ampicillin entry vector against a kanamycin
destination would keep a stray entry vector off an iGGA plate. No version of this design ever had
that, so it is a safeguard passed up rather than one lost. The marker is free to change, so a lab
that wants it can put its own entry vector on ampicillin.

**Four BbsI sites stay in the entry vector.** The argument is that no tube this plasmid sits in
ever holds BbsI, and that all four lie outside the piece a round frees. Both hold on the current
files, and both would stop holding if anyone opened an entry vector with BbsI. Worth re-checking
before any change to the enzyme choices.

**The 3' blunt site and the stop codon share a base.** Putting PmeI in past the tag respelled the
parent's stop from TAA to TAG, the new G being the blunt site's first base. The tag still
terminates, but the two now overlap: move that site and the tag stops terminating. The same
region has a second overlap, where the 3' BsaI site covers the tag's first base. Both are drawn
on the map, so that an edit cannot break one quietly.

None of them is a reason to hold up an order. They are the things to watch once the plasmids
are in hand.
