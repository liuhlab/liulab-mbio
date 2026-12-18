# The vectors built from DMX0001

A round of library assembly runs on two plasmids, and both are built from one deposited parent:
**DMX0001**, [Addgene 247434](https://www.addgene.org/247434/). This page says what the lab
changed, why each change is there, and which parts of the design are measured and which rest on
reasoning alone.

The two are the **destination vector**, which every round opens and takes a part into, and the
**DMX entry vector**, which holds one validated part until a round releases it. A third plasmid,
the working vector, takes the finished library at the end of the run and is not built from this
parent.

A few words used below:

| Word | What it means |
| --- | --- |
| Type IIS enzyme | An enzyme that cuts beside its own recognition sequence, not inside it. The four bases it leaves are yours to choose. BsaI, BsmBI and BbsI are the three used here |
| Overhang | The four-base single-stranded end such a cut leaves. Two pieces of DNA join only where their overhangs pair |
| Blunt cutter | PmeI and SrfI cut straight across both strands and leave no overhang. A blunt end cannot pair with a four-base end, so it joins nothing in these tubes |
| ccdB | A gene whose product kills ordinary *E. coli*. A plasmid still carrying it gives no colonies, so it weeds out vector that took no insert |
| AGGA and TTCC | The two overhangs every cargo in this method carries, one at each end |

## The three plasmids side by side

Every number here was measured from the files, not copied from a map.

| | DMX0001 (parent) | Destination | DMX entry vector |
| --- | --- | --- | --- |
| Length | 5,839 bp | 5,393 bp | 5,789 bp |
| Marker | AmpR (ampicillin) | KanR (kanamycin) | KanR (kanamycin) |
| BsaI sites | 3 | 2 | 2 |
| BsmBI sites | 2 | 0 | 2 |
| BbsI sites | 4, all in the backbone | 2, both inside the spacer | 4, all in the backbone |
| PmeI sites | 0 | 2 | 2 |
| SrfI sites | 1 (inside ccdB) | 1 (inside the spacer) | 1 (inside ccdB) |
| ccdB | yes | no | yes |
| What a cut frees | 430 bp, AGGA/TTCC | the 30-base spacer, AGGA/TTCC | the loaded part, AGGA/TTCC |

The parent is already a destination of sorts. Both its Type IIS pairs cut at the same two
places, and both leave AGGA and TTCC: exactly the overhangs this method's parts carry. That is
what makes it worth rebuilding rather than starting over.

## What changed in the destination vector

Four changes. A script makes all four from the parent file, so each one can be re-measured
rather than trusted.

| # | Change | Why |
| --- | --- | --- |
| 1 | The parent's 430 bp insert, ccdB and all, is swapped for a 34-base spacer | A round has to give that span up to a part. A BbsI cut frees 30 of those bases, with a four-base overhang left at each end. The two BsaI sites outside the span stay, because they free the finished insert at the end of the run |
| 2 | A PmeI site goes in on each side, just outside those two BsaI sites | They are for the end of the run, not for a round. When the finished library is cut out, PmeI strips the leftover backbone of the ends that would let it take its own cargo back |
| 3 | AmpR is replaced by KanR, and the parent's third BsaI site goes with it | The library ends up in an ampicillin backbone, and the two must not share a marker. That third site sat inside AmpR, so the swap removes it for free |
| 4 | All four of the parent's BbsI sites are silenced, a base each: two without changing the protein they sit in, two in DNA that codes for nothing | A round opens this plasmid with BbsI, and the only sites it may cut are the two inside the new spacer. Any other would be cut as well |

**Losing ccdB is not losing the safety net, but the net has a hole in it.** What a round does
about unwanted molecules, measured against the steps the package actually writes:

- The leftover donor backbone is cut by PmeI in the same tube that releases the part, so neither
  of the two pads left behind can join anything.
- The 30-base spacer that comes out of the destination carries an SrfI site, so it is chopped in
  the tube it leaves, and cannot drop back in.
- **Destination that never opened is not removed at all.** It is still a circle, and it still
  gives colonies. The round's page handles that by counting: plate a dilution beside a no-donor
  control, and subtract the control before judging the round against its colony floor.

Both digests are cleaned up before the ligation, so no enzyme is present while ends are being
joined. A toxin would have given the third case a real answer. The method's reason for not
carrying one is that it would have to ride through every round of the run.

## What changed in the entry vector

Two deliberate changes, plus what the marker swap takes with it.

| # | Change | Why |
| --- | --- | --- |
| 1 | AmpR is replaced by KanR, and the parent's third BsaI site goes with it | Same reason: the final working vector carries a different marker |
| 2 | A PmeI site goes in ahead of the ribosome binding site, and a second past the 6xHis tag | A loaded entry vector is what a round takes its part from. BsaI frees the part; PmeI, in the same tube, cuts up the backbone left behind |

The parent already spells the rest. Its two Type IIS pairs sit nested, one inside the other,
around the ccdB it carries: a cargo enters by the inner pair, and the ccdB leaves with that cut,
while the outer pair survives to free the part again later. That nesting is the parent's own
design, and the two blunt sites finish it.

The gain is at the ordering desk. The plasmid spells 25 bases of the 29-base pad at each end, so
every synthesised part is 50 bases shorter. Measured on the worked example: none of the 72 parts
carries a site for BsaI, the enzyme that releases it.

**This is one entry vector, not the only one.** The lab will build more, on whatever marker and
backbone it holds. What the method fixes is the region around the cut sites — 527 bases, blunt
site through blunt site — and nothing else: not the length, not the marker, not a base of the
backbone. Four rules decide whether a plasmid can serve:

1. A cargo enters by the inner enzyme pair, facing inward around the piece they take out.
2. The outer pair frees that same piece again.
3. The pair it frees on is the pair the barcode chain closes on.
4. A blunt site sits outside each freeing cut, clear of the primers that read a well.

Two things are worth knowing about how those rules are checked. Each one reads a simulated
digest and never the bases, so **ccdB itself is not required**: a plasmid with inert filler in
its place passes all four. And rule 4 is only asked where a primer that reads a well binds the
plasmid, since there is no window to judge a blunt site against otherwise.

The file that ships is the default instance of those rules on one chosen backbone:
[entry-vector.dna](../examples/ap1-library/entry-vector.dna) to open in SnapGene,
[entry-vector.gb](../examples/ap1-library/entry-vector.gb) as plain text, and
[entry-region.gb](../examples/ap1-library/entry-region.gb) for the 527 bases alone, which is what
a lab orders. A lab naming its own plasmid is held to the four rules and to nothing else. The
destination that goes with it is [vector.gb](../examples/ap1-library/vector.gb).

## Does it all hold up?

Mostly. Three claims are measured on the files, one is reasoning nobody has tested at the bench,
and four points are open.

| Claim | Standing |
| --- | --- |
| Both plasmids give up their piece on AGGA and TTCC | **Measured** from a simulated digest of each file |
| The blunt sites sit clear of the primers that read a well | **Measured** on the files, from the primer footprints |
| No part carries a site the enzyme that releases it cuts | **Measured**: no BsaI site in any of the 72 parts. Each part does carry two BbsI sites, which is the spacer it hands on, by design |
| The reaction leaves the wanted product as the only circle that can form | **Reasoned, and incomplete.** Unopened destination survives a round, as above. Nobody has counted colonies with and without the blunt cutters |

The four open points, written plainly:

**The 6xHis tag is out of frame.** On the entry vector the start codon and the tag are 451 bases
apart, so the tag only reads if the cargo between the two overhangs has a length that works out
to the right multiple of three. This comes from the parent, where the same two sit the same 451
bases apart; the rebuild neither caused it nor fixed it. Nothing in the method checks it, and
nothing in the method reads the tag. If you want a tagged protein off a validated clone, check
the arithmetic yourself.

**Both plasmids carry kanamycin resistance.** An ampicillin entry vector against a kanamycin
destination would keep a stray entry vector off the plate. No version of this design ever had
that, so it is a safeguard passed up rather than one lost: before the entry vector existed, the
destination stood in both roles and there was one marker to begin with. What keeps a wrong
molecule off the plate is the blunt cutting above, not the marker. The marker is free to change,
so a lab that wants the safeguard can put its own entry vector on ampicillin.

**Four BbsI sites stay in the entry vector.** The argument is that no tube this plasmid sits in
ever holds BbsI, and that all four lie outside the piece a round frees. Both hold on the current
files, and both would stop holding if anyone opened an entry vector with BbsI. Worth re-checking
before any change to the enzyme choices.

**The 3' blunt site and the stop codon share a base.** Putting PmeI in past the tag respelled
the parent's stop from TAA to TAG, the new G being the blunt site's first base. The tag still
terminates, but the two now overlap: move that site and the tag stops terminating. The same
region has a second overlap, where the 3' BsaI site covers the tag's first base. Both are drawn
on the map, so that an edit cannot break one quietly.

None of the four is a reason to hold up an order. They are the things to watch once the plasmids
are in hand.
