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
| What stops an empty clone growing | **ccdB** leaves with the cut. Cells that retain the intact cassette are selected against if they express ccdB and are sensitive to its product | **Nothing like it in a round.** PmeI and SrfI cut what should not survive, and T7 ligase cannot put a blunt end back together. The final transfer is the exception: it goes into a working vector fitted with a ccdB cassette, and that step does run a counter-selection |
| PmeI and SrfI | **no part in it at all** | the whole of its selection |

The two meet at exactly one point. A validated part sits in its entry vector, and iGGA takes that
loaded plasmid as its donor. Two PmeI sites support that hand-off. BbsI-free empty stock supports
later Golden Gate designs that use BbsI.

A few words used below:

| Word | What it means |
| --- | --- |
| Type IIS enzyme | An enzyme that cuts beside its own recognition sequence, not inside it. The four bases it leaves are yours to choose. BsaI, BsmBI and BbsI are the three used here |
| Overhang | The four-base single-stranded end such a cut leaves. Two pieces of DNA join only where their overhangs pair |
| Blunt cutter | PmeI and SrfI cut straight across both strands and leave no overhang at all |
| ccdB | A gene used to select against empty vector in *E. coli* that expresses it and is sensitive to its product |
| AGGA and TTCC | The two overhangs every cargo carries, one at each end |

## The three plasmids side by side

Every number here was measured from the files, not copied from a map.

| | DMX0001 (parent) | DMX entry vector | iGGA destination |
| --- | --- | --- | --- |
| Length | 5,839 bp | 3,163 bp | 5,393 bp |
| Marker | AmpR (ampicillin) | KanR (kanamycin) | KanR (kanamycin) |
| BsaI sites | 3 | 2 | 2 |
| BsmBI sites | 2 | 2 | 0 |
| BbsI sites | 4, all in the backbone | 0 | 2, both inside the spacer |
| PmeI sites | 0 | 2 | 2 |
| SrfI sites | 1 (inside ccdB) | 1 (inside ccdB) | 1 (inside the spacer) |
| ccdB | yes | yes | no |
| What a cut frees | 430 bp, AGGA/TTCC | the loaded part, AGGA/TTCC | the 30-base spacer, AGGA/TTCC |
| Drives its cargo | yes, from a backbone T7 promoter | **no** | no |

The parent is a good starting point for both. Its two Type IIS pairs sit nested, one inside the
other, around the ccdB it carries, and both pairs cut at the same two places and leave AGGA and
TTCC — exactly the overhangs the parts carry. A cargo enters by the inner pair and takes the ccdB
away with it; the outer pair survives, and can free the part again later.

## The DMX entry vector: four changes

| # | Change | Why |
| --- | --- | --- |
| 1 | The cassette moves onto pUC57-Kan, and the parent's third BsaI site and all four BbsI sites are left behind | The library ends up in an ampicillin backbone, and the two must not share a marker. The backbone reads no BsaI and no BbsI at all, so what would have been three domestication edits becomes none: only its two BsmBI sites are silenced |
| 2 | A PmeI site goes outboard of each BsaI site | **Not for DMX.** DMX never cuts this plasmid with PmeI. They are there so that a loaded entry vector can be handed to iGGA, which needs a blunt cut outside each of the two sites that free the part |
| 3 | The T7 promoter and the ribosome binding site move **inside** the stuffer, between the two BsmBI sites | Entry carries them off with ccdB, so a loaded vector holds its cargo as DNA and transcribes none of it. A part is expressed after transfer, in a vector chosen for it — not here, where uncontrolled expression of a toxic or aggregating domain would bias the library before it is built |
| 4 | ccdB stops being a fusion and gets its own cistron | The parent translates ccdB from a backbone start codon, through a 42-residue leader, as one reading frame. Move the binding site and that frame goes with it, so ccdB is given back the `ATG` it has of its own. The protein is unchanged |

DMX keeps the parent's entry chemistry. BsmBI admits the cargo, T4 ligase joins it, and the ccdB
that leaves with the cut selects against empty vector in a sensitive host that expresses it.

### Both ends of the region are load-bearing, and neither looks it

Moving the promoter nearly cost the read that validates every well, because the forward well
primer anneals to it. The footprint and the promoter overlap only partly: the primer's 31 bases
end one base before `TATAGGG`, the initiation module. So the footprint stays exactly where it
was and the module behind it becomes inert filler — a sequencing site that is not a promoter.

The far end has the same shape. The reverse well primer runs across the 5' end of the T7
terminator: nine of its bases lie ahead of that terminator and twenty inside it. Trimming the
terminator as a pET leftover would take most of the only site the reverse read has.

Call the forward pad effectively dead rather than provably dead. Stripped of its initiation
module, T7 polymerase can still bind the recognition half, and published promoter mutants there
lose orders of magnitude rather than reaching a clean zero.

Two more things follow, and both are worth saying out loud:

- **The SrfI site inside ccdB is not needed.** It came with the parent and it leaves with the
  ccdB the moment a cargo goes in. DMX has no use for it, and iGGA does not reach it either.
- **The ordering desk gains the most.** Because the plasmid spells 25 bases of the 29-base pad at
  each end, every synthesised part is 50 bases shorter. Measured on the worked example: none of
  the 72 parts carries a site for BsaI, the enzyme that frees it later.

### One entry vector, not the only one

The lab can choose a marker and backbone for the 653-base region. It holds more than the cut
sites: it also holds the promoter that drives the counter-selection, and the two places the
primers that read a well sit down. No backbone has to supply those three. Check the whole
assembled plasmid against these rules:

1. A cargo enters by the inner enzyme pair, facing inward around the piece they take out.
2. The outer pair frees that same piece again.
3. The pair it frees on is the pair the barcode chain closes on.
4. The empty vector has no BbsI sites, even across the origin.
5. A blunt site sits outside each freeing cut, clear of the primers that read a well.

Rules 1, 3 and 4 cover DMX entry, barcode ligation and stock compatibility. Rules 2 and 5 cover
iGGA's use of the loaded vector as a donor. Each round keeps donor release and destination
opening in separate digests.

The sequence checks can pass a stock with inert filler in the cassette. Bench counter-selection
requires ccdB. Rule 5 is measured from the primers that read a well, so on a plasmid neither
primer binds it is reported as not judged rather than passed.

The file that ships is the default instance on one chosen backbone:
[entry-vector.dna](../examples/ap1-library/synthesis/entry-vector.dna) to open in SnapGene,
[entry-vector.gb](../examples/ap1-library/entry-vector.gb) as plain text, and
[entry-region.gb](../examples/ap1-library/entry-region.gb) for the 711 bases alone, which is what
a lab orders for its choice of backbone.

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

Four claims are measured on the files and one is reasoning nobody has tested at the bench.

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

One measured point and two open ones on the plasmids themselves:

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

**The 3' blunt site and the stop codon share a base.** Putting PmeI in past the tag respelled the
parent's stop from TAA to TAG, the new G being the blunt site's first base. The tag still
terminates, but the two now overlap: move that site and the tag stops terminating. The same
region has a second overlap, where the 3' BsaI site covers the tag's first base. Both are drawn
on the map, so that an edit cannot break one quietly.

None of them is a reason to hold up an order. They are the things to watch once the plasmids
are in hand.
