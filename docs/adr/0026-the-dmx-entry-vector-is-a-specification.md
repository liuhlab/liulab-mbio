---
search:
  exclude: true
---

# The DMX entry vector is a specification, and the shipped record is one instance

The lab can make entry vectors on any marker and backbone that meet the stock requirements.
`synbio.igga.gate.check_entry_vector` reads the sequence, digests, and primer windows of that
empty vector.

1. **A cargo enters by the entry enzyme**, its two sites facing inward around the
   counter-selection they leave with.
2. **The external enzyme frees that same piece**, which makes a loaded vector a donor.
3. **The pair it frees on is the pair the kit's barcode chain closes on.** A scheme fixes one pair
   and a kit the other, and nothing else makes them agree.
4. **The whole circular stock has no BbsI site.** DMX uses BsmBI for entry and BsaI for
   barcoding and cargo release. BbsI-free stock is compatible with downstream Golden Gate
   designs that use BbsI. Once a cargo is installed, its own sites follow that downstream design.
5. **A blunt site sits outboard of each releasing cut**, inside the window the primers that read a
   well leave clear.

## Three layers

| Layer | What it is | What it fixes |
| --- | --- | --- |
| The principles | the checks above, as `check_entry_vector` | what any entry vector must do |
| The DMX entry region | 653 bases, everything both well primers read | the cut sites, promoter and windows, as DNA to order |
| The default plasmid | `entry-vector.gb`, 3,163 bases, KanR | one region in a BbsI-free backbone |

`entry-region.gb` ships the region, drawn element by element. Check the whole plasmid after
putting it in a backbone. It is not `vector.entry_cassette`, 378 synthetic bases with no
leader, start codon, ribosome binding site or tag, from which the plasmid a vendor returns is
dead. The region runs past both blunt
sites rather than ending on them, a digest fragment being cut inside each site. It also carries
the promoter that transcribes the counter-selection and both primer windows, which no backbone
supplies: `docs/adr/0038-an-unreadable-backbone-leaves-the-blunt-sites-unjudged.md`.

A count of releasing sites was what refused the molecule the lab holds:
`docs/adr/0027-a-donor-is-judged-on-what-the-digest-frees.md` records that half.

## The marker is free, and that costs a safeguard

Issue #628 recorded that AmpR on the donor against KanR on the destination keeps an escaped donor
off the plate. The default is KanR and so is the destination, so selection no longer tells the two
apart. The swap stays, departure D11 forcing it: the final transfer moves cargo into an AmpR or
CarbR working vector. What keeps a non-product off the plate is ADR 0025's selection, and principle
5 is the part the vector supplies, so a backbone with no blunt site beside a releasing cut now
fails rather than passing with a count of zero.

## Considered options

- **Keep one shipped record as the entry vector.** The counts then turn away every other molecule
  the lab makes, which is the defect above.
- **Ship the region alone.** A worked example needs a whole plasmid to plan against.
- **Allow BbsI in stock.** Fine for the DMX digest, but it can split the backbone in an assembly
  that uses BbsI.

## Consequences

`check_library` judges the entry vector and `plan_igga` hands it over, so a lab naming its own is
told what fails. A vector no cargo enters still plans every round and fails `entry cassette`; only
one the external enzyme frees nothing from is refused, there being no span to load a part into.

Barcode ligation moves to the molecule a read-back well holds. `check_dmx_vector` asked it of the
destination, which gives its own stuffer up on the same pair and answered for the wrong molecule.
