---
search:
  exclude: true
---

# The entry vector drives no cargo

DMX0001 drives its cargo. A T7 promoter and a ribosome binding site sit in the backbone, ahead
of the cassette, and a start codon reads through a 42-residue leader into ccdB. Load a part and
the same promoter reads the part.

That suits the parent, where the entry vector is also the expression vector. It does not suit a
part that crosses iGGA rounds as DNA and is expressed later, somewhere chosen for it: a domain
library at a pUC's copy number would be selected on how well each member tolerates
over-expression before it was ever assembled.

## Decision

Build the default entry vector on pUC57-Kan with the promoter and the binding site **inside the
stuffer**, between the two entry sites, so entry carries both away with ccdB. A loaded vector
holds its cargo as DNA and transcribes none of it.

Two things follow and neither is optional.

**ccdB gets its own cistron.** It had none: the parent translates it as a fusion, so moving the
binding site moves the frame. ccdB is given back its native `ATG`. The leader dropped with it is
CcdA residues 4 to 20, but DMX0001 carries no full `ccdA` ORF and CcdA neutralises CcdB from its
C-terminal domain, so it is vestige, not antidote.

**The forward well primer's footprint stays.** That primer anneals to the promoter being moved.
Its 31 bases end one base before `TATAGGG`, the initiation module, so the footprint is kept
exactly and the module behind it becomes inert filler. The backbone keeps a place to anneal and
not a promoter.

## Considered and rejected

**Leave the promoter in the backbone**, as the parent does. The expression is not wanted here and
cannot be turned off: no induction step exists for it to wait on.

**Add `lacI` and the lac operator.** They damp ccdB at the one step that depends on it, and the
operator without `lacI` is worse than either — some 500 plasmid copies would titrate the host's
LacI and de-repress its chromosomal *lac* operon.

**Keep a promoter and rely on a non-T7 host.** It makes the record's safety a property of where
it is used rather than of what it is.

**Change the well primers rather than keep the footprint.** Costs LevSeq compatibility and every
read-back primer in the order. The overlap made it unnecessary.

## Consequences

The released part does not change: all 72 blocks of the worked example free byte-identical bases
on the old vector and the new one, because the releasing cuts fall outside everything removed. No
part is redesigned, no overhang moves, and no ordered primer is affected.

The record shrinks from 5,789 to 3,163 bases and a loaded donor from 6,163 to 3,574. Backbone
domestication drops to two point mutations.

Both ends of the region are now load-bearing for sequencing rather than expression, and neither
looks it: the 5' end is a stripped promoter, the 3' end a terminator the reverse primer reads
across. `entry_region` draws both so an edit cannot quietly take one.

Two things are given up. There is no 6xHis tag, so no single-clone pulldown before a domain
enters a library. And the forward pad is effectively dead rather than provably dead — T7
polymerase still binds its recognition half — so read a loaded clone uninduced before trusting a
toxic part to it.

Copy number rises to a pUC's, which makes ccdB escape a better bargain for the cell. Removing the
promoter now controls burden, the job the parent gave to `rop`.
