---
search:
  exclude: true
---

# Every iGGA position admits its part on one entry overhang, the method's own

Every position enters on `AGGA`, the overhang iGGA's 5' external stuffer already carries; the
cloning scar was already shared. Barcode ligation then reaches every position, a build takes one
block vector, and the split's reservation has nothing left to diverge from.

## Why

Domain order stops being fixed at synthesis. A part carried its place in its stuffers, so another
arrangement meant re-tailoring every block.

The cost is paid in protein. An entry overhang is spelt by substituting the upstream part's last
residue, so one overhang forces the same residue at every junction: 48 changed termini of 72 on the
worked example, where there were 26. The residue is glycine, landing on a disordered
activation-domain tail and on a leucine zipper's last turn, where it reads as a helix C-cap. The
lab judges that acceptable.

Fidelity argues for neither design, and the split's reservation is what kept the first position
clean: `docs/research/synthesis-and-assembly-entry-overhang.md` holds both measurements.

## Considered options

- **One entry overhang a position.** Three silent failures: no barcode past the first position, a
  pool fragment free to ligate into its own vector, and a position spellable as an inner chain
  overhang, read back as a confident wrong address.
- **Patch each failure.** Three guards for one wrong choice, and order stays fixed at synthesis.
- **Nest a further Type IIS enzyme.** Spends the last free enzyme, and rescues iGGA's blocks only.

## The safeguard given up

Distinct overhangs admitted a part only at its own position, so a block pipetted into the wrong
round did not assemble. That is the same mechanism as deliberate re-ordering: a block that can go
anywhere on purpose can go anywhere by mistake. Nothing replaces it — a mis-pipetted block now
yields a wrong arrangement, which the product's sequence states.

## What is not covered

DMX reads back anything the lab holds, and cargo iGGA did not make arrives on whatever overhangs it
has, so it cannot be barcoded. The remedy, built when someone first points DMX at one: two annealed
oligos per uncommon overhang, carrying that overhang at one end and the chain's head at the
other.

## Consequences

`cost_standard` loses `pinned` and `reserved` together: the chain's own overhangs needed
reserving only while positions differed, and the gate's `barcode chain` verdict now catches on the
finished design what reserving kept out of the candidate pool.

Five glossary entries assert one entry overhang a position. Replacement wording:

- **Entry overhang.** iGGA has one, `AGGA`, admitting a part at every position; it is also the DMX
  barcode chain's head. A 5' external stuffer ends with it and an internal stuffer begins with it,
  so blocks are interchangeable and a round's part list sets their place.
- **Internal stuffer.** Its first bases are that one entry overhang.
- **External stuffer.** The 5' one ends with that one entry overhang.
- **Block vector.** One serves a whole build: every position's parts enter on the same overhang, so
  one backbone's pair opens for all. ADR 0025 has since retired this entry.
- **iGGA.** Which part list a round takes sets the domain order, so the same blocks build any
  arrangement.
