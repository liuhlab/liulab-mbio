---
search:
  exclude: true
---

# A read-back product is predicted on the molecule the well holds, or on nothing

Every DMX read-back PCR now carries a verdict: `synbio.igga.gate.check_readback` predicts the
product of each of the four reactions a design is read by — one index PCR on the whole loaded
plasmid, and three barcode-ligation reads on the closed barcoded molecule
`synbio.dmx.method.barcoded_template` builds. A reaction whose template cannot be built is
**not evaluated** and names the input it lacked. `synbio.dmx.readback_coverage` says the same
thing where there is no sequence at all.

## The judgement lives where the molecules are

DMX takes a design as a name and a count of its fragments, which is what lets it read back any
clonal stock a lab holds. Widening that to a template would put an input on the standalone path
that the standalone path can never fill. So the prediction is made in the iGGA gate, beside
`_barcode_chain`, and attributed to DMX in its own words. DMX keeps the half that needs no
sequence: which of the route's reactions were predicted, and what was missing. This also keeps a
`dmx` → `igga` import out, which rule 14 would not catch.

## The barcoded template is a circle, measured

All six read-back primers bind the constant region of one barcode group each, oriented
**outward** across the design, so every product runs the long way round — through the remaining
barcodes, across the design, and back. **The same five pieces in a line predict no product at
all.** Every product therefore crosses the record's origin, and ADR 0001 governs its span.

## One check, and the product is the one that reads the design

`read-back products` is one check name for both routes and for both halves of the judgement. A
read-back tube is there for one product, so a tube making none, a tube making two, and a tube
making one it was not for all fail the same question; the four-state model carries the reason.

An intended product is identified by **what it crosses**, not by its length: the one product
that reads across the whole design. A second product the size of the first is still a second
product. A proven one fails and blocks the order export; one needing a mismatch is plausible
and warns. A binding site facing nothing on the same molecule establishes neither, which is what
tells a design merely carrying an annealing region from one that amplifies.

## Considered options

- **Split the two routes into two checks.** Two passes over one report, and one predictor
  either way.
- **Judge every barcode combination.** 331,776 templates a design. One barcode a group answers
  the question, because a pair binds the constants a group shares.
- **Fail a backbone no well primer reads.** `check_entry_vector` asks such a vector for no
  blunt site, for the same reason: there is no index read on it to predict.

## Consequences

Over the AP-1 example the check made 288 judgements and found no unintended product: a gate
shown not to fire on correct work before it was committed. It reads no polymerase, cycle count
or secondary structure, and a kit the package never ships still gates three reactions in four.
