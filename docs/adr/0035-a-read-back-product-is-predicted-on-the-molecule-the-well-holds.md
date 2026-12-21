---
search:
  exclude: true
---

# A read-back product is predicted on the molecule the well holds, or on nothing

`check_readback` predicts the product of all four reactions a design is read by: one index PCR
on the whole loaded plasmid, and three barcode-ligation reads on the closed molecule
`barcoded_template` builds. A reaction whose template cannot be built carries **no verdict** and
names the input it lacked; `readback_coverage` says the same where there is no sequence at all.

## The judgement lives where the molecules are, and runs once

DMX takes a design as a name and a count of its fragments, which is what lets it read back any
stock a lab holds; widening that to a template puts an input on the standalone path that path
can never fill. So the prediction is made in the iGGA gate, beside `_barcode_chain`, and
attributed to DMX in its own words. DMX keeps the half that needs no sequence: which reactions
were predicted, and what was missing. That also keeps a `dmx` → `igga` import out, which rule 14
would not catch.

**`check_library` does not call it; fragment synthesis does.** The read-back's pages and both of
its order sheets are that stage's, so that is the gate they are written behind — the rule ADR
0031 already states for the oligo pool. Calling it in the library gate as well searched the same
72 molecules a second time, and charged the shared AP-1 plan fixture 0.47 s of the 1.05 s it
costs: 144 whole-plasmid binding searches, for an answer one stage already has.

## The barcoded template is a circle, measured

All six read-back primers bind one barcode group's constant region each, facing **outward**
across the design, so every product runs the long way round: through the remaining barcodes,
across the design, and back. **The same five pieces in a line predict no product at all.** Every
product therefore crosses the origin, and ADR 0001 governs its span.

## One check, and the product is the one that reads the design

`read-back products` is one name for both routes and both halves. A read-back tube is there for
one product, so making none, making two, and making one it was not for fail the same question;
the four-state model carries the reason.

The intended product is identified by **what it crosses**, not by its length: the one that reads
across the whole design. A second product the size of the first is still a second product. A
proven one fails and blocks the order export; one needing a mismatch warns. A binding site
facing nothing on the same molecule establishes neither — which tells a design merely carrying
an annealing region from one that amplifies.

## Considered options

- **Two checks, one a route.** Two passes over one report, and one predictor either way.
- **Every barcode combination.** 331,776 templates a design. One barcode a group answers it,
  because a pair binds the constants a group shares.
- **Fail a backbone no well primer reads.** `check_entry_vector` asks such a vector for no blunt
  site, for the same reason: there is no index read on it to predict.

## Consequences

Over the AP-1 example the check made 288 judgements and found no unintended product: a gate
shown not to fire on correct work before it was committed, and
`test_every_ap1_read_back_predicts_its_product_and_nothing_else` keeps it shown. It reads no
polymerase, cycle count or secondary structure, and a kit the package never ships still gates
three reactions in four. `plan_igga`'s frozen all-in-one scope (ADR 0033) renders read-back pages
its own gate no longer judges; no verb reaches that scope.
