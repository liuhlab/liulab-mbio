---
name: dmx-readback
description: >-
  Read a lab's own designs back one well at a time with `synbio.dmx`: clonal stock is spotted
  one design per well, every well is marked so sequencing says which well it came from —
  by barcode ligation in lysate or by index PCR — and each well is called against a read-depth
  floor. Writes an interactive HTML bench protocol for the sitting. Use whenever someone wants
  to validate, verify or read back plasmids they already hold, well by well: multiplexed Sanger
  or nanopore validation of a plate of clones, barcoding a plate for pooled sequencing, asking
  which marking route a plate should use, how many reads a well needs before it can be called,
  or which designs on a sheet are worth reading back at all.
---

# DMX validation

`synbio.dmx` plans the sitting. DMX validation checks one picked colony per well. Your job
is to hand it the sheet of designs, the archive plate they are spotted from, and the route, then
pass its plan on as written. Never call a well, a read count or a floor from your own reading:
the package works each one out, and nothing checks one you invented
(`docs/adr/0002-editable-protocols.md`).

**Fragment assembly** puts each complete design into the DMX entry vector. **DMX
validation** starts by picking colonies from the resulting stock and tests a sample of each
culture. **iGGA** combines parts from the original cultures that passed. Use `protein-assembly`
to plan the library, and `synbio synthesis plan BUILD --out DIR --validate` to read back designs
that stage has just ordered; the verb below reads back stock the lab already holds.
`docs/reference/dmx-vectors.md` describes the plasmid each stage handles.

## Run it

```bash
pixi run synbio dmx plan BUILD --out DIR
```

`BUILD` is a JSON file the user writes. Required: `name`, `designs` (a path), `archive`,
`route`, and `validate_from`. Optional: `selection` and `index_plate`. Copy
[the AP-1 DMX validation build](../../docs/examples/ap1-readback/build.json), a whole run with its sheet
and its rendered protocol beside it.

`designs` is a two-column tab-separated sheet, `name` and `fragments`, one design a row — any
lab's own list of what it holds, typed. A design's bases are never read: it arrives as a name
and a count of the pieces it was built from.

## The four things to ask the user

- **The archive plate**, by the name their lab calls it. DMX reads clonal material, so a run
  with no plate of stock to spot from has nothing to read — linear vendor DNA has no colony.
- **The route**, `barcode ligation` or `index PCR`. The table below is the trade.
- **The floor**, `validate_from`: the fragment count at or above which a design is read back.
  `0` reads every design on the sheet. A design built from one piece is usually not worth a well.
- **The drug the archive's vector selects on**, as `selection`. Left out, every plate says *the
  vector's own antibiotic* rather than naming one the run cannot know
  (`docs/adr/0016-selection-read-off-the-vector.md`).

## Which route

| | Barcode ligation | Index PCR |
| --- | --- | --- |
| Marks a well by | ligating one barcode from each of four kit groups, in heat-lysed lysate | amplifying the well with one barcoded primer pair |
| Needs | the lab's own barcode kit, whose sequences this package does not ship | a prepared plate of barcoded primer pairs, named as `index_plate` |
| Reads wanted | 150 | 20, with 10 tolerable |
| Scales to | 13,824 wells a plate | 9,216 wells on 192 primers |

Only the index PCR route takes an `index_plate`, and naming one on the other route is refused
rather than ignored. `docs/reference/dmx-barcode-kit.md` says what the kit file holds.

The two read floors are not a strict and a lenient pair: one is where consensus calling starts
and the other where a reader stops trusting a well, measured over different amplification and
different read filters. Do not compare them, and do not average them.

## Barcoding happens in lysate, on a throwaway aliquot

A barcoded molecule never has to grow: the ligation runs in heat-lysed lysate on a 2 µL aliquot
of the well's culture, and the product is amplified for sequencing. No transformation, no colony
and no selection follows it, and the culture in the well is the stock and is untouched. Say so
when a user asks what happens to the barcoded plasmid — the answer is a PCR, not a plate.

## Pooling, and when to split it

A barcoding plate is pooled and amplified whole, so every well on it competes with every other.
`--group-by-fragments` gives every fragment count barcoding plates of its own, keeping a design
built from two pieces out of a pool with designs built from seven, at the cost of a plate per
count. It changes nothing on the index PCR route, which amplifies a well at a time.

## What it writes

Both routes write `protocol.html` and `protocol.json`. Barcode ligation also writes
`dmx-barcode-assignments.tsv` and `dmx-readback-primers.tsv`.
Check the overview for the reference source and version. Keep unknowns explicit.
A plate name alone cannot identify the full index primer set.

## Before you hand it over

Give the user the route, the floor, how many of their designs cleared it, and how many wells
over how many picked plates that comes to — the command prints all of it in one line. Where the
plan leaves a hole, pass the hole on as written rather than filling it: a hole names what the
run could not know. `IDX1` is this method's own, and it stands on every index PCR route — the
192 index sequences are a plate the lab holds and the package ships none of them. `H22` is
iGGA's and belongs on no page from here.

`sequence-verify` judges the reads once they come back, against the record a clone should be.
`protein-assembly` plans an iGGA library, which is a different method; come here only for the
read-back.
