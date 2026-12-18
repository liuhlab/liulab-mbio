---
search:
  exclude: true
---

# The measurements behind one entry overhang for every iGGA position

Research note for the decision recorded in `docs/adr/0024-one-entry-overhang-every-position.md`.
It holds the two measurements that ADR cites and cannot carry itself: the ligation fidelity of the
barcode kit's overhangs, which rules fidelity out as an argument for or against per-position entry
overhangs, and the rate at which the oligo pool's split spells a junction too close to a block's
own terminal overhang, which is what the split's reservation exists for.

Both were measured on the branch that made the decision, on **2026-12-15**, against shipped data
and shipped code. Neither is a literature figure.

## 1. Fidelity does not discriminate between the alternatives

The DMX barcode kit chains its four barcodes between fixed overhangs, and the design closes the
circle as the fifth piece. Those five are `synbio.dmx.kit.CHAIN`:
`AGGA`, `GTTC`, `CCTT`, `TCAG`, `TTCC` — sourced in
`docs/research/synthesis-and-assembly-barcode-kit.md`. The first is also iGGA's own entry overhang,
read off the method's 5' external stuffer, and the last is its cloning scar.

Scored with `mbio.overhangs.fidelity` against the shipped BsaI-HFv2 matrix, which is the external
enzyme's own one-pot measurement (`docs/research/ligation-fidelity.md`):

| Set | Fidelity |
| --- | --- |
| the kit's five | 0.9964 |
| the five plus `AGAT` | 0.9949 |
| the five plus `GCAT` | 0.9964 |
| the five plus `AGAT` and `GCAT` | 0.9949 |

`AGAT` and `GCAT` are the second and third entry overhangs the AP-1 worked example carried under
per-position overhangs, so the last three rows are the reaction that keeping them would ask for.

The spread is 15 parts in ten thousand, over a reaction whose tube holds two overhangs at a time.
**So fidelity is not evidence for either design, and must not be cited as though it were.** A
reviewer reaching for it will find a number that reads the same whichever way the decision went.

Reproduce:

```python
from mbio.overhangs import fidelity
from synbio.dmx.kit import CHAIN
from synbio.igga.method import IGGA

fidelity(CHAIN, IGGA.external_enzyme).value
fidelity((*CHAIN, "AGAT"), IGGA.external_enzyme).value
```

`FidelityReport.measured` and `.enzyme_specific` are both `True` for all four rows: this is BsaI's
own matrix, not a stand-in and not a ligase profile.

## 2. The split's clash rates, and what the reservation buys

The oligo pool's split (`synbio.igga.cargo.design_pool`, through `mbio.split.split_cargo`) chooses
the internal junctions a long cargo is cut on. A **clash** here is an internal junction within the
distance rule — `mbio.overhangs.MIN_DISTANCE`, two bases, counted against the overhang and its
reverse complement — of the block's own terminal overhang. A clashing fragment can ligate straight
into the DMX entry vector instead of into its neighbour.

`design_pool` passed the *scheme's* entry overhang as the reservation, not the block's own. Under
per-position entry overhangs those differ from the second position onward, so nothing held the
block's own overhang out.

### As measured when the decision was taken

Over 40 random 1200 bp cargos a position, with the reservation the code passed at the time:

| Position | Entry overhang | Clashes, today's reservation | Clashes, no reservation |
| --- | --- | --- | --- |
| 1 | `AGGA` | 0 / 40 | 19 / 40 |
| 2 | `AGAT` | 6 / 40 | — |
| 3 | `GCAT` | 8 / 40 | — |

One of the 40 sets landed on the block's own overhang exactly, rather than merely within two bases
of it.

The reading that matters is the first row against the last column: the first position's 0 / 40 is
**the reservation working**, not that overhang being well separated. Pass no reservation and the
position that was clean is the one that fails most often.

### Reproduced independently

The run above did not record its random generator, its oligo length, or how it kept a random cargo
free of the sites the split refuses, so the counts cannot be reproduced digit for digit. Repeated
on arc on 2026-12-15 with those choices stated — `random.Random(0)`, oligo length 350,
`OligoLayout` as `design_pool` builds it, and each 1200 bp core redrawn until `mbio.sites.has_site`
finds no BsmBI, BsaI or BbsI site in it:

| Position | Entry overhang | Clashes, today's reservation | Clashes, no reservation |
| --- | --- | --- | --- |
| 1 | `AGGA` | 0 / 40 | 11 / 40 |
| 2 | `AGAT` | 7 / 40 | 7 / 40 |
| 3 | `GCAT` | 14 / 40 | 13 / 40 |

**The digits differ and the shape holds.** The first position is clean with the reservation and
fails often without it; the later positions fail at between a sixth and a third whatever is
reserved, because what is reserved is not their overhang. Both runs support the same two claims,
which are the ones the decision rests on, and neither claim depends on the counts being equal.

Treat either table as an order of magnitude. A cargo's junctions are chosen from the windows its
own bases allow, so the rate moves with cargo length, oligo length and base composition, and a
figure quoted to one clash is false precision.

## 3. What neither measurement covers

- **Yield.** Both tables count junctions a designer would refuse, not assemblies that failed at
  the bench. Nothing here measures how often a clashing junction actually mis-ligates.
- **The amino-acid cost.** The 26-to-48 changed termini of the AP-1 example is not a measurement
  of this kind: it is the worked example's own output, regenerated with the example and checked by
  the gate. `docs/research/ap1-demo-project.md` specifies that build.
- **Duplex strength.** `docs/research/ligation-fidelity.md`, section 11, records that no count
  matrix captures it, so neither does the table in section 1.

## Sources

- `src/synbio/dmx/kit.py`, `CHAIN`, for the five overhangs the barcode chain closes on, and
  `docs/research/synthesis-and-assembly-barcode-kit.md` for where they come from
- `src/synbio/igga/method.py`, `IGGA`, for the method's own entry overhang and cloning scar, and
  `docs/projects/igga.md`, which that scheme cites as its own source
- `docs/research/ligation-fidelity.md` for the shipped matrices, which way round they read, and
  the fidelity definition section 1 scores with
- `src/mbio/overhangs.py` (`fidelity`, `MIN_DISTANCE`, `refusal`), `src/mbio/split.py`
  (`split_cargo`) and `src/synbio/igga/cargo.py` (`design_pool`) — the code both measurements ran
  through, read at the commit that records this decision
