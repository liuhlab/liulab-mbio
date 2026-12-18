"""The style sheet the pages carry, and the primitives every diagram on them is drawn with.

Hue codes the three junction-forming Type IIS enzymes and nothing else: BsaI orange, BsmBI blue,
BbsI aqua. That triple is the only one from the validated categorical palette that clears the
all-pairs CVD and normal-vision floors (`scripts/validate_palette.js`, light, `--pairs all`), so
a fourth category takes a texture or a shape and never a fourth hue. Blunt cutters form no
junction, so they take a non-hue channel: neutral ink and a flat-cut glyph. Components take
neutral surfaces told apart by border and texture, and every coloured chip carries a visible
text label, which is the relief the orange slot's 2.88:1 contrast obliges.
"""

from __future__ import annotations

import html
from collections.abc import Iterable, Sequence
from itertools import pairwise

from mbio.bench.goldengate import LAST_RESORT

from . import facts

ENZ_HUE = {"BsaI": "bsa", "BsmBI": "bsm", "BbsI": "bbs"}

CSS = """
:root{
  --ink:#16222b; --mid:#45565f; --soft:#74848d; --line:#c6d1d7; --hair:#e3eaed;
  --paper:#fff; --wash:#f5f8f9; --deep:#eceff1;
  --bsa:#f47230; --bsa-bg:#fdeadf; --bsa-ink:#7d3307;
  --bsm:#257de0; --bsm-bg:#e2eefb; --bsm-ink:#10406f;
  --bbs:#00b894; --bbs-bg:#d9f5ee; --bbs-ink:#055c4b;
  --blunt:#56656e; --blunt-bg:#e7ecee;
  --sans:"Inter","Helvetica Neue",Helvetica,Arial,sans-serif;
  --mono:ui-monospace,"SF Mono",Menlo,Consolas,"DejaVu Sans Mono",monospace;
}
*{box-sizing:border-box}
html{background:#dfe5e8}
body{margin:0;color:var(--ink);
  font:10.4px/1.32 "var(--sans)","Helvetica Neue",ui-sans-serif,system-ui,sans-serif;
  -webkit-font-smoothing:antialiased;font-variant-numeric:tabular-nums}
.page{width:297mm;height:210mm;padding:5.5mm 6.5mm 4mm;background:var(--paper);margin:10px auto;
  position:relative;overflow:hidden;display:flex;flex-direction:column}
@page{size:A4 landscape;margin:0}
@media print{html{background:none}.page{margin:0;break-after:page}
  .page:last-child{break-after:auto}}

/* ---------------- page furniture ---------------- */
.ph{display:flex;align-items:flex-end;gap:3mm;border-bottom:2.2px solid var(--ink);
  padding-bottom:1.8mm;margin-bottom:2.2mm;flex:none}
.ph .n{font:800 26px/0.78 var(--sans);letter-spacing:-.05em;color:var(--line);flex:none}
.ph h1{margin:0;font:800 16.5px/1 var(--sans);letter-spacing:-.03em}
.ph .sub{margin:1.4px 0 0;color:var(--mid);font-size:9.6px;line-height:1.3;max-width:168mm}
.ph .tag{margin-left:auto;text-align:right;color:var(--soft);font-size:7.6px;line-height:1.38;
  flex:none;max-width:62mm}
.pf{margin-top:auto;padding-top:1.4mm;border-top:1px solid var(--hair);color:var(--soft);
  font-size:7.1px;line-height:1.4;flex:none;display:flex;gap:4mm}
.pf b{color:var(--mid);font-weight:700}
.pf .r{margin-left:auto;text-align:right;flex:none;max-width:70mm}

h2{margin:0 0 1.2mm;font:700 8.2px/1.1 var(--sans);letter-spacing:.09em;text-transform:uppercase;
  color:var(--mid);border-bottom:1px solid var(--line);padding-bottom:.9mm}
h2 em{font-style:normal;color:var(--soft);letter-spacing:.02em;text-transform:none;
  font-weight:600;float:right;max-width:55%;text-align:right}
p{margin:0 0 1.2mm}
.card{border:1px solid var(--line);border-radius:2.5px;padding:1.8mm 2mm;background:var(--paper);flex:none;
  min-width:0;overflow:hidden}
.card.fill{display:flex;flex-direction:column}
.card.fill>.fb{flex:1;display:flex;flex-direction:column;justify-content:space-between}
.note{color:var(--soft);font-size:7.5px;line-height:1.38;margin-top:.8mm}
.note b{color:var(--mid)}
.warn{border-left:2.5px solid var(--ink);padding-left:1.6mm;color:var(--mid);font-size:7.7px;
  line-height:1.4}
.warn b{color:var(--ink)}

/* ---------------- sequence ---------------- */
.seq{font-family:var(--mono);white-space:nowrap;
  letter-spacing:0}
.s{font-weight:700;padding:.4px 0}
.s.bsa{background:var(--bsa-bg);color:var(--bsa-ink);box-shadow:inset 0 -1.8px 0 var(--bsa)}
.s.bsm{background:var(--bsm-bg);color:var(--bsm-ink);box-shadow:inset 0 -1.8px 0 var(--bsm)}
.s.bbs{background:var(--bbs-bg);color:var(--bbs-ink);box-shadow:inset 0 -1.8px 0 var(--bbs)}
.s.blunt{background:var(--blunt-bg);color:var(--blunt);box-shadow:inset 0 -1.8px 0 var(--blunt);
  border-top:1.2px dashed var(--blunt)}
.s.oh{background:#fff;color:var(--ink);box-shadow:inset 0 0 0 1.2px var(--ink);font-weight:800}
.s.cds{background:var(--deep);color:var(--mid)}
.s.bc{background:repeating-linear-gradient(135deg,#eef2f4 0 2.5px,#dde5e9 2.5px 5px);
  color:var(--mid)}
.s.kill{background:var(--ink);color:#fff}
.s.stuff{background:repeating-linear-gradient(90deg,#f1f4f6 0 1.5px,#e2e8ec 1.5px 3px);
  color:var(--mid)}

/* a labelled base-level strip: bases contiguous, labels on the same character grid.
   `pre`, not `nowrap`: a label is placed at a width in `ch`, so a run of spaces in the
   bases row has to survive. `nowrap` collapses it and every label after it slides left. */
.ann{font-family:var(--mono);white-space:pre;line-height:1.25;padding-bottom:.7mm}
.ann .bases{display:block}
.ann .labs{display:block;height:2.7mm}
.ann .labs:first-of-type{margin-top:.4mm}

.ann .lab,.ann .gap{display:inline-block;vertical-align:top;white-space:nowrap;height:2.7mm}
.ann .lab{overflow:visible;border-left:1px solid var(--soft)}
.ann .cl{display:inline-block;overflow:hidden;white-space:nowrap;vertical-align:top}
.ann .lab i{font:700 6.2px/2.7mm var(--sans);font-style:normal;letter-spacing:.01em;
  color:var(--mid);text-transform:uppercase;padding-left:1.4px;white-space:nowrap}
.strand{color:var(--soft);font-weight:400}

.legend{display:flex;flex-wrap:wrap;gap:.9mm 2.6mm;font-size:7.4px;color:var(--mid);
  margin-top:1mm}
.legend i{font-style:normal;display:inline-flex;align-items:center;gap:2.5px;white-space:nowrap}
.sw{width:8px;height:8px;border-radius:1.5px;display:inline-block;flex:none}
.sw.oh{background:#fff;box-shadow:inset 0 0 0 1.2px var(--ink)}
.sw.bc{background:repeating-linear-gradient(135deg,#eef2f4 0 2.5px,#dde5e9 2.5px 5px)}
.sw.stuff{background:repeating-linear-gradient(90deg,#f1f4f6 0 1.5px,#e2e8ec 1.5px 3px)}
.sw.kill{background:var(--ink)}
.sw.blunt{background:var(--blunt-bg);box-shadow:inset 0 -2px 0 var(--blunt)}

/* ---------------- tables ---------------- */
table{border-collapse:collapse;width:100%;font-size:7.9px;line-height:1.28}
th{text-align:left;font-weight:700;color:var(--soft);font-size:6.9px;text-transform:uppercase;
  letter-spacing:.055em;border-bottom:1px solid var(--line);padding:.7mm .7mm;vertical-align:bottom}
td{padding:.62mm .7mm;border-bottom:1px solid var(--hair);vertical-align:top}
td.mono,th.mono{font-family:var(--mono);letter-spacing:-.015em}
tr.use td{background:#f8fafb}
tr.use td:first-child{box-shadow:inset 2px 0 0 var(--ink)}
.dot{width:6.5px;height:6.5px;border-radius:50%;display:inline-block;margin-right:2.5px;
  vertical-align:-.5px}
.dot.flat{border-radius:1px;background:var(--blunt-bg);box-shadow:inset 0 -2px 0 var(--blunt)}
.unused{color:#97a4ab;font-style:italic}

/* the cut drawn inside a table cell: two strands, tight, vertically centred */
table.enz td{vertical-align:middle;padding-top:.3mm;padding-bottom:.3mm}
table.enz td .seq{line-height:1.06;white-space:nowrap}
.nn{color:#aab6bc;font-weight:400}
.s.grey{background:var(--blunt-bg);color:var(--blunt)}
.duplex{position:relative}
.duplex .s{padding:.3px 0}
.duplex .cr{position:absolute;top:-.4px;bottom:-.4px;width:1.5px;margin-left:-.75px;
  background:#b8341f;box-shadow:0 0 0 .6px #fff;z-index:3;display:block}
table.enz td:first-child{white-space:nowrap}

/* a named primer binding site: a box, because the sequence is chosen, not random.
   Still on the monospace grid: the labels below are placed in ch units, so anything
   here that is not monospace drifts every label after it */
.s.pr{background:#fff;color:var(--mid);box-shadow:inset 0 0 0 1.1px var(--soft);
  font-weight:700;letter-spacing:0}
.sw.pr{background:#fff;box-shadow:inset 0 0 0 1.2px var(--soft)}

/* a card's standfirst: what the section is for, in a sentence */
.lede{color:var(--mid);font-size:7.9px;line-height:1.36;margin:0 0 1.3mm}
.lede b{color:var(--ink)}

/* codon framing */
.frame{font-family:var(--mono);white-space:nowrap;font-size:9.2px;line-height:1.5}
.frame .cod{display:inline-block;padding:0 1.5px;margin-right:2.6px;border-bottom:1.6px solid var(--line)}
.frame .cod.j{border-bottom-color:var(--ink)}
.frame .aa{display:block;font:700 6.4px/1.5 var(--sans);text-align:center;color:var(--soft);
  text-transform:uppercase;letter-spacing:.04em}
.frame .cod.j .aa{color:var(--ink)}

/* ---------------- the reaction ledger ---------------- */
.ledger td{border-bottom:1px solid var(--line);padding:.95mm .75mm}
.ledger th{background:var(--wash)}
.ledger td:first-child{width:4.6mm;color:var(--soft);font-weight:800;text-align:right;
  padding-right:1mm}
.ledger tr.grp td{background:var(--ink);color:#fff;font:800 6.9px/1.4 var(--sans);
  text-transform:uppercase;letter-spacing:.08em;padding:.65mm .8mm;border-bottom:none}
.ledger tr.grp td b{color:#fff;font-weight:800}
.ledger tr.grp td em{font-style:normal;color:#aebec6;letter-spacing:.02em;text-transform:none;
  font-weight:600}
.ledger .in{font-size:7.5px;color:var(--mid)}

/* ---------------- tube / parallelism markers ---------------- */
.tube{display:inline-block;font:800 6.5px/1.5 var(--sans);letter-spacing:.05em;text-transform:uppercase;
  padding:0 2.5px;border-radius:1.5px;white-space:nowrap;border:1px solid var(--ink);
  color:var(--ink);background:#fff}
.tube.same{background:var(--ink);color:#fff}
.tube.calc{border-style:dotted;color:var(--soft);border-color:var(--soft)}
.tube+.tube{margin-left:1.5px}

/* ---------------- part diagrams ---------------- */
.bar{display:flex;align-items:stretch;border:1px solid var(--mid);border-radius:2px;
  overflow:hidden;background:#fff}
.bar .c{display:flex;align-items:center;justify-content:center;overflow:hidden;
  border-right:1px solid var(--line);min-width:0;padding:0 1px}
.bar .c:last-child{border-right:none}
.bar .c span{font:700 7.1px/1.1 var(--sans);white-space:nowrap;overflow:hidden;
  text-overflow:ellipsis;color:var(--mid);text-align:center}
.bar .c.cds{background:var(--deep)}
.bar .c.cds span{color:var(--ink)}
.bar .c.stuff{background:repeating-linear-gradient(90deg,#f2f5f7 0 2px,#e3e9ed 2px 4px)}
.bar .c.bc{background:repeating-linear-gradient(135deg,#eef2f4 0 3px,#dde5e9 3px 6px)}
.bar .c.oh{background:#fff;box-shadow:inset 0 0 0 1.4px var(--ink)}
.bar .c.oh span{color:var(--ink);font-weight:800}
.bar .c.bsa{background:var(--bsa-bg)}.bar .c.bsa span{color:var(--bsa-ink)}
.bar .c.bsm{background:var(--bsm-bg)}.bar .c.bsm span{color:var(--bsm-ink)}

/* ---------------- grids ---------------- */
.body{flex:1;min-height:0;display:grid;gap:2.4mm}
.body>*{min-height:0}
.kv{display:flex;gap:1.6mm;font-size:7.9px;line-height:1.3;margin-bottom:.7mm}
.kv b{flex:none;width:19mm;color:var(--mid);font-weight:700}
.kv.w b{width:26mm}
.kv>div{min-width:0}
ul.t{margin:0;padding-left:3mm;font-size:7.9px;line-height:1.32}
ul.t li{margin-bottom:.55mm}
ul.t li b{font-weight:700}
.rowlab{font:800 7px/1.2 var(--sans);letter-spacing:.06em;text-transform:uppercase;color:var(--soft)}

/* the ledger pages take a half step down */
.tight table{font-size:7.6px;line-height:1.26}
.tight th{font-size:6.8px}
.tight td{padding:.55mm .6mm}
.tight .ledger td{padding:.47mm .62mm}
.ledger.sm{font-size:7.05px;line-height:1.24}
.tight .ledger.sm td{padding:.3mm .55mm}
.tight .ledger.sm th{font-size:6.4px;padding:.5mm .55mm}
.tight .note{font-size:7.1px;line-height:1.35}
.tight ul.t{font-size:7.5px;padding-left:2.8mm}
.tight .kv{font-size:7.5px}
.tight .kv b{width:17mm}
.tight .kv.w b{width:22mm}
.tight .warn{font-size:7.3px}
.tight p{font-size:7.6px}
.tight .card{padding:1.6mm 1.7mm}
.tight .legend{font-size:7px}
.tight .body{gap:2mm}

/* the enzyme page packs harder, so it drops a step in type size */
.dense table{font-size:7.3px;line-height:1.24}
.dense th{font-size:6.6px}
.dense td{padding:.5mm .55mm}
.dense .note{font-size:6.9px;line-height:1.34}
.dense ul.t{font-size:7.3px;padding-left:2.7mm}
.dense .kv{font-size:7.3px}
.dense .kv b{width:17mm}
.dense .kv.w b{width:22mm}
.dense .warn{font-size:7.2px}
.dense p{font-size:7.5px}
.dense h2{font-size:7.6px;margin-bottom:.9mm}
.dense .card{padding:1.5mm 1.6mm}
.dense .legend{font-size:6.9px}
.dense .ann .labs{height:2.4mm}
.dense .ann .lab,.dense .ann .gap{height:2.4mm}
.dense .ann .lab i{font:700 6px/2.4mm var(--sans)}
.dense .body{gap:1.9mm}
"""


def esc(text: str) -> str:
    """One string, safe to put in the markup."""
    return html.escape(text)


# --------------------------------------------------------------- sequence bits


def seq(
    parts: Sequence[tuple[str, str]], size: float = 8.4, prefix: str = "", suffix: str = ""
) -> str:
    """Bases in one row, each piece in its own class. Class '' is plain; bases stay contiguous."""
    out: list[str] = []
    if prefix:
        out.append(f'<span class="strand">{esc(prefix)}</span>')
    for bases, cls in parts:
        out.append(f'<span class="s {cls}">{esc(bases)}</span>' if cls else esc(bases))
    if suffix:
        out.append(f'<span class="strand">{esc(suffix)}</span>')
    return f'<div class="seq" style="font-size:{size}px">' + "".join(out) + "</div>"


def _wrap(parts: Sequence[tuple[str, str, str]], width: int) -> list[list[tuple[str, str, str]]]:
    """Chop (bases, class, label) triples into rows of at most `width` characters."""
    rows: list[list[tuple[str, str, str]]] = []
    row: list[tuple[str, str, str]] = []
    used = 0
    for bases, cls, label in parts:
        while bases:
            take = min(width - used, len(bases))
            row.append((bases[:take], cls, label))
            bases, used = bases[take:], used + take
            if used >= width:
                rows.append(row)
                row, used = [], 0
    if row:
        rows.append(row)
    return rows


def annotated(parts: Sequence[tuple[str, str, str]], size: float = 9.0, wrap: int = 0) -> str:
    """Draw a base-level strip: bases contiguous, each component labelled on the same grid.

    parts: (bases, class, label). Labels are anchored to the character grid and staggered over
    two rows, so a short component's label borrows the room of its neighbour instead of running
    into it. A label is still clipped where even that is not enough. `wrap` breaks the strip into
    rows of that many characters, splitting a component where it has to and keeping its colour
    across the break.
    """
    rows = _wrap(parts, wrap) if wrap else [list(parts)]
    out: list[str] = []
    for row in rows:
        bases: list[str] = []
        tiers: list[list[str]] = [[], []]
        # alternate over the labelled components only, so a short one borrows the
        # room of whatever follows it up to the next label on its own tier
        marked = [i for i, (_, _, label) in enumerate(row) if label]
        tier_of = {i: n % 2 for n, i in enumerate(marked)}
        room_of: dict[int, int] = {}
        for n, i in enumerate(marked):
            last = n + 2 >= len(marked)
            nxt = len(row) if last else marked[n + 2]
            room_of[i] = sum(len(row[k][0]) for k in range(i, nxt)) + (10 if last else 0)
        for i, (piece, cls, label) in enumerate(row):
            bases.append(f'<span class="s {cls}">{esc(piece)}</span>' if cls else esc(piece))
            mine = tier_of.get(i, 0)
            room = room_of.get(i, len(piece))
            for tier in (0, 1):
                if tier == mine and label:
                    tiers[tier].append(
                        f'<span class="lab" style="width:{len(piece)}ch">'
                        f'<span class="cl" style="max-width:{room}ch">'
                        f"<i>{esc(label)}</i></span></span>"
                    )
                else:
                    tiers[tier].append(f'<span class="gap" style="width:{len(piece)}ch"></span>')
        out.append(
            f'<span class="bases">{"".join(bases)}</span>'
            f'<span class="labs">{"".join(tiers[0])}</span>'
            f'<span class="labs">{"".join(tiers[1])}</span>'
        )
    return f'<div class="ann" style="font-size:{size}px">' + "".join(out) + "</div>"


def _strands(name: str, size: float, pad: int = 3) -> str:
    """Both strands of one enzyme's site, with the cuts marked and the overhang boxed.

    The cut is a red rule drawn *between* two bases, positioned off the character grid rather
    than occupying a cell, so the two strands stay aligned and read as a duplex. The stagger
    between the two rules is the overhang; the bases between them are boxed, because those are
    the ones a design chooses.
    """
    enzyme = facts.ENZYMES[name]
    site, top, bot = enzyme.site, enzyme.top_cut, enzyme.bottom_cut
    cls = ENZ_HUE.get(name, "blunt" if not enzyme.overhang_length else "grey")
    width = max(bot, top, len(site)) + pad
    comp = site.translate(str.maketrans("ACGT", "TGCA"))
    lo, hi = min(top, bot), max(top, bot)
    lead = 3  # the "5\u2032 " prefix, on the same monospace grid

    def row(spell: str, at: int) -> str:
        chars = spell + "N" * (width - len(spell))
        bounds = sorted({0, lo, hi, len(spell), len(chars)})
        out: list[str] = []
        for first, last in pairwise(bounds):
            text = chars[first:last]
            if not text:
                continue
            kind = cls if first < len(spell) else ("oh" if lo <= first < hi else "nn")
            out.append(f'<span class="s {kind}">{text}</span>')
        rule = f'<i class="cr" style="left:{lead + at}ch"></i>'
        return "".join(out) + rule

    return (
        f'<div class="seq duplex" style="font-size:{size}px">'
        f'<span class="strand">5\u2032 </span>{row(site, top)}'
        f'<span class="strand"> 3\u2032</span></div>'
        f'<div class="seq duplex" style="font-size:{size}px">'
        f'<span class="strand">3\u2032 </span>{row(comp, bot)}'
        f'<span class="strand"> 5\u2032</span></div>'
    )


def overhang_words(name: str) -> str:
    """Spell the overhang in words, never as an abbreviation."""
    enzyme = facts.ENZYMES[name]
    if not enzyme.overhang_length:
        return "none \u2014 blunt"
    return f"{enzyme.overhang_length} bases, {enzyme.end}"


def legend(items: Iterable[tuple[str, str]]) -> str:
    """Draw a key: one swatch and its label an entry."""
    bits: list[str] = []
    for label, kind in items:
        swatch = (
            f'<span class="sw {kind}"></span>'
            if kind in {"oh", "bc", "stuff", "kill", "blunt", "pr"}
            else f'<span class="sw" style="background:var(--{kind})"></span>'
        )
        bits.append(f"<i>{swatch}{esc(label)}</i>")
    return f'<div class="legend">{"".join(bits)}</div>'


KEY_COMPACT = legend(
    [("BsaI", "bsa"), ("BsmBI", "bsm"), ("BbsI", "bbs"), ("blunt: no hue", "blunt")]
)

ENZ_LEGEND = legend(
    [
        ("BsaI", "bsa"),
        ("BsmBI", "bsm"),
        ("BbsI", "bbs"),
        ("blunt cutter, no hue", "blunt"),
        ("the four designed bases", "oh"),
        ("barcode", "bc"),
        ("stuffer", "stuff"),
        ("counter-selection", "kill"),
        ("named primer site", "pr"),
    ]
)


def tube(text: str, kind: str = "") -> str:
    """Draw a marker saying what shares a vessel, or whether a step is parallel."""
    return f'<span class="tube {kind}">{esc(text)}</span>'


# --------------------------------------------------------------- tables


def enzyme_table(
    names: Sequence[str],
    *,
    iso: bool = True,
    role: bool = True,
    dose: bool = False,
) -> str:
    """One row an enzyme: its site drawn as a duplex, its overhang, and what it is for here."""
    head = ["Enzyme", "Recognition site, and where it cuts", "Overhang it leaves"]
    head += ["Golden Gate \u00b0C", "Heat inactivation"]
    if iso:
        head.append("Also sold as")
    if dose:
        head.append("Units per reaction")
    if role:
        head.append("Role in this lab")
    rows: list[str] = []
    for name in names:
        enzyme = facts.ENZYMES.get(name)
        if not enzyme:
            continue
        use = facts.USED_FOR.get(name, "")
        hue = ENZ_HUE.get(name)
        mark = (
            f'<span class="dot" style="background:var(--{hue})"></span>'
            if hue
            else '<span class="dot flat"></span>'
        )
        celsius = facts.golden_gate_celsius(name)
        gg = str(celsius) if celsius else ("last resort" if name in LAST_RESORT else "\u2014")
        hot = enzyme.heat_inactivation_celsius
        inactivation = (
            f"{hot} \u00b0C, {enzyme.heat_inactivation_minutes} min" if hot else "none published"
        )
        cells = [
            f"{mark}<b>{esc(name)}</b>",
            _strands(name, 7.0, pad=2),
            esc(overhang_words(name)),
            gg,
            esc(inactivation),
        ]
        if iso:
            cells.append(esc(", ".join(enzyme.isoschizomers) or "\u2014"))
        if dose:
            units = facts.enzyme_units(name)
            cells.append(" / ".join(units) if units else "\u2014")
        if role:
            # USED_FOR is this page's own prose and carries its own mark-up
            text = use if use else f'<span class="unused">{esc(facts.UNUSED_NOTE)}</span>'
            kit = facts.kit_number(name)
            if kit:
                text += f' <span class="note" style="display:inline">kit #{kit}</span>'
            cells.append(text)
        cls = ' class="use"' if use else ""
        rows.append(f"<tr{cls}>" + "".join(f"<td>{cell}</td>" for cell in cells) + "</tr>")
    return (
        "<table class='enz'><tr>"
        + "".join(f"<th>{one}</th>" for one in head)
        + "</tr>"
        + "".join(rows)
        + "</table>"
    )


def fidelity_table() -> str:
    """Draw the shipped matrices: which enzyme, cycled how, over how many observations."""
    rows = "".join(
        f'<tr><td><span class="dot" style="background:var(--{ENZ_HUE.get(one.enzyme, "blunt")})">'
        f"</span><b>{esc(one.product)}</b></td><td>{one.overhang_length} nt</td>"
        f"<td>{one.cycling_celsius[0]} / {one.cycling_celsius[1]} °C</td>"
        f'<td class="mono">{one.observations:,}</td><td>{esc(one.table)}</td></tr>'
        for one in facts.FIDELITY
    )
    return (
        "<table><tr><th>Shipped matrix</th><th>OH</th><th>Cycled at</th>"
        "<th>Observations</th><th>Source</th></tr>" + rows + "</table>"
    )


def ligase_table() -> str:
    """T4 against T7, at matched buffer, as the research note records them."""
    cols = "".join(f"<th>{one}</th>" for one in facts.LIGASE_COLUMNS)
    rows = ""
    for overhang, values in facts.LIGASE_ROWS:
        cells = "".join(f"<td>{one:.1f}</td>" for one in values)
        rows += f'<tr><td class="mono"><b>{overhang}</b></td>{cells}</tr>'
    return (
        f"<table><tr><th>Overhang</th>{cols}</tr>{rows}</table>"
        '<div class="note">Correct Watson\u2013Crick pair per 100,000 events (Bilotti 2022). '
        "Compare down a column, never across.</div>"
    )


def design_rules() -> str:
    """List what a set of four-base overhangs has to satisfy."""
    items = "".join(
        f"<li><b>{esc(title)}</b> — {esc(why)}</li>" for title, why in facts.DESIGN_RULES
    )
    return f'<ul class="t">{items}</ul>'


def caveats() -> str:
    """List what no fidelity matrix captures."""
    return (
        '<ul class="t">'
        + "".join(f"<li><b>{esc(title)}</b> — {esc(why)}</li>" for title, why in facts.CAVEATS)
        + "</ul>"
    )


# --------------------------------------------------------------- page furniture


def page_head(number: str, title: str, sub: str, tag: str) -> str:
    """Draw the page's own masthead: which sheet of the set it is, and what it covers."""
    return (
        f'<div class="ph"><div class="n">{number}</div><div><h1>{esc(title)}</h1>'
        f'<p class="sub">{sub}</p></div><div class="tag">{tag}</div></div>'
    )


def page_foot(key: str, right: str = "") -> str:
    """Draw the sources line.

    Two of the three sheets rest on CC BY 4.0 data, where naming the source is a condition of
    the licence rather than a courtesy.
    """
    return (
        f'<div class="pf"><div><b>Sources</b> {facts.SOURCES[key]}</div>'
        f'<div class="r">{right}</div></div>'
    )


def document(title: str, page: str, page_class: str) -> str:
    """One page, as a whole HTML document that carries its own style."""
    return (
        "<!DOCTYPE html>\n<html lang='en'><head><meta charset='utf-8'>"
        f"<title>{esc(title)}</title><style>{CSS}</style></head><body>"
        f'<div class="page {page_class}">{page}</div>'
        "</body></html>\n"
    )
