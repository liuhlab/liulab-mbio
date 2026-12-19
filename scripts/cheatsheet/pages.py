"""The three pages: which blocks each one carries, and how much of the sheet each block gets.

Each page is one A4 landscape sheet, and the three are read differently, which is why they are
laid out differently. **Golden Gate is looked up** — which enzyme, which overhang set, which
ligase — so it is a dense reference: fine type, many short rows, the whole enzyme and fidelity
table on the sheet. **DMX and iGGA are run**, step after step, so each is a ledger of reactions:
one row a reaction, with the tube, the order and what may run at the same time as columns of
that row, which answers the same-tube question from the row the reader is already in.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from mbio.bench.goldengate import END_SOAK_CELSIUS

from . import content, facts, render

DMX_SHEET_TITLE = "Fragment assembly and DMX validation"

#: Each page, as the file it is written to and the type size its layout takes.
SHEETS = (
    ("golden-gate.html", "Golden Gate", "dense"),
    ("dmx.html", DMX_SHEET_TITLE, "tight"),
    ("igga.html", "iGGA", "tight"),
)


def card(
    body: str,
    title: str = "",
    *,
    cls: str = "",
    note: str = "",
    lede: str = "",
    fill: bool = False,
) -> str:
    """One boxed section. `lede` is the sentence or two saying what the section is for."""
    head = f"<h2>{title}{f'<em>{note}</em>' if note else ''}</h2>" if title else ""
    if lede:
        head += f'<div class="lede">{lede}</div>'
    if fill:
        cls += " fill"
        body = f'<div class="fb">{body}</div>'
    return f'<div class="card {cls}">{head}{body}</div>'


def rowf(fracs: str, *cards: str) -> str:
    """Lay a row of cards out on explicit fractions of the page's width."""
    return (
        f'<div style="display:grid;grid-template-columns:{fracs};gap:2.4mm">'
        + "".join(cards)
        + "</div>"
    )


def cycling_table() -> str:
    """Both cycling tables: the master mix counts fragments and the kit counts inserts."""
    rows = "".join(
        f"<tr><td>{render.esc(a)}</td><td>{render.esc(b)}</td></tr>" for a, b in facts.GG_CYCLING
    )
    kit = "".join(
        f"<tr><td>{render.esc(a)}</td><td>{render.esc(b)}</td></tr>"
        for a, b in facts.GG_CYCLING_KIT
    )
    return (
        "<table><tr><th>Master mix, fragments</th><th>Cycling, against 16 °C</th></tr>"
        + rows
        + "</table>"
        '<table style="margin-top:1mm"><tr><th>Kit, inserts</th><th>Cycling</th></tr>'
        + kit
        + "</table>"
        '<div class="note">The kit counts inserts and the master mix counts fragments, so the '
        f"two tables do not line up. Every program ends on {SOAK}.</div>"
    )


# ===================================================================== the ledger

LEDGER_WIDTHS = (2, 9, 25, 11, 15, 25, 13)

LEDGER_HEAD = (
    "#",
    "Reaction or move",
    "What goes in",
    "Enzymes",
    "Temp &amp; time",
    "What comes out",
    "Tube",
)

SAME = render.tube("same tube", "same")
NEW = render.tube("new vessel")
CALC = render.tube("computational", "calc")
PAR = render.tube("parallel")
SEQ = render.tube("sequential")

#: The soak every `mbio.bench.goldengate.assembly_program` ends on. Two steps of a library run
#: reach it, both outside the rounds: the cargo assembly, and the final transfer.
SOAK = f"the {END_SOAK_CELSIUS:.0f} \u00b0C soak"

#: The two holds one cycle of a Golden Gate program alternates, read off the program itself.
CUT_STEP, SEAL_STEP, CYCLE_CELSIUS = facts.gg_cycle()


def ledger(
    head: Sequence[str],
    rows: Iterable[str | Sequence[str]],
    *,
    small: bool = False,
    widths: Sequence[int] = LEDGER_WIDTHS,
) -> str:
    """One row a reaction, numbered. A plain string is a heading that groups the rows under it."""
    cols = "".join(f'<col style="width:{one}%">' for one in widths)
    out = [
        f"<table class='ledger{' sm' if small else ''}'><colgroup>{cols}</colgroup><tr>"
        + "".join(f"<th>{one}</th>" for one in head)
        + "</tr>"
    ]
    number = 0
    for row in rows:
        if isinstance(row, str):
            out.append(f'<tr class="grp"><td colspan="{len(head)}">{row}</td></tr>')
            continue
        number += 1
        cells = "".join(f"<td>{one}</td>" for one in row)
        out.append(f"<tr><td>{number}</td>{cells}</tr>")
    out.append("</table>")
    return "".join(out)


def dmx_rows() -> list[str | tuple[str, ...]]:
    """Show fragment assembly followed by DMX validation."""
    return [
        "Fragment assembly <em>— two nested PCRs and BsmBI entry</em>",
        (
            "<b>PCR 1</b>",
            "the synthesised pool \u2014 its anatomy is below the ledger",
            "polymerase<br><b>P1 + P3</b>",
            "set your own cycle count — nobody has published one for this step",
            "one batch, out of the whole pool",
            f"{NEW} {PAR}",
        ),
        (
            "<b>PCR 2</b>",
            "PCR 1's product, which still carries the P2 site",
            "polymerase<br><b>P1 + P2</b>",
            "set your own cycle count, as for PCR 1",
            "one block, about 1 to 8 oligos a well, down from hundreds",
            f"{NEW} {PAR}",
        ),
        (
            "<b>Cargo entry</b>",
            "the block's fragments and the DMX entry vector, cut open at its nested cassette",
            "<b>BsmBI</b> + T4 ligase",
            f"42 °C against 16 °C, cycled, then {SOAK}",
            "the design in frame on AGGA and TTCC; ccdB leaves with the cassette. Empty clones "
            "are selected against in a sensitive host that expresses ccdB",
            f"{SAME}",
        ),
        "DMX validation <em>— pick single colonies, mark the wells, and sequence</em>",
        (
            "<b>Array</b>",
            "the transformed library, one spot a design",
            "—",
            "overnight at 37 °C on the vector's own drug",
            "about 2,500 colonies a plate; the archive is untouched",
            f"{NEW} {PAR}",
        ),
        (
            "<b>Pick</b>",
            "4 colonies a design into 60 µL low-salt LB",
            "—",
            "overnight at 37 °C, 1,000 rpm",
            "384-well culture plates — <b>these stay the stock</b>",
            f"{NEW} {PAR} {SEQ}",
        ),
        "Mark every well <em>— one plate of reactions either way; the route decides the plate "
        "format, the reagent and how deeply each well must be read</em>",
        (
            "<b>Compress</b>",
            "2 µL of each 60 µL well",
            "—",
            "—",
            "one 1536-well plate out of four picked plates",
            f"{NEW} {SEQ}",
        ),
        (
            "<b>Lyse</b>",
            "the compressed plate, foil-sealed and vacuum-bagged",
            "—",
            "98 °C for 30 min, then cool",
            "lysate, in the same well it will be marked in",
            f"{SAME} {PAR}",
        ),
        (
            "<b>Mark</b> <span class='in'>barcode ligation route</span>",
            "the lysate as template, plus one barcode from each of the four kit groups, "
            "chosen by the well's own address, to 3.5 µL" + content.dmx_chain_strip(),
            "<b>BsaI</b> + T4 ligase, in lysate",
            "30 cycles of 37 °C for 60 s against 16 °C for 60 s, then 60 °C for 5 min. "
            "It is a Golden Gate, so it cycles like one",
            "one closed circle a well, carrying the design and all four barcodes. "
            "No transformation: a barcoded molecule never grows",
            f"{SAME} {PAR}",
        ),
        (
            "<b>Mark</b> <span class='in'>index PCR route</span>",
            "1 µL of each picked well, 7 µL master mix, 2 µL of the pair the address names",
            "polymerase, one barcoded pair a well",
            "35 cycles: 10 touching down 68 → 63.5 °C, then 25 at 68 °C",
            "one barcoded amplicon a well",
            f"{NEW} {PAR}",
        ),
        "Read it <em>— the wells stop being separate here</em>",
        (
            "<b>Pool and amplify</b>",
            "the whole plate, pooled and cleaned up over two columns",
            "polymerase, the kit's three flanking pairs run separately",
            "10 cycles, high fidelity",
            "three amplicons, each entering the circle at a different rotation so all four "
            "barcodes stay on",
            f"{NEW} {PAR}",
        ),
        (
            "<b>Sequence</b>",
            "200 fmol of the pooled amplicons",
            "—",
            "one nanopore flow cell, which carries 24 plates of address space",
            "reads, each naming its own well",
            f"{NEW}",
        ),
        (
            "<b>Call</b>",
            "the reads",
            "—",
            "—",
            "a consensus a well, compared base for base with that well's design",
            f"{CALC}",
        ),
    ]


def round_rows() -> dict[str, tuple[str, ...]]:
    """One round, keyed by the `synbio.igga.protocols.assembly` step each row describes.

    **It is not one pot.** The two digests run in two tubes, a clean-up takes both enzymes away
    before the ligase goes in, a second clean-up desalts what the ligase made, and only then do
    cells see any of it. Every temperature and time is the step's own.
    """
    entry, scar = facts.INTERFACE["cargo"]
    return {
        "open": (
            "<b>Open the library</b>",
            "the library built so far, on its own stuffer-carrying vector",
            "<b>BbsI + SrfI</b>",
            facts.staged_digest("SrfI"),
            f"the vector, open on {entry} and {scar}. SrfI has chopped the "
            f"{len(facts.IGGA.internal_stuffer_core)} bp core out",
            f"{NEW} {PAR}",
        ),
        "release": (
            "<b>Release the parts</b>",
            "the whole validated part list, each member still on its DMX entry vector",
            "<b>BsaI + PmeI</b>",
            facts.staged_digest("PmeI"),
            f"the parts, free on {entry} and {scar}. PmeI has cut the backbone either side of "
            "each one",
            f"{NEW} {PAR}",
        ),
        "digest-cleanup": (
            "<b>Clean both digests up</b>",
            f"each digest, in the tube it ran in: {facts.SPRI_DIGEST}, eluted in water",
            "—",
            "<b>No heat kill.</b> The beads take both enzymes away",
            "two cleaned fragments, measured in picomoles. The shredded backbone and core leave "
            "with the enzymes",
            f"{NEW} {PAR}",
        ),
        "ligate": (
            "<b>Ligate</b>" + content.igga_junction_strip(),
            f"the two cleaned digests, {facts.RATIO}, with {facts.LIGASE_IN}",
            "<b>The ligase alone.</b> No restriction enzyme is left, and <b>T7 joins no blunt "
            "end</b>",
            f"{facts.LIGATION_HOLD}. <b>It does not cycle</b>",
            "the product: one part longer, one barcode longer, and open for the next round",
            f"{NEW} {SEQ}",
        ),
        "ligation-cleanup": (
            "<b>Clean the ligation up</b>",
            f"the whole ligation: {facts.SPRI_LIGATION}, eluted in water",
            "—",
            "—",
            "desalted product. Salt carried into the cuvette arcs the pulse",
            f"{NEW} {SEQ}",
        ),
        "electroporate": (
            "<b>Electroporate</b>",
            f"{facts.ELECTROPORATION_NG} of the cleaned ligation, into electrocompetent cells",
            "—",
            "one pulse, then recovery medium straight away",
            "the round's whole product, in cells",
            f"{NEW} {SEQ}",
        ),
        "grow": (
            "<b>Grow and prep</b>",
            "the recovery: a measured dilution plated, the rest in selective broth, and the "
            "no-donor control plated beside it",
            "—",
            f"{facts.OUTGROWTH}, not 37 °C",
            "the product as plasmid, harvested from the whole culture — <b>this is the next "
            "round's destination</b>",
            f"{NEW} {SEQ}",
        ),
    }


def igga_rows() -> list[str | tuple[str, ...]]:
    """One iGGA round, reaction by reaction, with what is made and validated before it."""
    entry, scar = facts.INTERFACE["cargo"]
    work5, work3 = facts.INTERFACE["working cassette"]
    return [
        "Before iGGA <em>— fragment assembly and DMX validation</em>",
        (
            "<b>Recode</b>",
            "the protein's coding sequence",
            "—",
            "—",
            "a sequence free of BsaI and of BsmBI. Recoding every cargo is mandatory, not a "
            "preference",
            f"{CALC}",
        ),
        (
            "<b>Synthesise</b>" + content.igga_part_bar(),
            f"{entry} — coding sequence — internal stuffer — barcode — {scar}",
            "—",
            "the vendor's own",
            "<b>no external stuffer is ordered</b>: the part picks the vector's own up when "
            "BsaI releases it",
            f"{NEW} {PAR}",
        ),
        (
            "<b>Fragment assembly</b>",
            "the synthesised part and the DMX entry vector",
            "<b>BsmBI</b> + T4 ligase",
            f"42 °C against 16 °C, then {SOAK}",
            "candidate colonies carrying the part on its DMX entry vector",
            f"{NEW} {SEQ}",
        ),
        (
            "<b>DMX validation</b>",
            "single colonies from fragment assembly",
            "route-dependent",
            "see the preceding sheet",
            "sequence-verified clones on their original DMX entry vectors",
            f"{NEW} {SEQ}",
        ),
        "The round <em>— two digests in two tubes, and a clean-up either side of the ligation. "
        "It is not one pot</em>",
        *round_rows().values(),
        "What is <em>not</em> in the product, and what removed it — no toxin anywhere, and the "
        f"{facts.SPRI_AFTER_DIGEST:g}\u00d7 clean-up carries every blunt piece off before the "
        "ligase sees it",
        *[
            (
                f"<b>{what}</b>",
                "a non-product species the round makes",
                f"<b>{removes}</b>",
                when,
                how,
                render.tube(tube, "same") if tube else "—",
            )
            for what, removes, when, tube, how in facts.NO_COUNTERSELECTION
        ],
        "After the last round <em>— the library leaves for a working vector</em>",
        (
            "<b>Transfer</b>",
            "the finished library, and the user's own working vector",
            "<b>BsaI + PmeI</b>, heat-killed, then <b>the vector's own cargo enzyme</b> + T7",
            "37 °C to release, heat-kill, 37 °C to assemble, then straight to the clean-up",
            f"the whole cassette on {work5} and {work3} — a step outside the rounds, which is why "
            "a block must spell no BsmBI either",
            f"{NEW} {SEQ}",
        ),
    ]


# ===================================================================== the pages

L1_TYPEIIS = (
    "A Type IIS enzyme cuts <b>outside</b> its own recognition site, so the four bases it leaves "
    "are yours to choose and its site departs with the flank you discard. That is what lets many "
    "fragments join in one tube with no scar. In every diagram below, the <b>boxed bases are the "
    "four you design</b>; N is any base."
)
L1_CYCLING = (
    f"<b>A cycle is two holds, not one temperature.</b> The enzyme {CUT_STEP}s at its own "
    f"temperature, then the ligase {SEAL_STEP}s at {CYCLE_CELSIUS:.0f} °C. The two optima differ, "
    "so alternating "
    "gives each enzyme its turn, and each further pass re-cuts a wrong join and seals a right "
    "one again. <b>Two fragments at 37 °C is one hold and no cycling at all</b>, which is the "
    "case most people arrive with. The 42 °C row cycles because that enzyme sits far from the "
    "ligase. More pieces means more cycles, not more enzyme."
)
L1_RXN = (
    "The amounts and volumes for one assembly, whatever method it serves. <b>One tube, start to "
    "finish.</b> Everything goes in together, the program beside this cycles it with nothing "
    "purified between, and the next vessel is the transformation. A method that splits the digest "
    "off from the ligation says so on its own sheet, as the iGGA round does."
)
L1_RULES = "What a set of four-base overhangs has to satisfy before you order DNA carrying it."

L2_LEDGER = (
    "Fragment assembly loads each design into its entry vector. DMX validation checks a "
    "sample from each picked culture. The <b>Tube</b> column shows which steps share a vessel "
    "and which can run at the same time."
)
L2_OLIGO = (
    "What you order from the vendor. The three <b>named primer sites</b> are drawn as boxes, not "
    "as runs of N: each is one sequence out of a fixed set someone already holds. Only the "
    "filler is genuinely random, and even that is seeded so the same build reproduces it."
)
L2_ENTRY = (
    "Where the cargo lands. The vector carries two nested pairs of sites: BsmBI brings the cargo "
    "in, and the BsaI pair outboard of it frees the cargo later."
)
L2_ROUTES = "Two ways to stamp a well\u2019s address onto its DNA. Pick one per run."

L3_LEDGER = (
    "One round joins one part list to the library over seven steps, and <b>never in one tube</b>: "
    "the two digests are cleaned up before the ligase goes in. The donor clones come from "
    "fragment assembly and DMX validation. The three rows under the round show how it selects "
    "without a toxin gene. The transfer after the last round is the exception: "
    "it goes into a working vector that carries one."
)
L3_FRAME = "Why joining parts on a four-base overhang never breaks the reading frame."
L3_STUFF = "Three pieces of filler, three jobs. Only the internal one is ever synthesised."
L3_BC = "Every part carries a barcode, and one read of the block names the whole combination."


def golden_gate() -> str:
    """Page 1: every enzyme, how it cuts, the reaction, and the four bases."""
    return (
        render.page_head("1", "Golden Gate", content.GG_SUB, content.gg_tag())
        + '<div class="body" style="grid-template-rows:auto 1fr;gap:2.4mm">'
        + card(
            content.gg_typeiis()
            + '<div class="rowlab" style="margin:1.7mm 0 .7mm">Blunt choppers — no overhang '
            "at all, so nothing they cut can ligate to a designed end. In iGGA they destroy the "
            "pieces a round throws away, which is what makes the round select itself.</div>"
            + content.gg_blunt(),
            "Every enzyme this lab can reach for",
            lede=L1_TYPEIIS,
            note="a ruled left edge marks the ones this lab runs",
        )
        + rowf(
            "0.92fr 0.78fr 1.36fr",
            card(cycling_table(), "Cycling", lede=L1_CYCLING),
            card(
                content.gg_reaction()
                + '<div class="rowlab" style="margin:1.7mm 0 .7mm">Which ligase closes the '
                "junction</div>" + content.gg_ligase(),
                "One reaction",
                lede=L1_RXN,
            ),
            card(
                content.gg_rules()
                + '<div class="rowlab" style="margin:1.7mm 0 .7mm">Ligation fidelity, '
                "measured — how often each pair joins the <i>right</i> partner. Read it "
                "while choosing an overhang set, before anything is ordered.</div>"
                + content.gg_matrices()
                + '<div class="rowlab" style="margin:1.7mm 0 .7mm">What no matrix catches</div>'
                + content.gg_caveats(),
                "Designing the four bases",
                lede=L1_RULES,
            ),
        )
        + "</div>"
        + render.page_foot("gga", render.ENZ_LEGEND)
    )


def dmx() -> str:
    """Page 2: fragment assembly and DMX validation, with the oligo and entry vector diagrams."""
    return (
        render.page_head(
            "2", DMX_SHEET_TITLE, content.DMX_SUB, content.dmx_tag() + render.KEY_COMPACT
        )
        + '<div class="body" style="grid-template-rows:1fr auto auto;gap:2.4mm">'
        + card(
            ledger(LEDGER_HEAD, dmx_rows(), small=True, widths=(2, 8, 24, 10, 18, 25, 13))
            + content.LEGEND_TUBE,
            lede=L2_LEDGER,
            fill=True,
        )
        + card(
            content.dmx_oligo_strip(8.4),
            "One synthesised oligo, element by element",
            lede=L2_OLIGO,
            note="5\u2032 → 3\u2032 as it is ordered",
        )
        + rowf(
            "1.42fr 1.36fr 0.74fr",
            card(
                content.dmx_entry_bases(7.4), "The DMX entry vector, at base level", lede=L2_ENTRY
            ),
            card(content.dmx_routes(), "The two marking routes", lede=L2_ROUTES),
            card(content.dmx_length_note(), "Choosing the oligo length"),
        )
        + "</div>"
        + render.page_foot("dmx")
    )


def igga() -> str:
    """Page 3: one iGGA round as a ledger, with the stuffers and the barcode block under it."""
    return (
        render.page_head("3", "iGGA", content.IGGA_SUB, content.igga_tag() + render.KEY_COMPACT)
        + '<div class="body" style="grid-template-rows:1fr auto;gap:2.4mm">'
        + card(
            ledger(LEDGER_HEAD, igga_rows(), small=True) + content.LEGEND_TUBE,
            "One iGGA round, reaction by reaction",
            lede=L3_LEDGER,
            fill=True,
        )
        + rowf(
            "1.1fr 1.04fr 1.26fr 0.98fr",
            card(content.igga_entry_rule(), "One entry overhang, everywhere"),
            card(content.igga_frame(), "The reading frame holds", lede=L3_FRAME),
            card(content.igga_stuffers(6.5), "The three stuffers", lede=L3_STUFF),
            card(content.igga_barcodes(7.0), "The barcode block reads backwards", lede=L3_BC),
        )
        + "</div>"
        + render.page_foot("igga")
    )


#: Each sheet's file name, and what writes it.
BUILDERS = {"golden-gate.html": golden_gate, "dmx.html": dmx, "igga.html": igga}


def pages() -> dict[str, str]:
    """Every sheet, as a whole HTML document, keyed by the file it is written to."""
    return {
        name: render.document(f"{title} — bench cheatsheet", BUILDERS[name](), density)
        for name, title, density in SHEETS
    }
