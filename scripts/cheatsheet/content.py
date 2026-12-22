"""One function a block of a page: the tables, the strips and the diagrams.

A block states facts; `pages` decides which page carries it and how much room it gets.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from mbio.bench.goldengate import (
    END_SOAK_CELSIUS,
    END_SOAK_SECONDS,
    FRAGMENT_PMOL,
    GOLDEN_GATE_PCR_CYCLES,
    INSERT_RATIO,
)
from mbio.sequence import Strand, reverse_complement
from mbio.sites import CutSite

from . import facts
from .render import (
    annotated,
    caveats,
    design_rules,
    enzyme_table,
    esc,
    fidelity_table,
    seq,
    tube,
    which_ligase,
)

# ------------------------------------------------------------------ helpers


def _triples(bases: str, found: Sequence[tuple[int, int, str, str]]) -> list[tuple[str, str, str]]:
    """Fill the gaps between (start, length, class, label) marks with plain runs."""
    out: list[tuple[str, str, str]] = []
    at = 0
    for start, length, cls, label in sorted(found):
        if start < at:
            continue
        if start > at:
            out.append((bases[at:start], "", ""))
        out.append((bases[start : start + length], cls, label))
        at = start + length
    if at < len(bases):
        out.append((bases[at:], "", ""))
    return out


def _reads(site: CutSite) -> str:
    """One enzyme's name with the arrow its strand earns it."""
    name = site.enzyme.name
    return f"{name} ▸" if site.strand == Strand.FORWARD else f"◂ {name}"


def _marks(
    bases: str, kinds: Mapping[str, str], blunt: str = ""
) -> list[tuple[int, int, str, str]]:
    """Every site these enzymes read in `bases`, as a (start, length, class, label) mark.

    `kinds` maps an enzyme to the class its bases take. A Type IIS site is labelled with the
    arrow its strand earns it; a blunt one takes `blunt`, which says the cut is flat instead.
    """
    return [
        (
            site.start,
            len(site.enzyme.site),
            kinds[site.enzyme.name],
            blunt if kinds[site.enzyme.name] == "blunt" else _reads(site),
        )
        for site in facts.sites_in(bases, tuple(kinds))
    ]


#: What joins the three stages, said the same way on the two sheets that take part in it.
#: Both run one way, which is the half a reader of either sheet cannot see from that sheet.
HAND_OFFS = (
    " <b>Both hand-offs between the stages run one way:</b> DMX's part carrier is the step an "
    "iGGA chain opens with, and a loaded DMX entry vector is iGGA's donor."
)


def bar(cells: Sequence[tuple[str, str, float]], *, height: str = "5.2mm") -> str:
    """Draw a part as one labelled chip a component, widths by weight."""
    out = [
        f'<div class="c {cls}" style="flex:{weight} 1 0"><span>{esc(label)}</span></div>'
        for label, cls, weight in cells
    ]
    return f'<div class="bar" style="height:{height}">' + "".join(out) + "</div>"


# ================================================================== PAGE 1


GG_SUB = (
    "The enzymes, how each one cuts, how to run the reaction, and what a four-base overhang "
    "set has to satisfy. Hue marks the three enzymes that form junctions in this lab."
)


def gg_typeiis() -> str:
    """Every Type IIS enzyme the package ships, with its dose and what it is used for."""
    return enzyme_table(facts.TYPE_IIS, iso=True, role=True, dose=True)


def gg_blunt() -> str:
    """List the blunt choppers, in the same table shape."""
    return enzyme_table(facts.BLUNT, iso=True, role=True)


def gg_ligase() -> str:
    """Which ligase closes the junction: T4 unless a blunt end must stay unjoined."""
    return which_ligase()


def gg_matrices() -> str:
    """Draw the shipped matrices, and name the one paper they all come from."""
    licence = facts.FIDELITY_LICENCE.split(",")[0]
    return (
        fidelity_table() + '<div class="note">All five from one paper and one assay — Pryor 2020, '
        f"{esc(facts.FIDELITY_SOURCE.doi)}, {esc(licence)}.</div>"
    )


def gg_reaction() -> str:
    """List the amounts and volumes for one assembly, whatever method it serves."""
    mix = facts.MASTER_MIX_VOLUMES
    return (
        f'<div class="kv w"><b>Per fragment</b><div>{FRAGMENT_PMOL} pmol, insert : vector '
        f"{INSERT_RATIO:.0f} : 1</div></div>"
        f'<div class="kv w"><b>Kit reaction</b><div>{facts.KIT_VOLUME_UL:.0f} µL with '
        f"{facts.KIT_BUFFER_UL:.0f} µL 10× T4 ligase buffer. The kit mix already holds T4 "
        f"ligase</div></div>"
        f'<div class="kv w"><b>Master mix #M1100</b><div>{mix[0][0]:.0f} µL with {mix[0][1]:.0f} µL '
        f"3× mix to six fragments, {mix[1][0]:.0f} / {mix[1][1]:.0f} µL from seven. Bring your own "
        f"Type IIS enzyme</div></div>"
        f'<div class="kv w"><b>End soak</b><div>{END_SOAK_CELSIUS:.0f} °C for '
        f"{END_SOAK_SECONDS // 60} min — a background digest of anything still closed, "
        f"<b>not</b> heat inactivation. It comes off where the tube's ligase must not be "
        f"heated: T7 in PEG is one, so an iGGA round and the final transfer run without it"
        f"</div></div>"
        f'<div class="kv w"><b>Amplicon insert</b><div>the fewest cycles that work; NEB prints '
        f"{GOLDEN_GATE_PCR_CYCLES}</div></div>"
        f'<div class="kv w"><b>Order of addition</b><div>DNA and water first, then master '
        f"mix</div></div>"
    )


def gg_rules() -> str:
    """List the four-base design rules."""
    return design_rules()


def gg_caveats() -> str:
    """List what no matrix catches."""
    return caveats()


def gg_tag() -> str:
    """Say what the enzyme records are, and how to read the diagrams."""
    return (
        f"Enzyme records: REBASE {facts.REBASE_VERSION}, built {facts.ENZYMES_BUILT}<br>"
        "5\u2032→3\u2032 unless marked · ▼▲ cut positions"
    )


# ================================================================== PAGE 2

DMX_SUB = (
    "Fragment assembly loads the DMX entry vector. DMX validation checks the clones by sequencing."
    + HAND_OFFS
)


def pbox(text: str, width: int = 20) -> str:
    """Draw a named binding site as a box of exactly `width` characters.

    A primer site is one of a fixed, ordered set of sequences someone already holds. Printing it
    as a run of N says the opposite, so it is drawn as a box carrying its name.
    """
    inner = width - 2
    text = text[:inner]
    pad = inner - len(text)
    left = pad // 2
    return "[" + " " * left + text + " " * (pad - left) + "]"


def dmx_oligo_strip(size: float = 8.6, wrap: int = 0) -> str:
    """One oligo of the pool, element by element, as `mbio.bench.pools` lays it out."""
    layout = facts.OLIGO
    site = layout.cutter.site
    entry, scar = facts.INTERFACE["cargo"]
    parts = [
        (pbox("P1 site"), "pr", "P1 forward, 1 of 35"),
        (site, "bsm", "BsmBI ▸"),
        (layout.spacer, "", ""),
        (entry, "oh", "entry"),
        ("─── cargo fragment ───", "cds", f"span ≤ length \u2212 {layout.overhead} nt"),
        (scar, "oh", "scar"),
        (reverse_complement(layout.spacer), "", ""),
        (reverse_complement(site), "bsm", "◂ BsmBI"),
        ("N" * 12, "stuff", "filler, screened & GC-aimed"),
        (pbox("P2 site, rev comp"), "pr", "P2 reverse, 1 of 96"),
        (pbox("P3 site, rev comp"), "pr", "P3 outer, 1 of 34"),
    ]
    return annotated(parts, size=size, wrap=wrap)


def dmx_length_note() -> str:
    """Say what fits in one oligo, and so how many pieces a gene is split into."""
    return (
        '<div class="lede">What you can fit in one oligo, and therefore how many pieces a gene '
        "has to be split into.</div>"
        f'<div class="warn"><b>Usable span = your oligo length \u2212 {facts.OLIGO_OVERHEAD} nt.</b> '
        f"The {facts.OLIGO_OVERHEAD} nt of overhead is fixed: three 20 nt primer sites, plus two "
        "BsmBI sites with their one-base spacer. The span has to carry the cargo fragment "
        "<i>and</i> its four-base overhang at each end.</div>"
        '<div class="note"><b>Pick the length from the vendor\u2019s product, not from habit.</b> '
        "An oligo pool runs 20\u2013350 nt and is single-stranded, so 350 nt is a ceiling, not a "
        "target. Order a pool at one length: nobody publishes a length-spread rule for "
        "single-stranded pools, so mixing lengths in one pool has no sourced guidance behind "
        "it.</div>"
    )


def dmx_entry_bases(size: float = 8.6) -> str:
    """Draw the ordered DMX entry vector's two flanks, from the record itself.

    This is the molecule the lab orders: the Addgene parent's cassette on a pUC57-Kan backbone,
    with a PmeI site outboard of each BsaI site and the promoter and binding site moved inside
    the stuffer. Every site is where `find_sites` says it is, and every overhang is the one the
    cut leaves, so neither is counted here.
    """
    bases = facts.ENTRY_BASES
    pme5, pme3 = facts.entry_site("PmeI", 0), facts.entry_site("PmeI", 1)
    bsa5, bsa3 = facts.entry_site("BsaI", 0), facts.entry_site("BsaI", 1)
    bsm5, bsm3 = facts.entry_site("BsmBI", 0), facts.entry_site("BsmBI", 1)

    def mark(site: CutSite, cls: str) -> tuple[int, int, str, str]:
        return (site.start, len(site.enzyme.site), cls, _reads(site))

    def overhang(site: CutSite, label: str) -> tuple[int, int, str, str]:
        """Where the cut leaves bases single-stranded, which is the overhang's own span."""
        assert site.overhang is not None
        return (min(site.top_cut, site.bottom_cut), len(site.overhang), "oh", label)

    def window(lo: int, hi: int, marks: Sequence[tuple[int, int, str, str]]) -> str:
        """Draw one window, refusing a mark it does not hold whole rather than dropping it."""
        outside = [label for at, n, _, label in marks if at < lo or at + n > hi]
        if outside:
            raise ValueError(f"{', '.join(outside)} lies outside the window {lo} .. {hi}")
        found = [(at - lo, n, cls, label) for at, n, cls, label in marks]
        return annotated(_triples(bases[lo:hi], found), size=size)

    lo5, hi5 = facts.entry_window(pme5, bsm5)
    five = window(
        lo5,
        hi5,
        [
            (pme5.start, len(pme5.enzyme.site), "blunt", "PmeI"),
            mark(bsa5, "bsa"),
            overhang(bsa5, "entry"),
            mark(bsm5, "bsm"),
        ],
    )
    lo3, hi3 = facts.entry_window(bsm3, pme3)
    three = window(
        lo3,
        hi3,
        [
            mark(bsm3, "bsm"),
            overhang(bsa3, "scar"),
            mark(bsa3, "bsa"),
            (pme3.start, len(pme3.enzyme.site), "blunt", "PmeI"),
        ],
    )
    return (
        f'<div class="kv"><b>5\u2032 side</b><div>{five}</div></div>'
        f'<div class="kv"><b>ccdB</b><div>'
        f"{seq([('T7 promoter · RBS · ccdB — counter-selection, with SrfI inside it', 'kill')], 8.2)}"
        '<div class="note">The promoter and the binding site sit here, inside the stuffer, so '
        "entry carries them off with ccdB. The plasmid carries the toxin and a "
        "<b>ccdB-sensitive host</b> selects against empty clones.</div></div></div>"
        f'<div class="kv"><b>3\u2032 side</b><div>{three}</div></div>'
        '<div class="note">The <b>BsmBI</b> sites leave with ccdB. <b>BsaI</b> sites stay on the '
        "clone for barcoding or cargo release. When added to a release digest, <b>PmeI</b> cuts "
        "the spent backbone. Empty stock is <b>BbsI-free</b> for downstream Golden Gate designs. "
        "What stays at each end is a well primer's footprint, not spare sequence: the 5\u2032 one "
        "is a promoter stripped to a place to anneal, the 3\u2032 one reads across the "
        f"terminator. An insert can carry its own sites. {facts.ENTRY_LENGTH:,} bp, KanR.</div>"
    )


def dmx_routes() -> str:
    """Compare the two ways to stamp a well's address on, and how deeply each is read."""
    rows = "".join(
        f'<tr><td><b>{esc(name)}</b></td><td>{esc(how)}</td><td class="mono">{esc(space)}</td>'
        f"<td>{esc(called)}</td><td>{esc(warn)}</td><td>{esc(cost)}</td></tr>"
        for name, how, space, called, warn, cost in facts.ROUTES
    )
    return (
        "<table><tr><th>Marking route</th><th>How a well is marked</th><th>Address space</th>"
        "<th>Called at</th><th>Warn band</th><th>What it costs</th></tr>" + rows + "</table>"
        '<div class="note"><b>The two floors are not a pair on one scale.</b> Both were read on '
        "the same kit and flow cell. 150 is a consensus-calling parameter, counted on filtered "
        "reads after a 10-cycle amplification of a pooled plate; 20 is a line on a human QC "
        "checklist, counted as alignments from a 35-cycle reaction in each well, and its lower "
        "mark is simulated. Nothing says how 150 was arrived at.</div>"
        '<div class="note"><b>The cost column does not rank the two.</b> Only the ligation '
        "route has a published cost table, and its authors wrote it. Both papers were searched "
        "and neither compares the routes on price.</div>"
    )


def dmx_chain_strip(size: float = 6.8) -> str:
    """Draw the four-barcode chain, compact, for an inline cell."""
    parts: list[tuple[str, str, str]] = []
    for index, (overhang, _) in enumerate(facts.CHAIN_JOINS):
        parts.append((overhang, "oh", overhang))
        if index < len(facts.CHAIN_JOINS) - 1:
            parts.append((f"barcode {index + 1}", "bc", f"kit group {index + 1}"))
    return annotated(parts, size=size)


def dmx_tag() -> str:
    """How to read the diagrams, and where the sequences themselves live."""
    return (
        "▸ ◂ point the way an enzyme reads<br>Barcode and primer sequences live in your own files"
    )


# ================================================================== PAGE 3

IGGA_SUB = (
    "One operation repeated: open the library, release the next part, close the circle. "
    "Two molecules, two enzyme pairs, and no toxin anywhere in it."
)


def igga_stuffers(size: float = 8.6) -> str:
    """Draw the three stuffers at base level, from the scheme's own constants."""
    ext5 = facts.IGGA.external_stuffer_5
    ext3 = facts.IGGA.external_stuffer_3
    core = facts.IGGA.internal_stuffer_core
    entry = facts.IGGA.internal_stuffer_prefix

    cutters = {"PmeI": "blunt", "BsaI": "bsa"}
    five = _marks(ext5, cutters, "PmeI ⊣")
    five.append((len(ext5) - len(entry), len(entry), "oh", "entry"))
    three = _marks(ext3, cutters, "⊢ PmeI")
    three.append((0, len(facts.SCAR), "oh", "scar"))
    inner = _marks(core, {"BbsI": "bbs", "SrfI": "blunt"}, "SrfI ⊣⊢")
    return (
        f'<div class="kv w"><b>5\u2032 external</b><div>{annotated(_triples(ext5, five), size)}'
        f'<div class="note">{len(ext5)} bp. PmeI outboard of BsaI, so releasing the part also '
        f"destroys what carried it.</div></div></div>"
        f'<div class="kv w"><b>Internal</b><div>'
        f"{annotated([(entry, 'oh', 'entry'), *_triples(core, inner)], size)}"
        f'<div class="note">{len(entry) + len(core)} bp whole. BbsI excises the {len(core)} bp '
        f"core and SrfI chops it, so an excised core cannot drop back in.</div></div></div>"
        f'<div class="kv w"><b>3\u2032 external</b><div>{annotated(_triples(ext3, three), size)}'
        f'<div class="note">{len(ext3)} bp, opening on the {facts.SCAR} scar, PmeI again '
        f"outboard.</div></div></div>"
        '<div class="note"><b>Reference shape for the flanks</b> \u2014 only PmeI, BsaI and the '
        "overhang bind; each donor supplies its own middle.</div>"
    )


def _codon(bases: str, acid: str, joint: bool = False) -> str:
    """One codon of the frame diagram, with the amino acid it spells under it."""
    return f'<span class="cod{" j" if joint else ""}">{bases}<span class="aa">{acid}</span></span>'


def igga_frame(size: float = 9.2) -> str:
    """How a four-base overhang joins two parts without shifting the reading frame.

    The arithmetic is the method's own: one base closes the codon the upstream part left open,
    and the remaining three are a codon of their own.
    """
    entry, scar = facts.INTERFACE["cargo"]
    return (
        '<div class="lede">A four-base overhang is not a codon, so iGGA splits it. The part '
        "upstream stops <b>two bases into its last codon</b>; the overhang\u2019s first base "
        "closes that codon, and its other three <b>are</b> the next codon. Four bases, two "
        "codons, no shift \u2014 at every junction, in every round.</div>"
        f'<div class="frame" style="font-size:{size}px">'
        + _codon("CTG", "Leu")
        + _codon("GC" + entry[0], "Ala", True)
        + _codon(entry[1:], "Gly", True)
        + _codon("ATG", "Met")
        + "</div>"
        '<div class="note" style="margin-top:.4mm">'
        f"<b>CTG</b> is the end of part n. <b>ATG</b> is the start of part n+1. The two codons "
        f"under the dark rule are the ones <b>{entry}</b> touches: it lends the <b>A</b> that "
        f"closes <b>GCA</b>, then spells <b>GGA</b> on its own \u2014 a glycine, at every part "
        f"junction.</div>"
        '<div class="note">The cloning scar works the same way: '
        f"<b>{scar}</b> closes a codon with its <b>T</b> and spells <b>TCC</b>, a serine. So a "
        "barcode junction always reads as one serine.</div>"
    )


def igga_entry_rule() -> str:
    """State the rule that makes the method iterative: one entry overhang everywhere."""
    entry, scar = facts.INTERFACE["cargo"]
    return (
        '<div class="lede"><b>Every part, at every position, enters on '
        f'<span class="s oh">{entry}</span> and leaves '
        f'<span class="s oh">{scar}</span>.</b> There is no second overhang set and no '
        "position-specific overhang to look up. Which part sits where is decided by "
        "<b>the order you run the rounds in</b> \u2014 nothing else.</div>"
        + bar(
            [
                ("destination so far", "", 11),
                (entry, "oh", 6),
                ("released part n", "cds", 13),
                (scar, "oh", 6),
                ("destination", "", 9),
            ],
            height="5.2mm",
        )
        + '<div class="note">Both molecules present the same two overhangs, so only two are '
        "ever in the tube, and a part lands 3\u2032 of everything already there.</div>"
        + '<table style="margin-top:1.2mm"><tr><th>Run the rounds in this order</th>'
        "<th>and the protein reads</th></tr>"
        "<tr><td>N-terminal list, DNA-binding domain, C-terminal</td>"
        "<td>N-term \u2013 DBD \u2013 C-term</td></tr>"
        "<tr><td>DNA-binding domain, N-terminal list, C-terminal</td>"
        "<td>DBD \u2013 N-term \u2013 C-term</td></tr></table>"
        '<div class="note">Same DNA both times — only the running order changed.</div>'
    )


def igga_barcodes(size: float = 8.6, wrap: int = 0) -> str:
    """Draw the barcode block the product keeps, in the order the finished molecule carries it.

    The last round's internal stuffer is never excised, so it stands **5' of** the block and is
    where the forward read anchors. The barcodes behind it are joined to each other by the
    cloning scar, and one more scar joins the oldest of them to the vector.
    """
    scar = facts.SCAR
    rounds = 3
    parts = [("stuffer", "stuff", "stuffer, kept")]
    for which in range(rounds, 0, -1):
        parts.append((f"barcode {which}", "bc", f"round {which}"))
        if which > 1:
            parts.append((scar, "oh", "scar"))
    parts.append((scar, "oh", "vector"))
    return (
        annotated(parts, size, wrap=wrap)
        + f'<div class="note">{esc(facts.BARCODE_RULE)} Drawn at three positions; a build names its '
        "own. The last round's <b>internal stuffer</b> is never excised, so it stands 5' of the "
        "block and anchors the read \u2014 a <b>pair</b>, forward there and back from the vector "
        f"past the final {scar}. The block stays in frame.</div>"
    )


def igga_tag() -> str:
    """How to read the arrows and the blunt marks."""
    return "▸ ◂ point the way an enzyme reads<br>⊣ ⊢ mark a blunt cut"


def igga_junction_strip(size: float = 7.2) -> str:
    """Draw the one pair of overhangs both molecules present, at base level."""
    entry, scar = facts.INTERFACE["cargo"]
    return annotated(
        [
            ("──destination──", "cds", "library so far"),
            (entry, "oh", "entry"),
            ("──released part──", "cds", "part n"),
            (scar, "oh", "scar"),
            ("──destination──", "cds", "vector"),
        ],
        size=size,
    )


def igga_part_bar() -> str:
    """Draw the synthesised part as one compact bar for a ledger cell."""
    entry, scar = facts.INTERFACE["cargo"]
    return bar(
        [
            (entry, "oh", 3.6),
            ("coding sequence", "cds", 8),
            ("internal stuffer", "stuff", 5.4),
            ("barcode", "bc", 3),
            (scar, "oh", 3.6),
        ],
        height="4mm",
    )


LEGEND_TUBE = (
    f'<div class="legend">{tube("same tube", "same")} same tube or well · '
    f"{tube('new vessel')} a different one · "
    f"{tube('computational', 'calc')} no bench step</div>"
)
