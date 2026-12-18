"""Every fact the three pages print, read off the package rather than retyped.

Nothing here spells a base the package already spells. A sequence comes from
`synbio.igga.method.IGGA`, from the DMX barcode kit, or from the shipped entry-vector record;
where a site falls in one is `mbio.sites.find_sites`' answer and not an offset counted here,
which is what keeps a reverse-strand overhang off by one from reaching a page.

What remains hand-written is this page's own editorial: which enzymes it lists, what each one is
for here, and the prose around the numbers. Each such block names the module it reads against.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from mbio.bench.goldengate import enzyme_component, golden_gate_temperature, kit_citation
from mbio.bench.pools import OligoLayout
from mbio.enzymes import Enzyme, enzymes
from mbio.io import read_record
from mbio.overhangs import STRONG_LIGATION, LigationMatrix, ligation_matrix, ligation_source
from mbio.sequence import SequenceRecord
from mbio.sites import CutSite, find_sites
from synbio.dmx.kit import CHAIN
from synbio.igga.method import IGGA, INTERFACE_OVERHANGS
from synbio.igga.project import BARCODE_LENGTH

REPO = Path(__file__).resolve().parents[2]

#: The DMX entry vector the lab orders, as `scripts/build_dmx_vector.py` writes it.
ENTRY_VECTOR = REPO / "docs/examples/ap1-library/entry-vector.gb"

# ---------------------------------------------------------------- the method

SCAR = IGGA.cloning_scar
INTERFACE = INTERFACE_OVERHANGS

# ---------------------------------------------------------------- enzymes

#: Every shipped enzyme, keyed by the name it ships under. An isoschizomer sold under another
#: name is a column of its record and not a key, so this page lists the enzymes the data has.
ENZYMES: Mapping[str, Enzyme] = {one.name: one for one in enzymes()}

_DATA = json.loads((files("mbio") / "data" / "enzymes.json").read_text(encoding="utf-8"))
REBASE_VERSION: str = _DATA["rebase_version"]
ENZYMES_BUILT: str = _DATA["built"]


def golden_gate_celsius(name: str) -> int | None:
    """Return the temperature NEB cycles this enzyme at, or ``None`` where it publishes none."""
    try:
        return int(golden_gate_temperature(ENZYMES[name]))
    except (KeyError, ValueError):
        return None


def kit_number(name: str) -> str | None:
    """Return the catalogue number of the kit built around this enzyme, if there is one."""
    try:
        return kit_citation(ENZYMES[name]).source
    except (KeyError, ValueError):
        return None


def enzyme_units(name: str) -> tuple[str, ...]:
    """Units of this enzyme one Ligase Master Mix reaction takes, by fragment-count tier.

    Empty where NEB's table has no row for it. `Component.final` is the units with the word
    `units` on it, which is how a protocol page prints them and not how a table column does.
    """
    try:
        return tuple(
            enzyme_component(ENZYMES[name], fragments).final.removesuffix(" units")
            for fragments in (2, 3, 7)
        )
    except (KeyError, ValueError):
        return ()


# ---------------------------------------------------------------- ligation fidelity

FIDELITY_SOURCE = ligation_source()

#: The licence the fidelity data ships under, read from the data file, which is its one home.
#: Attribution is a condition of it, so the page carries it and never restates it from memory.
FIDELITY_LICENCE: str = json.loads(
    (files("mbio") / "data" / "ligation_fidelity.json").read_text(encoding="utf-8")
)["source"]["licence"]

# ---------------------------------------------------------------- Golden Gate reaction

#: Type IIS enzymes the page lists, the lab's three first and the rest in the order a Golden
#: Gate design ranks them. The page's own order, so both tables on it read alike.
TYPE_IIS = ("BsaI", "BbsI", "BsmBI", "Esp3I", "PaqCI", "SapI", "BspQI", "AarI", "BpiI", "BtgZI")
BLUNT = ("PmeI", "SrfI", "SmaI")

#: The shipped fidelity matrices, ordered as the enzyme table above them orders their enzymes.
FIDELITY: tuple[LigationMatrix, ...] = tuple(
    matrix for matrix in (ligation_matrix(ENZYMES[name]) for name in TYPE_IIS) if matrix is not None
)

#: M1100 totals, µL, and the kit's: the reaction and the mix in it. `mbio.bench.goldengate`
#: keeps these private, so they are restated here rather than read.
MASTER_MIX_VOLUMES = ((15.0, 5.0), (30.0, 10.0))
KIT_VOLUME_UL = 20.0
KIT_BUFFER_UL = 2.0

#: What `assembly_program` returns with the #M1100 master mix, by fragment count, the vector
#: counted. Each cycle alternates the digest temperature with 16 °C.
GG_CYCLING = (
    ("2 fragments, one insert, at 37 °C", "a single 15 min hold — 60 min for a library"),
    ("2 fragments at 42 °C", "15 cycles of 60 s — 30 for a library"),
    ("3 to 6", "30 cycles of 60 s"),
    ("7 to 13", "30 cycles of 5 min"),
    ("14 and up", "60 cycles of 5 min"),
)

#: The kit's own cycling, which differs: it counts inserts, not fragments.
GG_CYCLING_KIT = (
    ("1 insert", "a single 5 min hold — 60 min for a library"),
    ("2 to 10 inserts", "30 cycles of 60 s"),
    ("11 and up", "30 cycles of 5 min"),
)

#: What each enzyme is used for here. An enzyme this lab does not run has no entry.
USED_FOR = {
    "BsaI": (
        "<b>The iGGA external cut.</b> Releases a finished part from the DMX entry vector it was "
        "validated on. Also runs in the barcode ligation route."
    ),
    "BbsI": (
        "<b>The iGGA internal cut.</b> Opens the growing library by excising its internal "
        "stuffer core."
    ),
    "BsmBI": (
        "<b>Cargo entry, in DMX.</b> Cuts each fragment out of its synthesised oligo, and puts "
        "the assembled gene into the DMX entry vector. Never used in an iGGA round."
    ),
    "PmeI": (
        "<b>Blunt.</b> Chops the donor backbone either side of the released part, so it cannot "
        "re-ligate and reach a colony."
    ),
    "SrfI": (
        "<b>Blunt.</b> Chops the internal stuffer core BbsI excised, so it cannot drop back in."
    ),
}

#: Why an enzyme nobody here runs is on the page at all.
UNUSED_NOTE = "Not used here \u2014 listed so nobody reaches for it thinking it is untried."

#: Correct Watson-Crick pair per 100,000 events, from Bilotti 2022, which the package does not
#: ship: a ligase matrix is read from a copy the user holds. `docs/research/ligation-fidelity.md`
#: records it, and the rule below is why the comparison runs down a column and never across.
LIGASE_COLUMNS = ("T4", "T7", "T4 PEG", "T7 PEG")
LIGASE_ROWS = (
    ("AGGA", (325.3, 95.5, 302.3, 275.7)),
    ("AGAT", (336.7, 66.5, 284.6, 175.8)),
    ("GCAT", (343.3, 497.2, 282.4, 458.9)),
    ("TTCC", (400.0, 165.0, 358.9, 335.7)),
)

LIGASE_RULE = (
    "Compare only down a matched-buffer column. There T7 costs AGAT 38% of its rate and leaves "
    f"GCAT better than T4, so the check is an absolute floor of {STRONG_LIGATION} per 100,000 — "
    "NEB's own strong-pair mark — and never a ratio."
)

#: The four-base design rules a set is held to.
DESIGN_RULES = (
    (
        "No site in any part",
        "a surviving recognition site is cut again; domesticate it out by synonymous codon.",
    ),
    (
        "Distinct, non-palindromic",
        "a palindrome anneals to itself, so the fragment goes in either way round.",
    ),
    (
        "No two of them one base apart",
        "every overhang is four bases, so distance is just mismatches: a pair differing at one "
        "position still anneals, and that is most of what a matrix counts as a wrong join.",
    ),
    (
        "Score the whole set",
        "fidelity is a property of the set, not of one overhang. Read the enzyme's own matrix.",
    ),
    (
        "Keep coding junctions in frame",
        "an overhang spends a codon: one base closing the last, plus a whole one.",
    ),
    (
        "End on the 60 °C soak",
        "it digests destination that never cut or re-ligated. It is not heat inactivation.",
    ),
)

#: What no matrix captures.
CAVEATS = (
    (
        "Buffer is a condition, not a detail",
        "the matrix changes with it. Compare T4 against T7 only in the same buffer.",
    ),
    (
        "Duplex strength drives efficiency",
        "not mismatch fidelity alone (Strzelecki 2024). No shipped matrix captures it.",
    ),
    (
        "A ligase matrix does not replace the enzyme's own",
        "a pure ligation, run without the enzyme and without cycling, reads optimistic.",
    ),
)

# ---------------------------------------------------------------- DMX

#: The oligo as `mbio.bench.pools.build_oligo` writes it. `overhead` does not depend on the
#: length, and 350 nt is the top of the vendor's own range, which the page prints as a ceiling.
OLIGO = OligoLayout(350, enzyme=IGGA.entry_enzyme)
OLIGO_OVERHEAD = OLIGO.overhead

#: What the chain's four-base joins join, on the strand the cargo reads on. The overhangs are
#: the kit's own; what each joins to what is this page's reading of them.
CHAIN_JOINS = tuple(
    zip(
        CHAIN,
        (
            "design 3\u2032 → group 1",
            "group 1 → 2",
            "group 2 → 3",
            "group 3 → 4",
            f"group {len(CHAIN) - 1} → design 5\u2032",
        ),
        strict=True,
    )
)

#: The two marking routes: how a well is marked, how much address space that reaches, and how
#: deeply it has to be read. From `synbio.dmx.method` and `docs/research/dmx-readback.md`.
ROUTES = (
    (
        "Barcode ligation",
        "1536-well plate, 4 barcodes ligated by BsaI in lysate",
        "24 × 24 × 24 wells, × 24 plates = 331,776",
        "called above 150 reads",
        "no warn band",
        "fixed cost, paid once whatever the library's size",
    ),
    (
        "Index PCR",
        "96-well index plate, one barcoded primer pair amplifies the well",
        "96 wells × 96 plates = 9,216",
        "called above 20 reads",
        "warns 10 to 20",
        "one barcoded primer pair a well, so the oligo set grows with the plate format",
    ),
)

# ---------------------------------------------------------------- iGGA

#: Why five enzymes and not three: iGGA carries no toxin, so the blunt pair is the selection.
NO_COUNTERSELECTION = (
    (
        "Donor backbone",
        "PmeI",
        "cut either side of the part. The fragments are blunt, so they cannot take an AGGA or "
        "TTCC end, and a re-ligated PmeI junction spells GTTTAAAC again and is cut again.",
    ),
    (
        "Excised stuffer core",
        "SrfI",
        f"cuts the {len(IGGA.internal_stuffer_core)} bp core, and re-cuts any core that re-forms, "
        "so it cannot drop back into the destination.",
    ),
    (
        "Destination that never opened",
        "60 °C end soak",
        "a background digest of vector that never cut, or that re-ligated. It is not heat "
        "inactivation.",
    ),
)

#: The barcode block, which reads backwards.
BARCODE_RULE = (
    f"Each round inserts its {BARCODE_LENGTH} bp barcode ahead of the ones already there, so a "
    "part joined at round r of n sits at slot n \u2212 r + 1 counting 5' to 3'. The block reads in the "
    "reverse of the order the rounds ran, which is what turns one read into the whole combination."
)

# ---------------------------------------------------------------- the entry vector

ENTRY = read_record(ENTRY_VECTOR)
ENTRY_BASES = ENTRY.sequence
ENTRY_LENGTH = len(ENTRY_BASES)

#: Every site the method's enzymes read in it, in top-strand order.
ENTRY_SITES: tuple[CutSite, ...] = find_sites(ENTRY, ("PmeI", "BsaI", "BsmBI", "SrfI"))

#: Named feature spans of the record, 0-based half-open.
ENTRY_FEATURES = {
    feature.name: (feature.segments[0].start, feature.segments[-1].end)
    for feature in ENTRY.features
}

#: The two windows the page draws, as (first base, last base), 0-based half-open.
ENTRY_WINDOW_5 = (308, 382)
ENTRY_WINDOW_3 = (789, 845)

# ---------------------------------------------------------------- sources

SOURCES = {
    "gga": (
        f"Pryor et al. 2020 PLoS One 15(9):e0238592 ({FIDELITY_LICENCE.split(',')[0]}) · "
        "Bilotti et al. 2022 NAR 50:4647 (CC BY 4.0) · Strzelecki et al. 2024 NAR 52:e95 · "
        "NEB #E1601/#E1602/#M1100 manuals, cited not redistributed · "
        f"REBASE {REBASE_VERSION}"
    ),
    "dmx": (
        "Qian et al. 2026 Nat. Commun. 17:9945 · Long et al. 2025 ACS Synth. Biol. 14:230 "
        "(LevSeq) · Addgene 247434 (DMX0001) · the three-primer scheme is unpublished, held as "
        "one diagram quoted with permission"
    ),
    "igga": (
        "Takacsi-Nagy et al. 2026 Cell 189:6024\u20136043.e10 (CC BY 4.0) · "
        "Lund et al. 2024 ACS Synth. Biol. 13:745 · Subramanian et al. 2018 Synth. Biol. 3:ysx008"
    ),
}


def sites_in(bases: str, names: tuple[str, ...]) -> tuple[CutSite, ...]:
    """Every site these enzymes read in a loose stretch of bases, such as one stuffer."""
    return find_sites(SequenceRecord(bases), names)


def entry_site(enzyme: str, which: int = 0) -> CutSite:
    """One of the entry vector's sites for an enzyme, counting from the 5' end of the record."""
    return tuple(one for one in ENTRY_SITES if one.enzyme.name == enzyme)[which]
