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

from mbio.bench.goldengate import (
    ACTIVATOR_UM,
    assembly_program,
    enzyme_component,
    golden_gate_temperature,
    kit_citation,
)
from mbio.bench.pools import OligoLayout
from mbio.enzymes import Enzyme, enzymes
from mbio.io import read_record
from mbio.overhangs import LigationMatrix, ligation_matrix, ligation_source
from mbio.sequence import SequenceRecord
from mbio.sites import CutSite, find_sites
from synbio.dmx.kit import CHAIN
from synbio.dmx.method import ROUTE_INDEX_PCR, ROUTE_LIGATION, Route
from synbio.igga.bench import (
    DIGEST_CELSIUS,
    DIGEST_SECONDS,
    GROWTH_CELSIUS,
    LIGASE,
    LIGASE_BUFFER,
    LIGATION_SECONDS,
    MOLAR_RATIO,
    OUTGROWTH_SECONDS,
    SPRI_AFTER_DIGEST,
    SPRI_AFTER_LIGATION,
    SPRI_BEADS,
    TRANSFORMATION_NG,
)
from synbio.igga.method import IGGA, INTERFACE_OVERHANGS
from synbio.igga.project import BARCODE_LENGTH
from synbio.igga.protocols.creation import pool_cycles
from synbio.igga.vector import cargo_candidates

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
#: keeps these private, so they are copied here, and `tests/scripts/test_cheatsheet_facts.py`
#: fails when a copy drifts.
MASTER_MIX_VOLUMES = ((15.0, 5.0), (30.0, 10.0))
KIT_VOLUME_UL = 20.0
KIT_BUFFER_UL = 2.0

#: The activator duplex NEB supplies with PaqCI, µL a reaction by fragment-count tier. Copied
#: the same way and for the same reason as the volumes above. It is not optional: the enzyme is
#: a tetramer, so a dose row printing the units alone sets up a reaction that will not cut.
ACTIVATOR_UL = (0.5, 0.5, 1.25)

#: Which enzymes take one. Spelled here so a second enzyme gaining an activator shows up as a
#: missing row rather than as silence.
NEEDS_ACTIVATOR = ("PaqCI",)


def activator_dose(name: str) -> str:
    """Say what activator one reaction takes, or nothing where the enzyme needs none."""
    if name not in NEEDS_ACTIVATOR:
        return ""
    volumes = " / ".join(f"{one:g}" for one in ACTIVATOR_UL)
    return f"+ {volumes} µL of {ACTIVATOR_UM:g} µM activator"


#: What `assembly_program` returns with the #M1100 master mix, by fragment count, the vector
#: counted. Each cycle alternates the digest temperature with 16 °C.
GG_CYCLING = (
    ("2 fragments, one insert, at 37 °C", "a single 15 min hold — 60 min for a library"),
    ("2 fragments at 42 °C", "15 cycles of 60 s — 30 for a library"),
    ("3 to 6", "30 cycles of 60 s"),
    ("7 to 13", "30 cycles of 5 min"),
    ("14 and up", "60 cycles of 5 min"),
)


def gg_cycle() -> tuple[str, str, float]:
    """Return what one cycle alternates, read off a cycling program the package builds.

    Returns the two steps' own labels and the temperature the second holds. A reader arriving at
    this page believes Golden Gate is one hold at one temperature, which is the first row of
    `GG_CYCLING` and no other.
    """
    first, second = assembly_program(ENZYMES["BsmBI"], fragments=2).stages[0].incubations
    return first.label.lower(), second.label.lower(), second.temperature_c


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
UNUSED_NOTE = "No role here \u2014 listed so nobody reaches for it thinking it is untried."

#: The enzymes `synbio.igga.vector.cargo_candidates` searches for the working vector's own cargo
#: enzyme, which runs the transfer after the last round. None has a role inside a round, so each
#: would otherwise read as untried on this table.
CARGO_CANDIDATES: tuple[str, ...] = cargo_candidates()

#: What that table says instead, for one of them.
CANDIDATE_NOTE = (
    "<b>No role in a round.</b> The final transfer's cargo enzyme is searched among these, so a "
    "build may pick it for you."
)

#: Which of the two ligases a reaction takes. NEB #M0318's product page says T7 does not join a
#: blunt end under the conditions these reactions run in, and `docs/research/bench-numbers.md`
#: quotes it. The iGGA sheet and `synbio.igga.bench.LIGASE` tell the same thing the same way.
WHICH_LIGASE = (
    (
        "T4 ligase",
        "the default for every reaction here, and what the kit and the master mix above "
        "already hold.",
    ),
    (
        "T7 ligase",
        "only where blunt ends must not join. T7 joins none, which is what keeps the blunt "
        "fragments an iGGA round discards from re-ligating. NEB #M0318.",
    ),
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
)

#: What no matrix captures.
CAVEATS = (
    (
        "Buffer is a condition, not a detail",
        "every matrix here was read in one buffer. Another buffer gives other numbers.",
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

#: The cycles Twist publishes for a pool of this length, banded by the length itself. It is
#: PCR1's count and PCR1's only: PCR2 amplifies PCR1's product, which no source covers.
POOL_CYCLES = pool_cycles(OLIGO.length)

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


def _address_space(route: Route) -> str:
    """How many wells a route addresses: the wells on a plate, the plates, and the total."""
    wells = " \u00d7 ".join(str(one) for one in route.well_axes) + " wells"
    comma = "," if len(route.well_axes) > 1 else ""
    return f"{wells}{comma} \u00d7 {route.plate_axis} plates = {route.capacity:,}"


def _warn_band(route: Route) -> str:
    """Say the band a well warns in, or that the route has none."""
    if route.tolerable_reads is None:
        return "no warn band"
    return f"warns {route.tolerable_reads} to {route.wanted_reads}"


#: The two marking routes: how a well is marked, how much address space that reaches, and how
#: deeply it has to be read. The depths and the address space are `synbio.dmx.method`'s own; the
#: wording of how a well is marked and what it costs is this page's, from
#: `docs/research/dmx-readback.md`. The cost column says what each route is known to cost and
#: not which is cheaper: `docs/research/route-choice.md` searched both papers and found no
#: comparison between them.
ROUTES = (
    (
        "Barcode ligation",
        "1536-well plate, 4 barcodes ligated by BsaI in lysate",
        _address_space(ROUTE_LIGATION),
        f"called above {ROUTE_LIGATION.wanted_reads} reads",
        _warn_band(ROUTE_LIGATION),
        "fixed cost, paid once whatever the library's size",
    ),
    (
        "Index PCR",
        "96-well index plate, one barcoded primer pair amplifies the well",
        _address_space(ROUTE_INDEX_PCR),
        f"called above {ROUTE_INDEX_PCR.wanted_reads} reads",
        _warn_band(ROUTE_INDEX_PCR),
        f"one thermocycled reaction a well, on the "
        f"{ROUTE_INDEX_PCR.well_axes[0] + ROUTE_INDEX_PCR.plate_axis} primers a plate set "
        "already holds. Nobody has priced it",
    ),
)

# ---------------------------------------------------------------- iGGA

#: Every enzyme a synthesised block is domesticated against, in the order `synbio.igga.parts`
#: holds a block clear of them: the method's three roles, then what it reserves. A build adds
#: its working vector's own cargo enzyme to the list and never replaces it, which is why the
#: sheet names the list and then says a build lengthens it.
DOMESTICATED: tuple[str, ...] = (
    IGGA.internal.name,
    IGGA.external.name,
    *(one.name for one in IGGA.blunt),
    *(one.name for one in IGGA.reserved_enzymes),
)

#: What each step of one round runs at, read off `synbio.igga.bench` and the programs
#: `synbio.igga.protocols.assembly` gives those steps. No number below is typed.
LIGATION_HOLD = f"room temperature, {LIGATION_SECONDS // 60} min"
OUTGROWTH = (
    f"{GROWTH_CELSIUS:.0f} °C, {OUTGROWTH_SECONDS[0] // 3600} to {OUTGROWTH_SECONDS[1] // 3600} h"
)
RATIO = f"{MOLAR_RATIO:g}:1 by moles"
LIGASE_IN = f"{LIGASE} in {LIGASE_BUFFER}"
ELECTROPORATION_NG = f"at most {TRANSFORMATION_NG:g} ng"

#: Each clean-up's bead ratio, which differ: twice the volume after the digests, once after the
#: ligation. Both elute in water.
SPRI_DIGEST = f"{SPRI_AFTER_DIGEST:g} volumes of {SPRI_BEADS}"
SPRI_LIGATION = f"{SPRI_AFTER_LIGATION:g} volume of {SPRI_BEADS}"


def staged_digest(added: str) -> str:
    """How long a two-enzyme digest runs, as `bench.digest_program` stages it.

    The second enzyme goes in after the first hour, so a row says two hours and not one.
    """
    hours = DIGEST_SECONDS // 3600
    plural = "" if hours == 1 else "s"
    return (
        f"{DIGEST_CELSIUS:.0f} \u00b0C, {hours} hour{plural}, then {hours} more with {added} added"
    )


#: Why five enzymes and not three: a round carries no toxin, so the blunt pair is the
#: selection. The transfer after the last round has the working vector's own ccdB instead.
#: Each entry names the tube its enzyme acts in, there being no tube the round shares.
NO_COUNTERSELECTION = (
    (
        "Donor backbone",
        "PmeI",
        f"{DIGEST_CELSIUS:.0f} \u00b0C",
        "the release digest",
        f"cut either side of the part. The fragments are blunt, so they cannot take an "
        f"{IGGA.entry_overhang} or {IGGA.scar_overhang} end, and T7 ligase joins no blunt end, "
        "so they cannot even re-ligate to each other. A PmeI junction that did re-form spells "
        "GTTTAAAC and is cut again.",
    ),
    (
        "Excised stuffer core",
        "SrfI",
        f"{DIGEST_CELSIUS:.0f} \u00b0C",
        "the opening digest",
        f"cuts the {len(IGGA.internal_stuffer_core)} bp core, and re-cuts any core that re-forms, "
        "so it cannot drop back into the destination.",
    ),
    (
        "Destination that never opened",
        "nothing",
        "\u2014",
        "",
        "it transforms and grows. The no-donor control plate measures it, and its colonies come "
        "off the round's count.",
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

#: How far either side of the outermost site a drawn window reaches: four bases, one overhang's
#: width, so no mark lands on the edge of the row.
ENTRY_MARGIN = 4


def entry_window(*sites: CutSite) -> tuple[int, int]:
    """Return the span the page draws around these sites, 0-based half-open, with a margin.

    Counting an offset by hand is what this module exists to stop, and a window is an offset. So
    a window is read off the sites it has to hold, and moves with them when a record is rebuilt.
    """
    spans = [(one.start, one.start + len(one.enzyme.site)) for one in sites]
    return min(lo for lo, _ in spans) - ENTRY_MARGIN, max(hi for _, hi in spans) + ENTRY_MARGIN


# ---------------------------------------------------------------- sources

SOURCES = {
    "gga": (
        f"Pryor et al. 2020 PLoS One 15(9):e0238592 ({FIDELITY_LICENCE.split(',')[0]}) · "
        "Strzelecki et al. 2024 NAR 52:e95 · "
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
