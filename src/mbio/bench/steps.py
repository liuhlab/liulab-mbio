"""The protocol steps any cloning pipeline reuses, each built from plain facts.

A pipeline runs these in its own order around its own steps, and passes its own notes where it
has something of its own to say; they follow the step's. Every sentence about the phenotype is
read off `mbio.bench.phenotype`. The smaller pieces every pipeline shapes the same way --
a verdict's badge, an overview card and a material row for an enzyme or a catalogued product --
are here too.
"""

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import KW_ONLY, dataclass, replace
from types import MappingProxyType

from mbio import checks as judged
from mbio.bench.amounts import (
    DNA_VOLUME_UL,
    Amount,
)
from mbio.bench.amounts import SOURCES as AMOUNT_SOURCES
from mbio.bench.gels import SOURCES as GEL_SOURCES
from mbio.bench.gels import agarose_percent, choose_ladder, resolution_note
from mbio.bench.materials import KIT_SOURCES, POLYMERASE_ON_ICE, kit_citation, material
from mbio.bench.materials import SOURCES as MATERIAL_SOURCES
from mbio.bench.pcr import SOURCES as PCR_SOURCES
from mbio.bench.pcr import (
    colony_pcr_program,
    colony_pcr_reaction,
    cycle_citation,
    pcr_program,
    pcr_reaction,
)
from mbio.bench.phenotype import Phenotype
from mbio.bench.plates import (
    PrimerPlates,
    compact,
    primer_plates,
    well_capacity,
    wells_of,
    working_well_ul,
)
from mbio.bench.validation import ColonyCheck, SangerRead
from mbio.enzymes import Enzyme
from mbio.primers.polymerase import ONETAQ, Polymerase
from mbio.protocol.model import (
    OVERVIEW_CHARS,
    Caution,
    Check,
    Citation,
    Expectation,
    Gel,
    Hole,
    Incubation,
    Item,
    Lane,
    Material,
    Note,
    Oligo,
    Protocol,
    Rule,
    Source,
    Step,
    Timer,
    Troubleshooting,
    number,
)
from mbio.sequence import SequenceRecord

#: The documents these shared steps and the materials they name are read from. A pipeline
#: building any of them merges this into its own `sources`, so the keys its rows cite resolve;
#: `citing` drops the ones that run never named. The polymerase protocol comes with it, because
#: the PCR step's own rows cite it.
SOURCES: Mapping[str, Source] = MappingProxyType(
    {
        **AMOUNT_SOURCES,
        **GEL_SOURCES,
        **MATERIAL_SOURCES,
        **KIT_SOURCES,
        "M0491": PCR_SOURCES["M0491"],
        "NEB-cloning": Source(
            "New England Biolabs, Troubleshooting Guide for Cloning",
            url="https://www.neb.com/en-us/tools-and-resources/troubleshooting-guides/troubleshooting-guide-for-cloning",
            date="2026-09-18",
            note="docs/research/restriction-ligation.md",
        ),
        "colony-pcr": Source(
            "New England Biolabs application note, Robust Colony PCR from Multiple E. coli "
            "Strains using OneTaq Quick-Load Master Mixes",
            edition="Y. Xu, 11/13",
            date="2026-09-12",
            note="docs/research/primer-design-and-pcr.md",
        ),
        "genewiz-sanger": Source(
            "Azenta/Genewiz, Sanger sequencing FAQ and technical notes",
            date="2026-09-12",
            note="docs/research/primer-design-and-pcr.md",
        ),
        "REBASE-DpnI": Source(
            "REBASE enzyme record for DpnI",
            url="http://rebase.neb.com/rebase/rebase.html",
            note="docs/research/golden-gate-assembly.md",
        ),
        "potapov-2018": Source(
            "Potapov, V. et al. (2018) Comprehensive profiling of four base overhang ligation "
            "fidelity by T4 DNA Ligase and application to DNA assembly. ACS Synth. Biol. 7, "
            "2665-2674",
            url="https://doi.org/10.1021/acssynbio.8b00333",
            note="docs/research/golden-gate-assembly.md",
        ),
    }
)

#: The DpnI digest that takes the plasmid template away. No supplier's table sets these, so they
#: are this package's choices; `docs/research/golden-gate-assembly.md` §3 justifies the digest
#: from REBASE's record of DpnI as methyl-directed.
DPNI_UNITS = 20
DPNI_CELSIUS = 37.0
DPNI_SECONDS = 3600

#: Dam methylates the adenine of this site, and DpnI cuts only where it has.
DAM_SITE = "GATC"

#: Transformation and plating, from the NEB #E1601 and #E1602 manuals (§5 of the same note):
#: microlitres, degrees Celsius and seconds.
CELLS_UL = 50.0
THAW_SECONDS = 600
ASSEMBLY_UL = 2.0
ICE_SECONDS = 1800
HEAT_SHOCK_CELSIUS = 42.0
HEAT_SHOCK_SECONDS = 30
RECOVER_SECONDS = 300
OUTGROWTH_UL = 950.0
OUTGROWTH_CELSIUS = 37.0
OUTGROWTH_SECONDS = 3600
PLATE_UL = 50.0
PLATE_DILUTION = 5

#: The indicator plate, from Potapov et al. 2018's recipe (§5): micrograms per millilitre of
#: X-gal and micromolar IPTG, and where the plate row cites it.
XGAL_UG_ML = 80
IPTG_UM = 200
PLATE_CITATION = Citation("potapov-2018", "methods")

#: The titles of the steps an oligo's row points at, written once so a row and its step cannot
#: drift. `pcr_title` gives the third.
COLONY_PCR_TITLE = "Screen colonies by PCR"
SEQUENCING_TITLE = "Confirm the clone by sequencing"


#: What quantifies a purified fragment, which every method that purifies one needs. The
#: measurement is named first and the instrument a bench says beside it.
QUANTIFY_EQUIPMENT = "Spectrophotometer (NanoDrop) or fluorometer (Qubit)"

#: The kit the sequencing step's miniprep takes. Which one is the user's call, so the row
#: names no product; it is here because three methods ask for the same miniprep.
MINIPREP_KIT = Material("Plasmid miniprep kit", note="for the clones that go to sequencing")

#: Where a plate of primers waits between runs.
PRIMER_PLATE_STORAGE = "-20 °C"

#: What a working plate may never do. It hangs on the item the plate is handed over as, so it
#: travels: the protocol pouring the plate and every protocol thawing one state the same rule,
#: and no edit to a step can drop it. Not on a material, since a materials table lists what a
#: protocol needs brought in; not on the plate, which stands on the page that lays it out.
WORKING_PLATE_SINGLE_USE = Rule(
    "forbids",
    "return to the freezer",
    "a thawed working plate is used once and discarded",
)

#: What the plates are made and split with.
PRIMER_PLATE_EQUIPMENT = (
    "Multichannel pipette",
    "Plate shaker",
    "Plate centrifuge",
)


@dataclass(frozen=True, slots=True)
class Transformation:
    """One supplier's heat-shock protocol, which no two of them state the same way.

    A method brings the numbers its own kit's manual gives; `NEB_TRANSFORMATION` is the one
    `transform_step` uses where a method names none.

    Parameters
    ----------
    cells_ul, reaction_ul
        Competent cells per tube, and how much of the reaction goes into them.
    source
        What the step calls that reaction, such as ``"the assembly"``.
    thaw_seconds, ice_seconds, heat_shock_celsius, heat_shock_seconds, recover_seconds
        Thawing the cells, and the shock itself. `thaw_seconds` is ``None`` where the kit's
        manual states no time, and the step then asks for a thaw without one.
    outgrowth_ul, outgrowth_celsius, outgrowth_seconds
        The medium and the recovery.
    plate_ul, dilution
        What is spread on one plate, and the dilution it is spread from.
    """

    _: KW_ONLY
    cells_ul: float
    reaction_ul: float
    source: str
    thaw_seconds: int | None
    ice_seconds: int
    heat_shock_celsius: float
    heat_shock_seconds: int
    recover_seconds: int
    outgrowth_ul: float
    outgrowth_celsius: float
    outgrowth_seconds: int
    plate_ul: float
    dilution: int


#: What `transform_step` asks for where a method names no protocol of its own: the constants
#: above, which are NEB's.
NEB_TRANSFORMATION = Transformation(
    cells_ul=CELLS_UL,
    reaction_ul=ASSEMBLY_UL,
    source="the assembly",
    thaw_seconds=THAW_SECONDS,
    ice_seconds=ICE_SECONDS,
    heat_shock_celsius=HEAT_SHOCK_CELSIUS,
    heat_shock_seconds=HEAT_SHOCK_SECONDS,
    recover_seconds=RECOVER_SECONDS,
    outgrowth_ul=OUTGROWTH_UL,
    outgrowth_celsius=OUTGROWTH_CELSIUS,
    outgrowth_seconds=OUTGROWTH_SECONDS,
    plate_ul=PLATE_UL,
    dilution=PLATE_DILUTION,
)


def dam_sites(record: SequenceRecord) -> int:
    """Count the sites in `record` that DpnI can cut once Dam has methylated them.

    A plasmid grown in a Dam-positive host carries them methylated and a PCR product does not,
    which is what lets DpnI take the template away and leave the amplicon.

    Examples
    --------
    >>> dam_sites(SequenceRecord("AAGATCAA"))
    1
    """
    haystack = record.sequence
    if record.topology == "circular":
        haystack += record.sequence[: len(DAM_SITE) - 1]
    return haystack.count(DAM_SITE)


def listed(items: Sequence[str]) -> str:
    """Join names the way a sentence does, with `and` before the last.

    Examples
    --------
    >>> listed(("GFP", "Linker", "Tag"))
    'GFP, Linker and Tag'
    """
    if len(items) < 3:
        return " and ".join(items)
    return f"{', '.join(items[:-1])} and {items[-1]}"


def spread(values: Iterable[float]) -> str:
    """Say one number, or the range a set of them covers, as a page prints either.

    Examples
    --------
    >>> spread((100.0, 100.0))
    '100'
    >>> spread((10.0, 200.75, 10.0))
    '10 to 201'
    """
    found = tuple(values)
    low, high = min(found), max(found)
    return number(low) if low == high else f"{number(low)} to {number(high)}"


def badges(checks: Sequence[judged.Check]) -> tuple[Check, ...]:
    """Return a plan's verdicts, one badge each, so a warning is seen and not read.

    A check no sourced threshold judges keeps its badge and shows no verdict on it, which is
    what stops it being read as a pass.
    """
    return tuple(Check(check.name, check.status, detail=check.detail) for check in checks)


def card(value: str, short: str) -> str:
    """Return the fact where an overview card holds it, and `short` where it does not.

    Examples
    --------
    >>> card("2 positions", "shorter")
    '2 positions'
    """
    return value if len(value) <= OVERVIEW_CHARS else short


def enzyme_material(enzyme: Enzyme, *, amount: str = "", note: str = "") -> Material:
    """Return one enzyme as a material, its own record carrying the supplier and catalogue number.

    `amount` is what one reaction takes of it, and `note` what it is there to cut.
    """
    return material(
        enzyme.commercial_name or enzyme.name,
        supplier=enzyme.supplier or "",
        catalog=enzyme.catalog_number or "",
        storage="-20 °C",
        amount=amount,
        note=note,
    )


#: A catalogue number at the end of a product name, such as ``"(M1100)"``. A letter and then a
#: digit, so a bracketed enzyme name is not read as one.
_CATALOG_RE = re.compile(r"^(?P<name>.*?)\s*\((?P<catalog>[A-Z]\d[\w./-]*)\)$")


def catalogued(
    name: str, *, supplier: str = "", storage: str = "", amount: str = "", note: str = ""
) -> Material:
    """Return one product as a material, taking the catalogue number out of a name carrying one.

    A name carrying none leaves the cell empty; nothing here invents one.

    Examples
    --------
    >>> catalogued("NEB 100 bp DNA Ladder (N3231)").catalog
    'N3231'
    >>> catalogued("Agarose and 1X TAE or TBE").catalog
    ''
    """
    found = _CATALOG_RE.match(name)
    if found is None:
        return material(name, supplier=supplier, storage=storage, amount=amount, note=note)
    return material(
        found["name"],
        supplier=supplier,
        catalog=found["catalog"],
        storage=storage,
        amount=amount,
        note=note,
    )


def plate_material(phenotype: Phenotype) -> Material:
    """Return the selection plates, poured as an indicator plate where the plate reads colour."""
    antibiotic = phenotype.antibiotic or "the vector's own antibiotic"
    amount = "one plate per transformation"
    if phenotype.blue_white:
        return Material(
            f"{phenotype.medium} agar plates with {antibiotic}, {XGAL_UG_ML} µg/mL X-gal "
            f"and {IPTG_UM} µM IPTG",
            amount=amount,
            citation=PLATE_CITATION,
        )
    return Material(f"{phenotype.medium} agar plates with {antibiotic}", amount=amount)


def pcr_title(name: str) -> str:
    """Return the title of the step that amplifies `name`, which its oligos name as their purpose."""
    return f"Amplify {name}"


def pcr_step(
    name: str,
    template: str,
    length_bp: int,
    *,
    polymerase: Polymerase,
    annealing_temperature: float,
    extension_seconds: int | None,
    cycles: int | None,
    cycles_citation: Citation | None,
    notes: Sequence[Note | str] = (),
) -> Step:
    """Return the step that makes one amplicon by PCR.

    Parameters
    ----------
    name
        What the amplicon is called, which titles the step, its reaction and its program.
    template
        What its template is called.
    length_bp
        The amplicon's length.
    polymerase, annealing_temperature, extension_seconds
        The PCR's, as the primer pair's report gives them.
    cycles
        How many cycles to run, as `mbio.bench.pcr.pcr_program` takes it: the
        polymerase's own `PcrProfile.cycles`, a count the method sources itself, or ``None``
        to leave it blank.
    cycles_citation
        Where `cycles` was read, which has no default either: `mbio.bench.pcr`'s
        `cycle_citation` for the profile's own count, the method's own for a count it chose.
    notes
        The caller's own.
    """
    return Step(
        pcr_title(name),
        key=f"pcr-{name}",
        instructions=(
            "Thaw the buffer, dNTPs and primers on ice, then vortex and spin them down.",
            f"Mix the master mix, dispense it into each tube, then add the {template} template.",
            f"Run the program below: {annealing_temperature:g} °C annealing and "
            f"{extension_seconds} s extension for a {length_bp} bp product.",
        ),
        # The cloning methods' polymerase material carries no catalogue number, so the step
        # states the caution that a material with one would hand it.
        cautions=(POLYMERASE_ON_ICE,),
        tables=(pcr_reaction(polymerase, title=f"{name} PCR"),),
        programs=(
            pcr_program(
                polymerase,
                annealing_temperature=annealing_temperature,
                amplicon_length=length_bp,
                cycles=cycles,
                cycles_citation=cycles_citation,
                title=f"{name} PCR",
            ),
        ),
        expected=(f"One band at {length_bp} bp.",),
        notes=tuple(notes),
        troubleshooting=(
            Troubleshooting(
                "No band",
                f"Drop the annealing temperature by 3 °C and check the {template} template is "
                "there.",
                citation=Citation("M0491", "annealing temperature"),
            ),
            Troubleshooting(
                "Several bands",
                "Raise the annealing temperature, or gel-purify the band of the right size.",
                citation=Citation("M0491", "annealing temperature"),
            ),
        ),
    )


def gel_step(amplicons: Sequence[tuple[str, int]]) -> Step:
    """Return the gel that checks every PCR before anything is spent on them.

    `amplicons` gives each amplicon's name and its length in base pairs, one lane each.
    """
    sizes = tuple(length_bp for _, length_bp in amplicons)
    percent = agarose_percent(sizes)
    return Step(
        "Check the PCRs on a gel",
        key="pcr-gel",
        instructions=(
            f"Use a {percent:g}% agarose gel.",
            "Load 5 µL of each reaction beside the ladder.",
            "Run until the dye front is two thirds down the gel.",
        ),
        gels=(
            Gel(
                choose_ladder(sizes),
                tuple(Lane(name, (length_bp,)) for name, length_bp in amplicons),
                title="PCR products",
            ),
        ),
        expected=tuple(f"{name}: one band at {length_bp} bp." for name, length_bp in amplicons),
        notes=(resolution_note(percent),),
        troubleshooting=(
            Troubleshooting(
                "A smear or an extra band",
                "Gel-purify the band of the right size; a wrong template in the assembly gives "
                "wrong clones.",
                citation=Citation("NEB-cloning", "colonies contain the wrong construct"),
            ),
        ),
    )


def dpni_step(
    pcrs: Sequence[str],
    templates: Sequence[tuple[str, int]],
    *,
    seconds: int = DPNI_SECONDS,
    inactivation: Incubation | None = None,
    notes: Sequence[Note | str] = (),
) -> Step:
    """Return the DpnI digest that takes the plasmid template away, so it cannot transform.

    Parameters
    ----------
    pcrs
        The PCRs to digest, by name.
    templates
        The plasmid each was amplified from, and the Dam sites it carries.
    seconds
        How long to digest. `DPNI_SECONDS` is this package's own choice; a method whose
        supplier prescribes the digest passes that supplier's time instead.
    inactivation
        The heat inactivation the supplier asks for after it, where one is prescribed.
    notes
        The caller's own, after the step's.
    """
    counted = ", ".join(f"{name} ({sites} Dam sites)" for name, sites in templates)
    kill = (
        ()
        if inactivation is None
        else (
            f"{inactivation.label} at {inactivation.temperature_c:g} °C for "
            f"{(inactivation.seconds or 0) // 60:g} minutes.",
        )
    )
    return Step(
        "Digest the plasmid template with DpnI",
        key="dpni-digest",
        instructions=(
            *(f"Add {DPNI_UNITS} units of DpnI to the {name} PCR and mix." for name in pcrs),
            f"Incubate at {DPNI_CELSIUS:g} °C for {seconds // 60} minutes.",
            *kill,
        ),
        timers=(
            Timer("DpnI digest", seconds),
            *(
                ()
                if inactivation is None or inactivation.seconds is None
                else (Timer(inactivation.label, inactivation.seconds),)
            ),
        ),
        expected=(
            "Nothing visible. The digest shows up later as fewer colonies carrying the "
            "template plasmid.",
        ),
        notes=(
            Note(
                f"DpnI cuts GATC only where Dam has methylated it, so it cuts {counted} and "
                "leaves the PCR product, which carries no methylation.",
                citation=Citation("REBASE-DpnI", "DpnI"),
            ),
            *notes,
        ),
        troubleshooting=(
            Troubleshooting(
                "Many colonies on the no-insert control",
                "The template survived: digest longer, or use more DpnI.",
                citation=Citation("NEB-cloning", "colonies contain the wrong construct"),
            ),
        ),
    )


def column(kit: Material) -> str:
    """Return what a step at the bench calls one column of this kit.

    A vendor calls the product a kit or a system; the bench calls one column by the rest of
    that name.

    Examples
    --------
    >>> from mbio.bench.materials import kit
    >>> column(kit("T1120"))
    'Monarch Spin DNA Gel Extraction column'
    >>> column(kit("Wizard SV Gel and PCR Clean-Up System"))
    'Wizard SV Gel and PCR Clean-Up column'
    """
    name = kit.name
    for ending in (" Kit", " System"):
        name = name.removesuffix(ending)
    return f"{name} column"


def cleanup_step(
    *,
    kit: Material,
    cautions: Sequence[Caution | str] = (),
    notes: Sequence[Note | str] = (),
    troubleshooting: Sequence[Troubleshooting] = (),
) -> Step:
    """Return the spin-column cleanup of every amplicon, carrying the caller's own words.

    `kit` is the product the run cleans up with, which the step names and the protocol's
    materials list it as; `mbio.bench.materials.kit` resolves what the caller was told. The
    recovery entry shows only for a kit whose own manual gives it, as ADR 0019 asks.
    """
    recovery = kit_citation(kit, "troubleshooting, low DNA yield")
    return Step(
        "Purify every amplicon",
        key="purify-amplicons",
        cautions=tuple(cautions),
        instructions=(
            f"Run each reaction over a {column(kit)} and elute in the smallest volume the "
            "kit allows.",
        ),
        expected=("Clean DNA, free of polymerase, primers and dNTPs.",),
        notes=tuple(notes),
        troubleshooting=(
            *(
                (
                    Troubleshooting(
                        "Low recovery",
                        "Elute in a larger volume and leave the buffer on the column longer.",
                        citation=recovery,
                    ),
                )
                if recovery
                else ()
            ),
            *troubleshooting,
        ),
    )


#: What the measuring step says when a DNA is too dilute for the reaction after it, and so what
#: that reaction's calculators fire.
TOO_DILUTE = Troubleshooting(
    "Too dilute to fit in the reaction", "Concentrate the amplicon, or scale the reaction up."
)


def quantify_step(amounts: Sequence[Amount]) -> Step:
    """Return the step that measures what the next reaction is about to take.

    The reaction's table takes each concentration measured here, built with
    `reaction_table(..., measured=True)`, and fires `TOO_DILUTE` where one does not fit.
    """
    wanted = tuple(
        f"{amount.name}: {number(amount.pmol)} pmol is {amount.nanograms:g} ng, so "
        f"{amount.nanograms / DNA_VOLUME_UL:.0f} ng/µL or more fits in {DNA_VOLUME_UL:g} µL."
        for amount in amounts
    )
    return Step(
        "Measure every concentration",
        key="quantify",
        instructions=(
            "Measure each purified amplicon by A260 (NanoDrop) or with a fluorometer (Qubit).",
            "Enter each concentration in the next table's Stock column.",
        ),
        expected=wanted,
        troubleshooting=(TOO_DILUTE,),
    )


def transform_step(
    host: str,
    phenotype: Phenotype,
    *,
    inserts: Sequence[str],
    colonies: str,
    protocol: Transformation = NEB_TRANSFORMATION,
    title: str = "Transform and plate",
    key: str = "transform",
    expected: Sequence[Expectation | str] = (),
    notes: Sequence[Note | str] = (),
    troubleshooting: Sequence[Troubleshooting] = (),
) -> Step:
    """Return the transformation and plating, with the colour the plate should show.

    Parameters
    ----------
    host
        The competent strain.
    phenotype
        What the product says about itself.
    inserts
        What the inserts are called, for a product that annotates no coding sequence among them.
    colonies
        How many colonies to expect, as a sentence: a count belongs to the pipeline's reaction.
    protocol
        The volumes and times to run it by, which are the kit manufacturer's.
    title
        The step's, for a method that transforms more than once and has to tell them apart.
    key
        The step's handle, which such a method also gives each of its transformations.
    expected, notes, troubleshooting
        The caller's own, after the step's.
    """
    results: list[Expectation | str] = [colonies]
    if phenotype.blue_white and phenotype.reporter is not None:
        results.append(
            f"Correct clones are white and empty vector is blue: the insertion interrupts "
            f"{phenotype.reporter.name}, which is then not there to complete the host's own."
        )
    results.extend(expected)
    said: list[Note | str] = [
        f"The plate reads colour only with an alpha-complementing host, such as {host}. "
        "A host that cannot complement gives white colonies whatever the clone carries."
        if phenotype.blue_white
        else "Colour does not report this insertion; screen every colony by PCR.",
    ]
    if not phenotype.expressed:
        said.append(_expression_note(phenotype, inserts))
    said.extend(notes)
    return Step(
        title,
        key=key,
        instructions=(
            f"Thaw {protocol.cells_ul:g} µL of {host} on ice"
            + (
                "."
                if protocol.thaw_seconds is None
                else f" for {protocol.thaw_seconds // 60} minutes."
            ),
            f"Add {protocol.reaction_ul:g} µL of {protocol.source} and flick the tube four or "
            "five times.",
            f"Hold on ice for {protocol.ice_seconds // 60} minutes.",
            f"Heat shock at {protocol.heat_shock_celsius:g} °C for "
            f"{protocol.heat_shock_seconds} seconds.",
            f"Return to ice for {protocol.recover_seconds // 60} minutes.",
            f"Add {protocol.outgrowth_ul:g} µL of outgrowth medium and shake at "
            f"{protocol.outgrowth_celsius:g} °C for {protocol.outgrowth_seconds // 60} minutes "
            "at 250 rpm.",
            f"Spread {protocol.plate_ul:g} µL of a 1:{protocol.dilution} dilution on a warmed "
            "plate and grow overnight at 37 °C.",
        ),
        cautions=("Competent cells die if they warm up; keep them on ice until the shock.",),
        timers=(
            *(() if protocol.thaw_seconds is None else (Timer("Thaw", protocol.thaw_seconds),)),
            Timer("On ice", protocol.ice_seconds),
            Timer("Heat shock", protocol.heat_shock_seconds),
            Timer("Back on ice", protocol.recover_seconds),
            Timer("Outgrowth", protocol.outgrowth_seconds),
        ),
        expected=tuple(results),
        notes=tuple(said),
        troubleshooting=(
            Troubleshooting(
                "No colonies",
                "Check the antibiotic and the cells' efficiency, and plate the rest of the "
                "outgrowth.",
                citation=Citation("NEB-cloning", "few or no transformants"),
            ),
            Troubleshooting(
                "A lawn",
                "Plate a smaller volume or a greater dilution next time.",
            ),
            *troubleshooting,
        ),
    )


def colony_pcr_step(
    check: ColonyCheck,
    *,
    junctions: int,
    notes: Sequence[Note | str] = (),
    troubleshooting: Sequence[Troubleshooting] = (),
) -> Step:
    """Return the colony PCR screen, saying which band means what.

    Parameters
    ----------
    check
        The colony PCR, its expected clones included.
    junctions
        How many junctions it reads.
    notes, troubleshooting
        The caller's own, after the step's. How many colonies read correct is one of them: it
        is the method's own measurement and not this builder's.
    """
    sizes = tuple(bp for clone in check.clones for bp in clone.bands_bp)
    crossings = "the flanking pair crosses them all"
    # The flanking pair comes first, so any primer past it is a junction primer.
    if len(check.primers) > 2:
        crossings += ", and each junction primer stops inside its own insert"
    expected = [
        f"Each of the {junctions} junctions is read: {crossings}.",
        *(
            f"{clone.name}: {', '.join(f'{bp} bp' for bp in clone.bands_bp) or 'no band'}."
            for clone in check.clones
        ),
    ]
    if check.reversed_clones:
        expected.append(
            "A reversed insert is told from a correct one, because the two vector primers sit at "
            "different distances from their own junctions."
            if check.tells_orientation
            else "These primers cannot tell a reversed insert from a correct one."
        )
    return Step(
        COLONY_PCR_TITLE,
        key="colony-pcr",
        instructions=(
            "Touch a well-separated colony with a sterile toothpick and stir it into the "
            "tube until the liquid clouds.",
            "Streak the same toothpick onto a numbered plate, so the clone survives the PCR.",
            f"Run the program below and load 5 µL on a {check.agarose_percent:g}% gel.",
        ),
        tables=(colony_pcr_reaction(),),
        programs=(
            colony_pcr_program(
                annealing_temperature=check.annealing_temperature,
                amplicon_length=max(sizes),
                cycles=ONETAQ.pcr.cycles,
                cycles_citation=cycle_citation(ONETAQ),
            ),
        ),
        gels=(check.gel,),
        expected=tuple(expected),
        notes=(
            "The long first step at 94 °C lyses the cells; there is no purified template.",
            *notes,
        ),
        troubleshooting=(
            Troubleshooting(
                "No band in any lane",
                "The colony was too much material: touch a smaller one, or dilute it.",
                citation=Citation("colony-pcr", "template"),
            ),
            *troubleshooting,
        ),
    )


def sequencing_step(
    reads: Sequence[SangerRead],
    *,
    junctions: Sequence[str],
    inserts: Sequence[str],
    product: str,
    instructions: Sequence[str] = (),
    notes: Sequence[Note | str] = (),
) -> Step:
    """Return the sequencing that confirms the junctions, which is the only thing that settles it.

    Parameters
    ----------
    reads
        The sequencing primers and the reads they have to give.
    junctions
        The bases each junction spells.
    inserts
        What the inserts are called.
    product
        The file name the plan writes its product under, which each read is checked against.
    instructions
        The caller's own, after the step's, such as what its provider asks to be sent.
    notes
        The caller's own, after the step's, such as how often its method misjoins a junction.
    """
    lengths = tuple(
        f"{read.primer.name} anneals {read.distance_bp} bp from its own junction and has to "
        f"read {read.read_bp} bp to cover the far one."
        for read in reads
    )
    return Step(
        SEQUENCING_TITLE,
        key="sequencing",
        instructions=(
            "Miniprep two or three colonies that read as correct.",
            "Send each miniprep with both sequencing primers.",
            *instructions,
            f"Check each read against {product}; keep a clone only when every junction and "
            "insert reads true.",
        ),
        expected=(
            *lengths,
            f"The junctions read as {listed(junctions)}, and the parts match {listed(inserts)}.",
        ),
        notes=(
            "Only a read across the junctions confirms the assembly, whatever the screen said.",
            "A provider whose read is shorter than the lengths above needs a further primer "
            "inside the inserts.",
            *notes,
        ),
        troubleshooting=(
            Troubleshooting(
                "The read starts too close to the junction",
                "Move the primer further out; the first bases after a primer are unreadable.",
                citation=Citation("genewiz-sanger", "sequencing primer design"),
            ),
        ),
    )


def library_prep(*, where: str) -> Hole:
    """Return the hole standing where a sequencing library prep would be.

    A method states the amplicon a read must cover, and which prep turns that amplicon into a
    sequenceable library follows from the sequencer the lab owns. No method sees that machine,
    so the prep stays open as a `lab` hole rather than naming a vendor kit or primer tail.

    ``docs/adr/0045-the-method-states-what-a-read-must-carry-and-the-instrument-is-the-labs.md``

    Raises
    ------
    ValueError
        If `where` is empty or whitespace.

    Examples
    --------
    >>> library_prep(where="the pooled amplicons").id
    'SEQ1'
    """
    if not where.strip():
        raise ValueError("where must name which read waits on a library prep")
    return Hole(
        "SEQ1",
        "no library prep is named: the amplicon is stated, and what makes it sequenceable "
        "follows from the machine that reads it",
        "lab",
        where=where,
        filled_by="the sequencer the lab owns, and the prep that machine's own workflow takes",
    )


def held_by_well(
    made: PrimerPlates,
    *,
    stock_um: float,
    working_um: float,
    draws: Mapping[str, float],
) -> dict[str, float]:
    """Return what each seated well of a working plate is made up to, keyed by its well.

    A well is sized by what the run takes out of it, so the primer every reaction of a batch
    draws on holds many times the one a single reaction draws on. `working_well_ul` is the
    arithmetic; this is where the plate's own seating says which draw belongs to which well.

    Raises
    ------
    ValueError
        If the concentrations are not positive, a working plate dilutes nothing, or a seated
        primer has no draw.

    Examples
    --------
    >>> made = primer_plates(["IDX1", "IDX2"], wells=96)
    >>> held_by_well(made, stock_um=100, working_um=10, draws={"IDX1": 182.5, "IDX2": 2.5})
    {'A1': 200.75, 'A2': 10.0}
    """
    for label, value in (
        ("the stock concentration", stock_um),
        ("the working concentration", working_um),
    ):
        if value <= 0:
            raise ValueError(f"primer plates: {label} is {number(value)}, which is not positive")
    if working_um >= stock_um:
        raise ValueError(
            f"a working plate at {number(working_um)} µM dilutes nothing from a stock plate at "
            f"{number(stock_um)} µM"
        )
    stock = made.stock
    seated = {
        one.well: stock.seating[one.well] for one in wells_of(stock, count=len(stock.seating))
    }
    missing = [name for name in seated.values() if name not in draws]
    if missing:
        raise ValueError(
            f"primer plates: nothing draws on {listed(missing)}, and a well is made up to what "
            "the run takes out of it"
        )
    return {
        well: working_well_ul(draws[name], dilution=stock_um / working_um)
        for well, name in seated.items()
    }


def primer_plate_steps(
    made: PrimerPlates,
    *,
    nanomoles: float,
    stock_um: float,
    working_um: float,
    draws: Mapping[str, float],
    diluent: str = "nuclease-free water",
) -> tuple[Step, ...]:
    """Return the steps that turn an order of dried primers into a stock plate and its copies.

    Parameters
    ----------
    made
        The plates, and where each primer sits in them.
    nanomoles
        What the vendor delivers in one well, which sets the volume it is resuspended in.
    stock_um, working_um
        What the stock plate and each working plate hold, µM.
    draws
        What the run takes out of each primer's working well, µL, one entry per primer seated.
        `held_by_well` turns it into what the well is made up to.
    diluent
        What the primers are resuspended and diluted in.

    Raises
    ------
    ValueError
        If an amount is not positive, a working plate dilutes nothing, or a seated primer has
        no draw.

    Examples
    --------
    >>> made = primer_plates(["IDX1"], wells=96)
    >>> steps = primer_plate_steps(made, nanomoles=25, stock_um=100, working_um=1,
    ...                            draws={"IDX1": 2.5})
    >>> [step.title for step in steps][:2]
    ['Order the primers', 'Resuspend the primers to 100 µM']
    """
    if nanomoles <= 0:
        raise ValueError(
            f"primer plates: the delivered amount is {number(nanomoles)}, which is not positive"
        )
    held = held_by_well(made, stock_um=stock_um, working_um=working_um, draws=draws)
    stock, working = made.stock, made.working
    count = len(stock.seating)
    resuspend_ul = nanomoles * 1000.0 / stock_um
    carries = tuple(round(one * working_um / stock_um, 2) for one in held.values())
    top_ups = tuple(
        round(one - carry, 2) for one, carry in zip(held.values(), carries, strict=True)
    )
    sources = wells_of(stock, count=count)
    plural = "" if len(working) == 1 else "s"
    alike = len(set(held.values())) == 1
    filling = (
        (
            f"Add {number(top_ups[0])} µL of {diluent} to the first {count} wells of each "
            f"working plate.",
            f"Move {number(carries[0])} µL from each well of {stock.name} into the same well "
            f"of every working plate.",
        )
        if alike
        else (
            f"Add {diluent} to the first {count} wells of each working plate, "
            f"{spread(top_ups)} µL as each well's label on the map below gives it.",
            f"Move {spread(carries)} µL from each well of {stock.name} into the same well of "
            f"every working plate, as the table below gives it.",
        )
    )
    return (
        Step(
            "Order the primers",
            key="order-primers",
            instructions=(
                f"Order every primer on the oligo sheet at the top of this page as one dried "
                f"{stock.wells}-well plate.",
            ),
            expected=(f"A sealed {stock.wells}-well plate holding {count} dried primers.",),
        ),
        Step(
            f"Resuspend the primers to {number(stock_um)} µM",
            key="resuspend-primers",
            instructions=(
                f"Add {number(resuspend_ul)} µL of {diluent} to each of the {count} wells.",
                "Seal the plate, shake it until every pellet is in solution, and spin it down.",
            ),
            cautions=("Spin the plate down before taking the seal off.",),
            expected=(f"Every well holds {number(resuspend_ul)} µL at {number(stock_um)} µM.",),
        ),
        Step(
            "Seat the stock plate",
            key="seat-stock-plate",
            instructions=(
                f"Check the supplier's plate map against the {stock.name} map below, well by well.",
                f"Write {stock.name} and the date on the plate skirt.",
            ),
            expected=(f"Every well of {stock.name} holds the primer the map below names.",),
        ),
        Step(
            f"Split {len(working)} working plate{plural} at {number(working_um)} µM",
            key="split-working-plates",
            instructions=(*filling, "Seal each plate, shake it, and spin it down."),
            transfers=tuple(
                compact(sources, one, carries, title=f"Stock into {one.name}") for one in working
            ),
            expected=(
                f"Each working plate holds {spread(held.values())} µL at {number(working_um)} µM "
                f"in {count} wells.",
            ),
            # The step that pours the wells is where a reader meets the volume, so it is where
            # the plate's own working volume is held open.
            holes=(well_capacity(max(held.values()), wells=stock.wells),),
        ),
        Step(
            "Label the plates and store them",
            key="store-plates",
            instructions=(
                f"Label {listed((stock.name, *(one.name for one in working)))} with the date.",
                f"Store every plate at {PRIMER_PLATE_STORAGE}.",
                "Thaw one working plate for a run, and throw it away once the run is set up.",
            ),
            expected=(
                f"{1 + len(working)} labelled plates at {PRIMER_PLATE_STORAGE}, "
                f"{len(working)} of them ready to run from.",
            ),
        ),
    )


def primer_plate_protocol(
    oligos: Sequence[Oligo],
    *,
    wells: int,
    copies: int,
    nanomoles: float,
    stock_um: float,
    working_um: float,
    draws: Mapping[str, float],
    diluent: str = "nuclease-free water",
    title: str = "Primer plates",
    order_sheet: str = "",
    stock_name: str = "primer stock plate",
    working_name: str = "primer working plate",
) -> Protocol:
    """Return the whole protocol that lays a run's routine primers out as plates.

    The primers are ordered once and seated once, so a later protocol names a plate and a well
    rather than a primer. It produces one item per plate: the stock plate, and one working plate
    per copy, which is thawed for one run and thrown away.

    Parameters
    ----------
    oligos
        The primers to order, in the order they are seated. Their names are what the plates seat.
    wells
        The format every plate comes in.
    copies
        How many working plates to split, one run each.
    nanomoles, stock_um, working_um, draws, diluent
        As `primer_plate_steps` takes them.
    title
        The page heading, for a run laying out more than one set of primers.
    order_sheet
        The file these primers are ordered from, as a path from the page, where the caller
        writes one.
    stock_name, working_name
        What the plates are called, which is what a later protocol names.

    Raises
    ------
    ValueError
        As `mbio.bench.plates.primer_plates` and `primer_plate_steps` raise it.

    Examples
    --------
    >>> order = [Oligo("IDX1", "ACGTACGTACGTACGTACGT")]
    >>> one = primer_plate_protocol(
    ...     order, wells=96, copies=2, nanomoles=25, stock_um=100, working_um=1,
    ...     draws={"IDX1": 2.5},
    ... )
    >>> [item.name for item in one.produces]
    ['primer stock plate', 'primer working plate 1', 'primer working plate 2']
    """
    made = primer_plates(
        [oligo.name for oligo in oligos],
        wells=wells,
        copies=copies,
        stock=stock_name,
        working=working_name,
    )
    steps = primer_plate_steps(
        made,
        nanomoles=nanomoles,
        stock_um=stock_um,
        working_um=working_um,
        draws=draws,
        diluent=diluent,
    )
    held = held_by_well(made, stock_um=stock_um, working_um=working_um, draws=draws)
    count = len(oligos)
    plural = "" if copies == 1 else "s"
    per_well = f"{spread(held.values())} µL per well"
    # A well's own volume is drawn on the map only where the wells differ; where they are all
    # alike the plate's note already says what every one of them holds.
    labels = (
        {}
        if len(set(held.values())) == 1
        else {well: f"{number(one)} µL" for well, one in held.items()}
    )
    diluent_ul = count * nanomoles * 1000.0 / stock_um + copies * sum(
        one - one * working_um / stock_um for one in held.values()
    )
    return Protocol(
        title,
        summary=(
            f"Order {count} primers as one {wells}-well plate, resuspend them to "
            f"{number(stock_um)} µM, and split {copies} working plate{plural} at "
            f"{number(working_um)} µM, one of them thawed for each run that needs these primers."
        ),
        overview={
            "Primers": f"{count} in a {wells}-well plate",
            "Stock plate": f"{number(stock_um)} µM",
            "Working plates": f"{copies} at {number(working_um)} µM",
            "Storage": PRIMER_PLATE_STORAGE,
        },
        produces=(
            Item(
                made.stock.name,
                f"{count} primers seated in a {wells}-well plate",
                spec=(f"{number(stock_um)} µM",),
                storage=PRIMER_PLATE_STORAGE,
            ),
            *(
                Item(
                    one.name,
                    f"a copy of {made.stock.name}, used for one run",
                    spec=(f"{number(working_um)} µM", per_well),
                    storage=PRIMER_PLATE_STORAGE,
                    rules=(WORKING_PLATE_SINGLE_USE,),
                )
                for one in made.working
            ),
        ),
        materials=(
            Material(diluent, amount=f"{number(diluent_ul)} µL in all"),
            Material(f"Empty {wells}-well plate", amount=f"{copies} for the working plates"),
            Material("Adhesive plate seals", amount=f"{1 + copies} seals"),
        ),
        oligos=tuple(oligos),
        order_sheet=order_sheet,
        equipment=PRIMER_PLATE_EQUIPMENT,
        plates=(
            made.stock,
            *(
                replace(
                    one,
                    labels=labels,
                    note=f"{number(working_um)} µM, {per_well}, {PRIMER_PLATE_STORAGE}",
                )
                for one in made.working
            ),
        ),
        steps=steps,
    )


def phenotype_sentences(phenotype: Phenotype, inserts: Sequence[str]) -> tuple[str, ...]:
    """Return what the product's own features say about the insert and about the plate.

    `inserts` names the inserts for a product that annotates no coding sequence among them.
    """
    coding = _coding_name(phenotype, inserts)
    lines: list[str] = []
    if phenotype.promoter is not None:
        way = (
            f"reads on the same strand as {phenotype.promoter.name}, "
            f"{phenotype.gap_bp} bp downstream of it"
            if phenotype.driven
            else (
                f"reads on the opposite strand from {phenotype.promoter.name}, "
                f"{phenotype.gap_bp} bp away, so that promoter does not transcribe it"
            )
        )
        lines.append(f"{coding} {way}.")
    site = "is a" if phenotype.ribosome_binding_site else "is no"
    lines.append(
        f"There {site} ribosome binding site annotated ahead of {coding}, so the clone "
        f"{'may make' if phenotype.expressed else 'is not expected to make'} its protein."
    )
    if phenotype.blue_white and phenotype.reporter is not None:
        lines.append(
            f"The insertion interrupts {phenotype.reporter.name}, so correct clones are white "
            "and empty vector is blue on X-gal and IPTG."
        )
    return tuple(lines)


def _expression_note(phenotype: Phenotype, inserts: Sequence[str]) -> str:
    """One sentence on whether the clone should make the insert's protein."""
    reasons = []
    if phenotype.promoter is not None and not phenotype.driven:
        reasons.append(f"it reads on the opposite strand from {phenotype.promoter.name}")
    if not phenotype.ribosome_binding_site:
        reasons.append("no ribosome binding site is annotated ahead of it")
    because = " and ".join(reasons) if reasons else "the product annotates nothing to drive it"
    return f"The clone is not expected to make {_coding_name(phenotype, inserts)}: {because}."


def _coding_name(phenotype: Phenotype, inserts: Sequence[str]) -> str:
    """Name the coding sequence the insert carries, or the inserts where none is annotated."""
    return phenotype.coding.name if phenotype.coding is not None else listed(inserts)
