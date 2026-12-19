"""The steps that read a plate of wells back, the route's own marking in the middle.

The picking and the calling are shared, and between them sits the step that marks a well:
barcode ligation in lysate on one route, index PCR on the other. The numbers these steps print
are `synbio.dmx.method`'s, so a page and the plates it pours cannot disagree.

No step here draws a figure: reading a well neither cuts nor joins anything, so no step has a
change to light up.
"""

from collections import Counter
from collections.abc import Sequence

from mbio.bench.readback import clean_colony_chance
from mbio.checks import counted
from mbio.protocol.model import (
    Citation,
    Note,
    Plate,
    Step,
    Timer,
    Transfer,
    Troubleshooting,
    sectioned,
)
from synbio.dmx.kit import GROUPS
from synbio.dmx.method import (
    BARCODE_ASSIGNMENTS_FILE,
    BARCODE_NG,
    BARCODE_WATER_UL,
    BIOASSAY_COLONIES,
    COMPRESSED_WELLS,
    CULTURE_UL,
    INDEX_EXTENSION_SECONDS,
    INDEX_MARKS,
    INDEX_MIX_UL,
    INDEX_OVERAGE,
    INDEX_PCR_UL,
    INDEX_PLATEAU_CYCLES,
    INDEX_PRIMER_UL,
    INDEX_TOUCHDOWN_C,
    INDEX_TOUCHDOWN_CYCLES,
    INDEX_TOUCHDOWN_STEP_C,
    INDEX_WELLS,
    INVERT_SECONDS,
    LYSATE_UL,
    LYSIS_C,
    LYSIS_SECONDS,
    MASTERMIX_UL,
    PICKED_WELLS,
    PICKER,
    POOL_COLUMNS,
    ROUTE_INDEX_PCR,
    ROUTE_LIGATION,
    SAMPLE_UL,
    SEAL_CATALOG,
    WELL_UL,
    Design,
    Validation,
    barcode_ligation_program,
    barcode_master_mix,
    index_pcr_program,
    index_pcr_reaction,
    plates_pooled,
    readback_pcr_program,
    readback_reactions,
    sampling,
    selected_on,
)


def chances(designs: Sequence[Design]) -> tuple[str, ...]:
    """Return one line a fragment count: how many designs it covers, and each one's chance.

    Grouped rather than listed, because every design of one fragment count carries the same
    chance and a library has more designs than a page has room for.

    Examples
    --------
    >>> chances((Design("a", 2), Design("b", 2), Design("c", 8)))
    ('2 fragments: 2 designs, 100.0% of picks clean', '8 fragments: 1 design, 66.7% of picks clean')
    """
    found = Counter(one.fragments for one in designs)
    return tuple(
        f"{counted(pieces, 'fragment')}: {counted(number, 'design')}, "
        f"{clean_colony_chance(pieces):.1%} of picks clean"
        for pieces, number in sorted(found.items())
    )


def pooled_plates(one: Validation) -> tuple[Plate, ...]:
    """Return the plates this read pools for sequencing: the marked ones, not the picked ones.

    Examples
    --------
    >>> from synbio.dmx.method import validation
    >>> one = validation(ROUTE_LIGATION, (Design("a", 4),), 0)
    >>> len(pooled_plates(one))
    1
    """
    return one.compressed if one.route is ROUTE_LIGATION else one.index


def validation_steps(one: Validation) -> tuple[Step, ...]:
    """Return the steps that read these designs back, the route's own in the middle.

    The picking is shared and the calling is shared; between them sits the route's own marking.
    Each step carries the section it belongs under, so every caller labels them alike.

    Examples
    --------
    >>> from synbio.dmx.method import validation
    >>> one = validation(ROUTE_INDEX_PCR, (Design("a", 4),), 0)
    >>> for step in validation_steps(one):
    ...     print(step.title)
    Array 1 design and grow
    Pick 4 colonies of each design
    Sample the picked plates into index plates
    Amplify each well with its own pair
    Pool and sequence
    Call every well
    """
    route = _ligation_steps(one) if one.route is ROUTE_LIGATION else _index_pcr_steps(one)
    return (
        *sectioned("Array and pick", _array_step(one), _pick_step(one)),
        *sectioned("Mark every well", *route),
        *sectioned("Call the wells", _call_step(one)),
    )


def _array_step(one: Validation) -> Step:
    """Spot every design the floor reads back, which is where the read-back set is chosen."""
    floor = (
        "every design, which a floor of zero does"
        if one.floor == 0
        else f"every design in {counted(one.floor, 'fragment')} or more"
    )
    return Step(
        f"Array {counted(len(one.designs), 'design')} and grow",
        key="array-designs",
        instructions=(
            "Spot each design from its archive plate as its own spot on a 25 cm BioAssay plate.",
            f"Grow overnight at 37 °C on {selected_on(one.selection)}.",
        ),
        expected=(
            f"One spot a design, at about {BIOASSAY_COLONIES:,} colonies a plate, which is the "
            "density picking wants.",
        ),
        notes=(
            f"This run reads back {floor}: {counted(len(one.designs), 'design')}. The rest "
            "stay polyclonal and are never read one design at a time.",
            "The archive is untouched: this reads a copy of it.",
        ),
        troubleshooting=(
            Troubleshooting(
                "A spot grows nothing",
                "Replate from another aliquot of the archive before re-synthesising the design.",
            ),
        ),
    )


def _pick_step(one: Validation) -> Step:
    """Pick the colonies, a quarter of a plate at a time, and print what each pick is worth."""
    sizes = ", ".join(f"{len(plate.labels)}" for plate in one.picked)
    assignments = (
        (
            f"Use {BARCODE_ASSIGNMENTS_FILE} as the pick list. Pick the colony for each "
            "design into its live_plate and live_well.",
        )
        if one.route is ROUTE_LIGATION
        else ()
    )
    return Step(
        f"Pick {one.colonies} colonies of each design",
        key="pick-colonies",
        instructions=(
            *assignments,
            f"Pick {one.colonies} colonies a design into {CULTURE_UL:g} µL low-salt LB with "
            f"{selected_on(one.selection)}, with the {PICKER}.",
            f"Fill one quarter of each {PICKED_WELLS}-well plate before starting the next.",
            "Seal the culture plate with a Breathe-Easier membrane and grow overnight at 37 °C "
            "with shaking at 1,000 rpm."
            if one.route is ROUTE_LIGATION
            else "Grow overnight at 37 °C.",
        ),
        expected=(
            f"{one.wells} wells over {counted(len(one.picked), 'plate')}: {sizes} picked.",
            "Every colony of one design sits on one plate.",
        ),
        notes=(
            Note(
                f"{one.colonies} colonies a design is the only count measured: four gave a clean "
                "copy of 343 of 458 genes.",
                citation=Citation("lund-2024", "colonies screened per gene"),
            ),
            *chances(one.designs),
            "A quarter at a time is what makes a part-filled plate give full plates downstream, "
            "and what keeps a mark off a plate that is mostly empty.",
        ),
        troubleshooting=(
            Troubleshooting(
                "A design in many fragments gives no clean colony",
                "The chances above say which designs that is likeliest for. Pick more colonies "
                "of those designs before the plates are poured, not after.",
            ),
        ),
    )


def _ligation_steps(one: Validation) -> tuple[Step, ...]:
    """Compress into 1536, lyse every well, barcode in the lysate, then pool and sequence."""
    moves = one.compressions
    return (
        Step(
            f"Compress the picked plates into {counted(len(one.compressed), 'barcoding plate')}",
            key="compress-plates",
            instructions=(
                f"Invert the picked plates for {INVERT_SECONDS // 60} minutes so the cells gather "
                "at the meniscus.",
                f"Move {LYSATE_UL:g} µL of each well into the {COMPRESSED_WELLS}-well plate.",
            ),
            timers=(Timer("Plates inverted", INVERT_SECONDS),),
            transfers=moves,
            expected=(f"{one.wells} wells of culture, {plates_pooled(one)}.",),
        ),
        Step(
            "Seal the plate and lyse every well",
            key="lyse-wells",
            instructions=(
                f"Seal the plate with aluminium foil ({SEAL_CATALOG}), then vacuum-seal it in "
                "a bag.",
                f"Hold the bagged plate in a {LYSIS_C:g} °C water bath for "
                f"{LYSIS_SECONDS // 60} minutes.",
                "Let the plate come back to room temperature, then take it out of the bag and "
                "peel the foil off.",
            ),
            timers=(Timer("Lysis", LYSIS_SECONDS),),
            expected=(
                f"Lysate in all {one.wells} wells, each well's volume unchanged and the foil "
                "unbroken.",
            ),
            notes=(
                Note(
                    "The published figure shows a shorter, cooler lysis than the protocol text "
                    "this page follows: 20 minutes in its caption and 95 °C in its icon.",
                    citation=Citation("Qian SI", "Day 4.1"),
                ),
                "The bag is what keeps the bath out of the wells, and the foil what keeps the "
                "wells apart.",
            ),
        ),
        Step(
            "Barcode each well in lysate",
            key="barcode-wells",
            instructions=(
                f"Use {BARCODE_ASSIGNMENTS_FILE} for both loading and demultiplexing.",
                f"Add {BARCODE_NG:g} ng of each of the {GROUPS} listed plasmids to its well. "
                "Divide the mass in ng by each measured stock concentration in ng/µL to get µL.",
                f"Subtract the four barcode volumes from {BARCODE_WATER_UL:g} µL to get "
                "the water volume. Concentrate the stocks if the total exceeds that volume.",
                f"Add {MASTERMIX_UL:g} µL of master mix to each {LYSATE_UL:g} µL lysate well "
                f"with its barcode and water additions for {WELL_UL:g} µL total.",
                "Seal the plate with fresh foil and incubate as shown below.",
            ),
            tables=(barcode_master_mix(one),),
            programs=(barcode_ligation_program(),),
            expected=(
                "One barcoded construct a well, carrying four barcodes chained head to tail.",
            ),
            notes=(
                Note(
                    "The supplement's 0.40 µL buffer plus both enzyme stocks totals 0.56 µL "
                    "before water. Using the notebook's 0.35 µL buffer totals 0.51 µL. "
                    "This recipe uses that sum for the mix.",
                    citation=Citation("Qian SI", "Day 4.1"),
                ),
                Note(
                    "The combined barcode and water volume follows the Echo notebook.",
                    citation=Citation("DMX notebook", "Barcode and master mix transfers"),
                ),
            ),
        ),
        Step(
            "Pool and sequence",
            key="pool-and-sequence",
            instructions=(
                "Invert each barcoding plate over its own reservoir and spin at 200 × g.",
                f"Clean up each pool across {counted(POOL_COLUMNS, 'Zyppy miniprep column')} "
                "and elute in 20 µL.",
                "Amplify each cleaned pool in three separate PCRs using the pairs below.",
                "Separate each product on a 1% agarose gel and extract each band with Zymoclean. "
                "Elute in 9 µL.",
                "Combine the three purified amplicons and quantify with Qubit dsDNA HS.",
                "Prepare 200 fmol of pooled amplicons with ONT Ligation Sequencing Kit V14 "
                "(SQK-LSK114) following the kit protocol, then load the MinION R10.4.1 flow cell (FLO-MIN114).",
            ),
            tables=readback_reactions(one),
            programs=(readback_pcr_program(),),
            expected=(f"Reads for {one.wells} wells, each identifiable by its four barcodes.",),
            notes=(
                Note(
                    "Each PCR amplifies a different junction. All three products retain the "
                    "insert and its four barcodes. DMX0 and DMX7 identify internal sites. "
                    "Order the six primers on the sheet for these PCRs. "
                    "Set read length filters from the amplicon sizes.",
                    citation=Citation("Qian SI", "Day 4.1 and 4.2, Table 4"),
                ),
                f"This read pools {counted(len(one.compressed), 'plate')}. The plate mark "
                f"can tell {counted(one.route.plate_axis, 'plate')} apart.",
            ),
        ),
    )


def _index_pcr_steps(one: Validation) -> tuple[Step, ...]:
    """Sample a quarter at a time into index plates, amplify on the pair each well's address names."""
    at = 0
    moves: list[Transfer] = []
    for plate in one.picked:
        many = -(-len(plate.labels) // INDEX_WELLS)
        moves += sampling(plate, one.index[at : at + many])
        at += many
    return (
        Step(
            "Sample the picked plates into index plates",
            key="sample-into-index-plates",
            instructions=(
                f"Move {SAMPLE_UL:g} µL of each well into its {INDEX_WELLS}-well plate, one "
                "quarter of the picked plate a pass.",
            ),
            transfers=tuple(moves),
            expected=(f"{counted(len(one.index), 'index plate')}, {one.wells} reactions in all.",),
            notes=(
                "One well in four lines up under a head built for the smaller format, so a "
                "quarter moves in one pass.",
            ),
        ),
        Step(
            "Amplify each well with its own pair",
            key="index-pcr",
            instructions=(
                f"Add {INDEX_MIX_UL:g} µL of the master mix below to each well, which already "
                f"holds its {SAMPLE_UL:g} µL of culture.",
                f"Add {INDEX_PRIMER_UL:g} µL of the pair its address names from "
                f"{one.index_plate or 'the prepared primer plate'}, for {INDEX_PCR_UL:g} µL "
                "a well.",
                "Seal the plate, spin it down, and run the program below.",
            ),
            tables=(index_pcr_reaction(one.wells),),
            programs=(index_pcr_program(),),
            expected=(
                "One barcoded amplicon a well. A well's own place in the plate names its "
                "forward mark — the first well the first mark — and every well of one plate "
                "takes that plate's own reverse mark.",
                "One band a well, the design plus about 100 bp: the two marks, and the stretch "
                "between the primer sites and the reading frame.",
            ),
            notes=(
                f"{INDEX_WELLS} forward marks and {INDEX_WELLS} reverse reach "
                f"{ROUTE_INDEX_PCR.capacity:,} wells, so the pairs already held cover far more than this "
                "run needs.",
                "The primer plate is built once as lab stock and a run calls for it; this "
                "protocol does not build one.",
                f"The first {INDEX_TOUCHDOWN_CYCLES} cycles touch down from "
                f"{INDEX_TOUCHDOWN_C[0]:g} to {INDEX_TOUCHDOWN_C[1]:g} °C, "
                f"{INDEX_TOUCHDOWN_STEP_C:g} °C a cycle, and {INDEX_PLATEAU_CYCLES} more run at "
                f"{INDEX_TOUCHDOWN_C[0]:g} °C.",
                f"Extension is {INDEX_EXTENSION_SECONDS // 60} minutes, what the authors ran for "
                "a gene below 1 kb. The published rule is at least one minute a kilobase, so a "
                "longer design wants it raised.",
                f"The mix is made {1 + INDEX_OVERAGE:g} times what the wells take, which is what "
                "LevSeq's own per-plate table spells out. Nothing says what the surplus is for.",
            ),
            troubleshooting=(
                Troubleshooting(
                    "A plate reads back far fewer wells than the others",
                    "LevSeq traces that to the amplification, not the sequencing: on a run of "
                    "ten plates three returned under 60% of their variants. Check each pool on "
                    "a gel before the library prep.",
                ),
            ),
            holes=() if one.index_plate else (INDEX_MARKS,),
        ),
        _sequencing_step(
            one, instructions=("Pool each index plate on its own and clean the pool up.",)
        ),
    )


def _sequencing_step(
    one: Validation, *, instructions: tuple[str, ...], notes: tuple[str, ...] = ()
) -> Step:
    """Pool the marked wells and sequence them, which both routes end their own stretch on.

    The route's own pooling and its reasons come in; what the pooled plates carry is counted
    here, so the page says what this read pools rather than what a read might.
    """
    pooled = pooled_plates(one)
    return Step(
        "Pool and sequence",
        key="pool-and-sequence",
        instructions=(*instructions, "Sequence the pool."),
        expected=(
            f"Reads for {one.wells} wells, every well told from the rest by the marks it carries.",
        ),
        notes=(
            *notes,
            f"This read pools {counted(len(pooled), 'plate')}. One axis of the address is the "
            f"plate, so the marks tell {counted(one.route.plate_axis, 'plate')} apart on one "
            "flow cell.",
        ),
    )


def _call_step(one: Validation) -> Step:
    """Demultiplex, judge each well on depth and then identity, and compact out what failed."""
    tolerated = (
        "."
        if one.route.tolerable_reads is None
        else f"; the {one.route.name} route tolerates {one.route.tolerable_reads} reads and "
        "warns between the two."
    )
    return Step(
        "Call every well",
        key="call-wells",
        instructions=(
            (
                f"Demultiplex with {BARCODE_ASSIGNMENTS_FILE} and the sequences of your barcode kit."
                if one.route is ROUTE_LIGATION
                else "Demultiplex the reads by address, checking each address rather than trusting a file."
            ),
            "Call a consensus a well, then compare it with that well's design base for base.",
            (
                "For downstream work, take the first passing original live well in the "
                "assignment sheet for each design."
                if one.route is ROUTE_LIGATION
                else "Reformat, compacting out the wells that failed."
            ),
        ),
        expected=(
            f"A well read more than {one.route.wanted_reads} times is called{tolerated}",
            "A pass matches across the whole designed region: both entry overhangs, the "
            "fragment, the stuffer and the barcode.",
        ),
        notes=(
            (
                "A shallow well carries no verdict, so wait for another read before selecting it."
                if one.route is ROUTE_LIGATION
                else "A well read too thinly carries no verdict and is not a failure, so reformatting "
                "does not compact it out."
            ),
            "More than one consensus is mixed, and mixed fails.",
            "A design with no passing well is picked again from the same archive spot before "
            "anyone re-synthesises it.",
        ),
        troubleshooting=(
            Troubleshooting(
                "A well's call is the right protein and the wrong barcode",
                "It fails. A barcode that no longer names its member cannot be put right by the "
                "linkage read later.",
            ),
        ),
    )
