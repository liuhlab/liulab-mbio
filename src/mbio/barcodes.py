"""Design the barcodes of one part list, and check a set someone already holds.

A barcode names one part, so a set has to hold three things at once: no two barcodes of one part
list may read as one another, none may spell a site a cloning enzyme reads, and none may put a
stop in any frame a construct reads it in — more than one molecule can carry one barcode, each
reading it in a frame of its own. Distance is checked **within a part list**, which is where two
barcodes are told apart and what the published set holds.

The composition dials are the other half, and `docs/research/barcode-design.md` is the evidence
for each: a GC band is convention that no measurement supports at this length, while a
homopolymer cap covers the indel a read is likeliest to carry. Candidates are drawn in a seeded
random order rather than walked in order, which is what keeps a set from opening on a run of one
base, and the seed is a parameter, so one request returns one set.
"""

import random
from collections import Counter
from collections.abc import Callable, Iterable, Mapping
from dataclasses import KW_ONLY, dataclass
from itertools import combinations, groupby
from typing import Literal

from mbio.checks import counted
from mbio.codons import amino_acid
from mbio.enzymes import Enzyme, get_enzyme
from mbio.sequence import SequenceRecord
from mbio.sites import EnzymeLike, find_sites

#: How the distance between two barcodes is counted. Hamming counts the positions two barcodes of
#: one length differ in, and cannot see an insertion or a deletion. Sequence-Levenshtein (Buschmann
#: & Bystrykh 2013) counts substitutions, insertions and deletions, and charges nothing for the
#: bases a read gains or loses past the barcode's end, which is what a lost base does to a read.
type Metric = Literal["hamming", "sequence-levenshtein"]

#: The fewest mismatches, or edits, two barcodes of one part list stand apart. Measured on the
#: published set in `docs/research/barcode-design.md`.
MIN_DISTANCE = 3

#: The metric a distance is counted in when the caller names none. Indel-aware, because the
#: dominant error of the long reads a barcode block is read with is an indel, which a Hamming rule
#: cannot see at any distance. `docs/research/barcode-design.md` measures what it costs.
METRIC: Metric = "sequence-levenshtein"

#: The longest run of one base a barcode may carry, and the one composition dial on by default:
#: a homopolymer indel is the dominant error of the long reads a barcode block is read with, and
#: a run is where one lands. `docs/research/barcode-design.md` weighs both. The number itself is
#: a judgement and not a measurement — one base longer would reject nothing that has been
#: published and is equally defensible.
MAX_HOMOPOLYMER = 5

#: No GC band, because no measurement supports one at this length: every band in the barcode
#: literature descends from a single uncited sentence, and the one study that imposed a band and
#: then measured its consequences found GC was not what separated its probes.
#: `docs/research/barcode-design.md` traces both, and the vendors document no band at all.
GC_BAND: tuple[float, float] | None = None

#: The seed a design draws with when the caller names none.
SEED = 0

#: The bases a barcode is spelled from, and the order an index spells them in.
BASES = "ACGT"

#: How many candidates in a row may be rejected before a design gives up on the space.
_TRIES = 4096


class SpaceExhaustedError(ValueError):
    """No further barcode could be found under the rules asked for.

    A `ValueError`, so a caller catching that catches this. The message says how many were
    found and which rule rejected the most candidates.
    """


@dataclass(frozen=True, slots=True)
class BarcodeRules:
    """What every barcode of one part list holds to, checked as it is read.

    Parameters
    ----------
    length
        How many bases name one part.
    scar
        The cloning scar joining one barcode to the next, ``""`` where a barcode stands alone.
        A barcode is read with the scar on either side of it, so a forbidden site, a stop or a
        homopolymer run spanning that junction is found rather than missed.
    flank
        What the barcode is joined to in the molecule it is read in, 5' side then 3' side, where
        that is not a barcode block: an index primer's annealing region, an adapter, a constant
        region. ``""`` on a side leaves that end free. ``None``, the default, is the block
        layout, and reads the scar on both sides. A site or a run reaching across a flank's
        junction is found exactly as one reaching across a scar's is. It is the other layout, so
        it is given with no `scar`, and nothing reads codons through it, so `phase` is ``None``.
    phase
        The reading frames a barcode is read in, each how many bases of its first codon were
        read before it, 0, 1 or 2: one frame, or several where more than one construct
        translates the barcode. ``None`` where none does, which takes away the stop-codon rule
        and the whole-codon rule together. One frame or several, it is held as the frames in
        ascending order, so read it back through `frames`.
    forbidden
        Enzymes whose recognition sites no barcode may spell, on either strand. Each an
        `Enzyme` or a name `mbio.enzymes.get_enzyme` answers to.
    distance
        The fewest mismatches, or edits, two barcodes of one part list may stand apart.
    max_homopolymer
        The longest run of one base a barcode may carry, scar included, or ``None`` for no cap.
    gc_band
        The share of G and C a barcode must hold, low and high inclusive, each 0 to 1. ``None``
        is no band at all, which is the default.
    metric
        How `distance` is counted: ``"hamming"`` in mismatches, or ``"sequence-levenshtein"`` in
        substitutions, insertions and deletions.

    Raises
    ------
    ValueError
        Naming what cannot be designed under: a length or a distance that is not positive, a
        scar or a flank that is not definite bases, a flank given with a cloning scar, no frame
        at all, a phase outside 0 to 2, a barcode and scar that are not a whole number of codons
        together, a GC band outside 0 to 1, or a metric that is neither.
    KeyError
        If a forbidden enzyme is not one the package ships.
    """

    length: int
    _: KW_ONLY
    scar: str = ""
    flank: tuple[str, str] | None = None
    phase: int | Iterable[int] | None = 0
    forbidden: Iterable[EnzymeLike] = ()
    distance: int = MIN_DISTANCE
    max_homopolymer: int | None = MAX_HOMOPOLYMER
    gc_band: tuple[float, float] | None = GC_BAND
    metric: Metric = METRIC

    def __post_init__(self) -> None:
        """Normalise the scar and the flank, then refuse rules no set could be designed under."""
        object.__setattr__(self, "scar", self.scar.upper())
        if self.flank is not None:
            before, after = self.flank
            object.__setattr__(self, "flank", (before.upper(), after.upper()))
        object.__setattr__(self, "forbidden", tuple(self.forbidden))
        if self.phase is not None:
            given = (self.phase,) if isinstance(self.phase, int) else tuple(self.phase)
            object.__setattr__(self, "phase", tuple(sorted(set(given))))
        if self.length <= 0:
            raise ValueError(f"a barcode needs a positive length, got {self.length}")
        if self.distance < 1:
            raise ValueError(f"two barcodes stand at least one apart, got {self.distance}")
        if self.metric not in _COUNTING:
            named = " or ".join(repr(one) for one in _COUNTING)
            raise ValueError(f"a metric is {named}, got {self.metric!r}")
        if bad := sorted(set(self.scar) - set(BASES)):
            raise ValueError(
                f"a cloning scar needs definite bases, and {''.join(bad)} is not one of ACGT"
            )
        if self.flank is not None:
            if self.scar:
                raise ValueError(
                    f"a barcode is joined to a cloning scar or to a flank, not to both, and "
                    f"{self.scar!r} and {self.flank!r} were both given"
                )
            if bad := sorted(set("".join(self.flank)) - set(BASES)):
                raise ValueError(
                    f"a flank needs definite bases, and {''.join(bad)} is not one of ACGT"
                )
            if self.phase is not None:
                read = ", ".join(str(one) for one in self.frames)
                raise ValueError(
                    f"a flank carries no reading frame, so a barcode joined to one is read in "
                    f"none; got phase {read}, and None is what a flank takes"
                )
        if self.max_homopolymer is not None and self.max_homopolymer < 1:
            raise ValueError(
                f"a homopolymer cap is at least one base, got {self.max_homopolymer}; "
                "pass None for no cap"
            )
        if self.gc_band is not None:
            low, high = self.gc_band
            if not 0 <= low <= high <= 1:
                raise ValueError(
                    f"a GC band runs low to high inside 0 to 1, got {low} to {high}; "
                    "pass None for no band"
                )
        self._check_frame()
        _resolve(self.forbidden)

    @property
    def enzymes(self) -> tuple[Enzyme, ...]:
        """The forbidden enzymes, each read into a record."""
        return _resolve(self.forbidden)

    @property
    def flanks(self) -> tuple[str, str]:
        """What the barcode is read joined to, 5' side then 3' side.

        The `flank` as given, or the cloning scar on both sides, which is the block layout. One
        pair, so a check reads what the molecule holds without asking which was named.
        """
        return self.flank if self.flank is not None else (self.scar, self.scar)

    @property
    def frames(self) -> tuple[int, ...]:
        """Every frame a barcode is read in, lowest phase first, empty where none reads it."""
        if self.phase is None:
            return ()
        return (self.phase,) if isinstance(self.phase, int) else tuple(self.phase)

    def _check_frame(self) -> None:
        """Refuse a barcode no construct could read as codons."""
        if self.phase is None:
            return
        if not self.frames:
            raise ValueError(
                "a barcode is read in at least one frame; pass None where the construct does "
                "not translate the barcode"
            )
        for phase in self.frames:
            if phase not in (0, 1, 2):
                raise ValueError(
                    f"a phase is 0, 1 or 2 bases into a codon, got {phase}; pass None where "
                    "the construct does not translate the barcode"
                )
        unit = self.length + len(self.scar)
        if unit % 3:
            raise ValueError(
                f"a barcode of {self.length} bases and a cloning scar of {len(self.scar)} make "
                f"{unit}, which is not a whole number of codons"
            )
        if (deepest := max(self.frames)) > len(self.scar):
            raise ValueError(
                f"a phase of {deepest} puts {deepest} base(s) before the barcode in its "
                f"first codon, and the {len(self.scar)}-base cloning scar does not hold them"
            )


def design_barcodes(count: int, rules: BarcodeRules, *, seed: int = SEED) -> tuple[str, ...]:
    """Design `count` barcodes for one part list, holding every rule of `rules`.

    Candidates are drawn from the whole space in a seeded random order and kept when they pass,
    so one seed returns one set. Walking the space in order instead opens the set on a run of
    one base and leaves it poor in G and C, which no filter here repairs — the reason the draw
    is shuffled is measured in `docs/research/barcode-design.md`.

    Parameters
    ----------
    count
        How many barcodes the part list needs.
    rules
        What each barcode, and each pair of them, must hold to.
    seed
        The seed the draw is made with.

    Returns
    -------
    tuple of str
        The barcodes, 5' to 3', in the order they were accepted.

    Raises
    ------
    SpaceExhaustedError
        If no further barcode can be found, naming which rule rejected the most candidates.
    ValueError
        If `count` is negative.
    KeyError
        If a forbidden enzyme is not one the package ships.

    Examples
    --------
    >>> design_barcodes(3, BarcodeRules(6))
    ('TACCAT', 'GACAGC', 'TTGATA')
    >>> design_barcodes(3, BarcodeRules(6)) == design_barcodes(3, BarcodeRules(6))
    True
    """
    if count < 0:
        raise ValueError(f"a part list needs no fewer than no barcodes, got {count}")
    enzymes = rules.enzymes
    space = 4**rules.length
    generator = random.Random(seed)
    chosen: list[str] = []
    drawn: set[int] = set()
    rejected: Counter[str] = Counter()
    misses = 0
    while len(chosen) < count:
        if len(drawn) == space or misses >= _TRIES:
            raise SpaceExhaustedError(_exhausted(count, chosen, rejected, rules, drawn, space))
        index = generator.randrange(space)
        if index in drawn:
            continue
        drawn.add(index)
        barcode = _spell(index, rules.length)
        broken = _problem(barcode, rules, enzymes)
        if broken is None and (near := _nearest(barcode, chosen, rules)) is not None:
            broken = near
        if broken is None:
            chosen.append(barcode)
            misses = 0
        else:
            rejected[broken[0]] += 1
            misses += 1
    return tuple(chosen)


def check_barcodes(barcodes: Iterable[str], rules: BarcodeRules) -> tuple[str, ...]:
    """Return one message per rule these barcodes break, empty where the set holds.

    Each barcode is judged on its own and each pair on its distance, so a set from anywhere —
    a published one, or one a user wrote by hand — is read by the rules a design works to.

    Examples
    --------
    >>> check_barcodes(["TACCAT", "GACAGC"], BarcodeRules(6))
    ()
    >>> check_barcodes(["AAAAAA", "AAAAAC"], BarcodeRules(6))[0]
    'AAAAAA carries a run of 6 A, over the cap of 5'
    """
    held = tuple(barcode.upper() for barcode in barcodes)
    enzymes = rules.enzymes
    problems = [
        f"{barcode} {broken[1]}"
        for barcode in held
        if (broken := _problem(barcode, rules, enzymes)) is not None
    ]
    counting = _COUNTING[rules.metric]
    problems.extend(
        f"{one} and {other} {_apart(apart, rules)}"
        for one, other in combinations(held, 2)
        if (counting.across_lengths or len(one) == len(other))
        and (apart := counting.measure(one, other)) < rules.distance
    )
    return tuple(problems)


def separation(barcodes: Iterable[str], *, metric: Metric = METRIC) -> int:
    """Return the fewest units any two of these barcodes stand apart: how far apart the set is.

    The unit is the metric's — mismatches for ``"hamming"``, edits for
    ``"sequence-levenshtein"`` — and the answer is the number a distance rule is read against.
    `check_barcodes` says which pair it is and which rule that breaks.

    Raises
    ------
    ValueError
        If fewer than two barcodes are given, which have no pair to measure, or if `metric` is
        neither. `"hamming"` also refuses two barcodes of different lengths.

    Examples
    --------
    >>> separation(["ACGTT", "ACGAA", "TTTTT"])
    2
    """
    if metric not in _COUNTING:
        named = " or ".join(repr(one) for one in _COUNTING)
        raise ValueError(f"a metric is {named}, got {metric!r}")
    held = [barcode.upper() for barcode in barcodes]
    if len(held) < 2:
        raise ValueError(f"a set stands apart from two barcodes up, and {len(held)} were given")
    measure = _COUNTING[metric].measure
    return min(measure(one, other) for one, other in combinations(held, 2))


def deletion_ambiguity(barcodes: Iterable[str]) -> float:
    """Return the share of one-base deletions that leave a read another barcode could leave too.

    Every base of every barcode is dropped in turn, and the shortened read counted as ambiguous
    where dropping a base of another barcode leaves the same read. That is what a Hamming rule
    cannot see at any distance, so it is the cost of choosing one, measured on the set in hand.

    Examples
    --------
    >>> deletion_ambiguity(["ACGTT", "CGTTG"])
    0.2
    """
    shortened = [
        [barcode[:at] + barcode[at + 1 :] for at in range(len(barcode))]
        for barcode in (one.upper() for one in barcodes)
    ]
    # How many barcodes leave each read, counting a barcode once however many of its bases leave
    # that read: two deletions inside one run are one read, and it is other barcodes that make it
    # ambiguous.
    leaves = Counter(read for reads in shortened for read in set(reads))
    every = [read for reads in shortened for read in reads]
    if not every:
        return 0.0
    return sum(leaves[read] > 1 for read in every) / len(every)


def _problem(
    barcode: str, rules: BarcodeRules, enzymes: tuple[Enzyme, ...]
) -> tuple[str, str] | None:
    """Which rule this one barcode breaks, as a key and a phrase, or ``None`` where it holds.

    The first rule broken is the one reported, cheapest and most telling first, so that a
    refusal names a filter rejecting everything rather than the distance rule that follows it.
    """
    if len(barcode) != rules.length:
        return "length", f"is {len(barcode)} bases, not the {rules.length} asked for"
    if bad := sorted(set(barcode) - set(BASES)):
        return "bases", f"holds {''.join(bad)}, which is not one of ACGT"
    if (run := _homopolymer(barcode, rules)) is not None:
        return run
    if rules.gc_band is not None:
        low, high = rules.gc_band
        share = sum(base in "GC" for base in barcode) / len(barcode)
        if not low <= share <= high:
            return (
                "gc",
                f"is {share:.0%} GC, outside the band {low:.0%} to {high:.0%}",
            )
    for phase, codon in _codons(barcode, rules):
        if amino_acid(codon) == "*":
            return (
                "stop",
                f"spells {codon}, a stop, at phase {phase}",
            )
    if enzymes and (site := _site(barcode, rules, enzymes)) is not None:
        return site
    return None


def _homopolymer(barcode: str, rules: BarcodeRules) -> tuple[str, str] | None:
    """Whether a run of one base through this barcode is over the cap, what it is joined to too.

    A barcode is read joined to something on each side, so a run can grow across either
    junction, and the run that matters is the longest one that molecule carries at or through
    this barcode. A run inside a flank alone is the flank's and belongs to no barcode.
    """
    if rules.max_homopolymer is None:
        return None
    before, after = rules.flanks
    base, run, crosses = _longest_run(
        before + barcode + after, (len(before), len(before) + rules.length)
    )
    if run <= rules.max_homopolymer:
        return None
    where = f" across the junction with {_joined(rules)}" if crosses else ""
    return (
        "homopolymer",
        f"carries a run of {run} {base}{where}, over the cap of {rules.max_homopolymer}",
    )


def _site(barcode: str, rules: BarcodeRules, enzymes: tuple[Enzyme, ...]) -> tuple[str, str] | None:
    """Whether a forbidden enzyme reads a site this barcode puts a base in, flanks included.

    The barcode is searched joined to what it sits between, so a site spanning either junction
    is found: the scar a ligation leaves on both sides of a barcode block, or the flank a
    one-sided junction puts against one end. Two things are not the barcode's doing and are
    passed over — a site lying wholly inside a flank, which is the flank's, and a site needing
    bases from two different barcodes, which are neighbours only once the block is built.
    """
    before, after = rules.flanks
    start, end = len(before), len(before) + rules.length
    found = [
        site
        for site in find_sites(SequenceRecord(before + barcode + after), enzymes)
        if site.start < end and site.end > start
    ]
    if not found:
        return None
    site = found[0]
    crosses = site.start < start or site.end > end
    where = f" across the junction with {_joined(rules)}" if crosses else ""
    return "site", f"spells a {site.enzyme.name} site{where}"


def _joined(rules: BarcodeRules) -> str:
    """Name the bases over a junction as a refusal names them: a cloning scar, or a flank."""
    return "the cloning scar" if rules.flank is None else "the flanking sequence"


def _codons(barcode: str, rules: BarcodeRules) -> list[tuple[int, str]]:
    """Every codon a construct reads that this barcode puts a base in, with the frame it is in.

    A barcode and its scar are a whole number of codons, so one frame repeats through the block:
    the bases before a barcode's first codon are the end of the scar that joins it to the last.
    Where more than one construct translates the barcode, each of their frames is read in turn.
    """
    read: list[tuple[int, str]] = []
    for phase in rules.frames:
        lead = rules.scar[len(rules.scar) - phase :] if phase else ""
        unit = lead + barcode + rules.scar
        read += [(phase, unit[at : at + 3]) for at in range(0, len(unit) - phase, 3)]
    return read


def _nearest(barcode: str, chosen: Iterable[str], rules: BarcodeRules) -> tuple[str, str] | None:
    """Whether this barcode stands too close to one already chosen."""
    measure = _COUNTING[rules.metric].measure
    for other in chosen:
        if (apart := measure(barcode, other)) < rules.distance:
            return "distance", _apart(apart, rules)
    return None


def _apart(apart: int, rules: BarcodeRules) -> str:
    """How two barcodes standing too close are described."""
    counting = _COUNTING[rules.metric]
    return (
        f"stand {counted(apart, counting.unit, counting.plural)} apart, "
        f"under the {rules.distance} one part list needs"
    )


def _hamming(one: str, other: str) -> int:
    """How many positions two barcodes of one length differ in."""
    return sum(a != b for a, b in zip(one, other, strict=True))


def _sequence_levenshtein(one: str, other: str) -> int:
    """Count the substitutions, insertions and deletions that make one barcode read as the other.

    A read runs on past a barcode's end, so a base an edit pushes off that end, or pulls in from
    beyond it, costs nothing: the distance is the least entry on the last row or the last column
    of the edit-distance table rather than its corner.
    """
    previous = list(range(len(other) + 1))
    least = previous[-1]
    for row, base in enumerate(one, start=1):
        current = [row]
        for column, partner in enumerate(other, start=1):
            current.append(
                min(
                    previous[column] + 1,
                    current[column - 1] + 1,
                    previous[column - 1] + (base != partner),
                )
            )
        least = min(least, current[-1])
        previous = current
    return min(least, *previous)


def _longest_run(sequence: str, span: tuple[int, int]) -> tuple[str, int, bool]:
    """Return the longest run of one base holding a base of `span`, and where it reaches.

    The base, how long the run is, and whether any of it falls outside `span`. Equal runs go to
    the one nearest the start.
    """
    start, end = span
    found = ("", 0, False)
    at = 0
    for base, same in groupby(sequence):
        run = len(tuple(same))
        if at < end and at + run > start and run > found[1]:
            found = (base, run, at < start or at + run > end)
        at += run
    return found


def _spell(index: int, length: int) -> str:
    """Spell one index of the ``4 ** length`` space as bases."""
    spelled = []
    for _ in range(length):
        index, remainder = divmod(index, 4)
        spelled.append(BASES[remainder])
    return "".join(reversed(spelled))


def _resolve(forbidden: Iterable[EnzymeLike]) -> tuple[Enzyme, ...]:
    """Read each forbidden enzyme, by name or by record, refusing a name nothing answers to."""
    return tuple(one if isinstance(one, Enzyme) else get_enzyme(one) for one in forbidden)


@dataclass(frozen=True, slots=True)
class _Counting:
    """How one metric counts a distance, and what it calls what it counts.

    `across_lengths` says whether two barcodes of different lengths can be counted at all: a
    mismatch needs a position in both, where an edit is what turns one length into the other.
    """

    measure: Callable[[str, str], int]
    unit: str
    plural: str
    across_lengths: bool


#: How each metric counts, named as the caller names it.
_COUNTING: Mapping[Metric, _Counting] = {
    "hamming": _Counting(_hamming, "mismatch", "mismatches", across_lengths=False),
    "sequence-levenshtein": _Counting(_sequence_levenshtein, "edit", "edits", across_lengths=True),
}

#: How each rule is named in a refusal, so that whoever reads one knows which dial to turn.
_WORDING: Mapping[str, Callable[[BarcodeRules], str]] = {
    "distance": lambda rules: (
        f"the distance rule (at least {rules.distance} {_COUNTING[rules.metric].plural} "
        "within a part list)"
    ),
    "homopolymer": lambda rules: f"the homopolymer cap (no run over {rules.max_homopolymer})",
    "gc": lambda rules: (
        f"the GC band ({rules.gc_band[0]:.0%} to {rules.gc_band[1]:.0%})"
        if rules.gc_band is not None
        else "the GC band"
    ),
    "site": lambda rules: (
        f"the forbidden {'site' if len(rules.enzymes) == 1 else 'sites'} "
        f"({', '.join(one.name for one in rules.enzymes)})"
    ),
    "stop": lambda _: "the stop-codon rule",
    "length": lambda rules: f"the length rule ({rules.length} bases)",
    "bases": lambda _: "the definite-bases rule",
}


def _exhausted(
    count: int,
    chosen: list[str],
    rejected: Counter[str],
    rules: BarcodeRules,
    drawn: set[int],
    space: int,
) -> str:
    """Say how far the design got and which rule took the space away from it."""
    ranked = sorted(rejected.items(), key=lambda entry: (-entry[1], entry[0]))
    named = ", ".join(f"{_WORDING[key](rules)} rejected {number}" for key, number in ranked)
    where = (
        f"every one of the {counted(space, 'barcode')} the space holds was drawn"
        if len(drawn) == space
        else f"no further barcode passed in {_TRIES} candidates"
    )
    return (
        f"{count} barcodes of {rules.length} bases were asked for and {len(chosen)} found: "
        f"{where}, and of {counted(sum(rejected.values()), 'candidate')} rejected, "
        f"{named or 'none was rejected by any rule'}"
    )
