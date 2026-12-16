"""The overhang standard a library build works to, and what it costs the proteins.

One standard serves the whole library, so the entry overhang every position admits a part on
forces terminal codons on every member of the part lists either side of it. The standard is
priced across every member, and it reports each part's wild-type residues beside the synthesised
ones, which is the bookkeeping a change table is written from.

A junction spells whole codons. The coding sequence upstream donates what the overhang needs to
finish the first of them, and the overhang's remaining bases spell codons of their own, which the
part either side may own: that split is what is chosen here, for the fewest changes. The first
position has the vector upstream rather than a part list, and a vector's stuffer is padding, so it
absorbs those codons and charges no protein for them.

Every junction's overhang is given rather than searched for — the one entry overhang at each
position, and the method's cloning scar at every part's 3' end — so this holds each to
`mbio.overhangs`' rules through its `refusal` and prices what it spells, rather than choosing
between candidates. One rule is this module's own: an overhang spelling a stop where the product
reads through it is refused as ``stop``, whichever part would own the codon. The entry overhang is
read twice at the first position — at the junction it admits a part on, and again at the end of
the terminal stuffer, which is never excised and so is read in frame — so it is priced in both
places.
"""

from collections.abc import Mapping, Sequence
from dataclasses import KW_ONLY, dataclass
from functools import cache
from itertools import product
from typing import Literal

from mbio.codons import CodonUsage, amino_acid, codon_usage
from mbio.enzymes import Enzyme
from mbio.overhangs import MIN_DISTANCE, Choice, Junction, Rejection, refusal
from synbio.igga.method import Scheme

#: One part list: the name each member is ordered under, and the protein it codes for.
type PartList = Mapping[str, str]

#: Which end of a part a junction spells.
type End = Literal["5'", "3'"]

#: What a report calls the junction every part's 3' end leaves.
SCAR = "cloning scar"


def junction_residues(overhang_length: int) -> tuple[int, int]:
    """Bases the upstream coding sequence donates to a junction, and codons the overhang spells.

    A junction spells whole codons: the sequence upstream donates what the overhang needs to
    finish the first, and the rest of the overhang spells codons of its own.

    Raises
    ------
    ValueError
        If `overhang_length` is not positive.

    Examples
    --------
    >>> junction_residues(4)
    (2, 1)
    >>> junction_residues(3)
    (0, 1)
    """
    if overhang_length < 1:
        raise ValueError(f"an overhang has at least one base, got {overhang_length}")
    donated = (-overhang_length) % 3
    return donated, (overhang_length - (3 - donated) % 3) // 3


@dataclass(frozen=True, slots=True)
class Terminus:
    """What one junction spells at one end of one part, wild type beside synthesised.

    Parameters
    ----------
    part
        The member of the part list, as it is named and ordered.
    position
        The position that part fills.
    end
        Which end of the part the junction spells.
    wild_type
        The residues the protein has there, in protein order.
    synthesised
        The residues the standard spells there, one for one against `wild_type`.
    """

    part: str
    position: str
    end: End
    wild_type: str
    synthesised: str

    @property
    def changed_residues(self) -> int:
        """How many of these residues the standard changes."""
        return sum(
            one != other for one, other in zip(self.wild_type, self.synthesised, strict=True)
        )

    @property
    def changed(self) -> bool:
        """Whether the standard changes this part at this end at all."""
        return bool(self.changed_residues)


@dataclass(frozen=True, slots=True)
class Standard:
    """The overhang standard one library build works to, and what it costs the proteins.

    Parameters
    ----------
    entry_overhangs
        One per position, in the order the rounds fill them.
    scar_overhang
        The overhang every part's 3' end leaves, shared by every position.
    choices
        What each junction took, the positions in order and the cloning scar last.
    termini
        Every part's wild-type and synthesised residues at a junction, so a change table is
        written from this alone.
    forced
        The junctions whose overhang changes a residue, reported rather than changed in silence.
    """

    entry_overhangs: tuple[str, ...]
    _: KW_ONLY
    scar_overhang: str
    choices: tuple[Choice, ...] = ()
    termini: tuple[Terminus, ...] = ()
    forced: tuple[str, ...] = ()

    @property
    def cost(self) -> int:
        """How many residues the standard changes, over every member of every part list."""
        return sum(one.changed_residues for one in self.termini)

    @property
    def changes(self) -> tuple[Terminus, ...]:
        """Only the parts the standard changes, in the order the termini are reported."""
        return tuple(one for one in self.termini if one.changed)


def design_standard(
    scheme: Scheme,
    positions: Sequence[str],
    part_lists: Sequence[PartList],
    *,
    entry_overhang: str,
    usage: CodonUsage | None = None,
    min_distance: int = MIN_DISTANCE,
    allow_uniform: bool = False,
) -> Standard:
    """Price the overhang standard these part lists are built to, and say what it charges them.

    Every junction's overhang is the method's own, so nothing is chosen between candidates: each
    is held to the overhang rules, and what it spells is priced across every member of the part
    lists either side of it, the cheapest reading of it taken.

    Parameters
    ----------
    scheme
        The method the standard is written into: its enzymes and the overhang length they leave,
        and the cloning scar every part's 3' end leaves.
    positions
        The positions, in the order the rounds fill them.
    part_lists
        One per position, in that order: each member's name and the protein it codes for, as
        one-letter amino acids.
    entry_overhang
        The one overhang every position admits its part on. The method's own, which its stuffers
        already spell, so a build takes one block vector and a block fits any position.
    usage
        The host's codon usage, which settles which residue stands in where the wild-type one
        cannot be spelled. Defaults to the shipped table.
    min_distance
        How many bases two overhangs of the standard must differ by.
    allow_uniform
        Accept an overhang of one base kind, as `design_overhangs` does.

    Raises
    ------
    ValueError
        If the part lists do not match the positions, a protein is too short or holds a letter
        that is not an amino acid, or a junction's overhang breaks a rule — which names it.
    KeyError
        If the method names an enzyme this package does not ship.
    """
    table = usage if usage is not None else codon_usage()
    enzyme = scheme.internal
    avoid = (scheme.external, *scheme.blunt)
    codons = junction_residues(enzyme.overhang_length)[1]
    sites = _sites(scheme, positions, part_lists, entry_overhang, codons, enzyme.overhang_length)
    readings = [_reading(site, table, enzyme, avoid, min_distance, allow_uniform) for site in sites]
    return _standard(sites, readings)


@dataclass(frozen=True, slots=True)
class _Site:
    """One junction of the standard: the overhang it takes, and the part lists either side of it."""

    name: str
    _: KW_ONLY
    overhang: str
    upstream: PartList | None
    upstream_position: str
    downstream: PartList | None
    downstream_position: str
    retained: tuple[str, str] | None = None


def _sites(
    scheme: Scheme,
    positions: Sequence[str],
    part_lists: Sequence[PartList],
    entry_overhang: str,
    codons: int,
    length: int,
) -> tuple[_Site, ...]:
    """Build one junction per position, plus the cloning scar, refusing part lists that do not fit.

    Raises
    ------
    ValueError
        On a part list count, an empty list, or an unreadable protein.
    """
    names = list(positions)
    if len(part_lists) != len(names):
        raise ValueError(
            f"this build has {len(names)} position(s) — {', '.join(names)} — and "
            f"{len(part_lists)} part list(s) were given"
        )
    for name, parts in zip(names, part_lists, strict=True):
        _checked(name, parts, codons)
    terminal = scheme.internal_stuffer_prefix
    retained = (terminal[: len(terminal) - length], scheme.internal_stuffer_core)
    made = [
        _Site(
            name,
            overhang=entry_overhang.upper(),
            upstream=part_lists[index - 1] if index else None,
            upstream_position=names[index - 1] if index else "",
            downstream=part_lists[index],
            downstream_position=name,
            retained=retained if index == 0 else None,
        )
        for index, name in enumerate(names)
    ]
    made.append(
        _Site(
            SCAR,
            overhang=scheme.cloning_scar.upper(),
            upstream=None,
            upstream_position="",
            downstream=None,
            downstream_position="",
        )
    )
    return tuple(made)


def _checked(position: str, parts: PartList, codons: int) -> None:
    """Refuse a part list a junction could not be spelled across.

    Raises
    ------
    ValueError
        If the list is empty, a protein holds a letter that is not an amino acid, or a protein is
        shorter than the residues a junction spells.
    """
    if not parts:
        raise ValueError(f"the part list for position {position!r} holds no part")
    shortest = codons + 1
    residues = set(_codons_for()) - {"*"}
    for name, protein in parts.items():
        upper = protein.upper()
        if bad := sorted(set(upper) - residues):
            raise ValueError(f"part {name!r} is not one-letter amino acids: {''.join(bad)}")
        if len(upper) < shortest:
            raise ValueError(
                f"part {name!r} is {len(upper)} amino acid(s), and a junction of this scheme "
                f"spells {shortest} at one end"
            )


@dataclass(frozen=True, slots=True)
class _Reading:
    """One junction's overhang: what it spells there, and what that costs."""

    overhang: str
    termini: tuple[Terminus, ...]
    cost: int


def _reading(
    site: _Site,
    usage: CodonUsage,
    enzyme: Enzyme,
    avoid: Sequence[Enzyme],
    min_distance: int,
    allow_uniform: bool,
) -> _Reading:
    """Return how this junction's overhang reads here, holding it to the rules first.

    Raises
    ------
    ValueError
        If the overhang breaks a rule or spells a stop the product reads through — which names
        the rule and why it refused.
    """
    broken: Rejection | None = refusal(
        site.overhang,
        enzyme,
        avoid=avoid,
        min_distance=min_distance,
        allow_uniform=allow_uniform,
    )
    if broken is None:
        read = _attempt(site, site.overhang, usage)
        if isinstance(read, _Reading):
            return read
        broken = read
    raise ValueError(
        f"the overhang {site.overhang!r} at {site.name!r} is refused: {broken.rule}, "
        f"because {broken.detail}"
    )


def _attempt(site: _Site, overhang: str, usage: CodonUsage) -> _Reading | Rejection:
    """Return the cheapest way to read this overhang here, or why no reading of it will do.

    The whole codons an overhang spells may be owned by the part either side of it, and that
    split is what is chosen: the same DNA, charged where it costs least. A tie goes to the split
    spelling fewer of the proteins' own residues, so a vector's padding takes what it can.
    """
    if site.retained is not None:
        held = _retained_stop(site.retained, overhang)
        if held is not None:
            return held
    if site.upstream is None and site.downstream is None:
        return _Reading(overhang, (), 0)
    suffix, codons = _spelling(overhang)
    for one in codons:
        if amino_acid(one) == "*":
            return Rejection(
                overhang,
                "stop",
                f"it spells {one} at the junction, which the product reads through in frame",
            )
    best: _Reading | None = None
    for split in range(len(codons) + 1):
        before = _termini(
            site.upstream, site.upstream_position, "3'", suffix, codons[:split], usage
        )
        after = _termini(site.downstream, site.downstream_position, "5'", "", codons[split:], usage)
        if before is None or after is None:
            continue
        termini = before + after
        cost = sum(one.changed_residues for one in termini)
        if best is None or (cost, _charged(termini)) < (best.cost, _charged(best.termini)):
            best = _Reading(overhang, termini, cost)
    if best is None:
        return Rejection(
            overhang, "stop", "no codon spelling it at this junction is anything but a stop"
        )
    return best


def _charged(termini: Sequence[Terminus]) -> int:
    """How many of the part lists' own residues a reading spells."""
    return sum(len(one.wild_type) for one in termini)


def _retained_stop(retained: tuple[str, str], overhang: str) -> Rejection | None:
    """Return why this entry overhang spells a stop in the retained terminal stuffer, or ``None``.

    A terminal position's internal stuffer is never excised, so the product keeps it whole and
    reads it in frame, and its prefix ends with the first position's entry overhang. Only the
    codons that overhang's own bases fall in are its doing; what the stuffer spells elsewhere is
    the scheme's.
    """
    head, tail = retained
    stuffer = head + overhang + tail
    for at in range((len(head) // 3) * 3, len(head) + len(overhang), 3):
        codon = stuffer[at : at + 3]
        if len(codon) == 3 and amino_acid(codon) == "*":
            return Rejection(
                overhang,
                "stop",
                f"it spells {codon} in the terminal stuffer the product retains and reads "
                "through in frame",
            )
    return None


def _spelling(overhang: str) -> tuple[str, tuple[str, ...]]:
    """Return the bases finishing the upstream part's last codon, and the codons after them."""
    donated, _ = junction_residues(len(overhang))
    start = (3 - donated) % 3
    return overhang[:start], tuple(overhang[at : at + 3] for at in range(start, len(overhang), 3))


def _termini(
    parts: PartList | None,
    position: str,
    end: End,
    suffix: str,
    codons: Sequence[str],
    usage: CodonUsage,
) -> tuple[Terminus, ...] | None:
    """Return what this junction spells at each member's end, or ``None`` where only a stop fits."""
    spelled = "".join(amino_acid(one) for one in codons)
    count = len(spelled) + (1 if end == "3'" and suffix else 0)
    if parts is None or not count:
        return ()
    made: list[Terminus] = []
    for name, protein in parts.items():
        upper = protein.upper()
        if end == "3'":
            wild = upper[-count:]
            shared = _shared(wild[0], suffix, usage) if suffix else ""
            if shared is None:
                return None
            synthesised = shared + spelled
        else:
            wild = upper[:count]
            synthesised = spelled
        made.append(Terminus(name, position, end, wild, synthesised))
    return tuple(made)


@cache
def _shared(wild: str, suffix: str, usage: CodonUsage) -> str | None:
    """Return the residue a codon ending in `suffix` spells for `wild`, or ``None`` for a stop.

    The wild-type residue stands where any of its codons ends in those bases. Where none does,
    the codon this host counts most often for it is overwritten at the bases the overhang fixes,
    which is the smallest change to the DNA that spells the junction.

    Cached: one host and 20 residues leave few answers, and reading a junction asks for them
    once a member a candidate overhang.
    """
    if any(codon.endswith(suffix) for codon in _codons_for()[wild]):
        return wild
    preferred = usage.synonymous(_codons_for()[wild][0])[0]
    fitting = [
        codon for codon in _every_codon() if codon.endswith(suffix) and amino_acid(codon) != "*"
    ]
    if not fitting:
        return None
    best = min(
        fitting,
        key=lambda codon: (-_agreement(codon, preferred), -usage.counts[codon], codon),
    )
    return amino_acid(best)


def _agreement(one: str, other: str) -> int:
    """How many positions two codons spell alike."""
    return sum(a == b for a, b in zip(one, other, strict=True))


@cache
def _every_codon() -> tuple[str, ...]:
    """All 64 codons."""
    return tuple("".join(bases) for bases in product("ACGT", repeat=3))


@cache
def _codons_for() -> Mapping[str, tuple[str, ...]]:
    """Each amino acid, and every codon that spells it."""
    families: dict[str, list[str]] = {}
    for codon in _every_codon():
        families.setdefault(amino_acid(codon), []).append(codon)
    return {one: tuple(codons) for one, codons in families.items()}


def _standard(sites: Sequence[_Site], readings: Sequence[_Reading]) -> Standard:
    """Gather what each junction takes, what it charges the part lists, and what it forces.

    Every junction's overhang is the method's own, so each choice carries an empty trail: there
    was no candidate to refuse on the way to it.
    """
    pairs = list(zip(sites, readings, strict=True))
    return Standard(
        tuple(one.overhang for one in readings[: len(sites) - 1]),
        scar_overhang=readings[-1].overhang,
        choices=tuple(
            Choice(Junction(site.name, overhang=site.overhang), one.overhang, 0, ())
            for site, one in pairs
        ),
        termini=tuple(one for reading in readings for one in reading.termini),
        forced=tuple(site.name for site, one in pairs if one.cost),
    )
