"""Which amplicons one primer pair makes across every template sharing its tube.

`mbio.primers.evaluation` judges a pair on the one template it was designed against and
`mbio.primers.genome` judges it against a genome on disk, which is a search `ipcr` runs. This is
the third case, run in memory: a tube holding many short templates, where the question is not
whether a primer binds somewhere but whether it makes an amplicon nobody asked for.

**An amplicon is its template and both its endpoints, never its length.** Two amplicons of equal
length on one template are two amplicons, and an unintended one the size of an intended one is
still unintended. `Specificity` compares what was found against what the tube is for, by that
identity.

**A binding site facing nothing is no amplicon.** A primer that binds a template once, with no
site of either primer facing it downstream, amplifies nothing there: pairing is what this looks
for, as `mbio.primers.placement.amplicon_sizes` pairs sites on one template.

**Proven amplicons and predicted ones are kept apart.** A search that allows no mismatch proves
what it finds: those bases are there. A search that allows mismatches predicts an amplicon the
thermodynamics make plausible, which is a warning and not a verdict on the design.

`Amplicon` here and `mbio.primers.genome.Amplicon` are the same concept read two ways. A genome
search keeps a length of its own, because `ipcr` searches annealing regions and the tails are
added back afterwards; here the endpoints carry every base, so the length is read off them.
"""

from collections.abc import Sequence
from dataclasses import dataclass

from mbio.primers.placement import _span, find_binding_sites, find_priming_sites
from mbio.primers.thresholds import THRESHOLDS, Thresholds
from mbio.sequence import (
    BindingSite,
    Segment,
    SequenceRecord,
    Strand,
    reverse_complement,
)


@dataclass(frozen=True, slots=True)
class Amplicon:
    """One amplicon a pair makes on one template, named by the template and both endpoints.

    Parameters
    ----------
    template
        What the template is called.
    start, end
        From the 5' end of the site on the top strand to the 5' end of the one facing it,
        0-based and half-open. `end` passes the template's length across the origin of a
        circular one, as `docs/adr/0001-coordinates.md` has it.
    mismatches
        Bases that do not pair at each of the two sites, the top strand's first. ``(0, 0)`` is
        an amplicon proven by the bases themselves.
    """

    template: str
    start: int
    end: int
    mismatches: tuple[int, int] = (0, 0)

    @property
    def length(self) -> int:
        """How many bases lie between its two endpoints.

        A 5' tail hanging off a binding site is not among them, which is where this parts from
        `mbio.primers.placement.amplicon_sizes`: a pool primer is its annealing region and
        carries no tail, so the bases the sites cover are every base of the amplicon.
        """
        return self.end - self.start

    @property
    def span(self) -> Segment:
        """Where it lies on its template."""
        return Segment(self.start, self.end)

    @property
    def proven(self) -> bool:
        """Whether both sites match exactly, which is what makes an amplicon more than plausible."""
        return not any(self.mismatches)


@dataclass(frozen=True, slots=True)
class Specificity:
    """What one pair made in one tube, beside what that tube is for.

    Parameters
    ----------
    found
        Every amplicon, in template then position order.
    expected
        The amplicons the tube is for, which a caller states; each is identified by its template
        and both endpoints and its `Amplicon.mismatches` is not read.
    """

    found: tuple[Amplicon, ...]
    expected: tuple[Amplicon, ...]

    @property
    def missing(self) -> tuple[Amplicon, ...]:
        """Each expected amplicon the pair did not make."""
        made = {_where(one) for one in self.found}
        return tuple(one for one in self.expected if _where(one) not in made)

    @property
    def unintended(self) -> tuple[Amplicon, ...]:
        """Each amplicon the tube is not for."""
        wanted = {_where(one) for one in self.expected}
        return tuple(one for one in self.found if _where(one) not in wanted)

    @property
    def proven(self) -> tuple[Amplicon, ...]:
        """Each unintended amplicon the bases themselves prove."""
        return tuple(one for one in self.unintended if one.proven)

    @property
    def predicted(self) -> tuple[Amplicon, ...]:
        """Each unintended amplicon needing a mismatch, which is plausible and not proven."""
        return tuple(one for one in self.unintended if not one.proven)


def pair_amplicons(
    forward: str,
    reverse: str,
    templates: Sequence[SequenceRecord],
    *,
    mismatches: int = 0,
    thresholds: Thresholds = THRESHOLDS,
) -> tuple[Amplicon, ...]:
    """Return every amplicon this pair can make on these templates, each named once.

    The two primers' sites are pooled and every site on the top strand is paired with every
    site facing it on the same template, as `amplicon_sizes` does, so an amplicon one
    primer makes alone is found as well. Each template is named by its record's own name.

    At `mismatches` zero every site matches exactly, which `find_binding_sites` reads: a
    template that cannot carry the primer's 3'-terminal `Thresholds.binding_min_length` bases
    cannot carry a site, so it is passed over before any site is looked for. Above zero a site
    may mismatch, which `find_priming_sites` reads with its thermodynamics, and every template
    is searched.

    Examples
    --------
    >>> oligo = SequenceRecord("ACCTAGGAGAAGTGGCCAGC" + "TTGCA" * 4 + "GCAGAACTCCTCTCCAAGGC")
    >>> found = pair_amplicons("ACCTAGGAGAAGTGGCCAGC", "GCCTTGGAGAGGAGTTCTGC", [oligo])
    >>> [(one.start, one.end, one.length) for one in found]
    [(0, 60, 60)]
    """
    found: list[Amplicon] = []
    for template in templates:
        placed = [
            site
            for sequence in dict.fromkeys((forward, reverse))
            for site in _sites(sequence, template, mismatches, thresholds)
        ]
        for site, apart in placed:
            if site.strand is not Strand.FORWARD:
                continue
            for other, other_apart in placed:
                if other.strand is not Strand.REVERSE:
                    continue
                length = _span(site, other, template)
                if length is not None:
                    found.append(
                        Amplicon(
                            template.name or "",
                            site.start,
                            site.start + length,
                            (apart, other_apart),
                        )
                    )
    return tuple(dict.fromkeys(found))


def check_specificity(
    forward: str,
    reverse: str,
    templates: Sequence[SequenceRecord],
    expected: Sequence[Amplicon],
    *,
    mismatches: int = 0,
    thresholds: Thresholds = THRESHOLDS,
) -> Specificity:
    """Return what this pair makes on these templates, beside the amplicons the tube is for.

    Examples
    --------
    >>> oligo = SequenceRecord("ACCTAGGAGAAGTGGCCAGC" + "TTGCA" * 4 + "GCAGAACTCCTCTCCAAGGC",
    ...                        name="one")
    >>> wanted = [Amplicon("one", 0, 60)]
    >>> found = check_specificity("ACCTAGGAGAAGTGGCCAGC", "GCCTTGGAGAGGAGTTCTGC", [oligo], wanted)
    >>> found.missing, found.unintended
    ((), ())
    """
    return Specificity(
        pair_amplicons(forward, reverse, templates, mismatches=mismatches, thresholds=thresholds),
        tuple(expected),
    )


def _where(amplicon: Amplicon) -> tuple[str, int, int]:
    """Return what identifies an amplicon: its template and both endpoints, never its length."""
    return (amplicon.template, amplicon.start, amplicon.end)


def _sites(
    sequence: str, template: SequenceRecord, mismatches: int, thresholds: Thresholds
) -> tuple[tuple[BindingSite, int], ...]:
    """Return where this primer sits on one template, with how many bases do not pair at each."""
    if mismatches:
        return tuple(
            (one.site, one.mismatches)
            for one in find_priming_sites(sequence, template, thresholds=thresholds)
            if one.mismatches <= mismatches
        )
    if not _matchable(sequence, template, thresholds.binding_min_length):
        return ()
    return tuple(
        (site, 0) for site in find_binding_sites(sequence, template, thresholds=thresholds)
    )


def _matchable(sequence: str, template: SequenceRecord, reach: int) -> bool:
    """Whether a template carries the 3'-terminal bases every exact site begins from.

    A site `find_binding_sites` returns matches at least `reach` bases back from the primer's
    3' end, so a template holding neither orientation of those bases holds no site. One tube
    asks about hundreds of templates, and this answers for all but a few of them at the speed
    of a substring search.
    """
    if len(sequence) < reach:
        return False
    tail = sequence[-reach:]
    bases = template.sequence
    if template.topology == "circular":
        bases += bases[: reach - 1]
    return tail in bases or reverse_complement(tail) in bases
