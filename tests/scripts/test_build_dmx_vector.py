"""What the two rebuilds read off their parents, and what the entry vector's two cuts leave.

The rebuilds themselves run under `pixi run examples-check`, which is a step of the `docs` CI
job rather than of the gate. These are the parents' side of that promise: the two tracked
GenBank files carry the bases, the topology and the one coding sequence each that
`scripts/build_dmx_vector.py` takes, so a re-conversion that loses any of it fails here rather
than in the example.

The entry vector is the parent plus two blunt sites and nothing else, so what it measures is
checked here rather than only in the example: where each site lands, what the parent still
spells around it, and that the result is still a donor the external enzyme opens.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from types import ModuleType

    import pytest

    from mbio.sequence import Feature, SequenceRecord

REPO = Path(__file__).resolve().parents[2]


def _script() -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "build_dmx_vector", REPO / "scripts/build_dmx_vector.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # Registered before it runs: `dataclasses` resolves annotations through `sys.modules`.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _cds(record: SequenceRecord, name: str) -> Feature:
    found = [one for one in record.features if one.name == name and one.type == "CDS"]
    assert len(found) == 1, f"{name}: {len(found)} coding sequences"
    return found[0]


def test_dmx0001_carries_the_ampr_the_rebuild_replaces(dmx0001: SequenceRecord) -> None:
    """The parent, and the marker the rebuild takes out: a joined CDS on the reverse strand."""
    from mbio.sequence import Strand

    assert (len(dmx0001), dmx0001.topology) == (5839, "circular")
    ampr = _cds(dmx0001, "AmpR")
    assert ampr.strand is Strand.REVERSE
    assert [(one.start, one.end) for one in ampr.segments] == [(1524, 2316), (2316, 2385)]


def test_pcr_blunt_ii_topo_carries_the_marker_that_goes_in(
    pcr_blunt_ii_topo: SequenceRecord,
) -> None:
    """The carrier, and the coding sequence the rebuild lifts out of it."""
    from mbio.sequence import Strand

    assert (len(pcr_blunt_ii_topo), pcr_blunt_ii_topo.topology) == (3519, "circular")
    marker = _cds(pcr_blunt_ii_topo, "NeoR/KanR")
    assert marker.strand is Strand.FORWARD
    assert [(one.start, one.end) for one in marker.segments] == [(1236, 2031)]


def test_the_entry_vector_is_the_parent_plus_two_blunt_sites(dmx0001: SequenceRecord) -> None:
    """Two insertions of eight bases, and no other site of any enzyme the method names."""
    from mbio.enzymes import get_enzyme
    from mbio.sites import find_sites

    script = _script()
    made = script.entry_vector(dmx0001)

    assert (len(made), made.topology, made.name) == (5855, "circular", script.ENTRY_NAME)
    counted = {
        enzyme.name: [(one.start, one.strand.name[0]) for one in find_sites(made, enzyme)]
        for enzyme in (*script.METHOD, get_enzyme("SmaI"))
    }
    assert counted["PmeI"] == [(314, "F"), (833, "F")]
    assert counted["BsaI"] == [(363, "F"), (805, "R"), (1680, "R")]
    assert counted["BsmBI"] == [(375, "R"), (793, "F")]
    assert counted["BbsI"] == [(4146, "F"), (4506, "F"), (4894, "R"), (5233, "R")]
    assert (counted["PaqCI"], counted["SrfI"], counted["SmaI"]) == ([], [(565, "F")], [(566, "F")])


def test_the_entry_vectors_blunt_sites_spare_the_binding_site_and_the_stop(
    dmx0001: SequenceRecord,
) -> None:
    """The 5' site sits in the spacer ahead of the ribosome binding site, the 3' past the tag.

    The spacing from the binding site to the start codon is what the 5' site must not stretch:
    that codon reads ccdB in frame, and ccdB is what counter-selects a well. The 3' site falls
    where the parent's own stop codon was, and leaves one.
    """
    from mbio.translate import translate

    made = _script().entry_vector(dmx0001)
    binding = next(one for one in made.features if one.type == "RBS")
    start = made.sequence.index("ATG", binding.segments[0].end)

    assert made.bases(307, 329) == "CCTCTAG" + "GTTTAAAC" + "AAATAAT"
    assert start - binding.segments[0].end == 7
    tag = next(one for one in made.features if one.name == "6xHis")
    assert translate(made.bases(tag.segments[0].end, tag.segments[0].end + 6)) == "W*"


def test_the_entry_vector_is_a_donor_the_external_enzyme_opens(dmx0001: SequenceRecord) -> None:
    """What BsaI frees is the parent's own cassette, on the two overhangs a part carries.

    The chopper aimed at that piece leaves with it: the parent's one SrfI site is inside the
    cassette, so the backbone a round throws away carries none.
    """
    from mbio.enzymes import get_enzyme
    from mbio.sites import find_sites
    from synbio.igga.method import IGGA
    from synbio.igga.vector import destination_vector, donor_cassette

    made = _script().entry_vector(dmx0001)
    donor = destination_vector(made, IGGA, cassette=donor_cassette(IGGA))

    assert (donor.stuffer.start, donor.stuffer.end) == (370, 800)
    assert donor.record.sequence == made.sequence
    (srfi,) = find_sites(made, get_enzyme("SrfI"))
    assert made.covers(donor.stuffer, srfi.span)


def test_a_parent_the_entry_vector_would_have_to_domesticate_is_refused(
    dmx0001: SequenceRecord,
) -> None:
    """No domestication pass runs, so a parent needing one is named rather than quietly edited."""
    import pytest

    from mbio.edits import insert

    stray, _ = insert(dmx0001, 3000, "GTTTAAAC")
    with pytest.raises(ValueError, match="PmeI"):
        _script().entry_vector(stray)


def test_the_genbank_written_carries_each_feature_colour(tmp_path: Path) -> None:
    """A coloured record reads back coloured: the writer spells the note the reader takes."""
    from mbio.io import read_record
    from mbio.sequence import Feature, Segment, SequenceRecord, Strand

    features = (
        Feature("ori", "rep_origin", (Segment(0, 12),), color="#ffff00"),
        Feature("lacI", "CDS", (Segment(16, 28),), strand=Strand.REVERSE, color="#993366"),
        Feature("joined", "misc_feature", (Segment(32, 40), Segment(48, 56)), color="#ccffcc"),
        Feature("plain", "misc_feature", (Segment(44, 48),)),
    )
    record = SequenceRecord("ACGT" * 16, name="coloured", features=features)
    path = tmp_path / "coloured.gb"
    _script().write_genbank(record, path)

    again = read_record(path)
    assert [one.color for one in again.features] == [one.color for one in features]
    assert [one.name for one in again.features] == [one.name for one in features]
    assert [[(s.start, s.end) for s in one.segments] for one in again.features] == [
        [(s.start, s.end) for s in one.segments] for one in features
    ]


def test_the_genbank_written_loses_a_segment_name_and_says_which(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """The lossy edge the writer documents, named on stderr rather than lost in silence."""
    from mbio.io import read_record
    from mbio.sequence import Feature, Segment, SequenceRecord

    promoter = Feature(
        "lac promoter",
        "promoter",
        (Segment(0, 6, name="-35"), Segment(6, 24), Segment(24, 31, name="-10")),
    )
    record = SequenceRecord("ACGT" * 16, name="named", features=(promoter,))
    path = tmp_path / "named.gb"
    _script().write_genbank(record, path)

    (again,) = read_record(path).features
    assert [(one.start, one.end) for one in again.segments] == [(0, 6), (6, 24), (24, 31)]
    assert [one.name for one in again.segments] == ["", "", ""]
    said = capsys.readouterr().err
    assert [name for name in ("-35", "-10") if f"{name!r}" in said] == ["-35", "-10"]


def test_the_definition_line_ends_in_one_full_stop_however_the_description_ends(
    tmp_path: Path,
) -> None:
    """Biopython terminates ``DEFINITION`` itself, so a description's own stop would double it."""
    from mbio.sequence import SequenceRecord

    for index, described in enumerate(("a stuffer.", "a stuffer")):
        record = SequenceRecord("ACGT" * 16, name="stuffer", notes={"Description": described})
        path = tmp_path / f"stuffer-{index}.gb"
        _script().write_genbank(record, path)

        (line,) = [one for one in path.read_text().splitlines() if one.startswith("DEFINITION")]
        assert line == "DEFINITION  a stuffer."
