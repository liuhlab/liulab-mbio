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


def test_the_entry_vector_reads_the_cassette_outboard_of_two_blunt_sites(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """Two sites of each enzyme that acts on a donor, and a kanamycin backbone behind them.

    The releasing pair is two here because the parent's third site lies in the marker this record
    does not carry. That is this backbone's arithmetic and not a principle: a lab keeping AmpR
    holds three, and the method asks for the cargo freed whole and not for a count.
    """
    from mbio.enzymes import get_enzyme
    from mbio.sites import find_sites

    script = _script()
    made = script.entry_vector(dmx0001, puc57_kan)

    assert (len(made), made.topology, made.name) == (3163, "circular", script.ENTRY_NAME)
    counted = {
        enzyme.name: [(one.start, one.strand.name[0]) for one in find_sites(made, enzyme)]
        for enzyme in (*script.METHOD, get_enzyme("SmaI"))
    }
    assert counted["PmeI"] == [(493, "F"), (932, "F")]
    assert counted["BsaI"] == [(511, "F"), (916, "R")]
    assert counted["BsmBI"] == [(523, "R"), (904, "F")]
    assert counted["BbsI"] == []
    assert (counted["PaqCI"], counted["SrfI"], counted["SmaI"]) == ([], [(676, "F")], [(677, "F")])
    assert _cds(made, script.MARKER_IN).name == "KanR"


def test_the_entry_vectors_promoter_and_binding_site_leave_with_the_counter_selection(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """Both sit between the two entry sites, so what admits a cargo is what carries them off.

    This is the whole of the redesign. The parent drives ccdB from a backbone promoter through a
    backbone binding site and a 42-residue leader, which means a loaded vector drives the cargo
    too. Here the promoter and the binding site are inside the stuffer and ccdB is translated
    from the start codon it has of its own, so entry leaves a plasmid that reads nothing.
    """
    from mbio.sites import find_sites
    from synbio.igga.method import IGGA

    script = _script()
    made = script.entry_vector(dmx0001, puc57_kan)
    first, last = sorted(find_sites(made, IGGA.entry), key=lambda one: one.start)
    stuffer = range(first.start, last.end)

    for name in ("T7 promoter", "RBS"):
        drawn = next(one for one in made.features if one.name == name).segments[0]
        assert drawn.start in stuffer, name
        assert drawn.end - 1 in stuffer, name
    ccdb = next(one for one in made.features if one.name == "ccdB").segments[0]
    assert made.bases(ccdb.start, ccdb.start + 3) == "ATG"
    assert ccdb.start in stuffer
    assert ccdb.end - 1 in stuffer
    assert not [one for one in made.features if one.name in ("6xHis", "start codon")]


def test_the_reference_entry_vector_passes_the_shape_the_method_asks_for(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """The principles a lab's own backbone is held to, on the one this repo ships.

    The chopper aimed at the piece a round throws away leaves with it: the one SrfI site is
    inside the cassette, so the backbone carries none.
    """
    from mbio.enzymes import get_enzyme
    from mbio.sites import find_sites
    from synbio.igga.gate import check_entry_vector

    made = _script().entry_vector(dmx0001, puc57_kan)
    judged = check_entry_vector(made)

    assert [one.name for one in judged] == [
        "entry cassette",
        "donor release",
        "barcode chain",
        "BbsI sites",
        "blunt sites",
    ]
    assert {one.status for one in judged} == {"pass"}
    assert [one.check.value for one in judged] == [393, 393, 393, 0, 2]
    (srfi,) = find_sites(made, get_enzyme("SrfI"))
    assert made.covers(judged[0].findings[0], srfi.span)


def test_a_parent_carrying_its_own_blunt_site_is_refused(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """Nothing is taken out, so a parent already reading a chopper is named rather than edited."""
    import pytest

    from mbio.edits import insert

    stray, _ = insert(dmx0001, 3000, "GTTTAAAC")
    with pytest.raises(ValueError, match="PmeI"):
        _script().entry_vector(stray, puc57_kan)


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


def test_the_entry_region_carries_the_promoter_and_both_windows_a_backbone_cannot_supply(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """What a lab orders to make a plasmid an entry vector: everything both well primers read.

    Wider than the two blunt sites, and that is the point. The promoter that transcribes the
    counter-selection and the two windows the well primers anneal to all sit outside the
    PmeI-to-PmeI span, and no backbone has to supply them. A region ordered without them builds
    a vector whose ccdB is never transcribed and whose blunt sites nothing can judge.
    """
    from mbio.primers.placement import find_binding_sites
    from synbio.igga.gate import WELL_PRIMERS

    script = _script()
    made = script.entry_vector(dmx0001, puc57_kan)
    region = script.entry_region(made)

    assert (len(region), region.topology, region.name) == (653, "linear", script.REGION_NAME)
    assert region.sequence == made.bases(401, 1054)
    assert all(len(find_binding_sites(one, region)) == 1 for one in WELL_PRIMERS)
    assert [one.name for one in region.features if one.type == "promoter"] == ["T7 promoter"]
    assert script.PMEI_SITE in region.sequence


def test_the_entry_region_holds_both_blunt_sites_whole_wherever_its_edges_fall(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """Both blunt sites come back from a vendor whole, which is the one thing a backbone cannot.

    A digest fragment is cut mid-site, so a span that ended at a blunt cut would build a plasmid
    carrying no blunt site at all. The region now runs well past both sites rather than ending
    on them, so the property is asserted by counting sites rather than by reading the ends.
    """
    from mbio.enzymes import get_enzyme
    from mbio.sites import find_sites

    script = _script()
    region = script.entry_region(script.entry_vector(dmx0001, puc57_kan))

    assert len(find_sites(region, get_enzyme("PmeI"))) == script.BLUNT_SITES


def test_the_entry_region_spells_no_site_beyond_the_ones_it_is_made_of(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """Every site in the ordered DNA is one of the method's own, and nothing came along with it.

    The two choppers are a pair, the releasing and the entry enzymes two each, and `SrfI` is the
    parent's one site inside ccdB, which leaves with the counter-selection. Nothing of the round's
    other tube is in here at all.
    """
    from mbio.enzymes import get_enzyme
    from mbio.sites import find_sites

    script = _script()
    region = script.entry_region(script.entry_vector(dmx0001, puc57_kan))
    counted = {
        enzyme.name: len(find_sites(region, enzyme))
        for enzyme in (*script.METHOD, get_enzyme("SmaI"))
    }

    assert counted == {
        "BsaI": 2,
        "BsmBI": 2,
        "BbsI": 0,
        "PaqCI": 0,
        "PmeI": 2,
        "SrfI": 1,
        "SmaI": 1,
    }


def test_the_entry_region_dropped_into_a_backbone_rebuilds_the_shipped_vectors_cassette(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """The region is the specification's reference implementation: backbone plus it is a donor.

    A plain backbone carrying it passes the principles the method asks of an entry vector, and
    frees the same 393 bases on the same pair as the plasmid this repo ships. Only the blunt
    windows go unjudged, no primer that reads a well binding a backbone of filler.
    """
    from mbio.sequence import SequenceRecord as Record
    from synbio.igga.gate import check_entry_vector
    from synbio.igga.vector import released_cargo

    script = _script()
    shipped = script.entry_vector(dmx0001, puc57_kan)
    region = script.entry_region(shipped)
    backbone = ("TA" * 300)[:600]
    built = Record(backbone + region.sequence + backbone, topology="circular", name="rebuilt")

    judged = check_entry_vector(built)
    assert {one.status for one in judged} == {"pass"}
    span = released_cargo(built)
    assert span is not None
    assert built.bases(span.start, span.end) == shipped.bases(518, 911)


def test_the_entry_region_annotates_every_element_and_both_overlaps(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """Someone opening it should see what they are buying, overlaps included.

    One of them makes the span fragile to edit: the reverse well primer's footprint runs across
    the 5' end of the terminator, so trimming that terminator as a pET leftover would take most
    of the only site the reverse read has. Both are drawn, so the overlap is visible on a map
    rather than only written down.
    """
    script = _script()
    region = script.entry_region(script.entry_vector(dmx0001, puc57_kan))
    drawn = {
        one.name: (one.type, [(s.start, s.end) for s in one.segments]) for one in region.features
    }

    assert set(drawn) >= {
        "PmeI",
        "BsaI",
        "BsmBI",
        "SrfI",
        "RBS",
        "ccdB",
        "T7 promoter",
        "T7 terminator",
        "fwd well primer pad",
        "rev well primer pad",
        script.ENTRY_OVERHANG_NAME,
        script.SCAR_OVERHANG_NAME,
    }
    # Counted from the span's own first base: 401 off every coordinate of the vector.
    assert drawn["fwd well primer pad"] == ("primer_bind", [(0, 31)])
    assert drawn["T7 promoter"] == ("promoter", [(136, 156)])
    assert drawn["RBS"] == ("RBS", [(165, 195)])
    assert drawn["ccdB"] == ("CDS", [(195, 501)])
    assert drawn[script.ENTRY_OVERHANG_NAME] == ("misc_feature", [(117, 121)])
    assert drawn[script.SCAR_OVERHANG_NAME] == ("misc_feature", [(510, 514)])
    # The promoter and the binding site read inside the pair of entry sites, which is what makes
    # entry take them away; ccdB opens on its own start codon rather than on a backbone one.
    entering = sorted(
        s.start for one in region.features if one.name == "BsmBI" for s in one.segments
    )
    assert entering[0] < drawn["T7 promoter"][1][0][0] < entering[1]
    assert entering[0] < drawn["RBS"][1][0][0] < entering[1]
    assert drawn["RBS"][1][0][1] == drawn["ccdB"][1][0][0]
    # The reverse footprint runs across the terminator's 5' end: nine of its bases lie ahead of
    # it and twenty inside, so neither can be trimmed without taking some of the other.
    assert drawn["rev well primer pad"] == ("primer_bind", [(596, 625)])
    assert drawn["T7 terminator"] == ("terminator", [(605, 653)])
    assert "load-bearing" in " ".join(region.notes["Description"].split()).lower()


def test_the_entry_vector_draws_every_element_the_region_draws(
    dmx0001: SequenceRecord, puc57_kan: SequenceRecord
) -> None:
    """A map of the plasmid should name the method's own parts, not only the parent's.

    Someone opening the record picks a tube from it: which enzyme admits a cargo, which releases
    it, and which overhang each cut leaves. The region drew all of it and the plasmid drew none,
    so the two maps named different things.
    """
    script = _script()
    vector = script.entry_vector(dmx0001, puc57_kan)
    start, _ = script._region_span(vector)
    drawn = {
        one.name: [(s.start, s.end) for s in one.segments]
        for one in vector.features
        if one.name not in {"PmeI"}
    }
    region = {
        one.name: [(s.start, s.end) for s in one.segments]
        for one in script.entry_region(vector).features
        if one.name not in {"PmeI"}
    }

    assert set(drawn) >= {
        "BsaI",
        "BsmBI",
        "SrfI",
        "ccdB",
        "T7 promoter",
        "RBS",
        "T7 terminator",
        "fwd well primer pad",
        "rev well primer pad",
        script.ENTRY_OVERHANG_NAME,
        script.SCAR_OVERHANG_NAME,
    }
    for name, segments in region.items():
        assert drawn[name] == [(one + start, other + start) for one, other in segments]
