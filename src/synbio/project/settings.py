"""What one project run resolved, where each setting came from, and the build each stage reads.

A project states its proteins and nothing else it does not mean to change. Everything a stage
needs beside them is resolved here: the method's own dials, the positions the record names carry,
and the standing stock a lab keeps under the names the method gives it. A run that means to
change one states that one, and the export then shows the value beside where it came from
(`docs/adr/0032-the-project-resolves-each-stage-s-build.md`).

**A measurement is never a default.** What a lab measured on its own bench -- the one-pot
assembly's vector mass, the share of reads whose barcode still names its part, either cycle
count -- has no method value to fall back on, so a project that has not run the pilot leaves
those holes standing and one that has states them as overrides.

**Each stage reads a build naming only what that stage takes.** The settings resolve one whole
build and then hand fragment synthesis and the rounds a copy each, with the other stage's keys
taken out, so neither entry point asks a user for a key it never reads.
"""

import json
import os
from collections.abc import Mapping, Sequence
from dataclasses import KW_ONLY, MISSING, dataclass, fields, replace
from pathlib import Path
from typing import Any

from mbio import jsonfile
from synbio.dmx import ROUTES
from synbio.igga.plan import part_records
from synbio.igga.project import BUILD_SETTINGS, Build, build_from

#: What a setting reads as where the method itself chose it.
METHOD_DEFAULT = "method default"

#: What it reads as where this run stated it instead.
OVERRIDE = "override"

#: What it reads as where the proteins themselves said it.
FROM_PROTEINS = "the proteins"

#: What it reads as where a record of the lab's standing stock supplied it.
LAB_STOCK = "lab stock"

#: What one resolved settings file is written as, so a reader knows what it is holding.
SETTINGS_FORMAT = "liulab-mbio/project-settings/1"

#: What the resolved settings are called in a project directory.
SETTINGS_FILE = "settings.json"

#: The dials the method sets, under the build's own key names. Every one of them is a choice
#: about how the method is run, so each has a value here; a number somebody measured has none.
DEFAULTS: Mapping[str, Any] = {
    "name": "",
    "host": "human",
    "oligo_length": 350,
    "batch_size": 96,
    "completeness": 0.99,
    "validate_from": 0,
    "routes": list(ROUTES),
}

#: The suffixes a record of the lab's stock is read from, in the order a directory holding
#: several is read.
RECORD_SUFFIXES = (".gb", ".gbk", ".genbank", ".dna", ".fasta", ".fa", ".fna")

#: Each standing stock a project resolves, and the suffixes its copy is read from. The file's
#: own stem is the build's key with its underscores written as hyphens, so a lab keeps one
#: directory of stock and every project in it names the same records.
STOCK: Mapping[str, tuple[str, ...]] = {
    "vector": RECORD_SUFFIXES,
    "entry_vector": RECORD_SUFFIXES,
    "working_vector": RECORD_SUFFIXES,
    "carrier": RECORD_SUFFIXES,
    "primers": (".tsv",),
}

#: The stock without which no stage can run: the vector a round opens, and the one every part
#: is released from. The rest leave a stage's own hole where the lab keeps none.
STOCK_REQUIRED = ("vector", "entry_vector")

#: Every key a settings file may state: the build's own names, less the two the proteins
#: themselves say.
SETTABLE = BUILD_SETTINGS - {"positions", "parts"}

#: What only fragment synthesis makes something of, so the build the rounds read names none of
#: them: the rounds join parts that are already made.
SYNTHESIS_ONLY = (
    "parts",
    "primers",
    "carrier",
    "validate_from",
    "routes",
    "index_plate",
    "primer_plates",
    "bands",
)

#: What only the rounds read, so the build fragment synthesis reads names none of it. One dial:
#: the chance a round is sized for that none of its products is missing.
LIBRARY_ONLY = ("completeness",)

#: What a key reads as where its stage does not take it, which is how a copy drops one: its own
#: default on the build, read off `synbio.igga.project.Build` so that is the one place a default
#: is written.
_ABSENT: Mapping[str, Any] = {
    one.name: one.default for one in fields(Build) if one.default is not MISSING
} | {one.name: one.default_factory() for one in fields(Build) if one.default_factory is not MISSING}


@dataclass(frozen=True, slots=True)
class ProjectSettings:
    """Every setting one project resolved, where each came from, and the stage builds it makes.

    Parameters
    ----------
    build
        The whole of what this project chose, as one build. No stage reads it: each reads its
        own copy below, so a key belonging to one stage never reaches the other.
    proteins
        The FASTA the project started from, the one project-specific input.
    chosen
        Every resolved setting as a reader takes it, under the build's own key names.
    origins
        Where each of those came from: `METHOD_DEFAULT`, `OVERRIDE`, `FROM_PROTEINS` or
        `LAB_STOCK`.
    """

    build: Build
    _: KW_ONLY
    proteins: Path
    chosen: Mapping[str, Any]
    origins: Mapping[str, str]

    @property
    def name(self) -> str:
        """What this project is called, empty where nothing named it."""
        return self.build.name

    @property
    def positions(self) -> tuple[str, ...]:
        """The position groups the record names carry, in the order the rounds fill them."""
        return self.build.positions

    @property
    def synthesis(self) -> Build:
        """The build fragment synthesis reads: the whole, less what only the rounds take."""
        return _without(self.build, LIBRARY_ONLY)

    @property
    def library(self) -> Build:
        """The build the rounds read: the whole, less every fragment-synthesis input.

        The parts reach the rounds as a collection and never as a FASTA, so this build designs
        nothing and names nothing that designs: `synbio.igga.plan_igga` refuses one that does.
        """
        return _without(self.build, SYNTHESIS_ONLY)

    def exported(self) -> dict[str, Any]:
        """Return this run's settings as a reader takes them, each beside where it came from.

        A file is written under its own name and never under the path it was read from, so a
        settings a lab circulates carries no directory of theirs and one project exports the
        same bytes wherever it ran. The export is a record of the run and not an input to
        another: the files it names are the lab's stock, wherever that is kept.
        """
        return {
            "format": SETTINGS_FORMAT,
            "settings": {
                key: Path(value).name if key in _FILE_KEYS else value
                for key, value in self.chosen.items()
            },
            "origins": dict(self.origins),
        }


def resolve(
    proteins: str | os.PathLike[str],
    *,
    stock: str | os.PathLike[str] | None = None,
    overrides: Mapping[str, Any] | None = None,
    name: str = "",
) -> ProjectSettings:
    """Resolve every setting one project runs under, from its proteins and what it overrides.

    The positions come off the record names, the dials off the method, and each standing stock
    off `stock` -- the directory the proteins sit in, where the caller names none. An override
    replaces whichever of those it names. A setting written as ``null`` takes its key away
    instead, back to the method naming none, which is how a project asks for no read-back at
    all.

    Parameters
    ----------
    proteins
        The FASTA of every part, each record named for the position group it fills.
    stock
        The directory the lab keeps its standing records in. The proteins' own directory where
        this names none.
    overrides
        What this run states instead of the method's own value, under the build's key names;
        `read_settings` reads a file of them.
    name
        What this project is called. It overrides a name the settings file states.

    Returns
    -------
    ProjectSettings
        What this run resolved, where each setting came from, and a build for each stage.

    Raises
    ------
    ValueError
        If the proteins hold no record, if two records share a name, if a record's name carries
        no position group, if the stock directory holds no vector or no entry vector, or on any
        check `synbio.igga.project.Build` makes of the result.
    KeyError
        If a resolved setting names an enzyme or a codon usage table this package does not ship.

    Examples
    --------
    >>> resolve("parts.fasta").positions  # doctest: +SKIP
    ('N', 'DBD', 'C')
    """
    file = Path(proteins).resolve()
    where = Path(stock).resolve() if stock is not None else file.parent
    chosen: dict[str, Any] = {"positions": list(grouped_positions(file)), "parts": str(file)}
    origins = {"positions": FROM_PROTEINS, "parts": FROM_PROTEINS}
    for key, value in DEFAULTS.items():
        chosen[key], origins[key] = value, METHOD_DEFAULT
    for key, suffixes in STOCK.items():
        found = _stocked(where, key, suffixes)
        if found is None:
            if key in STOCK_REQUIRED:
                raise ValueError(_missing(key, suffixes))
            continue
        chosen[key], origins[key] = str(found), LAB_STOCK
    for key, value in (overrides or {}).items():
        origins[key] = OVERRIDE
        if value is None:
            chosen.pop(key, None)
        else:
            chosen[key] = value
    if name:
        chosen["name"], origins["name"] = name, OVERRIDE
    return ProjectSettings(
        build_from(chosen, file),
        proteins=file,
        chosen=chosen,
        origins={key: origins[key] for key in chosen},
    )


def grouped_positions(proteins: str | os.PathLike[str]) -> tuple[str, ...]:
    """Return the position groups the record names of `proteins` carry, as they first appear.

    A record is named for the group it fills and then for itself, the two parted by the first
    underscore: ``DBD_JUN`` fills ``DBD``. The groups come back in the order the file first
    names each, which is the order the rounds then fill them in.

    Raises
    ------
    ValueError
        If the file holds no record, if two records share a name, or if a record's name carries
        no group at all.

    Examples
    --------
    >>> grouped_positions("parts.fasta")  # doctest: +SKIP
    ('N', 'DBD', 'C')
    """
    found: list[str] = []
    for named in part_records(proteins):
        group, _, rest = named.partition(_GROUP_SEPARATOR)
        if not group or not rest:
            raise ValueError(
                f"the record {named!r} names no position group: a part is named for the group "
                f"it fills and then for itself, the two parted by {_GROUP_SEPARATOR!r}"
            )
        if group not in found:
            found.append(group)
    return tuple(found)


def read_settings(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Read what one project overrides, as JSON written under the build's own key names.

    Every stock a settings file names is resolved against the file's own directory, as a build
    file's own paths are. A key written as ``null`` comes back as ``None``, which `resolve`
    reads as taking that key away.

    Raises
    ------
    ValueError
        On a key no build is written with, on one the proteins themselves say -- ``positions``
        and ``parts`` -- or on a named file that is not there.

    Examples
    --------
    >>> read_settings("settings.json")["host"]  # doctest: +SKIP
    'human'
    """
    file = Path(path)
    data = jsonfile.read_object(path)
    jsonfile.refuse_keys(data, frozenset(), SETTABLE, "a project settings")
    given = dict(data)
    for key in STOCK:
        if given.get(key) is not None:
            given[key] = str(
                jsonfile.named_file(
                    file,
                    jsonfile.text(given, key, "a project settings'"),
                    key,
                    "a project settings'",
                )
            )
    return given


def settings_text(settings: ProjectSettings) -> str:
    """Return one run's resolved settings as the JSON a reader anywhere on disk takes."""
    return json.dumps(settings.exported(), ensure_ascii=False, indent=2) + "\n"


def write_settings(settings: ProjectSettings, path: str | os.PathLike[str]) -> Path:
    """Write one run's resolved settings to `path`, making the directory where it is not there."""
    file = Path(path)
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(settings_text(settings), encoding="utf-8")
    return file


def _without(build: Build, keys: Sequence[str]) -> Build:
    """Return `build` with each of `keys` back to what it reads as when nothing names it.

    A key every build states names no such value, so dropping one raises `KeyError` on it.
    """
    return replace(build, **{key: _ABSENT[key] for key in keys})


def _stocked(where: Path, key: str, suffixes: Sequence[str]) -> Path | None:
    """Return the lab's copy of one stock, or none where that directory keeps no such file."""
    stem = key.replace("_", "-")
    for suffix in suffixes:
        found = where / f"{stem}{suffix}"
        if found.is_file():
            return found
    return None


def _missing(key: str, suffixes: Sequence[str]) -> str:
    """Say which record a project looked for and under which names, naming no directory of theirs."""
    stem = key.replace("_", "-")
    return (
        f"the stock directory keeps no {key}: a project reads one from "
        f"{' or '.join(f'{stem}{one}' for one in suffixes)} there, and the directory is the "
        "one the proteins sit in unless another is named. A record kept anywhere else is "
        "named by the settings file"
    )


#: The settings whose value is a file, which the export writes under its own name alone.
_FILE_KEYS = frozenset({"parts", *STOCK})

#: What parts a record's name into the group it fills and the part's own name.
_GROUP_SEPARATOR = "_"
