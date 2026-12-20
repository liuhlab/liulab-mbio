---
search:
  exclude: true
---

# The project resolves each stage's build, and a stage reads only its own keys

A project owner states the proteins: every part as a protein record, named for the position
group it fills and then for itself. Everything else is resolved. The groups come off those
names, every dial off the method, and the lab's standing stock off the directory the proteins
sit in, each record under the name the method gives it — `vector.gb`, `entry-vector.gb`,
`working-vector.gb`, `carrier.gb`, `primers.tsv`. What a run states instead is an override, and
the export names every effective setting beside where it came from: the method, the proteins or
the shelf.

## Each stage gets a build naming only what it reads

One build served every stage before this. A run that only ordered fragments still stated the
chance a round is sized for; a run that only joined parts already in hand still named a proteins
FASTA it would never read. The keys a stage ignores are the ones a user gets wrong.

So the settings resolve one whole build and hand each stage a copy with the other's keys taken
out. Two keys moved from required to optional to make that possible:

| Key | Whose it is | What refuses its absence |
| --- | --- | --- |
| `parts` | fragment synthesis | either planner, where it designs a block from a protein |
| `completeness` | the rounds | `plan_igga`, which sizes every round to it |

That is the cost: a build is now valid for one stage and not another, and the type no longer
says which. The refusals carry it instead, so each names the key and why the work needs it.

The destination vector stays required of every stage. Fragment synthesis reads it for one thing,
the marker a read-back's plates are poured on, so both entry points pour the same plate. It is
shared rather than the rounds' alone, and leaving it required is what keeps them agreeing — as
the working vector's cargo enzyme, read before any block is designed, keeps them reserving alike.

## A measurement is never a default

A number a lab read off its own bench — the one-pot assembly's vector mass, the share of reads
whose barcode still names its part, either cycle count — has no method value to fall back on. A
project that has not run the pilot leaves that hole standing, and one that has states it as an
override. Only choices about how the method is run get a default.

## Considered options

- **A project settings file with its own key names.** A second vocabulary for the same
  twenty-five keys, and two readers to keep in step. The build's names are the names.
- **One flag per setting.** Twenty-five options on one verb, each paid for by everyone who reads
  the help. The four that a project states often are flags; the rest is one JSON file.
- **Ship the stock as package data.** The destination and the entry vector are rebuilt from
  deposited parents by scripts in `scripts/`, and which backbone a lab holds is the lab's. Stock
  is named, never shipped.

## Consequences

Resolving stock by file name makes a directory layout part of the interface. A lab keeping its
records under other names states them in the settings file, which is the same escape every
override takes.

A setting written as `null` takes its key away rather than replacing it. Without that a project
could not ask for no read-back at all, because the floor and the routes are stated together
and absence is not a value either one takes.
