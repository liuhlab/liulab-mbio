---
search:
  exclude: true
---

# A reference set's default is its provenance, never its records

Two reference sets mark a DMX well: the barcode kit and the index primers. Neither ships its
sequences — ADR 0020's first question sends both to a file the user holds. A reviewer still has
to say which copy a plan used, and a plan read from a clean installation has no copy at all. The
first attempt printed one line per run, `Reference version: Unknown`, which was true of every
plan and therefore told a reviewer nothing.

**So the method's own default for each set is a record of where a complete copy comes from —
the document, its edition, what a complete copy holds and how many records that is — and never
the records.** A run that reads the user's copy replaces the origin and adds the file's digest;
everything else in the record stands. The two sets resolve apart, so supplying one leaves the
other's record untouched.

## A set nobody has sourced carries no source

The barcode kit's document is published and open, so its record names it and its edition. The
index primers' is not settled: `docs/research/route-b-index-primers.md` section 7 leaves which
192 marks a lab buys to the bench, and no document has been confirmed. That record therefore
carries no source at all and reports `Unknown` for both the document and the edition.

Naming a likely one would be the worse failure. A reviewer reading `NEBNext E6440` beside a plan
would take the set as established, and nothing downstream would disagree. An honest `Unknown` is
what sends them to the bench decision that is really open.

## Coverage is counted, and an absent set is not a set of none

What a run holds is counted against a complete copy, so a short copy reads as `48 records of 96,
incomplete`. A run holding no record says what it does have instead — stock names the addressing
derives, or a plate the lab named — and never a count. That is what keeps a plate name from
standing in for the collection it came from.

## Considered options

- **Ship the barcode kit's 96 sequences.** The paper is open access, so this is allowed, and it
  would make one set resolve whole from a clean installation. It splits the two sets' mechanisms
  for one run's convenience, and the kit the bench holds is the one that matters: a lab working
  from a shipped copy would never notice its own plates differing from it.
- **An `extras` package holding both sets.** Same split, and it moves the question to whether
  the extra is installed, which no plan can see.
- **Leave the single `Reference version` row.** It is one line and it cost nothing, which is why
  it was written. It cannot distinguish the set whose source is published from the set whose
  source is undecided, and that distinction is the whole of what a reviewer wants.

## Consequences

A plan always reports a source, an edition, a scope, a coverage and an origin for every set the
route it plans rests on, and a clean installation reports four of those five. Supplying a copy is
still the user's job and no default closes that; what the default closes is not knowing which copy
a finished page was built from. A set whose source is later settled gains its document by editing
one record, and every page that cites it follows.
