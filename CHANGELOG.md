# Changelog

Every change worth knowing about, newest first. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Version numbers are CalVer tags
of the form `vYYYY.M.PATCH`, and the tag is where the version comes from — nothing here
sets one.

## [Unreleased]

### Added

- A whole project is planned from the proteins it starts with.
  `pixi run synbio project plan PROTEINS.fasta --out DIR` asks for one file — every part as a
  protein record, named for the position group it fills and then for itself — and resolves
  everything else: the groups off those names, every dial off the method, and the lab's
  standing stock off the directory the proteins sit in. It writes the resolved settings beside
  where each one came from, a stage directory each for fragment synthesis and the library, and
  one overview linking them. `--settings` states whatever this run means to change, under the
  build's own key names, and a setting written as `null` takes its key away. Each stage is
  written where it is read on its own, and the parts reach the rounds as a part collection, so
  `igga plan --collection` over that file plans the same library. `plan_project` is the same
  plan in Python.

- Fragment synthesis has a way in of its own.
  `pixi run synbio synthesis plan BUILD --out DIR` plans the blocks to order and the clonal
  stock each one makes when it closes into the DMX entry vector, and stops there: no round is
  simulated, no destination vector is retrofitted and nothing moves into a working vector, so
  the folder is a plan someone reads by itself. `--validate` adds the DMX read-back, on the
  routes and from the floor the build names; without it no read-back protocol is written at
  all. It reads the build file the old all-in-one `igga plan` read, and both stages reserve the
  same enzymes and draw each barcode from the same seed, so one build orders the same DNA
  whichever verb is typed. `plan_synthesis` is the same plan in Python.

- The fragments an iGGA library takes are ordered from a verb of their own, which hands the
  parts on. `pixi run synbio synthesis igga-plan BUILD --out DIR` plans the same order
  `synthesis plan` does, under the requirements iGGA puts on a part, and writes `parts.json`
  beside it: the **part collection** the library's rounds start from. It plans no round, no
  destination vector and no final transfer. The collection names no other file, so it is moved
  where the parts themselves are recorded and the library is planned from it there:
  `pixi run synbio igga plan BUILD --out DIR --collection PARTS`, which the new `--collection`
  option is for. `plan_synthesis(build, handoff=True)` is the same order in Python, and
  `SynthesisPlan.collection` the handoff on its own.

- A lab whose parts are already made can plan the rounds from them alone.
  `plan_igga(build, collection=...)` takes a **part collection**: one JSON file naming every
  part, the position group it fills, the block as synthesised, its barcode and where its own
  coding bases lie. The file names no other file, so it is read from wherever it sits and not
  from the directory a synthesis order was exported into, and `synbio.igga.collection` writes
  one as well as reads it. Nothing is designed from it: the plan is the iterative assembly and
  the final transfer, so it orders no block, writes no order sheet and no amino-acid change
  table, bills no synthesised DNA and reads no design back. The plate of parts becomes one more
  thing the bench holds before round 1. A build naming an input only fragment synthesis makes
  something of — a primer set, a carrier, a fragment-count floor or a read-back route — is
  refused beside a collection.
  `docs/adr/0029-a-part-collection-is-the-handoff-into-the-rounds.md` records what the
  collection carries, what it leaves to the build, and what that costs.
- Every plan says which reference data it used. For each set the route it plans rests on, a
  read-back page and its check report now name five things: the document the set comes from,
  that document's edition, what a complete copy holds, how much of it this run resolved, and
  whether the copy came from the method's own default or from the user. The DMX barcode kit's
  document is published, so its default names it. No document has been confirmed for the index
  primer collection, so its default reports the source and the version as unknown rather than
  naming a likely one. Neither set's sequences ship. A plate name, or a copy short of a complete
  one, is never reported as the whole set.
  `docs/adr/0030-a-reference-default-is-its-provenance.md` holds the decision.
- `plan_dmx` and `plan_igga` take `barcode_kit`: the 96 barcodes a run marks its wells with,
  as a file or as one already read. It overrides `LIULAB_SYNBIO_DMX_BARCODES`. The plan records
  which copy it read, and supplying one changes nothing about the other reference set.
- The published site has a page for each method the package plans: Golden Gate, Gibson,
  restriction and ligation, Gateway, primer design with its genome check, barcode sets, codon
  optimisation, and maps and figures, under one page that chooses between them. Each one prints
  the command, the line that command really prints, and links the files that run wrote.
- Eight more worked examples ship, every byte of them written by the command its page prints:
  the same two records joined by Gibson and by restriction and ligation, a Gateway BP and LR
  pair on a donor and a destination built from the published att sequences, a primer pair, a
  24-barcode set, GFP written for *E. coli*, and three drawings of pUC19 and the finished
  plasmid. `scripts/check_examples.py` compares all fourteen.
- A library build may name the carrier its parts are kept in, and the run then opens by seating
  all of them: one part a well, in a plasmid supplied linearised, with nothing added to join the
  two. `plan_igga` writes it as the first protocol of the chain and the rounds pool their donors
  out of its plate. A build naming no `carrier` holds its parts already and plans what it did
  before. `docs/examples/ap1-library` seats its 72 parts in pCR-Blunt II-TOPO.

- DMX has a way in of its own. `pixi run synbio dmx plan BUILD --out DIR` reads
  designs back one well at a time, from a plate a lab already holds and with no library run
  behind it. The build file names the designs sheet, the archive plate, the marking route
  and the fragment-count floor. The sheet is two columns: a name, and how many fragments the
  design was built from. No sequence is read, so any frozen stock can be read back. The run
  designs no DNA, so a protocol folder is the whole of what it writes.
  `docs/examples/ap1-readback` is one such run, over the AP-1 library's own cargo.
- A repo-local `dmx-readback` skill that calls `synbio dmx plan`, so a coding agent asked to
  read a plate of clones back reaches the read-back rather than the library planner. It states
  what the build file needs, the two marking routes and what each one costs, and it says in its
  own words that DMX is not iGGA: no round, no chopper and no T7 ligase belongs on a page it
  plans.
- Three more commands write files. `barcode-design` writes a part list's barcodes and the checks
  on them, `primers design` writes the order sheet and, on a genome, every amplicon the pair
  makes there, and `codon-optimize --out` writes the coding sequence and the codons it moved.
  Without `--out` it still prints, as before.
- A ligase joins some overhangs far more rarely than another does, and that costs colonies rather
  than product. `mbio.overhangs.on_target` reports how often the ligase a matrix measured
  joined each overhang of a set to its own partner, and names the ones below the rate NEB calls a
  strong pair. A library plan reads one where you point it at a matrix you hold, with
  `--ligase-matrix` and `--ligase-sheet` or the `LIULAB_MBIO_LIGASE_MATRIX` variable, and every
  round then carries that number beside its fidelity score. Nothing is chosen or ranked on it and
  the fidelity score does not move, so a build designs the same library with the file and without
  it. The matrix stays on your own disk; none of it ships here.
- The library protocol's bill carries the oligo pool, which is the largest thing a build buys:
  how many oligos the split spends, the vendor band each quantity falls in, and how much room is
  left in that band. With no price record loaded the count and the band are still what the design
  computes and the money cell is a hole, because nothing here is ever estimated.
- The AP-1 example ships the two sheets its pool is ordered from, `pool.tsv` and
  `pool-primers.tsv`, and the command that writes them now lists them with the rest.
- A library project says which of its designs are read back, and how. `validate_from` is a
  fragment count: every design built from that many pieces or more is read back one well at a
  time, and the rest stay polyclonal. Leave it out and nothing is read, which is the default.
  Set it to `0` and every design is read. There is no shipped floor — the measured curve gives a
  design's chance of a clean colony, not the chance worth paying to check. `routes` says which
  read-back routes read the wells, `"barcode ligation"` or `"index PCR"` or both, and the two
  keys are stated together. The protocol prints each design's chance beside the floor, so
  the number reads as a choice.
- The bench is sized from the designs actually read. The picked plates, barcode ligation's compression
  into 1536 wells, index PCR's index plates and the reagents all follow from that set, so a design
  the floor leaves out costs no well. Picking fills one quarter of a picked plate at a time, which
  is what makes a part-filled plate give full index plates: the AP-1 demo's 288 wells give three
  index plates at 96, not four at 72. `mbio.bench.plates.interleave` is the general move
  behind it.
- The AP-1 example reads its wells back both ways at once, and says how to pick one. Its
  project file names both routes, so the run writes a page for each and marks them as the two
  ways of one job: they take one place in the run, each page names the other, and the bench does
  one of them. What to weigh is on the way in — a fixed cost per run that falls as more designs
  share it, against one thermocycled reaction in every well. How many wells each route reaches
  does not decide it, and the page says so. Nothing in the code picks a way.
- Gateway cloning, end to end. `mbio.cloning.gateway.plan_gateway` and `mbio
  cloning gateway plan` take an insert and a destination vector and plan both reactions. Nothing
  is cut and nothing is ligated here: two att sites recombine, and the reaction rewrites the
  sites themselves. So there is no enzyme to pick and no overhang to score. There are three
  routes, and your files choose one. An entry clone you already hold plans the LR reaction
  alone. A fragment that already carries att ends plans the BP reaction first, and its entry
  clone feeds LR. `--amplify` designs the two attB primers for a plain gene and amplifies it
  onto those ends. `Plan.write` writes the four files every cloning plan writes, plus the entry
  clone as a fifth where the BP reaction ran.
- Both vectors are your own files. No vector list ships with this package, and none is planned.
  A vector is recognised by searching its bases for att sites, allowing one base to differ
  outside the core of a site and none inside the seven that decide which site it is. The
  supplier's own sites drift between products, so a stored copy would turn a working vector
  away. A record carrying no site is refused, and the message names every site it looked for.
- The junction is not clean, and the plan says what it costs. A whole att site lands at each end
  of the insert, so the clone gains 25 bases there. Where a tag is read through one of them,
  `--fusion` says which end, and the frame is judged there: two more bases at the front end, one
  at the back. The tail an attB primer carries is four G residues, the 25 bp site and those
  frame bases. Those G residues leave with the BP by-product, so the entry clone reads the same
  whichever route made it.
- The protocol names both strains, and it screens what it made. A donor and a destination vector
  carry ccdB, so each is grown in a strain that resists it, while the clone is selected in a
  strain it kills. A strain carrying F′ fails that check by name, because its `ccdA` cancels the
  selection. Whether a reaction plated on a resistant strain still counter-selects is stated
  nowhere, so that check carries no verdict rather than a pass. Every plan then screens colonies
  across both joins and designs sequencing primers reading in from outside each. There are two
  lanes and not three: the two att sites differ, so the insert cannot go in backwards.
- A `gateway/METHOD.md` behind the `molecular-cloning` skill, which now chooses between four
  methods on the same five things, with a `variants.md` beside it for the published routes this
  command does not plan. A docs page follows one Gateway job end to end.
- Classical restriction and ligation cloning, end to end.
  `mbio.cloning.restriction.plan_restriction` takes a vector and an insert, plans both
  digests and the gel that separates their fragments, works the ligation out in picomoles, and
  designs the colony PCR, the diagnostic digest and the sequencing that confirm the clone. It
  says what each junction now reads, because this method's join puts the enzyme's own site back,
  and it says whether those extra bases hold your reading frame. `Plan.write` writes the same
  four files every cloning plan writes. The second record may be the insert itself or the
  plasmid it is cut out of. One already carrying both sites is cut out and taken off a gel. One
  carrying neither is amplified first, with a spacer and the site on each primer tail.
- `mbio cloning restriction plan` on the command line, and a `restriction-ligation`
  method file behind the `molecular-cloning` skill, which now sends a job to this method instead
  of calling it unsupported.
- The enzyme pair is chosen for you when you name none. Every pair of the 18 shipped enzymes
  that cut inside their own site is weighed, and each rejected pair is kept with the one
  sentence that rejected it: no site in the vector, a site inside the insert, a cut vector that
  closes on itself, or a digest that throws away more of the vector than it keeps. What survives
  is ranked on the buffer, the temperature, the heat step and the host's own methylation first,
  then on how much of the vector it gives up and how much of the insert it carries whole. Name
  one or two enzymes and that pair is planned, or refused in the same words.
- One enzyme at both ends, and blunt ends, are planned rather than refused. The cut vector can
  then close on itself, so the plan adds a phosphatase step before the ligation. The insert can
  also go in either way round, so the colony PCR reads out of the insert itself and draws a lane
  for the reversed clone. Where the two ends cannot pair, that lane is left off: it was a lane
  for a plasmid that cannot exist.
- Gibson assembly, end to end. `mbio.cloning.gibson.plan_gibson` and `mbio cloning
  gibson plan` take a vector and up to five inserts, in the order they go round the product and
  either way round. Nothing is cut, so a part that reads a site for every Type IIS enzyme still
  goes in as it is. The vector is opened by PCR across the span the inserts replace, or handed in
  already linear. Each junction gets an overlap of the length and melting temperature the kit
  documents, carried as a primer tail by the part on the other side, so the junction spells only
  what the parts spell. `Plan.write` writes the same four files a Golden Gate plan writes. The
  protocol runs from the two PCRs through the DpnI digest, a column cleanup, a reading of each
  concentration, the assembly and the plate, and ends at the sequencing rather than at the
  transformation.
- The kit is yours to name, and it sets the numbers. `--product` takes NEBuilder HiFi, the Gibson
  Assembly Master Mix or In-Fusion, and the start of a name is enough. Each carries its own
  overlap rule, reaction, incubation, molar ratio and documented fragment count, read from that
  supplier's own manual. Nothing is borrowed from one supplier to fill a gap in another: where
  Takara publishes no melting temperature for an overlap and no picomole band, those checks say
  so instead of passing. So do an overlap's GC and how alike two overlaps are, which nobody
  quantifies for any kit.
- A short part can be built from oligos instead of amplified. `--route stitch` lays a linker, a
  tag or a short promoter out as oligos that overlap each other and tile both strands, assembled
  in the same tube. Two ceilings, and they differ: above 500 bases the plan refuses, because
  twelve 60-base oligos are the most the method allows; outside 60 to 150 bp it warns, the window
  the route is worth using in.
- Two fragments that share nothing can be joined by one oligo. `--bridge BEFORE:AFTER` designs an
  oligo carrying bases from each end, so neither fragment needs a tailed primer and an amplicon
  made for something else goes in as it is. Both kinds of oligo are rows of the one order sheet,
  with the job each does. Neither primes anything, so no threshold judges it and its row carries
  no verdict rather than a pass nothing measured. In-Fusion takes no single-stranded oligo, so it
  refuses both routes and names the kits that can.
- A `gibson/METHOD.md` behind the `molecular-cloning` skill, which now chooses between two
  methods on the same five things, and a docs page following one Gibson job end to end.
- Each shipped enzyme now names the buffer its supplier sells it in, as `Enzyme.supplied_buffer`.
  All sixteen multiple cloning site enzymes read `rCutSmart Buffer`, so any pair of them can be
  cut in one tube; BsmBI-v2 and BspQI read `NEBuffer r3.1`. The buffer belongs to the product
  rather than to the enzyme name, and each one was read from that product's own page.
- A map of a sequence record. `mbio.plot.draw_map` and `mbio plot map RECORD -o
  map.html` draw a `.dna`, GenBank or FASTA file as a circular map, written as one HTML page that
  opens offline. A feature keeps the colour its file gives it. One with no colour takes a
  default for its type that people with colour blindness can tell apart. A feature's name sits on
  its arrow when it fits there, curved along the circle and upright at the bottom. Any other name
  sits in a box outside the circle, and no two boxes overlap. Hovering over a feature shows its
  name, type, span and length.
- A map shows where each primer binds and where enzymes cut. A primer is drawn in purple and
  labelled with its span. By default the map names the shipped enzymes that cut the record once,
  in bold, each with the base it cuts after. `--enzyme` names others, and the map then shows every
  site each one cuts. `--no-features`, `--no-primers` and `--no-cut-sites` leave a layer off,
  `--hide-type` leaves out a feature type, and `--source` draws the `source` feature. `draw_map`
  takes the same choices.
- A map as a line. A linear record, every FASTA file included, is always drawn as one, and
  `--linear` opens a circular record into one, with `• • •` at each end. `--region` draws one
  stretch of a record as a line: a feature's name, or `START..END` as the map numbers bases,
  such as `2680..10` across the origin. The line keeps the record's numbering, and an enzyme is
  bold only if it cuts the whole record once. Features lie under the line, named inside or
  underneath, and the labels above rise in steps so none overlaps another. `draw_map` takes
  `linear` and `region`.
- A crowded map grows before it hides a label: pUC19 with all 99 of its unique 6+ cutters still
  shows every label. Past that size, enzyme sites hide first, then primers, then boxed feature
  names, and only where labels crowd one another. A name on its feature never hides. The map says
  what it hid at its bottom right, such as `3 enzyme sites and 1 primer are hidden`, and the page
  lists the names when you hover over it. `plot map` prints the same words after the files it
  wrote, and `Drawing.hidden` gives each hidden label.
- A map as a PNG or a PDF, which looks the same on any computer, with no font installed. Name
  the file `map.png` or `map.pdf`; `-o` takes several files in one run, and `--dpi` sets the
  PNG's resolution, 300 by default. The letters are drawn as shapes, so the text in them cannot
  be searched or copied.
- The bases beside the map, as SnapGene's Sequence tab shows them. `--sequence-view` sets the
  record out in rows of 60 bases, or as many as `--bases-per-row` says. Each row has a ruler, both
  strands with a tick at every base between them, and the number of its last base at its right.
  `--one-strand` leaves out the bottom strand. Features lie under the bases as bars, and every
  coding sequence shows its protein under its bases in three-letter codes, with each stop in red.
  A region keeps the record's numbering. The page shows this view up to 100,000 bases; past that,
  name a region. A PNG is one image with this view under the map; one too big to make stops with
  an error that asks for a region or a PDF. A PDF has the map on its first page and the rows on
  the pages after, each page as many rows as fit, so a long record prints. `draw_map` takes
  `sequence_view`, `bases_per_row` and `both_strands`.
- Switches on the page. Features, primers and cut sites each have one, and so does each feature
  type. A switch shows or hides them where they are, so no label moves. `--no-features`,
  `--hide-type`, `--source` and the others now set what the page shows first, and a PNG or PDF
  still leaves out what they switch off. A circular record drawn whole flips between a circle
  and a line at the top right, and `--linear` shows the line first. A click on a feature, primer
  or cut site highlights it. The notice of hidden labels counts only those whose switches are on.
- Primers and cut sites in the sequence view. Each primer is an arrow beside the strand it copies.
  Its 5' tail bends away from the bases, and each base it does not pair with is marked in red. Each
  cut is drawn through both strands, so you can see the overhang it leaves. The enzymes that cut
  there are named above it, one name a line, in bold if they cut the record once. The view shows
  the same enzymes, layers and feature types as the map.
- The map and the sequence view work together on the page. The page carries the sequence view of
  up to 100,000 bases behind a Sequence switch at the top right, and `--sequence-view` turns it on
  from the start. Each view scrolls on its own. A click on a feature, primer or cut site in one
  view highlights it in both, and scrolls the other view to it. Both strands shows or hides the
  bottom strand without moving anything else, and `--one-strand` hides it from the start. Hover
  over a base to see its position. Drag over bases to select them: the page shows the stretch as
  `start .. end (n bp)`, and copying, or the Copy button, puts the top strand's bases on the
  clipboard. Nothing on the page changes the record.
- The page fits its width. Where full rows of the sequence view would shrink beside the map, the
  page shows rows half as long. On a narrower page the view goes under the map, which then takes
  at most 40% of the height, and the rows scroll below it. The bases keep their size either way.
- The map zooms. Use the Zoom slider above the map, or Ctrl or ⌘ with the wheel, which is also
  how a trackpad pinch reaches the page. The circle grows up to eight times about the pointer,
  text and all. The line is drawn again at two, four and eight times its length, so its text
  keeps its size, labels hidden for want of room come back, and the scale numbers more often.
  Each step's notice says what that step hid. Drag to move around a zoomed map, and Reset shows
  it whole. The circle and the line each keep their own zoom, and a printout shows the whole map,
  unzoomed. A PNG and a PDF are the same as before.
- Dragging across bases past the top or bottom of the sequence view scrolls it, faster the further
  past you go, and the selection follows.
- A repo-local `plot-map` skill that calls `plot map` and `draw_map`, so a coding agent asked to
  show a record hands back a map.
- A Golden Gate plan picks the codons of the host the part is for: `plan_assembly` takes
  `codon_table`, `goldengate plan` takes `--codon-table`, and a plan that has to propose
  domestication names the codons it would move to. The strain the protocol transforms is still
  `--host`, and still *E. coli*.
- A barcoded library of protein combinations, built in rounds rather than one pot.
  `mbio.library.plan_library` takes lists of proteins, or coding DNA, with a scheme and a
  destination vector. It picks the overhang standard that costs the proteins fewest changed
  residues, writes each part's synthesis sequence with its own barcode, fits a vector that cannot
  be opened yet, simulates every round, and counts the colonies a round needs for the coverage
  asked for. `LibraryPlan.write` puts the synthesis order sheet, the barcode table, the
  amino-acid change table, a record for each round, the assembled product, the protocol as JSON
  and the page rendered from it in one directory.
- `mbio library plan` on the command line, and a repo-local `protein-assembly` skill that
  calls it.
- Writing DNA for a protein, and choosing its codons for a host while clearing sites it must not
  spell (`mbio.translate`); and barcode sets held a set distance apart
  (`mbio.barcodes`). Each has its own skill, `codon-optimize` and `barcode-design`,
  because both are wanted outside a library build.
- SrfI and PmeI join the shipped enzymes, rebuilt through the enzyme-data builder.
- Two research notes: the library method with every number sourced to the paper it comes from,
  and whether a barcode set needs limits on GC and on repeated bases. The second measured the
  evidence rather than following custom, and the answer is a cap on repeated bases and no GC
  band at all.
- Golden Gate cloning, end to end. `mbio.goldengate.plan_assembly` takes a vector and
  any number of inserts, picks a Type IIS enzyme with no site in the parts, designs the whole
  overhang set, checks every primer, simulates the assembly, and designs the colony PCR and
  sequencing that confirm the clone. `Plan.write` writes the annotated product, the primer
  order sheet, the protocol as JSON data (`write_protocol`), and an interactive HTML bench
  protocol rendered from that data, whose order sheet carries each oligo's verdict, and says
  which check fired and what it measured.
- `mbio goldengate plan` and `mbio protocol render` on the command line, and a
  repo-local `golden-gate-assembly` skill that calls them.
- SnapGene `.dna` read and write, with editing that carries features and primer binding sites,
  under one 0-based half-open coordinate model shared by every module.
- Restriction enzyme, codon usage and ligation fidelity data, each rebuilt by a script in
  `scripts/` and sourced in a note under `docs/research/`.
- Codon usage for human and mouse, beside *E. coli* K-12: `codon_usage("human")` and
  `codon_usage("mouse")`. Each counts one coding sequence per protein-coding gene, the one
  GENCODE marks as canonical, on hg38 and mm39.
- Primer design and evaluation against NEB's published rules, per polymerase.
- Fidelity scoring against a ligase matrix the user holds, by `--ligase-matrix` or
  `LIULAB_MBIO_LIGASE_MATRIX`. Nothing from that archive ships here.
- Docs: a walkthrough of GFP into pUC19, with the plan it writes published as a live example.
- Docs: five reference pages, each written for a lookup rather than a tour of the modules.
  `reference/python.md` names the 61 calls a script makes, grouped by the job they do, and each
  heading prints the import line to copy. `reference/cli.md` documents every verb of both
  commands, its arguments and the files it writes, and a test holds that list to the apps
  themselves rather than to anything they print. Three lookups join them: what a ligation
  fidelity figure predicts and which enzyme stands in for which where nobody has measured one,
  the shape of the DMX barcode kit, whose 96 sequences you hold your own copy of, and what
  ships with the package against what it reads from your disk.

- Every DMX read-back PCR is checked for the product it has to make, where the molecules are
  available. The planner published the three barcode-ligation primer pairs and screened each
  cargo for a well primer's binding site, and neither says whether a pair makes the product the
  read needs. `check_readback` now predicts each of the four reactions a design is read by: the
  index PCR on the whole loaded plasmid, backbone included, and the three barcode-ligation reads
  on the closed barcoded molecule, which `barcoded_template` chains from your own kit file and
  the design. It runs in the stage that plans the read-back, which is the stage its order sheets
  are written behind. The intended product is the one that reads across the design, so a second product
  is caught even when it is exactly as long. A proven second product, or no product at all,
  fails and stops the order export; one needing a mismatch warns. A binding site facing nothing
  on the same molecule is no product. A reaction whose template this run has no input for reads
  `NO VERDICT` and names what was missing, so a read-back planned from design names and
  fragment counts alone still plans and still reports — `readback_coverage` writes that
  statement on a clean run. The AP-1 example's verdicts, primers, oligos and order are
  unchanged, and all 288 of its read-back judgements pass.
  `docs/adr/0035-a-read-back-product-is-predicted-on-the-molecule-the-well-holds.md` holds the
  decision, the measurement behind the closed template, and what it does not catch.

### Changed

- **`synbio igga plan` now joins parts that are already made, and nothing upstream of them.**
  It needs `--collection`, the `parts.json` that `synthesis igga-plan` or `project plan` writes,
  and it plans the rounds and the final transfer alone: no block is designed, no DNA is ordered
  and nothing is read back. Typed the old way, with a build alone, it plans nothing, exits 1 and
  names the two verbs that start from proteins — `project plan` for the whole run,
  `synthesis igga-plan` for the fragments — rather than quietly writing the downstream half of a
  run that was meant whole. No flag brings the old behaviour back. `--kind` and `--pattern` are
  gone from this verb with the parts FASTA they read; both are still on `synthesis plan`.
  [Where to start](https://liuhlab.github.io/liulab-mbio/projects/starting-points/) maps each
  starting point to its verb and each old use to what to run now.
- **The published AP-1 example starts at the project entry point.** It is written by
  `synbio project plan docs/examples/ap1-library/parts.fasta`, from the 72 grouped proteins and
  an overrides file holding the four things this lab measured, and it lands as `settings.json`,
  `overview.json`, `overview.html` and one directory a stage: `synthesis/` for the order and the
  pool, `igga/` for the rounds and the transfer. Every sheet and record is byte for byte what
  the old all-in-one command wrote, in its stage's directory rather than loose in one. A link
  into the example moves with it.
- A build names only what the stage reading it takes. `parts` and `completeness` are now
  optional: a plan made from parts already in hand reads no proteins FASTA, and an order
  planned for no library sizes no round. Either planner refuses a build that reaches the work
  needing the key, naming it.
- Planning a library is faster, and plans the same library. A plan designs its read-back primer
  pairs once rather than on every ask, a primer tail is built once an argument set, and the
  residue a junction shares with its host's codons is read once. Every library plan gains, and
  one writing its files or reading its chain twice gains most.
- The word cap on an agent-facing document now counts the whole file — tables and headings
  included, code fences and front matter not — and `conformance` counts it instead of vale,
  which reads a table as zero words and so had held a 2,250-word `AGENTS.md` to a measured 999
  against a cap of 1,000. Each cap is a number in `[tool.liulab.agent-docs]` rather than a rule
  in `styles/Lab/`: 1,000 for `AGENTS.md`, 1,200 under `skills/`, 1,500 for `docs/agents/` and
  600 for an ADR. The last two are higher than the caps they replace, because counted honestly
  the old numbers failed 14 documents already in the repo. `docs/adr/0028` records the trade.
- Tests now have time limits: 2 seconds for any one test and 45 seconds for the whole run,
  set in `pyproject.toml`. A test marked `slow` is exempt from both and runs only with
  `pixi run test-slow`. `pixi run check` now runs the tests even when an earlier step fails,
  so one run reports every failure. CI is one job that runs only on pull requests that are not
  drafts, and no longer runs again after a merge to `main`.
- Primer design is much faster, and still chooses the same primers. A candidate is checked for
  hairpins, dimers and binding elsewhere only while it could still be the one chosen, and a
  pair checked once is not checked again. Every plan that designs primers gains, the library
  plans most.
- Every bench page the package writes now reads the same way, whichever method wrote it. Its steps
  sit in named groups, so a reader sees the shape of the job before the first step, and the
  numbering still runs straight through. A note, a caution and a troubleshooting row each carry
  the document they were read from, so the page links the manual and the sentence keeps the reason
  without the vendor's name inside it; a sentence that only told the reader what to do is an
  instruction now, where it belongs. What a run leaves on disk follows its length rather than its
  name: a run of one protocol writes `protocol.json` and `protocol.html` side by side, and a run
  of several writes the folder of linked pages it always did. So `synbio dmx plan` writes two
  files where it wrote a folder of five, and the four cloning plans are as they were. Every
  cloning reaction now shows the molecule it makes, with what the reaction joined lit: the Golden
  Gate assembly, the Gibson incubation, the ligation, and both Gateway reactions. And every plan
  draws on its product each primer it designed, colony PCR and sequencing primers included, so the
  record you open carries the whole sheet and not only the pair that made the insert.

- The documentation site is arranged by what a reader is doing: Home, Methods, Protocols,
  Projects and Reference. A page is named for the thing it covers, so the menu now lists what
  the package ships. Protocols is a catalogue of the bench procedures it writes, with two pages
  under it on reading one and changing one. Projects holds the two methods this lab runs end to
  end. `Highly parallel DNA synthesis and assembly` becomes a page for iGGA and a page for DMX,
  each taking its worked run from the example it already had, and the specification behind both
  moves to the note that holds its evidence.

- What one library run chooses is a **build** everywhere, as it already is for a read-back:
  `LibraryPlan.build`, `plan_igga(build, ...)` and every `build=` the gate takes. A project is
  the chain of protocols a build writes, and nothing else. The file a user writes keeps the
  name `project.json`, so no build file has to move.

- A protocol now fails its own check when a number is missing only because nobody read the
  document that gives it. Every other missing number leaves the check with no verdict, as
  before: a number a bench settles, one the lab's own shelf settles, one a price list settles,
  and one nobody has published are all things a finished plan keeps rather than guesses. The one
  number that was waiting on a document is now filled. The index PCR that reads a well back
  prints 0.25 units of Taq, from the 5,000 units per millilitre the supplier states in its own
  specification sheet for the enzyme. The page names that sheet beside the number.

- The combinatorial library pipeline is named after its method rather than its product:
  `synbio.igga`, with `plan_igga` as its way in and `synbio igga plan` on the
  command line. Every cloning pipeline already names its way in after the method —
  `plan_assembly`, `plan_gibson`, `plan_restriction`, `plan_gateway` — and iGGA is what this one
  does. Nothing else changed: the same modules, the same tests, the same files written with the
  same bytes. "Library" still names the product everywhere it means the pool of constructs.
- The combinatorial library pipeline moved to `synbio`, the package for one named
  method's pipelines. It fixes one method's enzymes, stuffers and round order, so it sits on
  synbio's side of the boundary. Nothing was rewritten: the same eleven modules, the same tests,
  the same files written with the same bytes. The command is now `synbio library plan`
  rather than `mbio library plan`, and the import path moves with it:
  `synbio.library.plan_library`. `mbio` imports nothing from `synbio`.
- A plate step now names the medium the drug needs, and reads a marker the table does not know.
  `mbio.bench.phenotype` gained the markers Gateway's vectors carry: kanamycin, Zeocin
  and spectinomycin. Zeocin only works in low-salt medium, so `Phenotype.medium` sits beside the
  antibiotic and every method's plate step reads it. A resistance gene the table cannot name is
  now found anyway and named on the plate, rather than left out. A marker inside the piece a
  reaction throws away is skipped, because it is not what the plate selects.
- A check on a protocol page may now carry no verdict, and the page shows it as `no verdict`.
  A check with no verdict used to be dropped from the page, which read as though nobody had
  asked the question. It now gets a badge of its own, in a muted colour, with the reason and
  what to go and look up beneath it. This holds for any protocol, not only a cloning one. The
  first check to use it asks whether two restriction enzymes can share one tube: the package
  knows the buffer each is sold in, and where those differ, answering needs figures for how much
  activity each keeps in the other's buffer, which nothing this package may ship states.
- An insert with no room for a junction primer no longer stops a colony PCR being designed. A
  junction primer anneals 100 bases inside the insert, so a linker or a tag is too short to hold
  one. `mbio.bench.validation.colony_pcr_check` used to refuse; it now leaves that primer
  off, keeps the flanking pair that reads across the junction, and says the gel cannot tell an
  insert that short from one the wrong way round. Golden Gate plans of a short insert are
  designed rather than refused for the same reason.
- The cloning methods are grouped under one verb. `mbio goldengate plan` is now
  `mbio cloning goldengate plan`, and `mbio cloning --help` lists the methods this
  package plans. `mbio library plan` is unchanged. The import path moves with the verb:
  `mbio.cloning.goldengate.plan_assembly`. The plan writes the same four files, with the
  same names and the same bytes. The `golden-gate-assembly` skill is now `molecular-cloning`,
  which picks the method for the job and reads `golden-gate/METHOD.md` once it has.
- Barcode sets are designed on an indel-aware distance by default. `mbio.barcodes` takes
  the metric as a dial: `sequence-levenshtein`, which counts a lost or gained base, or `hamming`,
  which counts mismatches and cannot see one. Measured over the 11-mer space, between 19% and
  46% of the single deletions of a Hamming set read as another barcode of the same set, against
  none of an indel-aware one; the indel-aware rule costs about one base of barcode length at a given set
  size, rejects nothing in the published set, and every set it designs is a Hamming set too.
  `deletion_ambiguity` reports that share for any set, and a library protocol now prints it where
  the barcode block is read back. A library plan draws different barcodes than it did, the same
  seed still returning the same ones. `docs/research/barcode-design.md` section 10 is the
  measurement and the reasoning.
- Each designed oligo is judged by what it is for, and `plan_assembly` takes its thresholds for
  each role. A sequencing primer passes from 16 bases, the length of Genewiz's own M13F primer,
  while a PCR primer still needs 18. A design picks the primer length that warns least on
  length, GC, GC clamp and Tm. A band no published rule sets, such as the GC clamp, reads as
  proposed on the order sheet.
- The import packages and the two commands are now `mbio` and `synbio`. Every `liulab_mbio` and
  `liulab_synbio` import becomes `mbio` and `synbio`, and `pixi run liulab_mbio …` becomes
  `pixi run mbio …`. There is no alias and no deprecation period. The distribution is still
  `liulab-mbio`, so nothing about installing changes, and the `LIULAB_MBIO_*` and
  `LIULAB_SYNBIO_*` environment variables keep their names.

### Removed

- The template's placeholder `greet()`, its CLI verb and its test.

### Fixed

- The oligo pool's specificity check runs again, where the pool now is. Fragment synthesis took
  the pool and its order sheet over, and the check stayed with the library planner, which designs
  no pool from a part collection. So nothing ran it: the published synthesis report carried no
  amplicon row, and the order sheet was written on a check that never happened. The
  fragment-synthesis plan now judges every amplification its pool is pulled apart by, and its own
  report carries both amplicon rows beside the sheet they block. The AP-1 example's primers,
  oligos and order sheet are unchanged, and all 73 of its tubes pass.
- A project overview no longer reads as though every check was judged. Each stage's verdict came
  from the gate's checks alone, where a check with no verdict counts as a pass, while the stage's
  report also carries each protocol's own audit. A stage whose report showed three checks that
  nothing could judge was summarised as `PASS`. Every verdict on the overview is now read off the
  rows that report is written from, and it says how many of them carry no verdict at all:
  `PASS, 3 NO VERDICT`. `overview.json` gains an `unevaluated` count for each stage and for the
  project, so its format marker now reads `project-overview/2`.
- A read-back planned on its own writes its check report, a clean run included. The standalone
  `synbio dmx plan` used to write `checks.html` and `checks.json` only where a check had failed,
  so on a run where nothing failed a check the plan could not judge was stated nowhere: the
  published read-back example shipped neither report. Both are now written every run, before any
  sheet, so a `NO VERDICT` row and its reason are read off the page rather than off a missing
  page. A failed check still stops the command with no order written.
- A fragment-synthesis plan no longer asks for work no round does. Planned on its own, its
  Fragment assembly page wanted one outgrowth per round. It also named the destination vector's
  antibiotic on the selective broth and plates, while the step beside it spread each design on
  the entry vector's plate. One plate, two antibiotics. The page now asks for one outgrowth per
  design and reads its plate off the entry vector. A library plan runs rounds and opens a
  destination, so every word of its own pages is what it was.
- An oligo pool is checked for PCR specificity before its order sheet is written. The planner
  read each oligo's layout, its cut sites and its filler. It took no notice of which templates a
  primer pair met in the tube, so a pool passed in which one block's PCR2 pair copied a block
  belonging to another design. Every amplification is now judged where it runs: each PCR1
  against the whole ordered pool, each PCR2 against its own batch alone. So a gene primer reused
  in a second batch is no fault, because the two batches never share a tube. An amplicon is named
  by its template and both its ends, so an unintended one is caught even when it is exactly as
  long as an intended one. A binding site with nothing facing it is no amplicon at all. A pair
  that copies a block it was not given, or that copies nothing on its own block, fails. The
  report names the tube, the two primers, the oligo and where on it. The check searches for exact
  matches, and a caller who asks for near matches gets them as warnings rather than failures. The
  AP-1 example's primers, oligos and order sheet are unchanged, and every one of its 73 tubes
  passes. `docs/adr/0031-pool-specificity-by-amplicon.md` holds the decision and what it costs.
- A barcode is held clear of stop codons in every frame a construct reads it in, not one.
  `BarcodeRules.phase` now takes the frames a barcode is read in, and `--phase` repeats once per
  frame. An iGGA barcode is read twice: at phase 1 in the assembled library, and at phase 0 on
  the DMX entry vector a part is validated on. Four of the AP-1 example's 72 barcodes spelled a
  stop in that second frame, and there the stop stood between the vector's start codon and its
  6xHis tag, so the validated clone made an untagged protein and nothing said why. The worked
  example's barcodes are redrawn, and 48 of its 72 blocks now read the tag — the other 24 end a
  chain, which the method holds one base past whole codons, so no tag on that vector can read
  both them and the rest.
- An assembly well is weighed at its own block. A build that orders its blocks whole used to
  weigh every well from the mean of all the block lengths. A short block then got far too much
  DNA, and a long one far too little. The step now prints one reaction table for each block
  length, headed by that length, and a well takes the table its own block belongs to.
- The fix for a short block now matches the route that made it. A build ordering its blocks whole
  was sent to check a PCR2 lane, and that route runs no PCR. It is now told to check the block's
  length against its order sheet and set the well up again from its own tube. A build pulling its
  blocks out of a pool still reads its PCR2 lane.
- No read-back step draws a figure any more. The marking step drew the entry vector's empty
  cassette with the stuffer lit, and a picked well holds that stuffer no longer, so the caption
  had to say so. Reading a well cuts and joins nothing, so no step of a read-back has a change
  to show.
- The barcode ligation says where its cycling comes from. The published method holds that
  reaction at one temperature for an hour; this plan cycles it, as any Golden Gate is run. The
  step now carries both, the published hold and the ligase master mix's own program, each with
  the document it is read from. The equipment the route asks for names a thermocycler that takes
  the 1536-well barcoding plate, which a cycled plate needs and a one-temperature hold does not.
  The page comparing the two read-back routes no longer credits this one with needing no
  thermocycler, which is the published route's advantage and not this plan's.
- A round's destination is judged on the digest that opens it. It used to be judged on blunt
  sites beside the cuts the releasing enzyme makes, and that digest runs on the donor rather
  than on the destination, so a destination correct for the round it runs in was refused
  outright. It is now judged on the piece the internal enzyme frees: one blunt site inside that
  piece, and none outside it. Every destination is judged that way, not only one the primers
  that read a well bind.
- A cassette built on an enzyme whose cut falls inside its own site is refused, and the refusal
  says why. Such an enzyme used to be padded with filler in silence, and the cassette was built
  with that cut in the wrong place.
- A library protocol's citations name the paper's own heading. The notes on the digest, the
  ligation and the outgrowth pointed at a subheading nobody could check. Each now names the
  heading that was read, and the passage inside it.
- A primer design whose length band allows an annealing region over 60 nt, the longest primer3
  aligns, is refused at the call with an error naming the band. `design_primer`, `design_pair`
  and `ranked_pairs` all refuse it the same way. Before, such a design could end in a primer3
  error partway through, or return a primer whose longest candidates were never judged.
- A primer you already hold, with an annealing region over 60 nt, is judged instead of ending
  in a primer3 error. `evaluate_primer` finds its off-target sites on the region's 3'-terminal
  60 bases, and the genome check melts each site on those bases while its search and amplicons
  still span the whole region. Each check says so wherever it melted a site on those bases. `find_priming_sites` and
  `find_off_target_sites`, which report primer3's numbers for the exact sequence they get,
  refuse one over 60 nt with an error naming the limit.
- Drawing a map into a directory that is not there makes it, as every verb taking an output
  directory already did. `mbio plot map RECORD -o figures/map.pdf` used to end in a traceback.
- No Gateway clone is drawn with the site it no longer carries. The piece that moves brings the
  far half of its own att site along, and the old name was kept over bases the reaction had
  renamed, so an expression clone's map read `attL1` across part of its attB1. A recombination
  site the reaction has named in full is now the only one drawn there; every other annotation
  inside those 25 bases is left alone.
- A handling rule now reaches every page that handles the thing, not only the page that makes
  it. A rule hangs on the item a protocol hands over, so the protocol thawing a single-use
  primer plate states what it may never do just as the protocol pouring it does.
- No library page now says an enzyme has stopped cutting a record it still cuts. Each round's
  prep counts the sites its own product carries, the final assembly says the cargo enzyme cuts
  only the cassette it opens, and the AP-1 maps name the four enzymes the method turns on, which
  cut twice and so were drawn on none of them.
- A position printed for a reader counts from 1, as a span already did. Every junction,
  site and locus a bench page, a check or a summary line names is converted through
  `mbio.sequence.position_text`, and a genome locus reads `NAME:START..END`, the
  spelling `--region` takes.
- A run's bill tells the whole truth about money. Every reagent a protocol names is a row, with
  a charge where the record prices it and a declared hole where nothing does, so no item is
  passed over in silence. Money prints to the cent, and the column adds up to the total under
  it. A library build now states the working vector's mass alone: the release is never purified,
  so the digest fixes the cargo against it and a build can no longer ask for a ratio its own
  release contradicts.
- An amplicon found across a circular genome's origin reads round it: `pUC19:2677..481`,
  rather than an end counted past the sequence's length.
- The library run's pages no longer state a figure the package already computes. The equipment
  list carries one row per designed read, naming the span that read must cover in one read;
  the pool's concentration floor and the digest table that uses it are one number; the
  stuffer's two lengths are named as the whole and the excised core they are; and no page
  cites a kit the run never buys.

- A library read states what it must carry and names no instrument. The designed reads no
  longer class their amplicons as a long or a short read, the primer sheet loses that column,
  and every step that sequences one reads alike. No library prep is named for any of the three
  reads: which one a lab runs follows from the sequencer it owns, so the run ends with that
  held open and its holes check reads `no verdict`. The reasoning is in
  `docs/adr/0045-the-method-states-what-a-read-must-carry-and-the-instrument-is-the-labs.md`.
- A PDF page of the sequence view is now as tall as the rows on it. A short view used to be
  padded to A4's proportions, leaving two-thirds of the page blank.
- The library run's last page is one the bench can work. It names the record the plan now writes
  for the working vector with its ccdB cassette in, gives the one-pot assembly a reaction table
  carrying the cargo's own mass, buys one aliquot and one cuvette per pulse rather than per
  round, and names the plate the final transfer selects on.
- A feature now grows over new bases only where it has bases of its own either side of the
  edit, so a round's internal stuffer no longer reads over the whole cargo that replaced it.
- Bench text reads as the bench reads it: a count and its noun agree, so no page prints
  `tube(s)`; a span printed for a reader counts from 1 and includes its last base; and a
  protocol's materials table lists what its own steps reach and nothing else.
- A whole-number headroom on a bill row reads `350 length` again, not `350.0 length`. The
  quantity reached it as a float, and the trailing zero showed on every row carrying a band.
- The reversed-insert lane of a colony PCR is now read off a plasmid that can exist. The lane
  used to come from the product with its insert turned over in place. At an end with an overhang
  the two strands stop at different bases, and that put the overhang's bases on the wrong side of
  the join. The band was then off by the overhang, 231 bp where the real clone gives 227 with
  EcoRI. Now restriction and ligation turns the cut insert over and ligates it in, as the bench
  does.
- Golden Gate and Gibson no longer draw a lane for an insert the wrong way round. Neither can
  make one: no overhang in a Golden Gate set pairs with another backwards, and a Gibson insert
  shares its bases with the vector one way round only. With no orientation to tell, the colony
  PCR's reverse primer sits as close to its junction as the forward one, so both plans' bands
  are shorter than before.
- A plan no longer refuses a record that has a feature or primer across its origin when it has
  to read that record from the other strand. SnapGene often writes such a feature. Restriction
  and ligation refused any plasmid like this that an insert was cut from. Golden Gate and Gibson
  refused one given as an insert in reverse, and Gateway refused one whose first att site reads
  backwards. On the other strand, the feature still runs across the origin.
- A feature in pieces across the origin of a circular plasmid now keeps them in the order it
  reads. The GenBank reader sorted them by position, and so did turning a record over and
  building a plan's product. A feature that reads bases 91 to 98, then 2 to 8, came back reading
  2 to 8 first, so its bases came out of order. SnapGene files already kept the order.
- Golden Gate and Gibson now say why they refuse a feature named as the insertion site when it
  runs across the vector's origin, as the vector's `MCS` can. The message used to say only that
  the site did not lie inside the vector, with two positions counted from zero that could run
  backwards, such as 90-8. It now names the feature and the vector, says the site crosses the
  origin, and says what to do: move the vector's origin away from the site, or give a start and
  end on one side of it.
