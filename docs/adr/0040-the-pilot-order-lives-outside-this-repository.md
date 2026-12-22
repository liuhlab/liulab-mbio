---
search:
  exclude: true
---

# The pilot order lives outside this repository, pinned to a commit

The lab's pilot order is this package's method at pilot scale: a script that plans one library,
writes every sheet a supplier is sent, and hashes every file it wrote. It is the only build where fragment
assembly, DMX validation and iGGA run as one chain. The obvious place for it is here, beside the
worked example its inputs were copied from.

## Decision

It stays in a repository of its own, with no remote, and this repository carries no file of it
and no number from it. The order reads this package, and this package never reads the order. What
holds the two together is three refusals the order makes of itself: it will not run against a
checkout with uncommitted work, it records the commit it read, and it refuses when any of the
seven inputs it copied from `docs/examples/ap1-library` has fallen behind that commit.

`docs/projects/order-chain.md` documents the chain and those refusals in prose, and names the
entry point each stage calls. It is a guide, not a project page, because no verb here writes it.

## Considered and rejected

**Keep it under `docs/examples/`.** That folder is a generated corpus `scripts/check_examples.py`
rebuilds and compares byte for byte. An order has no generator here to compare against, and
adding one would mean this package regenerating a run it cannot price.

**Keep it in a subdirectory of this repository.** It would put one lab's quotes, vendors and
pilot proteins into a package other projects install, and tie the order's history to the
package's. An order changes when a vendor changes its price. A package should not.

**Publish the order's numbers on the page and keep the order outside.** This reads best and goes
stale first. Nothing in `pixi run check` can read a repository it does not contain, so a count on
the page would survive every rebuild of the order unchanged and unchallenged.

## Consequences

**No gate here can keep a number about the order honest, so the page states none.** Part counts,
library size, oligo lengths, file counts and prices live in the order's own provenance file,
hashed by the run that wrote them. The page carries the chain, the entry points and the contract,
which are facts about this package and change only when this package does.

The seven tracked files become a published reference other builds pin to. Changing one of them is
still free here, and an outside order built on an older copy now stops rather than ordering stale
bases. Renaming one of them is different. The order's build fails with a missing blob and says
nothing about the rename, and no check here warns first.

A reader cannot follow a link from the site into the order. The order is also built on the
all-in-one `plan_igga` call, which no verb offers, so this package cannot retire that call without
breaking a build it cannot see. That constraint amends
`docs/adr/0033-the-old-scope-stays-in-the-function-and-nowhere-else.md`, which had the branch
deleted by whoever next rewrote the demo's tests.
