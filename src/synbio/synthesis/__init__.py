"""Fragment synthesis: the blocks a method orders, and the clonal stock they make.

The stage a lab reaches for when it wants DNA to order rather than a library to build. It
owns fragment assembly -- every ordered block closed into the DMX entry vector, one clone a
design -- and, when the caller asks for it, the DMX validation that reads those clones back.
It owns no round and no final transfer: the library the parts join into is `synbio.igga`'s,
so a synthesis plan is readable on its own and needs no library plan beside it.

`plan_synthesis` is the way in. It reads the same `synbio.igga.project.Build` the library
planner reads, reserves the same enzymes and draws each barcode from the same seed, so the
same build orders the same DNA whichever verb was typed. Asked for the handoff, it writes the
part collection a library's rounds start from and still plans none of them. `chain` holds
which protocols the stage runs and the bill for them; `cli` is the two verbs.

DMX validation stays DMX's. This module asks for a route, a floor and a plate of designs --
each a name and a count of the pieces it was built from -- and `synbio.dmx` decides
everything else, so a lab reading an existing designs sheet back runs the same code.
"""

from synbio.synthesis.plan import Files, SynthesisPlan, plan_synthesis

__all__ = ["Files", "SynthesisPlan", "plan_synthesis"]
