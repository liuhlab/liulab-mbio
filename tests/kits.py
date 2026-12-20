"""A DMX barcode kit file, spelt the way the real one the package never ships spells itself.

The real kit's 96 UMIs stay user-held data, and none is needed here: every read-back primer
binds the constant region each group's barcodes share, and those constants are already the
package's own sequences. So this builds a kit whose barcodes carry them, chain head to tail on
the reverse complement of `synbio.dmx.kit.CHAIN`, and sit in the BsaI cassette the ligation
frees each of them from. The chain therefore closes round a design and
`synbio.dmx.method.barcoded_template` can build the molecule a read-back amplifies.
"""

from pathlib import Path

from mbio.sequence import reverse_complement
from synbio.dmx import kit, method

#: The columns a kit file holds, in the order written here.
HEADER = "name\tgroup\tindex\toverhang5\tumi\toverhang3\tfinal_seq"

#: The constant region at each end of each group's barcodes, which is what tells one group's
#: barcodes from another's and where every read-back primer binds. `DMX0` and `DMX7` flank the
#: design once the chain is closed, and the six read-back primers are `method.READBACK_PAIRS`.
CONSTANTS = (
    (reverse_complement(kit.DMX0), reverse_complement(method.READBACK_PAIRS[0][1][1])),
    (method.READBACK_PAIRS[0][0][1], reverse_complement(method.READBACK_PAIRS[1][1][1])),
    (method.READBACK_PAIRS[1][0][1], reverse_complement(method.READBACK_PAIRS[2][1][1])),
    (method.READBACK_PAIRS[2][0][1], kit.DMX7),
)


def umi(group: int, index: int) -> str:
    """Return a stand-in UMI, distinct for every group and index and spelling no BsaI site."""
    number = group * (kit.GROUP_SIZE + 1) + index
    return "".join("ACGT"[number >> shift & 3] for shift in (0, 2, 4, 6, 8)) + "TTACA" * 4


def kit_text(groups: int = kit.GROUPS, size: int = kit.GROUP_SIZE) -> str:
    """Return a kit file of `groups` groups of `size`, chaining the way the real one does."""
    lines = [HEADER]
    for group in range(1, groups + 1):
        five = reverse_complement(kit.CHAIN[group - 1])
        three = reverse_complement(kit.CHAIN[group])
        before, after = CONSTANTS[(group - 1) % len(CONSTANTS)]
        for index in range(1, size + 1):
            marks = umi(group, index)
            lines.append(
                f"DMX_{group}_{index}\t{group}\t{index}\t{five}\t{marks}\t{three}\t"
                f"GGTCTCA{five}{before}{marks}{after}{three}CGAGACC"
            )
    return "\n".join(lines) + "\n"


def write_kit(directory: Path, text: str | None = None) -> Path:
    """Write a kit file into `directory` and return the path."""
    path = directory / "dmx-barcodes.tsv"
    path.write_text(kit_text() if text is None else text, encoding="utf-8")
    return path


def read_kit(directory: Path) -> kit.Kit:
    """Write a whole kit and read it back, which is what most callers want of one."""
    return kit.read_kit(write_kit(directory))
