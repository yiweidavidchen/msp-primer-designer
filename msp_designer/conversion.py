"""
conversion.py
==============

Simulates bisulfite conversion on both strands of a DNA region, for
both the methylated and unmethylated allele.

Key fact this module exists to handle correctly: bisulfite converts
unmethylated cytosine to uracil (read as T after PCR), but methylated
cytosine (almost always in CpG context in mammalian genomes) is
protected and stays C. After conversion, the top and bottom strands are
NO LONGER complementary -- so the bottom strand must be converted
independently, not derived as the reverse complement of the converted
top strand.

Coordinate convention used throughout this package:
  - "top strand" positions are 0-indexed along the input sequence as
    given, 5' -> 3'.
  - "bottom strand" is the reverse complement of the input, ALSO
    indexed 0 at its own 5' end, 5' -> 3'. So bottom-strand index j
    corresponds to top-strand index (n - 1 - j), where n = len(top
    strand). This mapping is what `bottom_to_top_index` /
    `top_to_bottom_index` compute, and it is exercised directly in
    tests/test_conversion.py against hand-computed examples -- get this
    wrong and every downstream primer coordinate is wrong, so don't
    change it without re-verifying against those tests.

Biological simplifying assumption (documented, not hidden): CpG
methylation is assumed symmetric -- i.e. if a CpG site is methylated,
it's methylated on both strands of the dyad together. This is the
standard practical assumption real MSP design tools use; modeling
hemimethylation is out of scope for a primer-design tool.
"""

from dataclasses import dataclass

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def find_cpg_positions(seq: str) -> list[int]:
    """
    Return 0-indexed positions of the 'C' in every 'CG' dinucleotide
    in `seq` (i.e. the position of the cytosine that is protected from
    conversion when methylated).
    """
    return [i for i in range(len(seq) - 1) if seq[i] == "C" and seq[i + 1] == "G"]


def bisulfite_convert(seq: str, protect_positions: set[int]) -> str:
    """
    Convert every C in `seq` to T, except positions in `protect_positions`
    (which stay C -- these represent methylated, and therefore
    protected, cytosines). All other bases are unchanged.
    """
    chars = list(seq)
    for i, base in enumerate(chars):
        if base == "C" and i not in protect_positions:
            chars[i] = "T"
    return "".join(chars)


@dataclass(frozen=True)
class ConvertedRegion:
    """
    Holds the four converted sequences (top/bottom x methylated/
    unmethylated) plus the CpG site positions on each strand, for a
    single input region.
    """
    top_seq: str
    bottom_seq: str
    top_cpg_positions: list[int]      # 0-indexed, top-strand coordinates
    bottom_cpg_positions: list[int]     # 0-indexed, bottom-strand coordinates
    top_methylated: str
    top_unmethylated: str
    bottom_methylated: str
    bottom_unmethylated: str

    @property
    def length(self) -> int:
        return len(self.top_seq)

    def bottom_to_top_index(self, bottom_index: int) -> int:
        """Map a 0-indexed bottom-strand position to its top-strand equivalent."""
        return self.length - 1 - bottom_index

    def top_to_bottom_index(self, top_index: int) -> int:
        """Map a 0-indexed top-strand position to its bottom-strand equivalent."""
        return self.length - 1 - top_index


def build_converted_region(top_seq: str) -> ConvertedRegion:
    """
    Given an unconverted top-strand DNA sequence, build both strands'
    methylated and unmethylated bisulfite-converted versions.
    """
    bottom_seq = reverse_complement(top_seq)

    top_cpg = find_cpg_positions(top_seq)
    bottom_cpg = find_cpg_positions(bottom_seq)

    top_methylated = bisulfite_convert(top_seq, set(top_cpg))
    top_unmethylated = bisulfite_convert(top_seq, set())
    bottom_methylated = bisulfite_convert(bottom_seq, set(bottom_cpg))
    bottom_unmethylated = bisulfite_convert(bottom_seq, set())

    return ConvertedRegion(
        top_seq=top_seq,
        bottom_seq=bottom_seq,
        top_cpg_positions=top_cpg,
        bottom_cpg_positions=bottom_cpg,
        top_methylated=top_methylated,
        top_unmethylated=top_unmethylated,
        bottom_methylated=bottom_methylated,
        bottom_unmethylated=bottom_unmethylated,
    )
