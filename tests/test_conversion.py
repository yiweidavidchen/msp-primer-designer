import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from msp_designer.conversion import (
    bisulfite_convert,
    build_converted_region,
    find_cpg_positions,
    reverse_complement,
)


def test_reverse_complement():
    assert reverse_complement("AACGTC") == "GACGTT"
    assert reverse_complement("A") == "T"
    assert reverse_complement("") == ""


def test_find_cpg_positions():
    assert find_cpg_positions("AACGTC") == [2]
    assert find_cpg_positions("CGCGCG") == [0, 2, 4]
    assert find_cpg_positions("AAAA") == []


def test_bisulfite_convert_protects_specified_positions():
    seq = "AACGTC"
    # protect position 2 (the CpG C), leave position 5 (non-CpG C) unprotected
    converted = bisulfite_convert(seq, {2})
    assert converted == "AACGTT"
    # protect nothing -> all C's convert
    assert bisulfite_convert(seq, set()) == "AATGTT"


def test_build_converted_region_hand_verified_example():
    """
    Hand-computed in the scoping conversation before trusting this
    module -- see conversion.py's docstring for the coordinate
    convention this locks in.
    """
    top = "AACGTC"
    region = build_converted_region(top)

    assert region.bottom_seq == "GACGTT"
    assert region.top_cpg_positions == [2]
    assert region.bottom_cpg_positions == [2]
    assert region.top_methylated == "AACGTT"
    assert region.top_unmethylated == "AATGTT"
    assert region.bottom_methylated == "GACGTT"
    assert region.bottom_unmethylated == "GATGTT"


def test_index_mapping_is_self_consistent():
    top = "AACGTTAAGGTTAACCTTAAGGTTACGTT"
    region = build_converted_region(top)
    n = len(top)
    for top_idx in range(n):
        bottom_idx = region.top_to_bottom_index(top_idx)
        assert region.bottom_to_top_index(bottom_idx) == top_idx


def test_cpg_symmetry_across_strands():
    """
    For every top-strand CpG at position p, the corresponding bottom-
    strand CpG should be at position (n - 2 - p) -- verified by hand in
    the scoping conversation for a small example, generalized here.
    """
    top = "AACGTTAAGGTTAACCTTAAGGTTACGTTCCGGAA"
    region = build_converted_region(top)
    n = len(top)
    for p in region.top_cpg_positions:
        expected_bottom_pos = n - 2 - p
        assert expected_bottom_pos in region.bottom_cpg_positions, (
            f"top CpG at {p} should correspond to bottom CpG at {expected_bottom_pos}"
        )


def test_reverse_complement_of_bottom_equals_top():
    """Sanity check: reverse-complementing the bottom strand recovers the top strand exactly."""
    top = "ACGTACGTTGCACGTAGCTAGCTAGCATGC"
    region = build_converted_region(top)
    assert reverse_complement(region.bottom_seq) == top


if __name__ == "__main__":
    test_reverse_complement()
    test_find_cpg_positions()
    test_bisulfite_convert_protects_specified_positions()
    test_build_converted_region_hand_verified_example()
    test_index_mapping_is_self_consistent()
    test_cpg_symmetry_across_strands()
    test_reverse_complement_of_bottom_equals_top()
    print("All conversion tests passed.")
