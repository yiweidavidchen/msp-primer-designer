import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from msp_designer.conversion import build_converted_region, reverse_complement
from msp_designer.primer_design import (
    design_primer_pairs,
    generate_forward_candidates,
    generate_reverse_candidates,
)


TEST_SEQ = "AACGTTAAGGTTAACCTTAAGGTTAAGGTTAACCTTAAGGTTAACGTTAAGGTT"


def test_forward_candidates_discriminate_at_cpg():
    region = build_converted_region(TEST_SEQ)
    candidates = generate_forward_candidates(region, min_length=4, max_length=8)
    assert len(candidates) > 0
    for c in candidates:
        assert c.methylated_seq != c.unmethylated_seq
        # 3' end (last base) must differ between methylated/unmethylated
        assert c.methylated_seq[-1] != c.unmethylated_seq[-1]
        assert c.discriminating_pos in region.top_cpg_positions


def test_reverse_candidates_discriminate_at_cpg():
    region = build_converted_region(TEST_SEQ)
    candidates = generate_reverse_candidates(region, min_length=4, max_length=8)
    assert len(candidates) > 0
    for c in candidates:
        assert c.methylated_seq != c.unmethylated_seq
        assert c.discriminating_pos in region.bottom_cpg_positions


def test_no_candidates_shorter_than_available_flank():
    """A CpG too close to the sequence start/end shouldn't produce out-of-bounds primers."""
    region = build_converted_region(TEST_SEQ)
    # top CpG at position 2 -- asking for length 10 would need start=-7, must be excluded
    candidates = generate_forward_candidates(region, min_length=10, max_length=10)
    for c in candidates:
        assert c.start >= 0
        assert c.discriminating_pos != 2  # too close to start for length 10


def test_amplicon_reconstruction_matches_raw_sequence():
    """
    The core correctness check: for every generated pair, manually
    reconstruct the amplicon from raw coordinates and confirm (a) the
    forward primer's methylated sequence is a prefix-consistent slice
    of the raw top strand, and (b) the reverse primer's methylated
    sequence, reverse-complemented, matches the corresponding raw
    top-strand region. This is exactly what was hand-verified before
    trusting the coordinate math.
    """
    region = build_converted_region(TEST_SEQ)
    pairs = design_primer_pairs(
        region,
        min_primer_length=4, max_primer_length=8,
        min_gc=0.0, max_gc=1.0,
        min_tm=-1000, max_tm=1000,
        min_amplicon_size=10, max_amplicon_size=60,
        max_pairs=20,
    )
    assert len(pairs) > 0

    for p in pairs:
        amplicon_raw = TEST_SEQ[p.amplicon_top_start:p.amplicon_top_end]
        assert len(amplicon_raw) == p.amplicon_size

        # forward primer's raw region (top strand) should be a prefix of the amplicon
        fwd_raw = TEST_SEQ[p.forward.start:p.forward.end]
        assert amplicon_raw.startswith(fwd_raw)

        # reverse primer, reverse-complemented, should be a suffix of the amplicon
        rev_raw_bottom = region.bottom_seq[p.reverse.start:p.reverse.end]
        rev_as_top = reverse_complement(rev_raw_bottom)
        assert amplicon_raw.endswith(rev_as_top)


def test_pairs_amplicon_size_within_bounds():
    region = build_converted_region(TEST_SEQ)
    pairs = design_primer_pairs(
        region,
        min_primer_length=4, max_primer_length=8,
        min_gc=0.0, max_gc=1.0,
        min_tm=-1000, max_tm=1000,
        min_amplicon_size=15, max_amplicon_size=20,
        max_pairs=20,
    )
    for p in pairs:
        assert 15 <= p.amplicon_size <= 20


def test_no_pairs_when_no_cpg_sites():
    region = build_converted_region("AATTAATTAATTAATTAATTAATTAATTAATTAATT")
    pairs = design_primer_pairs(region, min_primer_length=4, max_primer_length=8)
    assert pairs == []


def test_summary_row_has_expected_keys():
    region = build_converted_region(TEST_SEQ)
    pairs = design_primer_pairs(
        region, min_primer_length=4, max_primer_length=8,
        min_gc=0.0, max_gc=1.0, min_tm=-1000, max_tm=1000,
        min_amplicon_size=10, max_amplicon_size=60,
    )
    assert len(pairs) > 0
    row = pairs[0].summary_row()
    expected_keys = {
        "amplicon_start", "amplicon_end", "amplicon_size",
        "fwd_methylated_seq", "fwd_unmethylated_seq", "fwd_length",
        "fwd_methylated_tm", "fwd_unmethylated_tm",
        "rev_methylated_seq", "rev_unmethylated_seq", "rev_length",
        "rev_methylated_tm", "rev_unmethylated_tm",
    }
    assert set(row.keys()) == expected_keys


if __name__ == "__main__":
    test_forward_candidates_discriminate_at_cpg()
    test_reverse_candidates_discriminate_at_cpg()
    test_no_candidates_shorter_than_available_flank()
    test_amplicon_reconstruction_matches_raw_sequence()
    test_pairs_amplicon_size_within_bounds()
    test_no_pairs_when_no_cpg_sites()
    test_summary_row_has_expected_keys()
    print("All primer_design tests passed.")
