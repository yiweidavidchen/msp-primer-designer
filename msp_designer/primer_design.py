"""
primer_design.py
==================

Generates candidate MSP primers whose 3' end lands on a CpG-derived
discriminating base (methylated allele retains C there; unmethylated
allele has T), then pairs forward + reverse candidates into amplicons.

Coordinate handling: forward primer candidates are generated directly
in top-strand coordinates. Reverse primer candidates are generated in
bottom-strand coordinates (since MSP reverse primers are synthesized to
match the bottom strand's converted sequence), then mapped back to
top-strand coordinates via `ConvertedRegion.bottom_to_top_index` when
assembling amplicons -- see conversion.py's module docstring for the
coordinate convention this relies on.
"""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass, field
from heapq import nsmallest

from .conversion import ConvertedRegion
from .tm import gc_content, melting_temp


@dataclass(frozen=True)
class PrimerCandidate:
    strand: str          # "forward" (top strand) or "reverse" (bottom strand)
    start: int             # 0-indexed start, in the primer's own strand coordinates
    end: int                 # 0-indexed exclusive end, same coordinates
    discriminating_pos: int    # 0-indexed position of the CpG-derived 3' base
    methylated_seq: str
    unmethylated_seq: str
    # precomputed once at creation so filtering/sorting/reporting don't
    # repeatedly recompute the same Tm/GC (this was a measurable hot path
    # on larger regions -- see the "Performance" note in the README)
    methylated_tm: float = field(compare=False, default=0.0)
    methylated_gc: float = field(compare=False, default=0.0)
    unmethylated_tm: float = field(compare=False, default=0.0)

    @property
    def length(self) -> int:
        return self.end - self.start


def _make_candidate(strand_label, start, end, pos, m_seq, u_seq) -> PrimerCandidate:
    return PrimerCandidate(
        strand=strand_label, start=start, end=end, discriminating_pos=pos,
        methylated_seq=m_seq, unmethylated_seq=u_seq,
        methylated_tm=melting_temp(m_seq),
        methylated_gc=gc_content(m_seq),
        unmethylated_tm=melting_temp(u_seq),
    )


def _generate_candidates(
    strand_label: str,
    methylated_full: str,
    unmethylated_full: str,
    discriminating_positions: list[int],
    min_length: int,
    max_length: int,
) -> list[PrimerCandidate]:
    """
    For each discriminating position, generate primer candidates of
    every length in [min_length, max_length] whose 3' end lands exactly
    on that position.
    """
    candidates = []
    for pos in discriminating_positions:
        for length in range(min_length, max_length + 1):
            end = pos + 1  # exclusive end, 3' base is at index `pos`
            start = end - length
            if start < 0:
                continue
            m_seq = methylated_full[start:end]
            u_seq = unmethylated_full[start:end]
            if m_seq == u_seq:
                # shouldn't happen for a true discriminating position, but
                # guard against it rather than emit a non-discriminating primer
                continue
            candidates.append(_make_candidate(strand_label, start, end, pos, m_seq, u_seq))
    return candidates


def generate_forward_candidates(region: ConvertedRegion, min_length: int, max_length: int) -> list[PrimerCandidate]:
    return _generate_candidates(
        "forward", region.top_methylated, region.top_unmethylated,
        region.top_cpg_positions, min_length, max_length,
    )


def generate_reverse_candidates(region: ConvertedRegion, min_length: int, max_length: int) -> list[PrimerCandidate]:
    return _generate_candidates(
        "reverse", region.bottom_methylated, region.bottom_unmethylated,
        region.bottom_cpg_positions, min_length, max_length,
    )


def _passes_filters(candidate: PrimerCandidate, min_gc: float, max_gc: float, min_tm: float, max_tm: float) -> bool:
    return min_gc <= candidate.methylated_gc <= max_gc and min_tm <= candidate.methylated_tm <= max_tm


@dataclass(frozen=True)
class MspPrimerPair:
    forward: PrimerCandidate
    reverse: PrimerCandidate
    amplicon_top_start: int   # 0-indexed, top-strand coordinates, inclusive
    amplicon_top_end: int       # 0-indexed, top-strand coordinates, exclusive
    amplicon_size: int

    def summary_row(self) -> dict:
        return {
            "amplicon_start": self.amplicon_top_start + 1,  # 1-indexed for display
            "amplicon_end": self.amplicon_top_end,
            "amplicon_size": self.amplicon_size,
            "fwd_methylated_seq": self.forward.methylated_seq,
            "fwd_unmethylated_seq": self.forward.unmethylated_seq,
            "fwd_length": self.forward.length,
            "fwd_methylated_tm": round(self.forward.methylated_tm, 1),
            "fwd_unmethylated_tm": round(self.forward.unmethylated_tm, 1),
            "rev_methylated_seq": self.reverse.methylated_seq,
            "rev_unmethylated_seq": self.reverse.unmethylated_seq,
            "rev_length": self.reverse.length,
            "rev_methylated_tm": round(self.reverse.methylated_tm, 1),
            "rev_unmethylated_tm": round(self.reverse.unmethylated_tm, 1),
        }


def design_primer_pairs(
    region: ConvertedRegion,
    min_primer_length: int = 18,
    max_primer_length: int = 28,
    min_gc: float = 0.30,
    max_gc: float = 0.60,
    min_tm: float = 50.0,
    max_tm: float = 90.0,
    min_amplicon_size: int = 80,
    max_amplicon_size: int = 300,
    max_pairs: int = 20,
) -> list[MspPrimerPair]:
    """
    Generate and pair forward/reverse MSP primer candidates.

    Note: GC/Tm filters are applied to the methylated-allele sequence
    (as the reference variant) -- the unmethylated variant's Tm is
    reported alongside for comparison but isn't separately filtered,
    since in practice you want both variants to co-amplify reasonably
    even though their sequences differ by 1+ bases.
    """
    fwd_candidates = generate_forward_candidates(region, min_primer_length, max_primer_length)
    rev_candidates = generate_reverse_candidates(region, min_primer_length, max_primer_length)

    fwd_filtered = [c for c in fwd_candidates if _passes_filters(c, min_gc, max_gc, min_tm, max_tm)]
    rev_filtered = [c for c in rev_candidates if _passes_filters(c, min_gc, max_gc, min_tm, max_tm)]

    # Precompute the top-strand-mapped values for each reverse candidate
    # ONCE, rather than inside the fwd x rev nested loop -- these don't
    # depend on the forward candidate at all, so recomputing them per
    # combination (the original approach) was pure waste and dominated
    # runtime on larger/CpG-dense regions (see the "Performance" note in
    # the README for benchmark numbers).
    rev_info = []
    for rev in rev_filtered:
        amplicon_top_end = region.bottom_to_top_index(rev.start) + 1
        rev_3prime_top = region.bottom_to_top_index(rev.discriminating_pos)
        rev_info.append((amplicon_top_end, rev_3prime_top, rev))
    rev_info.sort(key=lambda t: t[0])  # sort by amplicon_top_end for binary search
    rev_ends_sorted = [t[0] for t in rev_info]

    # For each forward candidate, amplicon_size = amplicon_top_end - fwd.start
    # must fall in [min_amplicon_size, max_amplicon_size], i.e. amplicon_top_end
    # must fall in [fwd.start + min_amplicon_size, fwd.start + max_amplicon_size].
    # Binary-search that window in the sorted reverse-candidate list instead of
    # scanning every reverse candidate for every forward candidate -- this is
    # what turns the pairing step from O(F x R) into O((F + R) log R).
    pairs = []
    for fwd in fwd_filtered:
        lo = bisect_left(rev_ends_sorted, fwd.start + min_amplicon_size)
        hi = bisect_right(rev_ends_sorted, fwd.start + max_amplicon_size)
        for amplicon_top_end, rev_3prime_top, rev in rev_info[lo:hi]:
            if fwd.end - 1 >= rev_3prime_top:
                continue  # primers would overlap
            pairs.append(MspPrimerPair(
                forward=fwd, reverse=rev,
                amplicon_top_start=fwd.start,
                amplicon_top_end=amplicon_top_end,
                amplicon_size=amplicon_top_end - fwd.start,
            ))

    # prefer pairs with balanced, moderate Tm and shorter amplicons (easier to run on a gel).
    # heapq.nsmallest is documented as exactly equivalent to sorted(...)[:n]
    # (same results, same tie-breaking order) but runs in O(N log k) instead
    # of O(N log N) -- on CpG-dense regions the candidate pair count can run
    # into the hundreds of thousands while max_pairs is typically ~10-20, so
    # this matters (see the "Performance" note in the README).
    return nsmallest(max_pairs, pairs, key=lambda p: (
        abs(p.forward.methylated_tm - p.reverse.methylated_tm),
        p.amplicon_size,
    ))
