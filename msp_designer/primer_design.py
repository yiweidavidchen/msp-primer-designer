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

from dataclasses import dataclass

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

    @property
    def length(self) -> int:
        return self.end - self.start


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
            candidates.append(PrimerCandidate(
                strand=strand_label,
                start=start,
                end=end,
                discriminating_pos=pos,
                methylated_seq=m_seq,
                unmethylated_seq=u_seq,
            ))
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


def _passes_filters(seq: str, min_gc: float, max_gc: float, min_tm: float, max_tm: float) -> bool:
    gc = gc_content(seq)
    tm = melting_temp(seq)
    return min_gc <= gc <= max_gc and min_tm <= tm <= max_tm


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
            "fwd_methylated_tm": round(melting_temp(self.forward.methylated_seq), 1),
            "fwd_unmethylated_tm": round(melting_temp(self.forward.unmethylated_seq), 1),
            "rev_methylated_seq": self.reverse.methylated_seq,
            "rev_unmethylated_seq": self.reverse.unmethylated_seq,
            "rev_length": self.reverse.length,
            "rev_methylated_tm": round(melting_temp(self.reverse.methylated_seq), 1),
            "rev_unmethylated_tm": round(melting_temp(self.reverse.unmethylated_seq), 1),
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

    fwd_filtered = [c for c in fwd_candidates if _passes_filters(c.methylated_seq, min_gc, max_gc, min_tm, max_tm)]
    rev_filtered = [c for c in rev_candidates if _passes_filters(c.methylated_seq, min_gc, max_gc, min_tm, max_tm)]

    pairs = []
    for fwd in fwd_filtered:
        for rev in rev_filtered:
            # map reverse primer's bottom-strand span to top-strand coordinates.
            # bottom span is [rev.start, rev.end); its 5' end (rev.start) maps to
            # the top-strand index that becomes the amplicon's far (right) boundary.
            amplicon_top_end = region.bottom_to_top_index(rev.start) + 1
            amplicon_top_start = fwd.start
            amplicon_size = amplicon_top_end - amplicon_top_start

            if amplicon_size < min_amplicon_size or amplicon_size > max_amplicon_size:
                continue

            # forward primer's 3' end must not extend past (or into) the reverse
            # primer's 3'-mapped position -- i.e. primers point toward each other
            # without overlapping.
            rev_3prime_top = region.bottom_to_top_index(rev.discriminating_pos)
            if fwd.end - 1 >= rev_3prime_top:
                continue

            pairs.append(MspPrimerPair(
                forward=fwd, reverse=rev,
                amplicon_top_start=amplicon_top_start,
                amplicon_top_end=amplicon_top_end,
                amplicon_size=amplicon_size,
            ))

    # prefer pairs with balanced, moderate Tm and shorter amplicons (easier to run on a gel)
    pairs.sort(key=lambda p: (
        abs(melting_temp(p.forward.methylated_seq) - melting_temp(p.reverse.methylated_seq)),
        p.amplicon_size,
    ))
    return pairs[:max_pairs]
