"""
plotting.py
============

Genome-track-style plot of the target region: CpG site positions along
the top strand, and the binding span of a chosen primer pair's forward
and reverse primers.
"""

import matplotlib.pyplot as plt

from .conversion import ConvertedRegion
from .primer_design import MspPrimerPair


def primer_pair_plot(region: ConvertedRegion, pair: MspPrimerPair, out_path: str, label: str = "region") -> str:
    n = region.length
    fig, ax = plt.subplots(figsize=(max(8, n * 0.03), 3))

    # backbone
    ax.plot([0, n], [0, 0], color="#888888", linewidth=2, zorder=1)

    # CpG sites (top strand)
    for pos in region.top_cpg_positions:
        ax.plot(pos + 1, 0, marker="|", markersize=14, color="#4C72B0", zorder=2)
    if region.top_cpg_positions:
        ax.plot([], [], marker="|", linestyle="none", color="#4C72B0", label="CpG site")

    # forward primer span
    fwd = pair.forward
    ax.plot([fwd.start + 1, fwd.end], [0.15, 0.15], color="#55A868", linewidth=4, solid_capstyle="butt",
             label="forward primer")
    ax.annotate("F→", (fwd.end, 0.15), fontsize=8, color="#55A868", ha="right", va="bottom")

    # reverse primer span, mapped to top-strand coordinates
    rev = pair.reverse
    rev_top_start = region.bottom_to_top_index(rev.end - 1) + 1  # leftmost top coordinate
    rev_top_end = region.bottom_to_top_index(rev.start) + 1        # rightmost top coordinate
    ax.plot([rev_top_start, rev_top_end], [-0.15, -0.15], color="#C44E52", linewidth=4, solid_capstyle="butt",
             label="reverse primer")
    ax.annotate("←R", (rev_top_start, -0.15), fontsize=8, color="#C44E52", ha="left", va="top")

    # amplicon span
    ax.plot([pair.amplicon_top_start + 1, pair.amplicon_top_end], [-0.3, -0.3],
             color="#333333", linewidth=1.5, linestyle="--", label="amplicon")

    ax.set_ylim(-0.5, 0.5)
    ax.set_xlim(0, n + 1)
    ax.set_yticks([])
    ax.set_xlabel("Position (bp, top strand)")
    ax.set_title(f"MSP primer pair — {label} (amplicon {pair.amplicon_size} bp)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.35), ncol=4, fontsize=8, frameon=False)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path
