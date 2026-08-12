"""
cli.py
======

Usage:
    # Design primer pairs and print a summary
    python -m msp_designer.cli design --fasta examples/example.fasta

    # Design and export to CSV
    python -m msp_designer.cli design --fasta examples/example.fasta -o primers.csv

    # Plot the top-ranked primer pair
    python -m msp_designer.cli plot --fasta examples/example.fasta -o pair.png
"""

import argparse

from .conversion import build_converted_region
from .export import pairs_to_csv
from .plotting import primer_pair_plot
from .primer_design import design_primer_pairs
from .sequence_io import clean_sequence, read_fasta


def _load_sequence(args) -> tuple[str, str]:
    if args.fasta:
        records = read_fasta(args.fasta)
        if getattr(args, "record", None):
            if args.record not in records:
                raise KeyError(f"Record '{args.record}' not found in {args.fasta}. "
                                f"Available: {list(records.keys())}")
            return args.record, records[args.record]
        label, seq = next(iter(records.items()))
        return label, seq
    elif args.seq:
        return "sequence", clean_sequence(args.seq)
    else:
        raise ValueError("Provide either --seq or --fasta")


def _add_common_args(p):
    p.add_argument("--seq", help="Raw unconverted genomic DNA sequence string")
    p.add_argument("--fasta", help="Path to FASTA file")
    p.add_argument("--record", help="Header of the FASTA record to use (default: first)")
    p.add_argument("--min-primer-length", type=int, default=18)
    p.add_argument("--max-primer-length", type=int, default=28)
    p.add_argument("--min-gc", type=float, default=0.30)
    p.add_argument("--max-gc", type=float, default=0.60)
    p.add_argument("--min-tm", type=float, default=50.0,
                    help="Marmur-Doty Tm, degrees C (see README -- runs higher than salt-corrected NN Tm)")
    p.add_argument("--max-tm", type=float, default=90.0)
    p.add_argument("--min-amplicon-size", type=int, default=80)
    p.add_argument("--max-amplicon-size", type=int, default=300)
    p.add_argument("--max-pairs", type=int, default=10)


def _design(args):
    label, seq = _load_sequence(args)
    region = build_converted_region(seq)
    pairs = design_primer_pairs(
        region,
        min_primer_length=args.min_primer_length,
        max_primer_length=args.max_primer_length,
        min_gc=args.min_gc, max_gc=args.max_gc,
        min_tm=args.min_tm, max_tm=args.max_tm,
        min_amplicon_size=args.min_amplicon_size,
        max_amplicon_size=args.max_amplicon_size,
        max_pairs=args.max_pairs,
    )
    return label, region, pairs


def cmd_design(args):
    label, region, pairs = _design(args)
    print(f"{label}: {region.length} bp, {len(region.top_cpg_positions)} CpG site(s), "
          f"{len(pairs)} primer pair(s) found")
    for i, p in enumerate(pairs, 1):
        row = p.summary_row()
        print(f"\nPair {i} — amplicon {row['amplicon_start']}-{row['amplicon_end']} "
              f"({row['amplicon_size']} bp)")
        print(f"  Forward (M): {row['fwd_methylated_seq']}  Tm={row['fwd_methylated_tm']}C")
        print(f"  Forward (U): {row['fwd_unmethylated_seq']}  Tm={row['fwd_unmethylated_tm']}C")
        print(f"  Reverse (M): {row['rev_methylated_seq']}  Tm={row['rev_methylated_tm']}C")
        print(f"  Reverse (U): {row['rev_unmethylated_seq']}  Tm={row['rev_unmethylated_tm']}C")

    if args.output:
        out = pairs_to_csv(pairs, args.output)
        print(f"\nWrote {out}")


def cmd_plot(args):
    label, region, pairs = _design(args)
    if not pairs:
        print(f"No primer pairs found for {label} -- nothing to plot.")
        return
    out = primer_pair_plot(region, pairs[0], args.output, label=label)
    print(f"Wrote {out} (plotted top-ranked pair of {len(pairs)} found)")


def main():
    parser = argparse.ArgumentParser(prog="msp-designer")
    sub = parser.add_subparsers(dest="command", required=True)

    p_design = sub.add_parser("design", help="Design MSP primer pairs and print/export a summary")
    _add_common_args(p_design)
    p_design.add_argument("-o", "--output", help="Optional CSV output path")
    p_design.set_defaults(func=cmd_design)

    p_plot = sub.add_parser("plot", help="Plot the top-ranked primer pair")
    _add_common_args(p_plot)
    p_plot.add_argument("-o", "--output", required=True)
    p_plot.set_defaults(func=cmd_plot)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
