# msp-primer-designer

Designs methylation-specific PCR (MSP) primers from a genomic DNA
sequence — simulates bisulfite conversion independently for the
methylated and unmethylated allele, on both strands, then proposes
primer pairs whose 3' ends land on CpG-derived discriminating bases.

## What MSP is, briefly

Bisulfite treatment converts unmethylated cytosine to uracil (read as T
after PCR), but methylated cytosine — almost always in CpG context in
mammalian genomes — is protected and stays C. This means after
conversion, a CpG site reads as **C in the methylated allele** and **T
in the unmethylated allele**. MSP exploits this by designing two primer
pairs per region — one whose 3' end matches the methylated (C) version,
one matching the unmethylated (T) version — and running them as
separate PCR reactions. Which reaction amplifies tells you the
methylation status.

## What this tool does

1. **Bisulfite conversion simulation** — builds all four converted
   sequences (top-strand methylated, top-strand unmethylated,
   bottom-strand methylated, bottom-strand unmethylated). This has to
   be done on **both strands independently**, since after conversion
   the strands are no longer complementary to each other.
2. **CpG site detection** on both strands.
3. **Primer candidate generation** — for every CpG site, generates
   candidate primers across a configurable length range whose 3' end
   sits exactly on the discriminating base (most sensitive position for
   Taq polymerase mismatch discrimination).
4. **Pairing** — combines forward + reverse candidates into amplicons
   within a target size range, filtered by GC content and melting
   temperature, ranked by Tm balance between the pair.
5. **Visualization** — genome-track-style plot showing CpG sites and
   primer binding positions along the region.

## Example output

![primer pair plot](docs/sample_pair.png)

(Synthetic example — see `examples/example.fasta`. Swap in a real
promoter/CpG-island region for actual primer design.)

## Install

```bash
pip install -r requirements.txt --break-system-packages
```

## Usage

```bash
# Design primer pairs and print a summary
python -m msp_designer.cli design --fasta examples/example.fasta

# Design and export to CSV
python -m msp_designer.cli design --fasta examples/example.fasta -o primers.csv

# Plot the top-ranked pair
python -m msp_designer.cli plot --fasta examples/example.fasta -o pair.png

# From a raw sequence string
python -m msp_designer.cli design --seq ACGTACGT...

# Tune parameters
python -m msp_designer.cli design --fasta examples/example.fasta \
    --min-primer-length 18 --max-primer-length 28 \
    --min-gc 0.3 --max-gc 0.6 --min-tm 50 --max-tm 90 \
    --min-amplicon-size 80 --max-amplicon-size 300
```

## Performance

Primer pairing uses a sorted binary-search approach rather than
checking every forward × reverse combination, and the top-`max_pairs`
selection uses a bounded heap instead of a full sort — both matter on
CpG-dense regions where the naive approach scales quadratically:

| Region length | CpG sites | Pairing time |
|---|---|---|
| 400 bp | 25 | ~0.02s |
| 2,000 bp | 170 | ~0.4s |
| 5,000 bp | 368 | ~0.7s |
| 10,000 bp | 764 | ~1.9s |

(For reference, the first, unoptimized version of this algorithm took
~3.9s at 5,000 bp and would have taken well over a minute at 10,000 bp
— verified equivalent output before and after via fuzz testing across
randomized sequences, see `tests/`.)

## Important caveats — read before ordering primers

- **Tm is a first-pass estimate, not a substitute for a real
  thermodynamic calculator.** This tool uses the Marmur-Doty formula
  (`Tm = 81.5 + 0.41*%GC - 675/length`), which is well-documented and
  reasonable for screening, but runs noticeably **higher** than
  salt-corrected nearest-neighbor Tm (the kind Primer3 or IDT's
  OligoAnalyzer compute) because it doesn't correct for typical PCR
  buffer salt concentration. Don't compare these Tm values directly
  against numbers from other tools without accounting for that offset
  — and re-check any candidate primer pair in a dedicated thermodynamic
  tool before ordering.
- **No secondary structure / primer-dimer / specificity checking.**
  This tool only checks 3'-end discrimination, GC%, approximate Tm, and
  amplicon size. It does not check for hairpins, primer-dimers, or
  off-target binding elsewhere in the genome (BLAST/in-silico PCR
  against a reference genome is a separate, necessary step).
- **Symmetric methylation is assumed.** A CpG site is treated as either
  fully methylated or fully unmethylated on both strands together. Real
  biology can have hemimethylation; modeling that is out of scope for a
  primer-design tool and is the same simplification real MSP design
  tools make in practice.
- **This only detects the classic CpG-island-adjacent MSP design
  pattern.** It's built around discriminating on single CpG sites near
  primer 3' ends, the standard MSP approach (Herman et al. 1996) — it
  doesn't do quantitative methylation percentage estimation (that's
  pyrosequencing/qMSP territory).

## Repo structure

```
msp-primer-designer/
  msp_designer/
    sequence_io.py    # FASTA parsing + DNA validation
    conversion.py        # bisulfite conversion + strand coordinate mapping
    tm.py                   # GC content + Marmur-Doty Tm
    primer_design.py          # candidate generation + pairing
    plotting.py                  # genome-track-style primer pair plot
    export.py                       # CSV export
    cli.py                             # command-line entry point
  examples/
    example.fasta       # synthetic CpG-rich demo region
  docs/
    sample_pair.png        # example output shown above
  tests/
```
