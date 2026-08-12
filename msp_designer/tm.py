"""
tm.py
=====

GC content and melting temperature (Tm) for primer candidates.

Tm is computed with the Marmur-Doty formula:

    Tm = 81.5 + 0.41 * (%GC) - 675 / length

This is a standard, widely-documented approximation appropriate for
primers in the ~18-28 bp range without explicit salt/Mg2+ correction.
It is NOT a nearest-neighbor thermodynamic calculation (like Primer3 or
IDT's OligoAnalyzer use) and does not account for salt concentration,
secondary structure, or primer-dimer risk. Treat Tm values from this
tool as a first-pass screen, not a substitute for running candidate
primers through a dedicated thermodynamic primer-design tool before
ordering them.
"""


def gc_content(seq: str) -> float:
    """Fraction (0-1) of G/C bases in seq."""
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return gc / len(seq)


def melting_temp(seq: str) -> float:
    """Marmur-Doty approximate Tm in degrees C. See module docstring for caveats."""
    length = len(seq)
    if length == 0:
        return 0.0
    gc_pct = gc_content(seq) * 100
    return 81.5 + 0.41 * gc_pct - 675 / length
