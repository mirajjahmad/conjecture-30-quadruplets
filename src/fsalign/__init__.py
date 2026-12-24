"""Frameshift-aware codon/protein local aligner (codons of 2, 3 or 4 bases)."""
from .core import Params, Alignment, Unit, align, find_alignments, revcomp, translate  # noqa: F401
