"""Validate DNA and calculate nucleotide statistics."""
from collections import Counter

DNA_ALPHABET = frozenset("ACGTRYSWKMBDHVN")


def validate_dna(sequence: str) -> str:
    """Return uppercase IUPAC DNA, rejecting empty or invalid sequences."""
    sequence = sequence.upper()
    if not sequence:
        raise ValueError("DNA sequence is empty.")
    invalid = sorted(set(sequence) - DNA_ALPHABET)
    if invalid:
        raise ValueError(f"Invalid DNA characters: {', '.join(repr(c) for c in invalid)}")
    return sequence


def nucleotide_counts(sequence: str) -> dict[str, int]:
    """Count each canonical nucleotide in valid IUPAC DNA."""
    counts = Counter(validate_dna(sequence))
    return {base: counts[base] for base in "ATGC"}


def ambiguous_nucleotides(sequence: str) -> dict[str, int]:
    """Report counts of observed non-ACGT IUPAC symbols."""
    counts = Counter(validate_dna(sequence))
    return {base: counts[base] for base in sorted(counts) if base not in "ACGT"}


def gc_content_percent(sequence: str) -> float:
    """Calculate 100 * (G + C) / total length, including ambiguous bases."""
    sequence = validate_dna(sequence)
    return 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)
