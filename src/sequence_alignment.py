"""Pairwise alignment, column metrics, and readable alignment exports."""

import csv
from math import isfinite
from pathlib import Path

from Bio.Align import Alignment, PairwiseAligner

from src.data_preparation import validate_dna


Metrics = dict[str, str | int | float]
ALIGNMENT_COLUMNS = [
    "species_1", "species_2", "alignment_method", "algorithm_name",
    "alignment_score", "query_length", "subject_length", "alignment_length",
    "matches", "mismatches", "gap_columns", "gap_openings",
    "identity_percent", "query_coverage_percent", "subject_coverage_percent",
    "query_start", "query_end", "subject_start", "subject_end",
]


def create_aligner(
    method: str = "global",
    match_score: float = 2,
    mismatch_score: float = -1,
    gap_open_score: float = -2,
    gap_extend_score: float = -2,
) -> PairwiseAligner:
    """Configure all internal and terminal gap scores explicitly."""
    if method not in ("global", "local"):
        raise ValueError("Alignment method must be 'global' or 'local'.")
    scores = (match_score, mismatch_score, gap_open_score, gap_extend_score)
    if not all(isfinite(score) for score in scores):
        raise ValueError("Alignment scores must be finite numbers.")
    if match_score <= 0 or mismatch_score > 0 or gap_open_score >= 0 or gap_extend_score >= 0:
        raise ValueError("Use a positive match score, nonpositive mismatch, and negative gap scores.")
    # These aggregate properties also set left/right gaps in both sequences.
    return PairwiseAligner(
        mode=method,
        match_score=match_score,
        mismatch_score=mismatch_score,
        open_gap_score=gap_open_score,
        extend_gap_score=gap_extend_score,
    )


def align_sequences(
    sequence_1: str,
    sequence_2: str,
    method: str = "global",
    match_score: float = 2,
    mismatch_score: float = -1,
    gap_open_score: float = -2,
    gap_extend_score: float = -2,
) -> tuple[Alignment, PairwiseAligner]:
    """Return only the first optimal alignment and its configured aligner."""
    sequence_1, sequence_2 = validate_dna(sequence_1), validate_dna(sequence_2)
    if (set(sequence_1) | set(sequence_2)) - set("ACGT"):
        raise ValueError("Alignment requires unambiguous A/C/G/T DNA.")
    aligner = create_aligner(method, match_score, mismatch_score, gap_open_score, gap_extend_score)
    alignment = next(iter(aligner.align(sequence_1, sequence_2)), None)
    if alignment is None:
        raise ValueError("No positive-scoring local alignment was found.")
    return alignment, aligner


def validate_alignment_rows(sequence_1: str, sequence_2: str) -> None:
    """Require nonempty, equally long ACGT/gap rows without double-gap columns."""
    if not sequence_1 or len(sequence_1) != len(sequence_2):
        raise ValueError("Aligned rows must be nonempty and have equal lengths.")
    if (set(sequence_1) | set(sequence_2)) - set("ACGT-"):
        raise ValueError("Aligned rows must contain only uppercase A/C/G/T and '-'.")
    if any(a == b == "-" for a, b in zip(sequence_1, sequence_2)):
        raise ValueError("An alignment column cannot contain two gaps.")
    if not sequence_1.replace("-", "") or not sequence_2.replace("-", ""):
        raise ValueError("Each aligned row must contain a nucleotide.")


def aligned_sequences(alignment: Alignment) -> tuple[str, str]:
    """Get gapped rows by indexing the alignment, not parsing its display text."""
    sequence_1, sequence_2 = str(alignment[0]), str(alignment[1])
    validate_alignment_rows(sequence_1, sequence_2)
    return sequence_1, sequence_2


def sequence_identity(matches: int, alignment_length: int) -> float:
    """Calculate identity over all alignment columns, including gaps."""
    if alignment_length <= 0 or not 0 <= matches <= alignment_length:
        raise ValueError("Identity needs a positive length and a valid match count.")
    return 100.0 * matches / alignment_length


def count_alignment_columns(sequence_1: str, sequence_2: str) -> dict[str, int]:
    """Count matches, mismatches, gap columns, and gap runs in both rows."""
    validate_alignment_rows(sequence_1, sequence_2)
    counts = {"matches": 0, "mismatches": 0, "gap_columns": 0, "gap_openings": 0}
    for index, (base_1, base_2) in enumerate(zip(sequence_1, sequence_2)):
        if "-" in (base_1, base_2):
            counts["gap_columns"] += 1
        elif base_1 == base_2:
            counts["matches"] += 1
        else:
            counts["mismatches"] += 1
        for row in (sequence_1, sequence_2):
            if row[index] == "-" and (index == 0 or row[index - 1] != "-"):
                counts["gap_openings"] += 1
    return counts


def calculate_alignment_metrics(
    alignment: Alignment,
    species_1: str,
    species_2: str,
    method: str,
    algorithm: str,
) -> Metrics:
    """Use species 1 as query and species 2 as subject in all output fields."""
    query, subject = aligned_sequences(alignment)
    counts = count_alignment_columns(query, subject)
    length = len(query)
    if counts["matches"] + counts["mismatches"] + counts["gap_columns"] != length:
        raise ValueError("Alignment column counts are inconsistent.")
    query_length, subject_length = len(alignment.sequences[0]), len(alignment.sequences[1])
    query_start, subject_start = (int(value) + 1 for value in alignment.coordinates[:, 0])
    query_end, subject_end = (int(value) for value in alignment.coordinates[:, -1])
    query_bases, subject_bases = len(query.replace("-", "")), len(subject.replace("-", ""))
    if query_bases != query_end - query_start + 1 or subject_bases != subject_end - subject_start + 1:
        raise ValueError("Alignment rows and original sequence coordinates disagree.")
    return {
        "species_1": species_1, "species_2": species_2,
        "alignment_method": method, "algorithm_name": algorithm,
        "alignment_score": float(alignment.score),
        "query_length": query_length, "subject_length": subject_length,
        "alignment_length": length, **counts,
        "identity_percent": sequence_identity(counts["matches"], length),
        "query_coverage_percent": 100.0 * query_bases / query_length,
        "subject_coverage_percent": 100.0 * subject_bases / subject_length,
        "query_start": query_start, "query_end": query_end,
        "subject_start": subject_start, "subject_end": subject_end,
    }


def write_alignment_results(results: list[Metrics], path: Path) -> None:
    """Export metrics, rounding only CSV percentages to six decimals."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=ALIGNMENT_COLUMNS)
        writer.writeheader()
        for result in results:
            row = dict(result)
            for column in ("identity_percent", "query_coverage_percent", "subject_coverage_percent"):
                row[column] = f"{result[column]:.6f}"
            writer.writerow(row)


def write_alignment_text(
    alignment: Alignment,
    metrics: Metrics,
    aligner: PairwiseAligner,
    path: Path,
    block_width: int = 60,
) -> None:
    """Write numbered alignment blocks and the actual scoring parameters."""
    if block_width <= 0:
        raise ValueError("Alignment block width must be positive.")
    query, subject = aligned_sequences(alignment)
    lines = [
        f"Species 1 (query): {metrics['species_1']}",
        f"Species 2 (subject): {metrics['species_2']}",
        f"Method: {metrics['alignment_method']}",
        f"Algorithm: {aligner.algorithm}",
        f"Match: {aligner.match_score:g}; mismatch: {aligner.mismatch_score:g}; "
        f"gap open: {aligner.open_gap_score:g}; gap extend: {aligner.extend_gap_score:g}",
        "Internal and terminal gaps have the same scores in both sequences.",
        "Selection: first optimal alignment only; alternatives are not enumerated.",
        f"Score: {metrics['alignment_score']:g}; identity: {metrics['identity_percent']:.6f}%",
        f"Length: {metrics['alignment_length']}; matches: {metrics['matches']}; "
        f"mismatches: {metrics['mismatches']}; gap columns: {metrics['gap_columns']}; "
        f"gap openings: {metrics['gap_openings']}",
        f"Query: {metrics['query_start']}-{metrics['query_end']} of {metrics['query_length']}; "
        f"coverage: {metrics['query_coverage_percent']:.6f}%",
        f"Subject: {metrics['subject_start']}-{metrics['subject_end']} of {metrics['subject_length']}; "
        f"coverage: {metrics['subject_coverage_percent']:.6f}%",
        "Sequence coordinates are 1-based inclusive within the input COX1 sequence.",
        "Column numbers refer to this alignment (including gaps).",
        "Legend: | match, . mismatch, space gap. A gap-only block has '-' coordinates.",
        "",
    ]
    query_position, subject_position = int(metrics["query_start"]), int(metrics["subject_start"])
    for offset in range(0, len(query), block_width):
        block_1, block_2 = query[offset:offset + block_width], subject[offset:offset + block_width]
        markers = "".join(" " if "-" in (a, b) else "|" if a == b else "."
                          for a, b in zip(block_1, block_2))
        lines.append(f"Columns {offset + 1}-{offset + len(block_1)}")
        for label, block, position in (("Query", block_1, query_position),
                                       ("Subject", block_2, subject_position)):
            count = len(block.replace("-", ""))
            start, end = (str(position), str(position + count - 1)) if count else ("-", "-")
            lines.append(f"{label:<7} {start:>6} {block} {end}")
            if label == "Query":
                lines.append(" " * 15 + markers)
        query_position += len(block_1.replace("-", ""))
        subject_position += len(block_2.replace("-", ""))
        lines.append("")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
