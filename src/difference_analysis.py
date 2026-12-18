"""Detect nucleotide differences relative to the first aligned sequence."""

import csv
from collections import Counter
from pathlib import Path

from src.sequence_alignment import validate_alignment_rows


Difference = dict[str, str | int]
DIFFERENCE_COLUMNS = [
    "species_1", "species_2", "alignment_method", "alignment_position",
    "species_1_sequence_position", "species_2_sequence_position",
    "species_1_nucleotide", "species_2_nucleotide", "difference_type",
]
SUMMARY_COLUMNS = [
    "species_1", "species_2", "alignment_method", "substitution_count",
    "insertion_count", "deletion_count", "total_differences",
]


def find_differences(
    aligned_1: str,
    aligned_2: str,
    species_1: str,
    species_2: str,
    method: str,
    query_start: int = 1,
    subject_start: int = 1,
) -> list[Difference]:
    """Scan columns with independent 1-based positions; gaps have blank positions."""
    validate_alignment_rows(aligned_1, aligned_2)
    if query_start < 1 or subject_start < 1:
        raise ValueError("Sequence start positions must be 1-based and positive.")
    position_1, position_2 = query_start, subject_start
    differences = []
    for column, (base_1, base_2) in enumerate(zip(aligned_1, aligned_2), start=1):
        if base_1 != base_2:
            if base_1 == "-":
                difference_type = "insertion"
            elif base_2 == "-":
                difference_type = "deletion"
            else:
                difference_type = "substitution"
            differences.append({
                "species_1": species_1, "species_2": species_2,
                "alignment_method": method, "alignment_position": column,
                "species_1_sequence_position": position_1 if base_1 != "-" else "",
                "species_2_sequence_position": position_2 if base_2 != "-" else "",
                "species_1_nucleotide": base_1, "species_2_nucleotide": base_2,
                "difference_type": difference_type,
            })
        if base_1 != "-":
            position_1 += 1
        if base_2 != "-":
            position_2 += 1
    return differences


def summarize_differences(
    differences: list[Difference], species_1: str, species_2: str, method: str,
) -> Difference:
    """Count differing nucleotide columns, not evolutionary events or gap runs."""
    counts = Counter(row["difference_type"] for row in differences)
    return {
        "species_1": species_1, "species_2": species_2, "alignment_method": method,
        "substitution_count": counts["substitution"],
        "insertion_count": counts["insertion"],
        "deletion_count": counts["deletion"],
        "total_differences": len(differences),
    }


def write_difference_results(
    differences: list[Difference], summaries: list[Difference], directory: Path,
) -> None:
    """Write per-column differences and their per-alignment count summaries."""
    directory.mkdir(parents=True, exist_ok=True)
    for name, columns, rows in (
        ("genetic_differences.csv", DIFFERENCE_COLUMNS, differences),
        ("difference_summary.csv", SUMMARY_COLUMNS, summaries),
    ):
        with (directory / name).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
