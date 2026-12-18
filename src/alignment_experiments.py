"""Evaluate three linear gap penalties using the existing alignment module."""

import csv
from itertools import combinations
from math import isclose
from pathlib import Path

from src.sequence_alignment import ALIGNMENT_COLUMNS, Metrics, align_sequences, calculate_alignment_metrics


SCENARIOS = [("low_gap_penalty", -1), ("baseline", -2), ("high_gap_penalty", -4)]
EXPERIMENT_COLUMNS = ["scenario", "match_score", "mismatch_score", "gap_open_score", "gap_extend_score", *ALIGNMENT_COLUMNS]


def run_parameter_experiments(sequences: dict[str, str]) -> list[Metrics]:
    """Run three scenarios for each pair and global/local method."""
    results = []
    for scenario, gap_score in SCENARIOS:
        for method in ("global", "local"):
            for first, second in combinations(sequences, 2):
                alignment, aligner = align_sequences(sequences[first], sequences[second], method,
                                                     2, -1, gap_score, gap_score)
                metrics = calculate_alignment_metrics(alignment, first, second, method, aligner.algorithm)
                results.append({"scenario": scenario, "match_score": 2, "mismatch_score": -1,
                                "gap_open_score": gap_score, "gap_extend_score": gap_score, **metrics})
    return results


def verify_baseline(experiments: list[Metrics], expected: list[Metrics]) -> None:
    """Compare recomputed baseline metrics to current or saved Phase 2 rows."""
    if any(any(column not in row for column in ALIGNMENT_COLUMNS) for row in expected):
        raise ValueError("Invalid baseline CSV: required columns are missing.")
    baseline = [row for row in experiments if row["scenario"] == "baseline"]
    key = lambda row: (row["species_1"], row["species_2"], row["alignment_method"])
    if len(baseline) != len(expected) or {key(row) for row in baseline} != {key(row) for row in expected}:
        raise ValueError("Baseline comparison has missing or duplicate alignment rows.")
    expected_by_key = {key(row): row for row in expected}
    if len(expected_by_key) != len(expected):
        raise ValueError("Duplicate saved baseline rows.")
    for row in baseline:
        previous = expected_by_key[key(row)]
        for column in ALIGNMENT_COLUMNS:
            try:
                equal = (str(row[column]) == str(previous[column]) if column in ALIGNMENT_COLUMNS[:4] else
                         isclose(float(row[column]), float(previous[column]), rel_tol=0, abs_tol=0.000001))
            except (KeyError, ValueError, TypeError) as error:
                raise ValueError(f"Invalid baseline field: {column}.") from error
            if not equal:
                raise ValueError(f"Baseline changed for {key(row)}: {column}.")


def write_parameter_experiments(results: list[Metrics], path: Path) -> None:
    """Export all experiment metrics and scoring parameters."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=EXPERIMENT_COLUMNS)
        writer.writeheader()
        for result in results:
            row = dict(result)
            for field in ("identity_percent", "query_coverage_percent", "subject_coverage_percent"):
                row[field] = f"{row[field]:.6f}"
            writer.writerow(row)
