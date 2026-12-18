"""Check all scenarios and baseline agreement without fixed dataset results."""

import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from src.alignment_experiments import run_parameter_experiments, verify_baseline, write_parameter_experiments
from src.sequence_alignment import align_sequences, calculate_alignment_metrics


class AlignmentExperimentTests(unittest.TestCase):
    """Recompute small synthetic alignments under the requested scores."""

    def setUp(self) -> None:
        self.sequences = {"human": "ACGTACGT", "chimpanzee": "ACGTTCGT", "gorilla": "ACGTCGT"}
        self.results = run_parameter_experiments(self.sequences)

    def test_three_pairs_two_methods_three_scenarios(self) -> None:
        self.assertEqual(len(self.results), 18)
        self.assertEqual(len({(row["scenario"], row["species_1"], row["species_2"], row["alignment_method"])
                              for row in self.results}), 18)
        for row in self.results:
            expected_gap = {"low_gap_penalty": -1, "baseline": -2, "high_gap_penalty": -4}[row["scenario"]]
            self.assertEqual((row["match_score"], row["mismatch_score"], row["gap_open_score"], row["gap_extend_score"]),
                             (2, -1, expected_gap, expected_gap))

    def test_baseline_matches_independent_default_calls(self) -> None:
        expected = []
        for method in ("global", "local"):
            for first, second in (("human", "chimpanzee"), ("human", "gorilla"), ("chimpanzee", "gorilla")):
                alignment, aligner = align_sequences(self.sequences[first], self.sequences[second], method)
                expected.append(calculate_alignment_metrics(alignment, first, second, method, aligner.algorithm))
        verify_baseline(self.results, expected)
        with TemporaryDirectory() as directory:
            path = Path(directory) / "experiments.csv"
            write_parameter_experiments(self.results, path)
            with path.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 18)
            verify_baseline(self.results, [row for row in rows if row["scenario"] == "baseline"])

    def test_count_score_identity_and_coverage_consistency(self) -> None:
        for row in self.results:
            self.assertEqual(row["matches"] + row["mismatches"] + row["gap_columns"], row["alignment_length"])
            self.assertEqual(row["alignment_score"], 2 * row["matches"] - row["mismatches"] + row["gap_open_score"] * row["gap_columns"])
            self.assertAlmostEqual(row["identity_percent"], 100 * row["matches"] / row["alignment_length"])
            for role in ("query", "subject"):
                consumed = row[f"{role}_end"] - row[f"{role}_start"] + 1
                self.assertAlmostEqual(row[f"{role}_coverage_percent"], 100 * consumed / row[f"{role}_length"])

    def test_baseline_changes_are_rejected(self) -> None:
        expected = [dict(row) for row in self.results if row["scenario"] == "baseline"]
        expected[0]["matches"] += 1
        with self.assertRaisesRegex(ValueError, "Baseline changed"):
            verify_baseline(self.results, expected)
        with self.assertRaisesRegex(ValueError, "missing or duplicate"):
            verify_baseline(self.results, [])


if __name__ == "__main__":
    unittest.main()
