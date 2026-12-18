"""Check independent biological position counters and difference classification."""

import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from src.difference_analysis import find_differences, summarize_differences, write_difference_results
from src.sequence_alignment import align_sequences, aligned_sequences, calculate_alignment_metrics


class DifferenceAnalysisTests(unittest.TestCase):
    """Use explicit gapped examples to avoid depending on optimal-alignment ties."""

    def find(self, first: str, second: str, query_start: int = 1, subject_start: int = 1) -> list[dict]:
        """Scan a synthetic pair with fixed labels."""
        return find_differences(first, second, "first", "second", "global", query_start, subject_start)

    def test_identical_sequences_have_zero_counts(self) -> None:
        differences = self.find("ACGT", "ACGT")
        self.assertEqual(differences, [])
        summary = summarize_differences(differences, "first", "second", "global")
        self.assertEqual([summary[key] for key in
                          ("substitution_count", "insertion_count", "deletion_count", "total_differences")], [0, 0, 0, 0])

    def test_single_substitution_record(self) -> None:
        self.assertEqual(self.find("ACGT", "ACCT"), [{
            "species_1": "first", "species_2": "second", "alignment_method": "global",
            "alignment_position": 3, "species_1_sequence_position": 3,
            "species_2_sequence_position": 3, "species_1_nucleotide": "G",
            "species_2_nucleotide": "C", "difference_type": "substitution",
        }])

    def test_insertion_relative_to_first_sequence(self) -> None:
        row = self.find("AC-GT", "ACGGT")[0]
        self.assertEqual(row["difference_type"], "insertion")
        self.assertEqual(row["alignment_position"], 3)
        self.assertEqual((row["species_1_sequence_position"], row["species_2_sequence_position"]), ("", 3))
        self.assertEqual((row["species_1_nucleotide"], row["species_2_nucleotide"]), ("-", "G"))

    def test_deletion_relative_to_first_sequence(self) -> None:
        row = self.find("ACGGT", "AC-GT")[0]
        self.assertEqual(row["difference_type"], "deletion")
        self.assertEqual((row["species_1_sequence_position"], row["species_2_sequence_position"]), (3, ""))

    def test_positions_after_insertion(self) -> None:
        rows = self.find("AC-GT", "ATTGC")
        self.assertEqual([row["alignment_position"] for row in rows], [2, 3, 5])
        self.assertEqual([(row["species_1_sequence_position"], row["species_2_sequence_position"])
                          for row in rows], [(2, 2), ("", 3), (4, 5)])
        self.assertEqual([row["difference_type"] for row in rows], ["substitution", "insertion", "substitution"])

    def test_positions_after_deletion(self) -> None:
        rows = self.find("ACGTA", "A-GTC")
        self.assertEqual([(row["species_1_sequence_position"], row["species_2_sequence_position"])
                          for row in rows], [(2, ""), (5, 4)])

    def test_independent_local_start_offsets(self) -> None:
        rows = find_differences("AC-GT", "ATTGC", "first", "second", "local", 3, 7)
        self.assertEqual([row["alignment_position"] for row in rows], [2, 3, 5])
        self.assertEqual([(row["species_1_sequence_position"], row["species_2_sequence_position"])
                          for row in rows], [(4, 8), ("", 9), (6, 11)])
        self.assertTrue(all(row["alignment_method"] == "local" for row in rows))

    def test_multiple_gaps_count_nucleotides(self) -> None:
        differences = self.find("AC--GT-A", "A-TTGTCA")
        summary = summarize_differences(differences, "first", "second", "global")
        self.assertEqual((summary["substitution_count"], summary["insertion_count"],
                          summary["deletion_count"], summary["total_differences"]), (0, 3, 1, 4))
        self.assertEqual([row["alignment_position"] for row in differences], [2, 3, 4, 7])

    def test_terminal_gap_positions(self) -> None:
        rows = self.find("--ACGT-", "TTACGTA")
        self.assertEqual([row["alignment_position"] for row in rows], [1, 2, 7])
        self.assertEqual([row["species_2_sequence_position"] for row in rows], [1, 2, 7])
        self.assertTrue(all(row["species_1_sequence_position"] == "" for row in rows))

    def test_real_local_alignment_offsets_with_internal_gap(self) -> None:
        alignment, aligner = align_sequences("TTACGTTGCAAA", "GGACGTTAGCACC", "local")
        metrics = calculate_alignment_metrics(alignment, "first", "second", "local", aligner.algorithm)
        rows = find_differences(*aligned_sequences(alignment), "first", "second", "local",
                                int(metrics["query_start"]), int(metrics["subject_start"]))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["alignment_position"], 6)
        self.assertEqual(rows[0]["species_1_sequence_position"], "")
        self.assertEqual(rows[0]["species_2_sequence_position"], 8)

    def test_invalid_rows_and_starts(self) -> None:
        for rows in (("", ""), ("AC", "A"), ("A-", "A-"), ("AN", "AC")):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.find(*rows)
        for starts in ((0, 1), (1, -2)):
            with self.subTest(starts=starts), self.assertRaises(ValueError):
                self.find("AC", "AC", *starts)

    def test_csv_preserves_blank_gap_positions(self) -> None:
        rows = self.find("AC-GT", "ATTGC")
        summary = summarize_differences(rows, "first", "second", "global")
        with TemporaryDirectory() as directory:
            root = Path(directory)
            write_difference_results(rows, [summary], root)
            with (root / "genetic_differences.csv").open(encoding="utf-8", newline="") as handle:
                output = list(csv.DictReader(handle))
            self.assertEqual(output[1]["species_1_sequence_position"], "")
            self.assertEqual(output[1]["species_2_sequence_position"], "3")
            with (root / "difference_summary.csv").open(encoding="utf-8", newline="") as handle:
                output_summary = next(csv.DictReader(handle))
            self.assertEqual(output_summary["total_differences"], "3")


if __name__ == "__main__":
    unittest.main()
