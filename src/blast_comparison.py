"""Run local BLAST+ and compare one selected HSP with pairwise alignments."""

import os
import shutil
from math import isclose, isfinite
from pathlib import Path

from src.sequence_alignment import Metrics


OUTFMT_FIELDS = "qseqid sseqid pident length nident mismatch gaps gapopen qstart qend sstart send qcovhsp qcovs evalue bitscore score".split()
BLAST_OPTIONS = [
    "-task", "blastn", "-strand", "plus", "-reward", "2", "-penalty", "-3",
    "-gapopen", "5", "-gapextend", "2", "-word_size", "11", "-dust", "no",
    "-soft_masking", "false", "-evalue", "10", "-num_threads", "1",
]
BLAST_ENVIRONMENT = {
    "BLAST_USAGE_REPORT": "false",
    "NCBI_DONT_USE_NCBIRC": "1",
    "NCBI_CONFIG__BLAST__DATA_LOADERS": "none",
}
HSP_COLUMNS = [
    "query_id", "subject_id", "reported_identity_percent", "alignment_length",
    "matches", "mismatches", "gap_columns", "gap_openings", "query_start",
    "query_end", "subject_start", "subject_end", "reported_qcovhsp", "reported_qcovs",
    "evalue", "bit_score", "raw_score",
]


def resolve_blast_executable(executable: str | None = None) -> Path:
    """Find an explicit path, BLASTN_PATH, or PATH entry."""
    requested = executable or os.environ.get("BLASTN_PATH")
    if requested:
        candidate = Path(requested).expanduser()
        if candidate.is_file():
            return candidate.resolve()
        found = shutil.which(requested)
        if found:
            return Path(found).resolve()
        raise ValueError(f"BLAST+ executable not found: {requested}. Check BLASTN_PATH.")
    found = shutil.which("blastn")
    if found:
        return Path(found).resolve()
    raise ValueError("Set BLASTN_PATH to a local blastn executable.")


def parse_blast_tsv(path: Path, query_length: int, subject_length: int) -> list[Metrics]:
    """Parse and validate every plus-strand HSP, preserving reported rounding."""
    if query_length <= 0 or subject_length <= 0:
        raise ValueError("BLAST coverage requires positive original sequence lengths.")
    hsps = []
    integer_columns = set(HSP_COLUMNS[3:12])
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            values = line.rstrip("\r\n").split("\t")
            try:
                if len(values) != len(HSP_COLUMNS):
                    raise ValueError(f"Expected {len(HSP_COLUMNS)} tab-separated fields.")
                hsp = {}
                for column, value in zip(HSP_COLUMNS, values):
                    hsp[column] = (value if column in ("query_id", "subject_id") else
                                   int(value) if column in integer_columns else float(value))
                numeric = [value for value in hsp.values() if isinstance(value, (int, float))]
                if not all(isfinite(value) for value in numeric):
                    raise ValueError("Nonfinite numeric value.")
                length = hsp["alignment_length"]
                matches, mismatches, gaps = (hsp[key] for key in ("matches", "mismatches", "gap_columns"))
                if length <= 0 or min(matches, mismatches, gaps, hsp["gap_openings"]) < 0:
                    raise ValueError("Invalid alignment length or negative counts.")
                if matches + mismatches + gaps != length:
                    raise ValueError("Matches + mismatches + gaps must equal alignment length.")
                if not ((gaps == hsp["gap_openings"] == 0) or 1 <= hsp["gap_openings"] <= gaps):
                    raise ValueError("Gap openings disagree with gap columns.")
                for role, original_length in (("query", query_length), ("subject", subject_length)):
                    if not 1 <= hsp[f"{role}_start"] <= hsp[f"{role}_end"] <= original_length:
                        raise ValueError("Invalid plus-strand coordinates.")
                query_bases = hsp["query_end"] - hsp["query_start"] + 1
                subject_bases = hsp["subject_end"] - hsp["subject_start"] + 1
                # Every paired column consumes one base in each row. A valid
                # total alone can hide an overlong row and a short opposite row.
                for role, span in (("query", query_bases), ("subject", subject_bases)):
                    if not matches + mismatches <= span <= length:
                        raise ValueError(f"Invalid {role} span for alignment length and gap count.")
                if query_bases + subject_bases != 2 * length - gaps:
                    raise ValueError("Coordinates and gap counts disagree.")
                identity = 100.0 * matches / length
                if not isclose(hsp["reported_identity_percent"], identity, abs_tol=0.00051, rel_tol=0):
                    raise ValueError("Reported identity disagrees with nucleotide counts.")
                if any(not 0 <= hsp[key] <= 100 for key in ("reported_qcovhsp", "reported_qcovs")):
                    raise ValueError("Reported query coverage is outside 0-100%.")
                if hsp["evalue"] < 0 or hsp["bit_score"] <= 0 or hsp["raw_score"] <= 0:
                    raise ValueError("Invalid E-value or score.")
                if not hsp["query_id"] or not hsp["subject_id"]:
                    raise ValueError("Missing sequence identifier.")
                hsp.update({
                    "identity_percent": identity,
                    "query_coverage_percent": 100.0 * query_bases / query_length,
                    "subject_coverage_percent": 100.0 * subject_bases / subject_length,
                    "selected_hsp_row": line_number,
                })
            except (ValueError, TypeError, OverflowError) as error:
                raise ValueError(f"Invalid BLAST TSV {path.name}, line {line_number}: {error}") from error
            hsps.append(hsp)
    return hsps


def select_best_hsp(hsps: list[Metrics]) -> Metrics | None:
    """Prefer bit score, then E-value, raw score, length, and coordinates."""
    if not hsps:
        return None
    return min(hsps, key=lambda row: (
        -row["bit_score"], row["evalue"], -row["raw_score"], -row["alignment_length"],
        row["query_start"], row["subject_start"], row["query_end"], row["subject_end"],
        row["query_id"], row["subject_id"], row["mismatches"], row["gap_columns"], row["gap_openings"],
    ))
