"""
Output files of an integration.

Writes windows_trace.csv (one row per window), the rescued stretches as BED and as an INSDC
feature table (rescued.bed, rescued.tbl), and computes the summary metrics stored in qc.json.

Example:
    write_windows_trace(rows, out / "windows_trace.csv")
    features = rescued_features(rescued, final.coordinates)
    write_rescued_annotation(features, "sample1", out / "rescued.bed", out / "rescued.tbl", "0.2.0")
"""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

import numpy as np

from .consensus import FinalSequence
from .sequences import mask_to_intervals
from .windows import WINDOW_STATUSES, discordant_mask


def write_windows_trace(rows: list[dict], path: Path) -> None:
    """Write the window table (columns as produced by windows.evaluate_windows)."""
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def rescued_features(rescued: np.ndarray, coordinates: np.ndarray) -> list[tuple[int, int]]:
    """
    Rescued stretches in the coordinates of the integrated FASTA: 0-based half-open (start, end).

    A stretch interrupted by a trusted insertion is reported as separate features.
    """
    pos = coordinates[np.asarray(rescued, dtype=bool) & (coordinates >= 0)]
    if pos.size == 0:
        return []
    breaks = np.flatnonzero(np.diff(pos) != 1)
    starts = np.concatenate([[pos[0]], pos[breaks + 1]])
    ends = np.concatenate([pos[breaks], [pos[-1]]]) + 1
    return [(int(s), int(e)) for s, e in zip(starts, ends)]


def write_rescued_annotation(features: list[tuple[int, int]], name: str, bed_path: Path,
                             tbl_path: Path, version: str) -> None:
    """
    Write the rescued stretches as BED (0-based) and as an INSDC 5-column feature table
    (1-based, misc_feature) to submit with the sequence, so rescued bases stay identifiable.
    """
    with open(bed_path, "w") as fh:
        fh.writelines(f"{name}\t{start}\t{end}\tpriorcons_rescued\n" for start, end in features)
    with open(tbl_path, "w") as fh:
        fh.write(f">Feature {name}\n")
        for start, end in features:
            fh.write(f"{start + 1}\t{end}\tmisc_feature\n")
            fh.write("\t\t\tnote\tbases below the coverage threshold of the consensus, filled from a "
                     f"lower-coverage consensus after prior-guided validation (PriorCons {version})\n")


def _coverage(seq: str) -> float:
    """Percentage of positions with a call (anything but N or gap)."""
    missing = sum(1 for c in seq if c in "Nn-")
    return round((len(seq) - missing) / len(seq) * 100, 3)


def _substitutions(ref: str, seq: str) -> int:
    """Positions where `seq` has a call (not N or gap) that differs from the reference."""
    return sum(1 for r, s in zip(ref, seq) if r != s and s not in "-nN")


def _identity(seq: str, ref: str) -> float | None:
    """Fraction of identical bases where both have A/C/G/T (None if there is no such position)."""
    shared, discordant = discordant_mask(seq, ref)
    if not shared.any():
        return None
    return round(float((shared & ~discordant).sum() / shared.sum()), 4)


def qc_metrics(ref: str, trusted: str, candidate: str, consensus: str, rescued: np.ndarray,
               rows: list[dict], final: FinalSequence,
               candidate_insertions: list[tuple[int, str]]) -> dict:
    """Summary metrics of one integration (sequences in reference coordinates)."""
    trusted_cov = _coverage(trusted)
    final_cov = _coverage(consensus)
    trusted_subs = _substitutions(ref, trusted)
    final_subs = _substitutions(ref, consensus)
    # Substitutions expected if the rescued part diverged from the reference like the trusted part.
    expected = round(final_cov * trusted_subs / trusted_cov, 3) if trusted_cov else float("nan")
    shared, discordant = discordant_mask(trusted, candidate)
    n_shared = int(shared.sum())
    status_counts = Counter(row["status"] for row in rows)

    qc = {
        "ref_length": len(consensus),
        "trusted_coverage": trusted_cov,
        "final_coverage": final_cov,
        "coverage_gain": round(final_cov - trusted_cov, 3),
        "rescued_bases": int(rescued.sum()),
        "rescued_intervals": mask_to_intervals(rescued),
        "trusted_substitutions": trusted_subs,
        "final_substitutions": final_subs,
        "expected_substitutions": expected,
        "observed_minus_expected_substitutions": round(final_subs - expected, 3),
        "trusted_insertions": [[int(a), s] for a, s in final.insertions],
        "n_trusted_insertions": len(final.insertions),
        "trusted_insertions_length": sum(len(s) for _, s in final.insertions),
        "skipped_n_insertions": len(final.skipped_insertions),
        "masked_gaps": [[int(s), int(n)] for s, n in final.masked_gaps],
        "candidate_only_insertions": [[int(a), len(s)] for a, s in candidate_insertions],
        "trusted_ref_identity": _identity(trusted, ref),
        "candidate_ref_identity": _identity(candidate, ref),
        "shared_positions": n_shared,
        "discordant_positions": int(discordant.sum()),
        "discordance_per_10kb": round(discordant.sum() / n_shared * 1e4, 3) if n_shared else None,
        "n_windows": len(rows),
        "n_windows_passed": sum(1 for row in rows if row["passed"]),
    }
    for status in WINDOW_STATUSES:
        qc[f"windows_{status}"] = int(status_counts.get(status, 0))
    return qc
