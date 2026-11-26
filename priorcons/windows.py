"""
Window evaluation.

The genome is scanned in overlapping windows (reference coordinates). A window of the candidate
consensus is accepted only if it passes every check below; the first check that fails is
recorded as the window status in windows_trace.csv:

    trusted_complete          the trusted consensus has nothing to fill in the window
    no_gain                   the candidate has no A/C/G/T base at any fillable position
    candidate_too_incomplete  the candidate has max_candidate_missing or more non-A/C/G/T positions
    candidate_fragmented      the candidate is split in more than max_candidate_fragments blocks
    candidate_insertion       the candidate has an insertion relative to the reference, not shared
                              with the trusted consensus, inside the window or at its edges
    discordant                trusted and candidate disagree at more than max_discordant positions
                              where both have A/C/G/T
    neighbor_novel            the window would add a base that none of the database genomes closest
                              to the trusted consensus carries
    pass                      accepted

Example:
    windows = sliding_windows(len(ref), 100, 50)
    rows = evaluate_windows(windows, trusted, candidate, novel, anchors)
    accepted = accepted_positions(rows, len(ref))
"""
from __future__ import annotations

import numpy as np

from .sequences import is_base

WINDOW_STATUSES = (
    "trusted_complete", "no_gain", "candidate_too_incomplete", "candidate_fragmented",
    "candidate_insertion", "discordant", "neighbor_novel", "pass",
)


def sliding_windows(length: int, win: int = 100, overlap: int = 50) -> list[tuple[int, int]]:
    """
    (start, end) of overlapping windows over a sequence of `length` positions.

    A final window anchored at the 3' end is added when the regular step does not reach it,
    so every position is covered by at least one window.
    """
    if win <= 0 or overlap < 0:
        raise ValueError("Window size must be positive and overlap non-negative")
    if overlap >= win:
        raise ValueError("Window overlap must be smaller than the window size")
    if win > length:
        raise ValueError(f"Window size ({win}) larger than the reference ({length})")
    windows = [(start, start + win) for start in range(0, length - win + 1, win - overlap)]
    if windows[-1][1] < length:
        windows.append((length - win, length))
    return windows


def trusted_missing_mask(trusted: str) -> np.ndarray:
    """
    Positions of the trusted consensus that carry no call and may be filled: N and terminal gaps.

    Internal gaps are deletions called by the trusted consensus and ambiguity symbols are calls,
    so neither is ever filled.
    """
    arr = np.frombuffer(trusted.upper().encode(), dtype=np.uint8)
    mask = arr == ord("N")
    called = np.flatnonzero(arr != ord("-"))
    if called.size == 0:
        mask[:] = True
    else:
        mask[:called[0]] = True
        mask[called[-1] + 1:] = True
    return mask


def discordant_mask(trusted: str, candidate: str) -> tuple[np.ndarray, np.ndarray]:
    """(shared, discordant): positions with A/C/G/T in both, and those where the two differ."""
    shared = is_base(trusted) & is_base(candidate)
    differs = (np.frombuffer(trusted.encode(), dtype=np.uint8)
               != np.frombuffer(candidate.encode(), dtype=np.uint8))
    return shared, shared & differs


def evaluate_windows(windows: list[tuple[int, int]], trusted: str, candidate: str,
                     novel: np.ndarray, candidate_insertion_anchors: list[int],
                     max_candidate_missing: int = 50, max_candidate_fragments: int = 2,
                     max_discordant: int = 0) -> list[dict]:
    """
    Evaluate every window and return one row per window with its counts and status.

    Args:
        windows: (start, end) pairs in reference coordinates
        trusted, candidate: sequences in reference coordinates
        novel: True where the candidate base is carried by no neighbour (database.novel_bases)
        candidate_insertion_anchors: reference positions after which the candidate has an
            insertion that the trusted consensus lacks
        max_candidate_missing: windows with this many or more non-A/C/G/T candidate positions fail
        max_candidate_fragments: windows where the candidate has more gap-separated blocks fail
        max_discordant: maximum disagreements allowed where both consensuses have A/C/G/T
    """
    fillable = trusted_missing_mask(trusted)
    candidate_base = is_base(candidate)
    trusted_base = is_base(trusted)
    _, discordant = discordant_mask(trusted, candidate)
    # Only bases that would actually be written count towards the neighbour check.
    novel_fill = novel & fillable & candidate_base
    anchors = np.asarray(sorted(candidate_insertion_anchors), dtype=int)

    rows = []
    for start, end in windows:
        # An insertion after position start - 1 lies at the left edge of the window.
        n_anchors = int(((anchors >= start - 1) & (anchors < end)).sum())
        fragments = sum(1 for block in candidate[start:end].split("-") if block)
        row = {
            "start": start,
            "end": end,
            "trusted_missing": int(fillable[start:end].sum()),
            "candidate_missing": int((~candidate_base[start:end]).sum()),
            "candidate_fragments": fragments,
            "rescuable_positions": int((fillable[start:end] & candidate_base[start:end]).sum()),
            "shared_positions": int((trusted_base[start:end] & candidate_base[start:end]).sum()),
            "discordant_positions": int(discordant[start:end].sum()),
            "candidate_insertions": n_anchors,
            "novel_positions": int(novel_fill[start:end].sum()),
        }
        if row["trusted_missing"] == 0:
            status = "trusted_complete"
        elif row["rescuable_positions"] == 0:
            status = "no_gain"
        elif row["candidate_missing"] >= max_candidate_missing:
            status = "candidate_too_incomplete"
        elif not 1 <= fragments <= max_candidate_fragments:
            status = "candidate_fragmented"
        elif n_anchors:
            status = "candidate_insertion"
        elif row["discordant_positions"] > max_discordant:
            status = "discordant"
        elif row["novel_positions"] > 0:
            # Zero tolerance for bases absent from every neighbour (validated default).
            status = "neighbor_novel"
        else:
            status = "pass"
        row["status"] = status
        row["passed"] = status == "pass"
        rows.append(row)
    return rows


def accepted_positions(rows: list[dict], length: int) -> np.ndarray:
    """
    Positions accepted for filling: covered by at least one window and by no rejected window.

    With 50 % overlap every interior position lies in two windows and both must pass, which
    makes the result independent of window order.
    """
    covered = np.zeros(length + 1, dtype=int)
    rejected = np.zeros(length + 1, dtype=int)
    for row in rows:
        covered[row["start"]] += 1
        covered[row["end"]] -= 1
        if not row["passed"]:
            rejected[row["start"]] += 1
            rejected[row["end"]] -= 1
    return (np.cumsum(covered)[:-1] > 0) & (np.cumsum(rejected)[:-1] == 0)
