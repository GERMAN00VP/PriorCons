"""
Integrated consensus.

Fills the accepted missing positions of the trusted consensus with candidate bases, then puts
back the structure of the trusted assembly that was removed when moving to reference coordinates
(its insertions) and masks long gap runs.

Example:
    consensus, rescued = fill_consensus(trusted, candidate, accepted)
    final = restore_trusted_structure(trusted_aln, ref_aln, consensus, max_deletion_length=15)
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .sequences import detect_insertions, is_base, mask_to_intervals
from .windows import trusted_missing_mask


def fill_consensus(trusted: str, candidate: str, accepted: np.ndarray) -> tuple[str, np.ndarray]:
    """
    Integrated consensus in reference coordinates, and the mask of rescued positions.

    The trusted consensus is never overwritten: a position is taken from the candidate only if
    it is missing in the trusted consensus, accepted by the windows and A/C/G/T in the candidate
    (ambiguity symbols, N and gaps of the candidate are never written).
    """
    if len(candidate) != len(trusted):
        raise ValueError("Trusted and candidate sequences must have the same length")
    rescued = accepted & trusted_missing_mask(trusted) & is_base(candidate)
    consensus = np.array(list(trusted))
    consensus[rescued] = np.array(list(candidate))[rescued]
    return "".join(consensus), rescued


@dataclass
class FinalSequence:
    """Integrated consensus in output form, with what was restored and masked."""

    sequence: str                         # gap-free sequence written to the FASTA
    insertions: list[tuple[int, str]]     # trusted insertions put back (anchor, string)
    skipped_insertions: list[tuple[int, str]]  # trusted insertions made only of N, not put back
    masked_gaps: list[tuple[int, int]]    # (start, length) of gap runs written as N
    coordinates: np.ndarray               # output position of each reference position, -1 if not written


def restore_trusted_structure(trusted_aln: str, ref_aln: str, consensus: str,
                              max_deletion_length: int = 15) -> FinalSequence:
    """
    Re-insert the trusted insertions and mask long gaps in the integrated consensus.

    - Every trusted insertion is kept whatever its length (e.g. the 72-nt G duplication of
      RSV-A); insertions made only of N carry no information and are skipped.
    - Candidate insertions are never added: the candidate only fills reference positions.
    - Gap runs longer than `max_deletion_length` (0 disables it), i.e. long internal deletions
      of the trusted consensus and terminal stretches reached by neither consensus, are written
      as the same number of N, so the output keeps the reference length there.

    Args:
        trusted_aln, ref_aln: trusted and reference rows of the original alignment
        consensus: integrated consensus in reference coordinates (may contain '-')
    """
    ref_length = sum(1 for c in ref_aln if c != "-")
    if len(consensus) != ref_length:
        raise ValueError("The consensus must have one position per reference base")

    kept, skipped = [], []
    for anchor, inserted in detect_insertions(trusted_aln, ref_aln):
        if set(inserted.upper()) <= {"N"}:
            skipped.append((anchor, inserted))
        else:
            kept.append((anchor, inserted))
    after_anchor = {}
    for anchor, inserted in kept:
        after_anchor[anchor] = after_anchor.get(anchor, "") + inserted

    bases = list(consensus)
    masked = []
    if max_deletion_length > 0:
        gaps = np.frombuffer(consensus.encode(), dtype=np.uint8) == ord("-")
        for start, end in mask_to_intervals(gaps):
            if end - start > max_deletion_length:
                bases[start:end] = ["N"] * (end - start)
                masked.append((start, end - start))

    # Build the output and record where each reference position lands in it.
    pieces = [after_anchor.get(-1, "")]
    written = len(pieces[0])
    coordinates = np.full(ref_length, -1, dtype=int)
    for pos, base in enumerate(bases):
        if base != "-":
            coordinates[pos] = written
            pieces.append(base)
            written += 1
        inserted = after_anchor.get(pos, "")
        pieces.append(inserted)
        written += len(inserted)
    return FinalSequence("".join(pieces), kept, skipped, masked, coordinates)
