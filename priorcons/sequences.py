"""
Sequence input and reference coordinates.

Reads FASTA files (plain or gzipped), validates and encodes nucleotides, moves aligned
sequences to reference coordinates and finds insertions relative to the reference.

Nucleotide codes used throughout the package:
    A=0, C=1, G=2, T=3, any other IUPAC symbol or N=4, gap=5

Example:
    ids, seqs = read_alignment("sample.aln.fasta")
    keep = reference_columns(seqs[ids.index("RSV_AD")])
    trusted = to_reference(seqs[ids.index("trusted")], keep)
"""
from __future__ import annotations

import gzip
import hashlib
from collections.abc import Iterator
from pathlib import Path

import numpy as np

CODE_AMBIGUOUS = 4
CODE_GAP = 5
_INVALID = 255

# Lookup table from ASCII byte to nucleotide code; U is read as T.
_ENCODE = np.full(256, _INVALID, dtype=np.uint8)
for _code, _base in enumerate("ACGT"):
    _ENCODE[ord(_base)] = _ENCODE[ord(_base.lower())] = _code
_ENCODE[ord("U")] = _ENCODE[ord("u")] = 3
for _base in "RYKMSWBDHVN":
    _ENCODE[ord(_base)] = _ENCODE[ord(_base.lower())] = CODE_AMBIGUOUS
_ENCODE[ord("-")] = CODE_GAP


def open_text(path: str | Path):
    """Open a text file for reading, transparently decompressing .gz files."""
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield (id, sequence) records; the id is the first word of the header."""
    name, chunks = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"{path}: empty FASTA header")
                name, chunks = header.split()[0], []
            else:
                if name is None:
                    raise ValueError(f"{path}: sequence data before the first FASTA header")
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def encode(seq: str, seq_id: str = "sequence") -> np.ndarray:
    """Encode a sequence as uint8 codes; raise on symbols that are not IUPAC nucleotides or '-'."""
    codes = _ENCODE[np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)]
    bad = np.flatnonzero(codes == _INVALID)
    if bad.size:
        symbols = sorted({seq[i] for i in bad[:50]})
        raise ValueError(f"Sequence '{seq_id}' contains invalid symbols {symbols} "
                         f"(first at alignment column {bad[0] + 1})")
    return codes


def is_base(seq: str) -> np.ndarray:
    """True at A/C/G/T positions; ambiguity symbols, N and gaps are False."""
    return encode(seq) < 4


def read_alignment(path: str | Path) -> tuple[list[str], list[str]]:
    """
    Read a small alignment (reference, trusted, candidate) as validated upper-case strings.

    Raises ValueError if the file is empty or the sequences differ in length.
    """
    ids, seqs = [], []
    for seq_id, seq in read_fasta(path):
        encode(seq, seq_id)
        ids.append(seq_id)
        seqs.append(seq.upper().replace("U", "T"))
    if not ids:
        raise ValueError(f"Alignment file is empty: {path}")
    if len({len(s) for s in seqs}) > 1:
        raise ValueError(f"Sequences in {path} do not all have the same length: not an alignment")
    return ids, seqs


def reference_columns(ref_aligned: str) -> np.ndarray:
    """Boolean mask of the alignment columns where the reference has a base (no gap)."""
    return np.frombuffer(ref_aligned.encode(), dtype=np.uint8) != ord("-")


def to_reference(seq_aligned: str, keep: np.ndarray) -> str:
    """Keep only the alignment columns selected by `keep` (see reference_columns)."""
    return np.frombuffer(seq_aligned.encode(), dtype=np.uint8)[keep].tobytes().decode()


def normalised_reference(seq: str) -> str:
    """Reference without gaps, upper case, U as T and every ambiguity symbol as N, for comparisons."""
    return np.frombuffer(b"ACGTN-", dtype=np.uint8)[encode(seq)].tobytes().decode().replace("-", "")


def detect_insertions(seq_aligned: str, ref_aligned: str) -> list[tuple[int, str]]:
    """
    Insertions of a sequence relative to the reference in the original (unfiltered) alignment.

    Returns (anchor, inserted string) pairs; the insertion follows reference position `anchor`
    (0-based), and -1 means before the first reference base.
    """
    if len(seq_aligned) != len(ref_aligned):
        raise ValueError("Aligned sequences must have the same length")
    insertions = []
    ref_pos = -1
    pos, length = 0, len(ref_aligned)
    while pos < length:
        if ref_aligned[pos] != "-":
            ref_pos += 1
            pos += 1
            continue
        inserted = []
        while pos < length and ref_aligned[pos] == "-":
            if seq_aligned[pos] != "-":
                inserted.append(seq_aligned[pos])
            pos += 1
        if inserted:
            insertions.append((ref_pos, "".join(inserted)))
    return insertions


def mask_to_intervals(mask: np.ndarray) -> list[tuple[int, int]]:
    """Convert a boolean mask into 0-based half-open (start, end) intervals."""
    padded = np.concatenate([[False], np.asarray(mask, dtype=bool), [False]]).astype(int)
    steps = np.diff(padded)
    return [(int(s), int(e)) for s, e in zip(np.flatnonzero(steps == 1), np.flatnonzero(steps == -1))]


def file_md5(path: str | Path, chunk_size: int = 1 << 20) -> str:
    """MD5 of a file's bytes, recorded in qc.json to trace the inputs."""
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()
