"""
Genome database and neighbour check.

The database is a reference-anchored alignment of previously sequenced genomes of the same
virus or subtype (e.g. MAFFT --addfragments --keeplength), including the reference. It is the
prior information PriorCons relies on: a candidate base may only be written if at least one of
the genomes closest to the sample carries it.

Inputs:  database alignment (FASTA, optionally .gz) and the reference ID.
Outputs: genome IDs, a (genomes x reference length) code matrix and the reference sequence.

Example:
    ids, genomes, ref = load_database("RSV_AD_db.aln.fasta.gz", "RSV_AD")
    idx, dist = nearest_genomes(encode(trusted), genomes, k=10)
    novel = novel_bases(encode(candidate), genomes[idx])
"""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

from .sequences import CODE_GAP, encode, read_fasta

logger = logging.getLogger(__name__)

# A genome must share at least half of the trusted A/C/G/T positions to be a neighbour, so a
# genome that barely overlaps the sample cannot become a neighbour by default.
MIN_SHARED_FRACTION = 0.5


def load_database(path: str | Path, ref_id: str) -> tuple[list[str], np.ndarray, str]:
    """
    Read the database alignment and move it to reference coordinates.

    Returns:
        (genome IDs, uint8 code matrix of the genomes without the reference, reference sequence
        normalised with normalised_reference)
    """
    ids, rows, length = [], [], None
    for seq_id, seq in read_fasta(path):
        codes = encode(seq, seq_id)
        if length is None:
            length = codes.size
        elif codes.size != length:
            raise ValueError(f"{path}: sequence '{seq_id}' has length {codes.size}, expected {length}: "
                             "the database is not an alignment")
        ids.append(seq_id)
        rows.append(codes)
    if not ids:
        raise ValueError(f"Database file is empty: {path}")
    if ref_id not in ids:
        raise ValueError(f"Reference ID '{ref_id}' not found in the database {path}")
    if len(set(ids)) != len(ids):
        logger.warning("Database %s contains duplicated sequence IDs", path)

    codes = np.vstack(rows)
    del rows
    ref_index = ids.index(ref_id)
    codes = codes[:, codes[ref_index] != CODE_GAP]
    # Decoding the gap-free reference row already yields the normalised form (A/C/G/T/N).
    ref_seq = np.frombuffer(b"ACGTN-", dtype=np.uint8)[codes[ref_index]].tobytes().decode()
    keep = [i for i in range(len(ids)) if i != ref_index]
    logger.info("Loaded database with %d genomes, reference length %d", len(keep), codes.shape[1])
    return [ids[i] for i in keep], codes[keep], ref_seq


def nearest_genomes(query: np.ndarray, genomes: np.ndarray, k: int = 10,
                    chunk_rows: int = 2000) -> tuple[np.ndarray, np.ndarray]:
    """
    Indices of the `k` database genomes closest to `query`, and their distances.

    Distance = mismatches / positions where both have A/C/G/T. The query is the trusted
    consensus, so only bases already supported by the sample choose the neighbours and the
    candidate never chooses its own judges. Ties keep database order.
    """
    query_base = query < 4
    n_query = int(query_base.sum())
    if n_query == 0 or genomes.shape[0] == 0:
        return np.array([], dtype=int), np.array([])
    dist = np.full(genomes.shape[0], np.inf)
    for i in range(0, genomes.shape[0], chunk_rows):
        block = genomes[i:i + chunk_rows]
        both = (block < 4) & query_base[None, :]
        shared = both.sum(axis=1)
        mismatches = (both & (block != query[None, :])).sum(axis=1)
        enough = shared >= MIN_SHARED_FRACTION * n_query
        dist[i:i + len(block)] = np.where(enough, mismatches / np.maximum(shared, 1), np.inf)
    order = np.argsort(dist, kind="stable")
    order = order[np.isfinite(dist[order])][:k]
    return order, dist[order]


def novel_bases(candidate: np.ndarray, neighbours: np.ndarray) -> np.ndarray:
    """
    True where the candidate has an A/C/G/T base that none of the neighbours carries.

    Positions where no neighbour has a base are False: there is nothing to compare with.
    """
    if neighbours.shape[0] == 0:
        return np.zeros(len(candidate), dtype=bool)
    neighbour_base = neighbours < 4
    carried = (neighbour_base & (neighbours == candidate[None, :])).any(axis=0)
    return (candidate < 4) & neighbour_base.any(axis=0) & ~carried
