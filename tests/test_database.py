"""Tests of the database reader and the neighbour check."""
import gzip

import numpy as np
import pytest
from conftest import write_fasta

from priorcons.database import load_database, nearest_genomes, novel_bases
from priorcons.sequences import encode


def test_load_database_moves_to_reference_coordinates(tmp_path):
    p = tmp_path / "db.fasta.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(">g1\nACTTGT\n>REF\nAC--GR\n>g2\nA-AAG-\n")
    ids, genomes, ref = load_database(p, "REF")
    assert ids == ["g1", "g2"] and ref == "ACGN"
    assert genomes.tolist() == [encode("ACGT").tolist(), encode("A-G-").tolist()]


def test_load_database_errors(tmp_path):
    p = write_fasta(tmp_path / "db.fasta", [("REF", "ACGT"), ("g", "ACG")])
    with pytest.raises(ValueError, match="not an alignment"):
        load_database(p, "REF")
    write_fasta(p, [("g", "ACGT")])
    with pytest.raises(ValueError, match="not found"):
        load_database(p, "REF")


def test_nearest_genomes_ranks_by_distance_and_needs_overlap():
    query = encode("ACGTACGTAC")
    genomes = np.vstack([encode("ACGTACGTAA"),     # 1 mismatch
                         encode("ACGTACGTAC"),     # identical
                         encode("NNNNNNNNAC"),     # identical but shares < 50 % of the query
                         encode("TTGTACGTAC")])    # 2 mismatches
    idx, dist = nearest_genomes(query, genomes, k=10)
    assert idx.tolist() == [1, 0, 3] and dist[0] == 0
    assert nearest_genomes(query, genomes, k=1)[0].tolist() == [1]
    assert len(nearest_genomes(encode("NNNN"), genomes[:, :4])[0]) == 0


def test_novel_bases():
    neighbours = np.vstack([encode("ACGN"), encode("ATGN")])
    # T at 1 is carried by the second genome, A at 2 by none, position 3 has nothing to compare with
    assert novel_bases(encode("ATAC"), neighbours).tolist() == [False, False, True, False]
    assert not novel_bases(encode("ACGT"), neighbours[:0]).any()
