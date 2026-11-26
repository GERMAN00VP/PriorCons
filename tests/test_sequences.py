"""Tests of FASTA input, encoding, reference coordinates and insertions."""
import gzip

import numpy as np
import pytest
from conftest import write_fasta

from priorcons.sequences import (
    detect_insertions,
    encode,
    file_md5,
    is_base,
    mask_to_intervals,
    normalised_reference,
    read_alignment,
    read_fasta,
    reference_columns,
    to_reference,
)


def test_encode_codes():
    assert list(encode("ACGTacgtUuRYNn-")) == [0, 1, 2, 3, 0, 1, 2, 3, 3, 3, 4, 4, 4, 4, 5]
    assert is_base("ACGTNRY-").tolist() == [1, 1, 1, 1, 0, 0, 0, 0]


@pytest.mark.parametrize("bad", ["ACGTX", "ACG*T", "AC GT", "ACGT.", "ACGTÑ"])
def test_encode_rejects_invalid_symbols(bad):
    with pytest.raises(ValueError, match="invalid symbols"):
        encode(bad, "s1")


def test_read_fasta_multiline_gz_and_header_words(tmp_path):
    text = ">seq1 description here\nACGT\nAC\n\n>seq2\nNNNN\n"
    plain = tmp_path / "a.fasta"
    plain.write_text(text)
    gz = tmp_path / "a.fasta.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(text)
    for path in (plain, gz):
        assert list(read_fasta(path)) == [("seq1", "ACGTAC"), ("seq2", "NNNN")]


def test_read_fasta_rejects_sequence_before_header(tmp_path):
    p = tmp_path / "bad.fasta"
    p.write_text("ACGT\n>s\nACGT\n")
    with pytest.raises(ValueError):
        list(read_fasta(p))


def test_read_alignment_normalises_and_checks_lengths(tmp_path):
    p = write_fasta(tmp_path / "a.fasta", [("r", "acgu-"), ("s", "ACGTN")])
    assert read_alignment(p) == (["r", "s"], ["ACGT-", "ACGTN"])
    write_fasta(p, [("r", "ACGT"), ("s", "ACG")])
    with pytest.raises(ValueError, match="same length"):
        read_alignment(p)
    p.write_text("")
    with pytest.raises(ValueError, match="empty"):
        read_alignment(p)


def test_reference_coordinates():
    keep = reference_columns("AC--GT")
    assert to_reference("ACTTGT", keep) == "ACGT" and to_reference("A-AAG-", keep) == "A-G-"


def test_normalised_reference():
    assert normalised_reference("acg-tR") == normalised_reference("ACGUN") == "ACGTN"


def test_detect_insertions():
    assert detect_insertions("ACTTTG-CCAN", "AC---GT--A-") == [(1, "TTT"), (3, "CC"), (4, "N")]
    assert detect_insertions("-AC", "-AC") == []
    assert detect_insertions("GAC", "-AC") == [(-1, "G")]


def test_mask_to_intervals():
    assert mask_to_intervals(np.array([0, 1, 1, 0, 1], bool)) == [(1, 3), (4, 5)]
    assert mask_to_intervals(np.zeros(3, bool)) == []


def test_file_md5(tmp_path):
    p = tmp_path / "x"
    p.write_bytes(b"hello")
    assert file_md5(p) == "5d41402abc4b2a76b9719d911017c592"
