"""Shared helpers for the PriorCons tests."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DATA = Path(__file__).resolve().parent / "data"


def write_fasta(path, records):
    """Write (name, sequence) records to a FASTA file and return its path."""
    with open(path, "w") as fh:
        fh.writelines(f">{name}\n{seq}\n" for name, seq in records)
    return path


def random_genome(length, seed=0):
    """Random A/C/G/T sequence of the given length."""
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=length))


@pytest.fixture(scope="session")
def data_dir():
    return DATA


@pytest.fixture
def genome():
    return random_genome
