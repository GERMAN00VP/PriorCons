"""
Regression on real RSV-A data: 104 open-access Pathoplexus genomes (tests/data/README.md) and
two simulated samples whose truth is known (sim_truth.fasta).

The expected values are fixed outputs of the checks this version implements (neighbour check
with no base absent from every neighbour, no likelihood test): the integrated sequences must
stay identical (md5) and contain no error against the truth.
"""
import hashlib
import json

import pytest

from priorcons import cli
from priorcons.sequences import read_fasta

EXPECTED = {
    "sim1": {"rescued_bases": 830, "final_coverage": 96.662, "windows_pass": 26,
             "md5": "f693c5ab5c185e9322b1f4130a8d6593"},
    "sim2": {"rescued_bases": 630, "final_coverage": 95.352, "windows_pass": 23,
             "md5": "5d488a70f71c508e0e2a47d661ff5a28"},
}


@pytest.mark.parametrize("sample", ["sim1", "sim2"])
def test_simulated_samples(data_dir, tmp_path, sample):
    out = tmp_path / sample
    assert cli.main(["integrate-consensus", "--input", str(data_dir / f"{sample}.aln.fasta"),
                     "--ref", "RSV_AD", "--trusted", "trusted", "--candidate", "candidate",
                     "--database", str(data_dir / "RSV_AD_db.aln.fasta.gz"),
                     "--output_dir", str(out), "--name", sample]) == 0
    qc = json.loads((out / "qc.json").read_text())
    expected = EXPECTED[sample]
    for key in ("rescued_bases", "final_coverage", "windows_pass"):
        assert qc[key] == expected[key], key
    assert qc["database_genomes"] == 104 and len(qc["closest_genomes"]) == 10
    (_, seq), = read_fasta(out / "integrated_consensus.fasta")
    assert hashlib.md5(seq.encode()).hexdigest() == expected["md5"]
    (_, truth), = read_fasta(data_dir / "sim_truth.fasta")
    assert sum(1 for a, b in zip(seq, truth.upper()) if a in "ACGT" and a != b) == 0
