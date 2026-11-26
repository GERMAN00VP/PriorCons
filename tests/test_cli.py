"""End-to-end tests of priorcons integrate-consensus on small synthetic datasets."""
import csv
import json

import numpy as np
import pytest
from conftest import random_genome, write_fasta

from priorcons import __version__, cli
from priorcons.sequences import read_fasta


def mutate(seq, rate, rng):
    s = np.array(list(seq))
    mut = rng.random(len(s)) < rate
    s[mut] = rng.choice(list("ACGT"), size=mut.sum())
    return "".join(s)


@pytest.fixture
def dataset(tmp_path):
    """Reference, 40 database genomes 1 % away from it, and a sample with a 60-nt masked block."""
    rng = np.random.default_rng(7)
    ref = random_genome(1000, 7)
    db = [("REF", ref)] + [(f"g{i}", mutate(ref, 0.01, rng)) for i in range(40)]
    truth = db[1][1]  # a genome every base of which the database carries
    write_fasta(tmp_path / "db.fasta", db)
    trusted = truth[:300] + "N" * 60 + truth[360:]
    aln = write_fasta(tmp_path / "aln.fasta", [("REF", ref), ("T", trusted), ("C", truth)])
    return tmp_path, ref, truth, trusted, aln


def integrate(tmp, aln, *extra, out="out"):
    code = cli.main(["integrate-consensus", "--input", str(aln), "--ref", "REF", "--trusted", "T",
                     "--candidate", "C", "--database", str(tmp / "db.fasta"),
                     "--output_dir", str(tmp / out), *extra])
    return code, tmp / out


def trace(out):
    with open(out / "windows_trace.csv") as fh:
        return list(csv.DictReader(fh))


def test_help_and_version(capsys):
    assert cli.main([]) == 0
    assert cli.main(["--version"]) == 0
    assert __version__ in capsys.readouterr().out
    assert cli.main(["unknown-command"]) == 1


def test_end_to_end(dataset):
    tmp, _, truth, _, aln = dataset
    code, out = integrate(tmp, aln, "--name", "sampleX")
    assert code == 0
    (name, seq), = read_fasta(out / "integrated_consensus.fasta")
    assert name == "sampleX" and seq == truth
    qc = json.loads((out / "qc.json").read_text())
    assert qc["rescued_bases"] == 60 and qc["rescued_intervals"] == [[300, 360]]
    assert qc["windows_pass"] == 3 and qc["final_coverage"] == 100.0
    assert qc["database_genomes"] == 40 and len(qc["database_md5"]) == 32
    assert len(qc["closest_genomes"]) == 10 and qc["closest_genomes"][0]["id"] == "g0"
    assert sum(qc[f"windows_{s}"] for s in ("trusted_complete", "pass")) == qc["n_windows"]
    assert {"status", "novel_positions", "discordant_positions"} <= set(trace(out)[0])


def test_rescued_annotation_files(dataset):
    tmp, _, _, _, aln = dataset
    code, out = integrate(tmp, aln)
    assert code == 0
    bed = (out / "rescued.bed").read_text().split("\n")[0].split("\t")
    assert [int(bed[1]), int(bed[2])] == [300, 360]
    tbl = (out / "rescued.tbl").read_text().splitlines()
    assert tbl[0].startswith(">Feature") and tbl[1] == "301\t360\tmisc_feature"


def test_base_carried_by_no_neighbour_blocks_its_windows(dataset):
    tmp, ref, truth, trusted, _ = dataset
    db = dict(read_fasta(tmp / "db.fasta"))
    pos = 330
    absent = next(b for b in "ACGT" if all(g[pos] != b for g in db.values()))
    cand = truth[:pos] + absent + truth[pos + 1:]
    aln = write_fasta(tmp / "novel.fasta", [("REF", ref), ("T", trusted), ("C", cand)])
    code, out = integrate(tmp, aln)
    assert code == 0
    assert [r["status"] for r in trace(out) if r["start"] in ("250", "300")] == ["neighbor_novel"] * 2
    qc = json.loads((out / "qc.json").read_text())
    (_, seq), = read_fasta(out / "integrated_consensus.fasta")
    assert seq[pos] == "N" and qc["rescued_bases"] < 60


def test_discordant_candidate_is_rejected(dataset):
    tmp, ref, truth, trusted, _ = dataset
    pos = 290  # called by the trusted consensus, in the window 250-350
    cand = truth[:pos] + ("A" if truth[pos] != "A" else "C") + truth[pos + 1:]
    aln = write_fasta(tmp / "d.fasta", [("REF", ref), ("T", trusted), ("C", cand)])
    code, out = integrate(tmp, aln)
    qc = json.loads((out / "qc.json").read_text())
    assert code == 0 and qc["windows_discordant"] >= 1 and qc["discordant_positions"] == 1
    code, out = integrate(tmp, aln, "--max-discordant", "1", out="out2")
    assert json.loads((out / "qc.json").read_text())["windows_discordant"] == 0


def test_candidate_only_insertion_blocks_rescue(dataset):
    tmp, ref, truth, trusted, _ = dataset
    ins = "GATTACA"
    ref_aln = ref[:330] + "-" * len(ins) + ref[330:]
    c_aln = truth[:330] + ins + truth[330:]
    aln = write_fasta(tmp / "i.fasta", [("REF", ref_aln), ("T", trusted[:330] + "-" * 7 + trusted[330:]),
                                        ("C", c_aln)])
    code, out = integrate(tmp, aln)
    assert code == 0
    qc = json.loads((out / "qc.json").read_text())
    assert qc["windows_candidate_insertion"] >= 1 and qc["candidate_only_insertions"] == [[329, 7]]
    # the same insertion in the trusted consensus is consistent: rescue proceeds and it is kept
    aln2 = write_fasta(tmp / "i2.fasta", [("REF", ref_aln), ("T", trusted[:330] + ins + trusted[330:]),
                                          ("C", c_aln)])
    code, out = integrate(tmp, aln2, out="out2")
    assert code == 0
    qc = json.loads((out / "qc.json").read_text())
    assert qc["windows_candidate_insertion"] == 0 and qc["trusted_insertions"] == [[329, ins]]
    (_, seq), = read_fasta(out / "integrated_consensus.fasta")
    assert seq == truth[:330] + ins + truth[330:]


def test_indel_structure_of_the_trusted_assembly_is_never_changed(dataset):
    """Insertions and deletions come from the trusted assembly only, never from the candidate."""
    tmp, ref, truth, _, _ = dataset
    ref_aln = ref[:400] + "---" + ref[400:600] + "--" + ref[600:]
    trusted = truth[:400] + "ACG" + truth[400:500] + "-" * 20 + truth[520:600] + "--" + truth[600:]
    cand = truth[:400] + "ACG" + truth[400:600] + "TT" + truth[600:]
    aln = write_fasta(tmp / "indel.fasta", [("REF", ref_aln), ("T", trusted), ("C", cand)])
    code, out = integrate(tmp, aln)
    assert code == 0
    (_, seq), = read_fasta(out / "integrated_consensus.fasta")
    assert seq[400:403] == "ACG" and seq[503:523] == "N" * 20
    assert "TT" + truth[600:610] not in seq
    qc = json.loads((out / "qc.json").read_text())
    assert qc["n_trusted_insertions"] == 1 and qc["candidate_only_insertions"] == [[599, 2]]


def test_alignment_warning(dataset):
    tmp, ref, _, trusted, _ = dataset
    other = random_genome(1000, 123)
    aln = write_fasta(tmp / "bad.fasta", [("REF", ref), ("T", trusted), ("C", other)])
    code, out = integrate(tmp, aln)
    qc = json.loads((out / "qc.json").read_text())
    assert code == 0 and qc["alignment_warning"] and qc["candidate_ref_identity"] < 0.5
    assert qc["rescued_bases"] == 0


def test_reference_must_match_the_database(dataset):
    tmp, _, truth, trusted, _ = dataset
    aln = write_fasta(tmp / "other_ref.fasta", [("REF", random_genome(1000, 99)), ("T", trusted), ("C", truth)])
    assert integrate(tmp, aln)[0] == 2
    assert integrate(tmp, aln, "--skip-ref-check")[0] == 0
    short = write_fasta(tmp / "short.fasta", [("REF", "A" * 500), ("T", "A" * 500), ("C", "A" * 500)])
    assert integrate(tmp, short, "--skip-ref-check")[0] == 2


@pytest.mark.parametrize("records,extra", [
    ([("REF", "ACGT"), ("T", "ACGT"), ("T", "ACGT")], []),          # duplicated IDs
    ([("REF", "ACGT"), ("T", "ACGX"), ("C", "ACGT")], []),          # invalid symbol
    ([("REF", "ACGT"), ("T", "ACGT"), ("X", "ACGT")], []),          # candidate ID missing
    ([("REF", "ACGT"), ("T", "ACGT"), ("C", "ACGT")], ["--max-discordant", "-1"]),
    ([("REF", "ACGT"), ("T", "ACGT"), ("C", "ACGT")], ["--neighbors", "0"]),
])
def test_invalid_inputs_exit_2(dataset, records, extra):
    tmp = dataset[0]
    aln = write_fasta(tmp / "bad.fasta", records)
    assert integrate(tmp, aln, *extra)[0] == 2


def test_missing_files_exit_2(dataset):
    tmp, _, _, _, aln = dataset
    assert integrate(tmp, tmp / "none.fasta")[0] == 2
    (tmp / "db.fasta").unlink()
    assert integrate(tmp, aln)[0] == 2
