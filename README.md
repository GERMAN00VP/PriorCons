# PriorCons

**Prior-guided consensus integration for viral genomes**

PriorCons fills the positions that a high-confidence consensus leaves as `N` with bases from a
less conservative consensus of the same sample, and only where genomes already sequenced for that
virus support them. Bases the high-confidence consensus called are never changed.

It takes three sequences aligned to a reference:

- a **trusted** consensus: produced with stringent criteria, reliable but with masked positions;
- a **candidate** consensus: from the same reads with relaxed criteria (lower depth, another
  assembler...). Which candidate to use, and with which thresholds, is decided upstream by the
  pipeline or the user; PriorCons takes it as given;
- the **reference** used for both.

The prior information is a **database** of genomes of the same virus or subtype aligned to the
same reference. For every 100-nt window, a candidate base may only be written if at least one of
the 10 database genomes closest to the sample carries it.

---

## Installation

```bash
conda install -c bioconda priorcons
# or
pip install priorcons
```

The only dependency is `numpy`.

---

## Workflow

1. **Align the database to the reference** (once per virus or subtype), keeping reference
   coordinates, and include the reference in the file:

   ```bash
   mafft --6merpair --keeplength --addfragments database.fasta reference.fasta | gzip > database.aln.fasta.gz
   ```

   In this command: `--addfragments` aligns every genome against the
   reference alone, `--keeplength` drops insertion columns so the output stays in reference
   coordinates (and includes the reference), and `--6merpair` is the fast pairwise mode.

2. **Align reference, trusted and candidate** of each sample. With three sequences a
   high-sensitivity alignment is affordable:

   ```bash
   cat reference.fasta trusted.fasta candidate.fasta | mafft --localpair --maxiterate 1000 - > sample.aln.fasta
   ```

3. **Integrate** (`priorcons integrate-consensus`):

   ```bash
   priorcons integrate-consensus \
       --input sample.aln.fasta \
       --ref REF_ID --trusted TRUSTED_ID --candidate CANDIDATE_ID \
       --database database.aln.fasta.gz \
       --output_dir sample_out
   ```

   The reference must have the same ID and the same sequence in both alignments.

What happens inside, in order:

1. Both alignments are moved to reference coordinates (columns where the reference has a gap are
   removed; the trusted insertions are put back at the end).
2. The 10 database genomes closest to the **trusted** consensus are found (distance = mismatches
   over shared A/C/G/T positions; a genome must share at least half of the trusted bases). The
   candidate takes no part in choosing them.
3. The genome is scanned in windows of 100 nt overlapping by 50, plus a last window anchored at
   the 3' end. A window is accepted only if every check passes:
   - the trusted consensus has something to fill and the candidate has an A/C/G/T base there;
   - the candidate has fewer than `--max-candidate-missing` non-A/C/G/T positions and at most
     `--max-candidate-fragments` gap-separated fragments;
   - the candidate has no insertion relative to the reference that the trusted consensus lacks;
   - trusted and candidate agree wherever both have A/C/G/T (`--max-discordant 0`);
   - every base the window would add is carried by at least one of the closest genomes.
4. A missing position is filled only if every window covering it was accepted, only with A, C, G
   or T, and never where the trusted consensus has a call or an internal deletion.
5. The trusted insertions are re-inserted whatever their length (insertions made only of N are
   skipped); candidate insertions are never added. Gap runs longer than `--max-deletion-length`
   are written as N.

The defaults are the configuration validated on public RSV data; see
[`docs/defaults.md`](docs/defaults.md) for what each one is based on and for the known limitation
(within-sample polymorphism).

### Options

| option | default | meaning |
|---|---|---|
| `--input` | required | alignment of reference, trusted and candidate (FASTA) |
| `--ref`, `--trusted`, `--candidate` | required | sequence IDs |
| `--database` | required | reference-anchored alignment of database genomes, reference included (FASTA, optionally `.gz`) |
| `--output_dir` | required | output directory |
| `--name` | input file name | header of the integrated FASTA |
| `--win`, `--overlap` | 100, 50 | window geometry |
| `--neighbors` | 10 | closest database genomes used to check each window |
| `--max-candidate-missing` | 50 | reject windows with this many or more non-A/C/G/T candidate positions |
| `--max-candidate-fragments` | 2 | reject windows where the candidate has more gap-separated fragments |
| `--max-discordant` | 0 | reject windows where trusted and candidate differ at more positions |
| `--max-deletion-length` | 15 | longer gap runs are written as N (0 = never) |
| `--min-ref-identity` | 0.85 | flag `alignment_warning` if trusted or candidate are less identical to the reference |
| `--skip-ref-check` | off | accept a reference that differs between `--input` and `--database` (lengths must match) |
| `--log-level` | INFO | DEBUG, INFO, WARNING or ERROR |

Exit codes: `0` success, `2` invalid input (message in the log; a retry will not help), `1`
unexpected error (with traceback).

### Running it from a pipeline

PriorCons is a plain command with file inputs and a directory output. Pin the container to a
released version, do not retry exit code `2`, and collect `qc.json` rather than parsing the log.

---

## Outputs

| file | content |
|---|---|
| `integrated_consensus.fasta` | the integrated sequence |
| `qc.json` | inputs and their md5, parameters, coverage before and after, rescued bases and intervals (0-based, half-open, reference coordinates), substitutions against the reference, trusted and candidate-only insertions, masked gaps, discordance between trusted and candidate, window status counts, closest genomes and their distances, `alignment_warning` |
| `windows_trace.csv` | one row per window: `trusted_missing`, `candidate_missing`, `candidate_fragments`, `rescuable_positions`, `shared_positions`, `discordant_positions`, `candidate_insertions`, `novel_positions`, `status`, `passed` |
| `rescued.bed` | rescued stretches in the coordinates of the integrated FASTA |
| `rescued.tbl` | the same stretches as an INSDC 5-column feature table (`misc_feature` with a note) |

Window `status`, checked in this order (the first that applies is reported): `trusted_complete`,
`no_gain`, `candidate_too_incomplete`, `candidate_fragmented`, `candidate_insertion`,
`discordant`, `neighbor_novel`, `pass`.

**Submit `rescued.tbl` with the sequence**, so that the filled positions stay identifiable in
public databases.

---

## Code

| module | role |
|---|---|
| `cli.py` | `priorcons` entry point, dispatches the subcommand |
| `integrate_consensus.py` | `integrate-consensus`: options, input checks and the steps above |
| `sequences.py` | FASTA reading, nucleotide codes, reference coordinates, insertions |
| `database.py` | database reading, closest genomes, bases absent from them |
| `windows.py` | sliding windows, window checks, accepted positions |
| `consensus.py` | filling, re-insertion of trusted insertions, masking of long gaps |
| `report.py` | `qc.json` metrics, `windows_trace.csv`, `rescued.bed` / `rescued.tbl` |

## Tests

```bash
pip install ".[test]"
python -m pytest tests
```

Unit, property-based (hypothesis) and end-to-end tests, plus a regression on 104 open-access
RSV-A genomes from Pathoplexus (`tests/data/README.md`) whose expected output is that of the
validated configuration.

---

## Citing

This software was developed by Germán Vallejo Palma at the Instituto de Salud Carlos III
(ISCIII) — National Centre of Microbiology, Respiratory Viruses and Influenza Unit.

If you use this software in a publication, report, or product, please cite the
appropriate authors and include the above attribution.

## License

Apache License 2.0 (`LICENSE`). Redistributions must include the attribution in `NOTICE`.
Versions up to v0.1.4 were released under the Attribution Permissive License (APL) 1.0.
