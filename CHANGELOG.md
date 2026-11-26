# Changelog

All notable changes to this project are documented in this file.

---

## [v0.2.0] - 2026-11-26

First release after v0.1.4; no version was published in between. This entry lists every change
from v0.1.4. The command line is not compatible with v0.1.x.

### Changed

- **Window decisions use a database of genomes instead of a likelihood score.** `build-priors`
  and its Parquet file are gone: `integrate-consensus --database` takes the reference-anchored
  alignment of database genomes (FASTA, optionally gzipped) directly. A window is accepted only if
  every base it would add is carried by at least one of the `--neighbors` (10) database genomes
  closest to the trusted consensus.
- `--trusted` and `--candidate` are required; the positional order `[ref, trusted, candidate]` is
  no longer read.
- `windows_trace.csv` columns and `qc.json` keys have neutral snake_case names.
- Licence changed from the Attribution Permissive License (APL) 1.0 to Apache-2.0. The
  attribution to the Instituto de Salud Carlos III is kept in `NOTICE`, which Apache-2.0 requires
  to be included in every redistribution. Versions v0.1.x remain under APL 1.0.
- The only dependency is numpy (biopython, pandas, pyarrow, matplotlib, scipy and seaborn
  removed). Python 3.9 or newer.

### Added

- Structural checks per window, each reported as an explicit `status` in `windows_trace.csv`:
  incomplete or fragmented candidate (`--max-candidate-missing`, `--max-candidate-fragments`),
  candidate insertions the trusted consensus lacks, disagreement between trusted and candidate
  where both call a base (`--max-discordant`, default 0), bases absent from every neighbour.
- `rescued.bed` and `rescued.tbl` (INSDC feature table, `misc_feature`) with the filled stretches
  in the coordinates of the integrated FASTA, to submit with the sequence.
- `qc.json` records the md5 of the inputs, every parameter, coverage before and after, rescued
  intervals, trusted and candidate-only insertions, masked gaps, discordance, window status
  counts, the closest genomes and an `alignment_warning` (`--min-ref-identity`).
- The reference must be identical in both alignments (`--skip-ref-check` to accept a different
  sequence of the same length).
- Options `--name`, `--win`, `--overlap`, `--max-deletion-length`, `--log-level`.
- Exit codes: 0 success, 2 invalid input, 1 unexpected error with traceback.
- Unit, property-based, end-to-end and regression tests, CI on Python 3.9-3.13.

### Fixed

- The last positions of the genome are validated: a final window is anchored at the 3' end.
- Bases called by the trusted consensus are never overwritten; only N and terminal gaps are
  filled.
- Only A/C/G/T are written: ambiguity codes, N and gaps of the candidate are never copied.
- Trusted insertions of any length (e.g. the 72-nt G duplication of RSV-A) are kept; insertions
  made only of N are skipped.
- A position is filled only if every window covering it is accepted, independently of window
  order.

---

## [v0.1.0] - 2025-10-23
### First version upload

## [v0.1.1] - 2025-12-03 

### New Features and Improvements

    Integrated Quality Control (QC) Analysis: Added a new comprehensive QC module (priorcons qc) for post-processing and evaluation of results. This includes:

        Aggregation and plotting of Performance Metrics (qc.json).

        Identification and plotting of Sequence Recovery Hotspots (window_trace.csv).

    Built-in Data: Implemented the infrastructure to include static data files (like GFF annotations) within the package using priorcons/data/.

    CLI Enhancement: The main CLI (priorcons/cli.py) was updated to include the new qc sub-command, and the package entry points were reorganized in priorcons/__init__.py.

###  Bug Fixes and Technical Changes

    Fixed Dependencies/Configuration: Resolved minor configuration issues and updated dependencies in pyproject.toml.

    Removed Legacy Files: The redundant setup.cfg file was removed in favor of the standardized pyproject.toml.

    Cleanup of Sample Data: All large, specific sample files, prior parquet files, test data, and reference FASTA sequences were removed from the repository (rsv_files/ directory cleanup).

    Internal File Cleanup: Removed Python cache files (__pycache__/) and unused utility files (utils.cpython-312.pyc, etc.).

###  Refactoring

    Package Structure: Introduced .gitignore and consolidated package configuration for easier installation and distribution (PyPI/Bioconda/Containers).
