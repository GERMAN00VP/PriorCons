"""
priorcons integrate-consensus: fill the missing positions of a trusted consensus with bases of
a candidate consensus that the closest database genomes support.

Inputs:
    --input     alignment of reference, trusted and candidate consensus (FASTA)
    --database  reference-anchored alignment of database genomes, including the reference
Outputs (in --output_dir):
    integrated_consensus.fasta, qc.json, windows_trace.csv, rescued.bed, rescued.tbl

Steps:
    1. read both alignments and check that they share the same reference
    2. move trusted and candidate to reference coordinates
    3. find the database genomes closest to the trusted consensus
    4. evaluate sliding windows and resolve them into accepted positions
    5. fill, re-insert the trusted insertions, mask long gaps and write the outputs

Exit codes: 0 success, 2 invalid input (message in the log), 1 unexpected error (traceback).

Example:
    priorcons integrate-consensus --input sample.aln.fasta --ref RSV_AD \
        --trusted sample_trusted --candidate sample_candidate \
        --database RSV_AD_db.aln.fasta.gz --output_dir sample_out
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from . import __version__
from .consensus import fill_consensus, restore_trusted_structure
from .database import load_database, nearest_genomes, novel_bases
from .report import (
    qc_metrics,
    rescued_features,
    write_rescued_annotation,
    write_windows_trace,
)
from .sequences import (
    detect_insertions,
    encode,
    file_md5,
    normalised_reference,
    read_alignment,
    reference_columns,
    to_reference,
)
from .windows import accepted_positions, evaluate_windows, sliding_windows

logger = logging.getLogger(__name__)

LOG_FORMAT = "[%(asctime)s] %(levelname)s - %(message)s"
# Above this many disagreements per 10 kb of shared positions the candidate or the alignment
# is flagged in qc.json (alignment_warning) and in the log.
MAX_DISCORDANCE_PER_10KB = 10


class InputError(ValueError):
    """Invalid or incompatible input (exit code 2)."""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Command-line options of integrate-consensus."""
    p = argparse.ArgumentParser(
        prog="priorcons integrate-consensus",
        description="Fill missing positions of a trusted consensus with candidate bases supported by "
                    "the closest genomes of a database")
    p.add_argument("--input", required=True, type=Path,
                   help="Alignment of reference, trusted and candidate consensus (FASTA)")
    p.add_argument("--ref", required=True, help="Reference ID, in both --input and --database")
    p.add_argument("--trusted", required=True, help="Trusted (high-confidence) consensus ID in --input")
    p.add_argument("--candidate", required=True, help="Candidate (less conservative) consensus ID in --input")
    p.add_argument("--database", required=True, type=Path,
                   help="Reference-anchored alignment of database genomes including the reference "
                        "(FASTA, optionally .gz)")
    p.add_argument("--output_dir", required=True, type=Path, help="Output directory")
    p.add_argument("--name", default=None,
                   help="Header of the integrated FASTA (default: --input file name without extension)")
    p.add_argument("--win", type=int, default=100, help="Window size (default=100)")
    p.add_argument("--overlap", type=int, default=50, help="Window overlap (default=50)")
    p.add_argument("--neighbors", type=int, default=10,
                   help="Database genomes closest to the trusted consensus used to check each window "
                        "(default=10)")
    p.add_argument("--max-candidate-missing", type=int, default=50,
                   help="Reject windows where the candidate has this many or more non-A/C/G/T "
                        "positions (default=50)")
    p.add_argument("--max-candidate-fragments", type=int, default=2,
                   help="Reject windows where the candidate has more gap-separated fragments (default=2)")
    p.add_argument("--max-discordant", type=int, default=0,
                   help="Reject windows where trusted and candidate differ at more than this many "
                        "positions with A/C/G/T in both (default=0)")
    p.add_argument("--max-deletion-length", type=int, default=15,
                   help="Gap runs longer than this in the integrated consensus are written as N "
                        "(default=15; 0 = never)")
    p.add_argument("--min-ref-identity", type=float, default=0.85,
                   help="Warn (alignment_warning in qc.json) if trusted or candidate are less identical "
                        "than this to the reference at shared positions (default=0.85)")
    p.add_argument("--skip-ref-check", action="store_true",
                   help="Do not require the reference of --input to be identical to the one in --database "
                        "(the lengths must still match)")
    p.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    return p.parse_args(argv)


def check_options(args: argparse.Namespace) -> None:
    """Fail early on missing files and out-of-range values."""
    for label, path in (("Input alignment", args.input), ("Database", args.database)):
        if not path.exists():
            raise InputError(f"{label} file not found: {path}")
    if args.neighbors < 1 or args.max_candidate_fragments < 1:
        raise InputError("--neighbors and --max-candidate-fragments must be >= 1")
    if args.max_candidate_missing < 0 or args.max_discordant < 0 or args.max_deletion_length < 0:
        raise InputError("--max-candidate-missing, --max-discordant and --max-deletion-length must be >= 0")


def sample_sequences(args: argparse.Namespace) -> dict[str, str]:
    """Read --input and check that reference, trusted and candidate are present and distinct."""
    ids, seqs = read_alignment(args.input)
    if len(set(ids)) != len(ids):
        raise InputError(f"Duplicated sequence IDs in {args.input}: {ids}")
    if len({args.ref, args.trusted, args.candidate}) != 3:
        raise InputError("Reference, trusted and candidate IDs must be different")
    for label, seq_id in (("Reference", args.ref), ("Trusted", args.trusted), ("Candidate", args.candidate)):
        if seq_id not in ids:
            raise InputError(f"{label} ID '{seq_id}' not found in {args.input}: {ids}")
    return dict(zip(ids, seqs))


def run(args: argparse.Namespace) -> dict:
    """Run one integration and write its outputs; return the qc dictionary."""
    check_options(args)
    aligned = sample_sequences(args)
    ref_aln, trusted_aln, candidate_aln = aligned[args.ref], aligned[args.trusted], aligned[args.candidate]
    keep = reference_columns(ref_aln)
    ref = to_reference(ref_aln, keep)
    trusted = to_reference(trusted_aln, keep)
    candidate = to_reference(candidate_aln, keep)

    genome_ids, genomes, db_ref = load_database(args.database, args.ref)
    if genomes.shape[1] != len(ref):
        raise InputError(f"The reference has {len(ref)} bases in {args.input} and {genomes.shape[1]} in "
                         f"{args.database}: the database was not aligned to this reference")
    if not args.skip_ref_check and normalised_reference(ref) != db_ref:
        raise InputError(f"The reference '{args.ref}' differs between {args.input} and {args.database}. "
                         "Use the same reference or --skip-ref-check")

    # The trusted consensus alone chooses the neighbours, so the candidate never chooses its judges.
    idx, dist = nearest_genomes(encode(trusted), genomes, k=args.neighbors)
    if len(idx) == 0:
        logger.warning("No database genome shares enough positions with the trusted consensus: "
                       "the neighbour check cannot reject any window")
    else:
        logger.info("Neighbour check: %d closest genomes (distance %.4f-%.4f)",
                    len(idx), dist.min(), dist.max())
    novel = novel_bases(encode(candidate), genomes[idx])

    # A candidate insertion also present in the trusted consensus (same anchor and length) is
    # consistent with it and comes back with the trusted insertions; any other one leaves the
    # structure of its windows unknown, so those windows are rejected.
    trusted_insertions = {(a, len(s)) for a, s in detect_insertions(trusted_aln, ref_aln)}
    candidate_insertions = [(a, s) for a, s in detect_insertions(candidate_aln, ref_aln)
                            if (a, len(s)) not in trusted_insertions]

    windows = sliding_windows(len(ref), args.win, args.overlap)
    logger.info("Evaluating %d windows (win=%d, overlap=%d)", len(windows), args.win, args.overlap)
    rows = evaluate_windows(windows, trusted, candidate, novel, [a for a, _ in candidate_insertions],
                            max_candidate_missing=args.max_candidate_missing,
                            max_candidate_fragments=args.max_candidate_fragments,
                            max_discordant=args.max_discordant)
    consensus, rescued = fill_consensus(trusted, candidate, accepted_positions(rows, len(ref)))
    final = restore_trusted_structure(trusted_aln, ref_aln, consensus, args.max_deletion_length)
    if final.skipped_insertions:
        logger.info("Skipped %d trusted insertions made only of N", len(final.skipped_insertions))

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    name = args.name or args.input.stem
    with open(out / "integrated_consensus.fasta", "w") as fh:
        fh.write(f">{name}\n{final.sequence}\n")
    write_windows_trace(rows, out / "windows_trace.csv")
    features = rescued_features(rescued, final.coordinates)
    write_rescued_annotation(features, name, out / "rescued.bed", out / "rescued.tbl", __version__)

    qc = {
        "priorcons_version": __version__,
        "name": name,
        "ref_id": args.ref,
        "trusted_id": args.trusted,
        "candidate_id": args.candidate,
        "alignment_file": args.input.name,
        "alignment_md5": file_md5(args.input),
        "database_file": args.database.name,
        "database_md5": file_md5(args.database),
        "database_genomes": len(genome_ids),
        "win": args.win,
        "overlap": args.overlap,
        "neighbors": args.neighbors,
        "max_candidate_missing": args.max_candidate_missing,
        "max_candidate_fragments": args.max_candidate_fragments,
        "max_discordant": args.max_discordant,
        "max_deletion_length": args.max_deletion_length,
    }
    qc.update(qc_metrics(ref, trusted, candidate, consensus, rescued, rows, final, candidate_insertions))
    qc["rescued_features_output"] = [[s, e] for s, e in features]
    qc["closest_genomes"] = [{"id": genome_ids[i], "distance": round(float(d), 5)} for i, d in zip(idx, dist)]

    warning = False
    for label in ("trusted", "candidate"):
        ident = qc[f"{label}_ref_identity"]
        if ident is not None and ident < args.min_ref_identity:
            warning = True
            logger.warning("%s consensus is only %.1f%% identical to the reference: wrong subtype, wrong "
                           "reference or failed alignment", label.capitalize(), ident * 100)
    if qc["discordance_per_10kb"] is not None and qc["discordance_per_10kb"] > MAX_DISCORDANCE_PER_10KB:
        warning = True
        logger.warning("Trusted and candidate disagree at %.1f per 10 kb shared positions: the candidate "
                       "is unreliable or the alignment is poor", qc["discordance_per_10kb"])
    qc["alignment_warning"] = warning
    with open(out / "qc.json", "w") as fh:
        json.dump(qc, fh, indent=2)

    logger.info("Rescued %d bases; coverage %.3f%% -> %.3f%%. Results in %s",
                qc["rescued_bases"], qc["trusted_coverage"], qc["final_coverage"], out)
    return qc


def setup_logging(level: str = "INFO") -> None:
    """Attach one stderr handler to the 'priorcons' logger; the library stays silent otherwise."""
    root = logging.getLogger("priorcons")
    root.setLevel(level)
    if not any(isinstance(h, logging.StreamHandler) for h in root.handlers):
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter(LOG_FORMAT))
        root.addHandler(handler)
    root.propagate = False


def main(argv: list[str] | None = None) -> int:
    """Entry point of the subcommand; returns the exit code."""
    args = parse_args(argv)
    setup_logging(args.log_level)
    try:
        run(args)
    except (ValueError, FileNotFoundError) as e:
        logger.error("%s", e)
        return 2
    except Exception:
        logger.exception("Unexpected error; please report it with the command and input files")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
