"""
Command-line entry point of PriorCons.

Usage:
    priorcons integrate-consensus [options]   (see priorcons integrate-consensus -h)
    priorcons --version
"""
from __future__ import annotations

import sys

from . import __version__, integrate_consensus

USAGE = f"""
PriorCons {__version__}

Usage:
  priorcons <subcommand> [options]

Available subcommands:
  integrate-consensus  Fill missing positions of a trusted consensus with candidate bases
                       supported by the closest genomes of a database

Use 'priorcons <subcommand> -h' for details.
"""


def main(argv: list[str] | None = None) -> int:
    """Dispatch to the subcommand and return its exit code."""
    argv = argv if argv is not None else sys.argv[1:]
    if not argv or argv[0] in ("-h", "--help"):
        print(USAGE)
        return 0
    if argv[0] in ("--version", "-v", "-V"):
        print(f"priorcons {__version__}")
        return 0
    if argv[0] == "integrate-consensus":
        return integrate_consensus.main(argv[1:])
    print(f"Unknown command: {argv[0]}", file=sys.stderr)
    print("Use 'priorcons --help' for available commands.", file=sys.stderr)
    return 1


def entrypoint() -> None:
    """Console script declared in pyproject.toml."""
    sys.exit(main())


if __name__ == "__main__":
    entrypoint()
