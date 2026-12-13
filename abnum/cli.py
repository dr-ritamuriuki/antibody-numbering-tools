"""Command line interface: number sequences from a FASTA file."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .germline import describe
from .scheme import number_sequence


def read_fasta(path: Path) -> dict[str, str]:
    """Minimal FASTA reader. Keeps the identifier up to the first whitespace."""
    records: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks)
            name = line[1:].split()[0] or f"seq{len(records) + 1}"
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="abnum", description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)

    pn = sub.add_parser("number", help="number sequences and report regions")
    pn.add_argument("fasta", type=Path)
    pn.add_argument("--out", type=Path, help="write JSON here instead of stdout")

    pp = sub.add_parser("positions", help="print position/residue pairs for one sequence")
    pp.add_argument("sequence")

    args = p.parse_args(argv)

    if args.command == "number":
        records = read_fasta(args.fasta)
        if not records:
            print(f"no sequences found in {args.fasta}", file=sys.stderr)
            return 1
        out = {}
        for name, seq in records.items():
            try:
                out[name] = describe(seq)
            except ValueError as exc:
                out[name] = {"error": str(exc)}
        text = json.dumps(out, indent=2)
        if args.out:
            args.out.write_text(text)
            print(f"wrote {args.out}")
        else:
            print(text)
        return 0

    domain = number_sequence(args.sequence)
    for r in domain.residues:
        print(f"{r.label}\t{r.aa}")
    for w in domain.warnings:
        print(f"warning: {w}", file=sys.stderr)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
