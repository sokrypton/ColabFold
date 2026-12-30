"""
Generate a compact colabfold_complexes JSON manifest from protein FASTA/CSV files.
Unique sequences are stored once and complexes are pre-sorted by total length, so
colabfold_search --build-store and colabfold_pair --chunk K/N can read the same file.
"""

import itertools
import logging
from argparse import ArgumentDefaultsHelpFormatter, ArgumentParser
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

import orjson

from colabfold.input import COMPLEXES_DIALECT, get_queries, safe_filename

logger = logging.getLogger(__name__)

_PROTEIN_INPUT_SUFFIXES = {".fasta", ".faa", ".fa", ".csv", ".tsv"}


def _read_proteins(path: Path) -> List[Tuple[str, str]]:
    """Read single-chain protein records as (id, sequence) from a FASTA/CSV/TSV file."""
    if not path.is_file() or path.suffix.lower() not in _PROTEIN_INPUT_SUFFIXES:
        raise ValueError(
            f"{path}: expected a protein FASTA/CSV/TSV file "
            f"({', '.join(sorted(_PROTEIN_INPUT_SUFFIXES))})"
        )
    try:
        queries, _ = get_queries(path, sort_queries_by="none")
    except AssertionError as e:
        raise ValueError(f"{path}: CSV/TSV must contain 'id' and 'sequence' columns") from e

    proteins: List[Tuple[str, str]] = []
    seen_ids = set()
    for header, seq, a3m, extras in queries:
        if not isinstance(header, str) or not header.strip():
            raise ValueError(f"{path}: empty protein id/header")
        if not isinstance(seq, str) or a3m is not None or extras is not None:
            raise ValueError(
                f"{path}: '{header}' is not a single protein sequence; "
                "colabfold_complexes expects single-chain protein inputs"
            )
        seq = seq.strip().upper()
        if not seq or any(c.isspace() for c in seq) or "*" in seq:
            raise ValueError(f"{path}: '{header}' contains invalid characters or whitespace")
        pid = header.split()[0]
        if pid in seen_ids:
            raise ValueError(f"{path}: duplicate protein id '{pid}'")
        seen_ids.add(pid)
        proteins.append((pid, seq))
    if not proteins:
        raise ValueError(f"{path}: no protein sequences found")
    return proteins


def _format_part(pid: str, copies: int) -> str:
    return f"{pid}x{copies}" if copies > 1 else pid


def _merge_chains(items: Sequence[Tuple[str, int]]) -> List[Tuple[str, int]]:
    """Merge identical sequences while preserving first-appearance order."""
    merged: Dict[str, int] = {}
    for seq, copies in items:
        merged[seq] = merged.get(seq, 0) + copies
    return list(merged.items())


def build_manifest(
    raw_complexes: Iterable[Tuple[str, Sequence[Tuple[str, int]]]],
    max_length: Optional[int] = None,
) -> Dict[str, object]:
    """Deduplicate sequences, filter by max_length, sort by total length, and pack."""
    if max_length is not None and max_length < 1:
        raise ValueError(f"--max-length must be >= 1, got {max_length}")

    seq_to_idx: Dict[str, int] = {}
    sequences: List[str] = []
    kept: List[Tuple[int, str, List[List[int]]]] = []
    seen_filenames: Dict[str, str] = {}
    skipped = 0

    for name, items in raw_complexes:
        merged = _merge_chains(items)
        total_len = sum(len(seq) * copies for seq, copies in merged)
        if max_length is not None and total_len > max_length:
            skipped += 1
            continue
        fname = safe_filename(name)
        if fname in seen_filenames:
            raise ValueError(
                f"duplicate complex output name '{fname}' (from '{seen_filenames[fname]}' and '{name}')"
            )
        seen_filenames[fname] = name
        chain_spec = []
        for seq, copies in merged:
            idx = seq_to_idx.get(seq)
            if idx is None:
                idx = len(sequences)
                seq_to_idx[seq] = idx
                sequences.append(seq)
            chain_spec.append([idx, copies])
        kept.append((total_len, name, chain_spec))

    if not kept:
        raise ValueError("no complexes generated (check inputs and --max-length)")
    if skipped:
        logger.info(f"Filtered out {skipped} complex(es) longer than {max_length} aa")

    kept.sort(key=lambda item: item[0])
    return {
        "dialect": COMPLEXES_DIALECT,
        "version": 1,
        "sequences": sequences,
        "complexes": [[name, chain_spec] for _, name, chain_spec in kept],
    }


def _gen_all_vs_all(
    proteins: Sequence[Tuple[str, str]],
    copies: Tuple[int, int] = (1, 1),
    include_homomers: bool = False,
    ordered: bool = False,
) -> Iterator[Tuple[str, List[Tuple[str, int]]]]:
    c1, c2 = copies
    if c1 < 1 or c2 < 1:
        raise ValueError(f"--copies must be positive integers, got {copies}")
    emit_ordered = ordered or (c1 != c2)
    for i, (id_a, seq_a) in enumerate(proteins):
        j_range = range(len(proteins)) if emit_ordered else range(i, len(proteins))
        for j in j_range:
            if j == i and not include_homomers:
                continue
            id_b, seq_b = proteins[j]
            name = f"{_format_part(id_a, c1)}_{_format_part(id_b, c2)}"
            yield name, [(seq_a, c1), (seq_b, c2)]


def _gen_cross(
    groups: Sequence[Sequence[Tuple[str, str]]],
    copies: Optional[Sequence[int]] = None,
) -> Iterator[Tuple[str, List[Tuple[str, int]]]]:
    if len(groups) < 2:
        raise ValueError("cross requires at least 2 input files")
    counts = [1] * len(groups) if copies is None else list(copies)
    if len(counts) != len(groups):
        raise ValueError(f"--copies expects {len(groups)} integer(s), got {len(counts)}")
    if any(c < 1 for c in counts):
        raise ValueError(f"--copies must be positive integers, got {counts}")
    seen: Dict[str, str] = {}
    for group in groups:
        for pid, seq in group:
            if pid in seen and seen[pid] != seq:
                raise ValueError(f"protein id '{pid}' has conflicting sequences across input files")
            seen[pid] = seq
    for combo in itertools.product(*groups):
        name = "_".join(_format_part(pid, c) for (pid, _), c in zip(combo, counts))
        chains = [(seq, c) for (_, seq), c in zip(combo, counts)]
        yield name, chains


def _gen_homomers(
    proteins: Sequence[Tuple[str, str]], copies: int = 2
) -> Iterator[Tuple[str, List[Tuple[str, int]]]]:
    if copies < 1:
        raise ValueError(f"--copies must be >= 1, got {copies}")
    for pid, seq in proteins:
        yield _format_part(pid, copies), [(seq, copies)]


def _parse_list_line(line: str, list_path: Path, lineno: int) -> Tuple[str, List[str]]:
    """Parse a from-list line supporting 'P1 P2', 'P1\\tP2', 'P1:P2', or 'name\\tP1:P2'."""
    if "\t" in line:
        cols = [c.strip() for c in line.split("\t")]
        if any(not c for c in cols):
            raise ValueError(f"{list_path}:{lineno}: empty tab-separated field")
        if len(cols) == 2 and (":" in cols[1] or any(ch.isspace() for ch in cols[1])):
            name, spec = cols[0], cols[1]
            pids = spec.split() if any(ch.isspace() for ch in spec) else [p.strip() for p in spec.split(":") if p.strip()]
        else:
            pids = cols
            name = "_".join(pids)
    else:
        pids = line.split() if any(ch.isspace() for ch in line) else [p.strip() for p in line.split(":") if p.strip()]
        name = "_".join(pids)
    if not pids:
        raise ValueError(f"{list_path}:{lineno}: no protein ids on line")
    return name, pids


def _gen_from_list(
    list_path: Path, fasta_paths: Sequence[Path]
) -> Iterator[Tuple[str, List[Tuple[str, int]]]]:
    id_to_seq: Dict[str, str] = {}
    for fp in fasta_paths:
        for pid, seq in _read_proteins(fp):
            if pid in id_to_seq and id_to_seq[pid] != seq:
                raise ValueError(f"protein id '{pid}' has conflicting sequences across input files")
            id_to_seq[pid] = seq

    for lineno, raw in enumerate(list_path.read_text().splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        name, pids = _parse_list_line(line, list_path, lineno)
        missing = [pid for pid in pids if pid not in id_to_seq]
        if missing:
            raise ValueError(f"{list_path}:{lineno}: unknown protein id(s): {', '.join(missing)}")
        yield name, [(id_to_seq[pid], 1) for pid in pids]


def main(argv: Optional[List[str]] = None):
    parser = ArgumentParser(
        description="Generate a compact colabfold_complexes JSON manifest for MSA reuse screens.",
        formatter_class=ArgumentDefaultsHelpFormatter,
    )
    sub = parser.add_subparsers(dest="command", required=True)

    def add_sub(name: str, help_text: str) -> ArgumentParser:
        p = sub.add_parser(name, help=help_text, formatter_class=ArgumentDefaultsHelpFormatter)
        p.add_argument(
            "-o", "--output", type=Path, required=True, help="Output colabfold_complexes JSON file."
        )
        p.add_argument(
            "--max-length", type=int, default=None, help="Skip complexes longer than this total length."
        )
        return p

    p_ava = add_sub("all-vs-all", "Generate pairs within a single protein FASTA/CSV.")
    p_ava.add_argument("fasta", type=Path, help="Input protein FASTA/CSV/TSV.")
    p_ava.add_argument(
        "--copies", type=int, nargs=2, default=[1, 1], metavar=("A", "B"),
        help="Copy counts for chain A and chain B.",
    )
    p_ava.add_argument(
        "--include-homomers", action="store_true", help="Also include self-pairs (A with A)."
    )
    p_ava.add_argument(
        "--ordered", action="store_true", help="Emit both (A, B) and (B, A) when A == B copies."
    )

    p_cross = add_sub("cross", "Generate the Cartesian product across two or more protein FASTA/CSV files.")
    p_cross.add_argument("fastas", type=Path, nargs="+", help="Two or more protein FASTA/CSV/TSV files.")
    p_cross.add_argument(
        "--copies", type=int, nargs="+", default=None, metavar="N",
        help="Copy count for each input file (defaults to 1 per file).",
    )

    p_homo = add_sub("homomers", "Generate homomers for every protein in a FASTA/CSV.")
    p_homo.add_argument("fasta", type=Path, help="Input protein FASTA/CSV/TSV.")
    p_homo.add_argument("--copies", type=int, default=2, help="Number of copies per protein.")

    p_list = add_sub("from-list", "Generate complexes from an explicit list file and sequence FASTA/CSV file(s).")
    p_list.add_argument(
        "list_file", type=Path,
        help="Text/TSV file with one complex per line: 'P1 P2', 'P1<TAB>P2', 'P1:P2', or 'name<TAB>P1:P2'.",
    )
    p_list.add_argument("fastas", type=Path, nargs="+", help="Protein FASTA/CSV/TSV file(s) defining IDs.")

    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO)

    try:
        if args.command == "all-vs-all":
            raw = _gen_all_vs_all(
                _read_proteins(args.fasta),
                copies=(args.copies[0], args.copies[1]),
                include_homomers=args.include_homomers,
                ordered=args.ordered,
            )
        elif args.command == "cross":
            raw = _gen_cross([_read_proteins(fp) for fp in args.fastas], copies=args.copies)
        elif args.command == "homomers":
            raw = _gen_homomers(_read_proteins(args.fasta), copies=args.copies)
        else:
            raw = _gen_from_list(args.list_file, args.fastas)
        manifest = build_manifest(raw, max_length=args.max_length)
    except (OSError, ValueError) as e:
        parser.error(str(e))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(orjson.dumps(manifest))
    logger.info(
        f"Wrote {len(manifest['complexes'])} complexes ({len(manifest['sequences'])} unique sequences) to {args.output}"
    )


if __name__ == "__main__":
    main()
