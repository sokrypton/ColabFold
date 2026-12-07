#!/usr/bin/env python3
"""
Write the complexes of a screen as one FASTA file for colabfold_search / colabfold_pair:
one record per complex, chains separated by ':'.

By default every protein is paired with every other protein (all-vs-all), each pair
once and without homodimers. With --pair-list only the listed complexes are written.
"""

import re
import sys
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path


def die(message):
    sys.exit(f"Error: {message}")


def protein_id(header):
    """First word of the header; the accession for UniProt headers (sp|P12345|NAME)."""
    word = header.split()[0] if header.split() else ""
    uniprot = re.match(r"^(?:sp|tr)\|([^|]+)\|", word)
    if uniprot:
        word = uniprot.group(1)
    # same characters as colabfold's safe_filename, so ids and file names agree
    return "".join(c if c.isalnum() or c in "_.-" else "_" for c in word)


def read_proteins(path):
    """A FASTA file, or a directory of FASTA files, with one record per protein."""
    files = sorted(f for f in path.iterdir() if f.suffix in (".fasta", ".fa", ".faa")) if path.is_dir() else [path]
    if not files:
        die(f"no .fasta, .fa or .faa files in {path}")
    proteins = {}
    for file in files:
        name = None
        for line in file.read_text().splitlines():
            line = line.strip()
            if line.startswith(">"):
                name = protein_id(line[1:])
                if not name:
                    die(f"{file}: record without a name")
                if name in proteins:
                    die(f"{file}: the protein id '{name}' occurs more than once")
                proteins[name] = ""
            elif line:
                if name is None:
                    die(f"{file}: sequence before the first '>' line")
                proteins[name] += line.rstrip("*").upper()
    for name, seq in proteins.items():
        if not seq:
            die(f"protein '{name}' has no sequence")
        if ":" in seq:
            die(f"protein '{name}' contains ':'. Give one protein per record and list complexes with --pair-list")
        if not seq.isalpha():
            die(f"protein '{name}' contains characters that are not amino acid letters")
    return proteins


def read_pair_list(path, proteins):
    complexes = []
    for number, line in enumerate(path.read_text().splitlines(), 1):
        line = line.split("#")[0].strip()
        if not line:
            continue
        ids = [protein_id(word) for word in re.split(r"[,;\s]+", line) if word]
        if len(ids) < 2:
            die(f"{path} line {number}: a complex needs at least two protein ids")
        unknown = [i for i in ids if i not in proteins]
        if unknown:
            die(f"{path} line {number}: not in the protein FASTA: {', '.join(unknown)}")
        complexes.append(tuple(ids))
    return list(dict.fromkeys(complexes))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("proteins", type=Path, help="FASTA file (or directory of FASTA files), one record per protein")
    parser.add_argument("output", type=Path, help="FASTA file to write, one record per complex")
    parser.add_argument("--pair-list", type=Path, help="Text file with one complex per line: two or more protein ids separated by spaces, tabs or commas. Replaces all-vs-all.")
    parser.add_argument("--include-homodimers", action="store_true", help="All-vs-all: also pair every protein with itself")
    parser.add_argument("--include-mirrored", action="store_true", help="All-vs-all: write both A:B and B:A")
    parser.add_argument("--table", type=Path, help="Also write a table of the complexes (name, total length, protein ids)")
    args = parser.parse_args()

    proteins = read_proteins(args.proteins)
    if args.pair_list:
        if args.include_homodimers or args.include_mirrored:
            die("--include-homodimers and --include-mirrored only apply to all-vs-all; with --pair-list, list those complexes")
        complexes = read_pair_list(args.pair_list, proteins)
    else:
        ids = list(proteins)
        complexes = []
        same_sequence = 0
        for a, b in combinations(ids, 2):
            if proteins[a] == proteins[b] and not args.include_homodimers:
                same_sequence += 1
                continue
            complexes.append((a, b))
            if args.include_mirrored:
                complexes.append((b, a))
        if args.include_homodimers:
            complexes += [(a, a) for a in ids]
        if same_sequence:
            print(f"Skipped {same_sequence} pairs of proteins with identical sequences (homodimers).", file=sys.stderr)
    if not complexes:
        die("no complexes to predict")

    names = ["_".join(ids) for ids in complexes]
    if len(set(names)) != len(names):
        die("two complexes get the same name; protein ids with '_' in them can collide, rename them")
    with args.output.open("w") as f:
        for name, ids in zip(names, complexes):
            f.write(f">{name}\n{':'.join(proteins[i] for i in ids)}\n")
    if args.table:
        with args.table.open("w") as f:
            f.write("complex\tlength\tproteins\n")
            for name, ids in zip(names, complexes):
                f.write(f"{name}\t{sum(len(proteins[i]) for i in ids)}\t{','.join(ids)}\n")
    used = {i for ids in complexes for i in ids}
    print(f"{len(complexes)} complexes of {len(used)} proteins ({len(proteins)} in the input)")


if __name__ == "__main__":
    main()
