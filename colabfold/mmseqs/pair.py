"""
Build the MSAs of a batch of complexes from the per-chain search results of
colabfold_search --chains-only. The chains are not searched again: only the
pairing runs here, on index files that point into the store.
"""

import logging
import shutil
import tempfile
from argparse import ArgumentParser, ArgumentDefaultsHelpFormatter
from pathlib import Path
from typing import List

from colabfold.input import get_queries, msa_to_str, safe_filename
from colabfold.mmseqs.search import mmseqs_search_pair, run_mmseqs

logger = logging.getLogger(__name__)


def link_db(src: Path, dst: Path, keys: List[int]):
    """Make dst a database whose entry i is entry keys[i] of src. The data is not
    copied: dst links to the data files of src and gets its own index."""
    with Path(f"{src}.index").open() as f:
        entries = {int(key): rest for key, rest in (line.split("\t", 1) for line in f)}
    for file in src.parent.glob(f"{src.name}*"):
        suffix = file.name[len(src.name):]
        # the data file, its splits (.0, .1, ...) and its type
        if suffix in ("", ".dbtype") or suffix[1:].isdigit():
            Path(f"{dst}{suffix}").symlink_to(file.resolve())
    Path(f"{dst}.index").write_text("".join(f"{i}\t{entries[key]}" for i, key in enumerate(keys)))


def write_header_db(dst: Path, headers: List[int], dbtype: Path):
    """Write a header database whose entry i is headers[i], storing each distinct
    header once."""
    stored = {}
    with dst.open("wb") as data:
        for header in sorted(set(headers)):
            stored[header] = (data.tell(), data.write(f"{header}\n\0".encode()))
    Path(f"{dst}.index").write_text("".join(f"{i}\t{stored[h][0]}\t{stored[h][1]}\n" for i, h in enumerate(headers)))
    shutil.copyfile(dbtype, f"{dst}.dbtype")


def main():
    parser = ArgumentParser(formatter_class=ArgumentDefaultsHelpFormatter)
    parser.add_argument("query", type=Path, help="fasta file with the complexes, chains separated by ':'.")
    parser.add_argument("store", type=Path, help="Result directory of colabfold_search --chains-only")
    parser.add_argument("dbbase", type=Path, help="The database directory the store was searched in")
    parser.add_argument("base", type=Path, help="Directory for the MSAs of this batch")
    parser.add_argument(
        "--chunk", type=str, default="1/1",
        help="Only build the MSAs of chunk i of n of the complexes, e.g. 3/16. The complexes are sorted by length first. With a Slurm array 1-16: $SLURM_ARRAY_TASK_ID/$SLURM_ARRAY_TASK_COUNT.",
    )
    parser.add_argument("--db1", type=Path, default=Path("uniref30_2302_db"), help="UniRef database")
    parser.add_argument(
        "--pair-mode", type=str, default="unpaired_paired", choices=["unpaired", "paired", "unpaired_paired"],
        help="Multimer MSA pairing mode for complex prediction: unpaired MSA only, paired MSA only, both (default).",
    )
    parser.add_argument("--filter", type=int, default=1, choices=[0, 1, 2], help="2: filter the paired MSA")
    parser.add_argument("--pairing_strategy", type=int, default=0, help="pairaln - Pairing strategy.")
    parser.add_argument("--mmseqs", type=Path, default=Path("mmseqs"), help="Location of the mmseqs binary.")
    parser.add_argument(
        "--db-load-mode", type=int, default=2,
        help="Database preload mode 0: auto, 1: fread, 2: mmap, 3: mmap+touch",
    )
    parser.add_argument("--threads", type=int, default=64, help="Number of threads to use.")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO)

    # the i-th sequence of the store's query.fas is entry i of its databases
    stored = {seq: i for i, seq in enumerate(args.store.joinpath("query.fas").read_text().split("\n")[1::2])}

    queries, is_complex = get_queries(args.query)
    i, n = (int(part) for part in args.chunk.split("/"))
    queries = queries[(i - 1) * len(queries) // n : i * len(queries) // n]
    # per job: its name, its distinct chains and how often each occurs
    jobs = []
    for raw_jobname, seqs, _, _ in queries:
        seqs = [seqs] if isinstance(seqs, str) else seqs
        unique = list(dict.fromkeys(seqs))
        jobs.append((raw_jobname, unique, [seqs.count(seq) for seq in unique]))
    # every chain of the batch: its entry in the store, its header and its job
    keys = [stored[seq] for _, seqs, _ in jobs for seq in seqs]
    headers = [101 + j for _, seqs, _ in jobs for j in range(len(seqs))]
    logger.info(f"Chunk {args.chunk}: {len(jobs)} jobs, {len(keys)} chains")

    keep_paired = args.pair_mode != "unpaired" and is_complex is True and len(jobs) > 0
    keep_unpaired = args.pair_mode != "paired"

    args.base.mkdir(exist_ok=True, parents=True)
    work = Path(tempfile.mkdtemp(prefix="pair_tmp_", dir=args.base))
    if keep_paired:
        for db in ["qdb", "res_exp_realign", "prof_res"]:
            link_db(args.store.joinpath(db), work.joinpath(db), keys)
        write_header_db(work.joinpath("qdb_h"), headers, args.store.joinpath("qdb_h.dbtype"))
        run_mmseqs(args.mmseqs, ["lndb", work.joinpath("qdb_h"), work.joinpath("prof_res_h")])
        with work.joinpath("qdb.lookup").open("w") as f:
            id = 0
            for file_number, (raw_jobname, seqs, _) in enumerate(jobs):
                for _ in seqs:
                    f.write(f"{id}\t{raw_jobname.split()[0]}\t{file_number}\n")
                    id += 1
        mmseqs_search_pair(
            mmseqs=args.mmseqs, dbbase=args.dbbase, base=work, uniref_db=args.db1,
            filter=args.filter == 2, threads=args.threads, db_load_mode=args.db_load_mode,
            pairing_strategy=args.pairing_strategy, pair_env=False, search=False,
        )

    id = 0
    for raw_jobname, seqs, cardinality in jobs:
        # sum > 1 allows homomer pairing
        paired_msa = [] if keep_paired and sum(cardinality) > 1 else None
        unpaired_msa = [] if keep_unpaired else None
        for _ in seqs:
            if keep_unpaired:
                # the stored MSA names its query 101; in the complex it is headers[id]
                a3m = args.store.joinpath(f"{keys[id]}.a3m").read_text().split("\n")
                unpaired_msa.append("\n".join(f">{headers[id]}" if line == ">101" else line for line in a3m))
            if paired_msa is not None:
                paired_msa.append(work.joinpath(f"{id}.paired.a3m").read_text())
            id += 1
        if is_complex is True:
            msa = msa_to_str(unpaired_msa, paired_msa, seqs, cardinality)
        else:
            msa = unpaired_msa[0]
        args.base.joinpath(f"{safe_filename(raw_jobname)}.a3m").write_text(msa)
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
