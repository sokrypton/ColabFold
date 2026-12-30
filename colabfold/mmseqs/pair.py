"""
Build the MSAs of a batch of complexes from the per-chain search results of
colabfold_search --build-store. The chains are not searched again: only the
pairing runs here, on index files that point into the store.
"""

from functools import lru_cache
import logging
import os
import shutil
import tempfile
from argparse import ArgumentDefaultsHelpFormatter, ArgumentParser
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

from colabfold.input import (
    get_queries,
    load_complexes_json,
    msa_to_str,
    parse_fasta,
    queries_from_complexes_json,
    safe_filename,
)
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
        if suffix in ("", ".dbtype") or (suffix.startswith(".") and suffix[1:].isdigit()):
            Path(f"{dst}{suffix}").symlink_to(file.resolve())
    Path(f"{dst}.index").write_text("".join(f"{i}\t{entries[key]}" for i, key in enumerate(keys)))


def write_header_db(dst: Path, headers: List[int], dbtype: Path):
    """Write a header database whose entry i is headers[i], storing each distinct
    header once."""
    stored = {}
    with dst.open("wb") as data:
        for header in sorted(set(headers)):
            stored[header] = (data.tell(), data.write(f"{header}\n\0".encode()))
    Path(f"{dst}.index").write_text(
        "".join(f"{i}\t{stored[h][0]}\t{stored[h][1]}\n" for i, h in enumerate(headers))
    )
    shutil.copyfile(dbtype, f"{dst}.dbtype")


def rewrite_a3m_header(text: str, header: int) -> str:
    """Rewrite query header '>101' lines in a per-chain A3M to '>{header}'."""
    if header == 101:
        return text
    if text.startswith(">101\n"):
        text = f">{header}\n" + text[5:]
    elif text == ">101":
        return f">{header}"
    text = text.replace("\n>101\n", f"\n>{header}\n")
    if text.endswith("\n>101"):
        text = text[:-5] + f"\n>{header}"
    return text


def parse_chunk(chunk: str) -> Tuple[int, int]:
    """Parse a 1-based 'K/N' chunk specification (matching GNU split -n K/N)."""
    parts = chunk.split("/")
    if len(parts) != 2:
        raise ValueError(f"invalid --chunk '{chunk}': expected K/N, e.g. 1/4")
    i, n = int(parts[0]), int(parts[1])
    if n < 1 or not (1 <= i <= n):
        raise ValueError(f"invalid --chunk '{chunk}': expected 1 <= K <= N")
    return i, n


def pair_jobs_from_store(
    jobs: Sequence[Tuple[str, List[str], List[int]]],
    stored: Dict[str, int],
    store: Path,
    dbbase: Path,
    work: Path,
    *,
    mmseqs: Path = Path("mmseqs"),
    uniref_db: Path = Path("uniref30_2302_db"),
    spire_db: Path = Path("spire_ctg10_2401_db"),
    pair_env: bool = False,
    filter: bool = False,
    threads: int = 64,
    db_load_mode: int = 0,
    pairing_strategy: int = 0,
) -> None:
    """Pair multi-chain jobs in `work` by linking per-chain DB entries from `store`."""
    if not jobs:
        return
    keys = [stored[seq] for _, seqs, _ in jobs for seq in seqs]
    headers = [101 + j for _, seqs, _ in jobs for j in range(len(seqs))]
    for db in ("qdb", "res_exp_realign", "prof_res"):
        link_db(store.joinpath(db), work.joinpath(db), keys)
    write_header_db(work.joinpath("qdb_h"), headers, store.joinpath("qdb_h.dbtype"))
    run_mmseqs(mmseqs, ["lndb", work.joinpath("qdb_h"), work.joinpath("prof_res_h")])
    with work.joinpath("qdb.lookup").open("w") as f:
        entry_id = 0
        for file_number, (raw_jobname, seqs, _) in enumerate(jobs):
            job_tag = raw_jobname.split()[0] if raw_jobname.strip() else f"job{file_number}"
            for _ in seqs:
                f.write(f"{entry_id}\t{job_tag}\t{file_number}\n")
                entry_id += 1
    mmseqs_search_pair(
        mmseqs=mmseqs,
        dbbase=dbbase,
        base=work,
        uniref_db=uniref_db,
        spire_db=spire_db,
        pair_env=pair_env,
        filter=filter,
        threads=threads,
        db_load_mode=db_load_mode,
        pairing_strategy=pairing_strategy,
        search=False,
        pair=True,
    )


def iter_job_msas(
    jobs: Sequence[Tuple],
    stored: Dict[str, int],
    store: Path,
    pair_work: Optional[Path],
    *,
    keep_unpaired: bool,
    keep_paired: bool,
    is_complex: bool,
    env_pair_work: Optional[Path] = None,
) -> Iterator[Tuple[Tuple, Optional[List[str]], Optional[List[str]], Optional[str]]]:
    """Yield (job, unpaired_msa, paired_msa, msa_str) for each job, caching per-chain A3Ms."""
    db_index = store.joinpath("final.a3m.index")
    a3m_offsets: Optional[Dict[int, Tuple[int, int]]] = None
    a3m_fh = None
    if keep_unpaired and db_index.is_file():
        with db_index.open() as f:
            a3m_offsets = {
                int(k): (int(off), int(length))
                for k, off, length in (line.split("\t") for line in f)
            }
        a3m_fh = store.joinpath("final.a3m").open("rb")

    @lru_cache(maxsize=256)
    def _read_chain_a3m(chain_key: int) -> str:
        if a3m_fh is not None:
            off, length = a3m_offsets[chain_key]
            a3m_fh.seek(off)
            return a3m_fh.read(length).rstrip(b"\x00").decode()
        return store.joinpath(f"{chain_key}.a3m").read_text()

    try:
        pair_id = 0
        for job in jobs:
            _, seqs, cardinality, *_ = job
            paired_msa = [] if is_complex is True and keep_paired and sum(cardinality) > 1 else None
            unpaired_msa = [] if keep_unpaired else None
            for j, seq in enumerate(seqs):
                if unpaired_msa is not None:
                    unpaired_msa.append(rewrite_a3m_header(_read_chain_a3m(stored[seq]), 101 + j))
                if paired_msa is not None:
                    text = pair_work.joinpath(f"{pair_id}.paired.a3m").read_text()
                    if env_pair_work is not None:
                        text += env_pair_work.joinpath(f"{pair_id}.env.paired.a3m").read_text()
                    paired_msa.append(text)
                    pair_id += 1
            if not seqs:
                msa = None
            elif is_complex is True:
                msa = msa_to_str(unpaired_msa, paired_msa, seqs, cardinality)
            else:
                msa = unpaired_msa[0] if unpaired_msa else None
            yield job, unpaired_msa, paired_msa, msa
    finally:
        if a3m_fh is not None:
            a3m_fh.close()


def _load_chunk_queries(
    query_path: Path, chunk: Tuple[int, int]
) -> Tuple[List[Tuple[str, object, object, object]], bool]:
    """Load queries for chunk (i, n), slicing colabfold_complexes JSON before expansion."""
    manifest = load_complexes_json(query_path)
    if manifest is not None:
        is_complex = any(
            sum(copies for _, copies in chains) > 1 for _, chains in manifest["complexes"]
        )
        return queries_from_complexes_json(manifest, chunk=chunk), is_complex
    queries, is_complex = get_queries(query_path)
    i, n = chunk
    return queries[(i - 1) * len(queries) // n : i * len(queries) // n], is_complex


def main(argv: Optional[List[str]] = None):
    parser = ArgumentParser(formatter_class=ArgumentDefaultsHelpFormatter)
    parser.add_argument(
        "query", type=Path, help="Complexes input (colabfold_complexes JSON, FASTA, CSV/TSV, or directory)."
    )
    parser.add_argument("store", type=Path, help="Result directory of colabfold_search --build-store")
    parser.add_argument("dbbase", type=Path, help="The database directory the store was searched in")
    parser.add_argument("base", type=Path, help="Directory for the MSAs of this batch")
    parser.add_argument(
        "--chunk", type=str, default="1/1",
        help="Only build the MSAs of chunk K of N of the complexes, e.g. 3/16 (sorted by length first; e.g. Slurm: $SLURM_ARRAY_TASK_ID/16).",
    )
    parser.add_argument("--db1", type=Path, default=Path("uniref30_2302_db"), help="UniRef database")
    parser.add_argument(
        "--pair-mode", type=str, default="unpaired_paired", choices=["unpaired", "paired", "unpaired_paired"],
        help="Multimer MSA pairing mode for complex prediction: unpaired MSA only, paired MSA only, both (default).",
    )
    parser.add_argument(
        "--filter", type=int, default=1, choices=[0, 1, 2],
        help="0/1: no paired MSA filtering (default); 2: filter the paired MSA (matches colabfold_search).",
    )
    parser.add_argument("--pairing_strategy", type=int, default=0, help="pairaln - Pairing strategy.")
    parser.add_argument("--mmseqs", type=Path, default=Path("mmseqs"), help="Location of the mmseqs binary.")
    parser.add_argument(
        "--db-load-mode", type=int, default=0,
        help="Database preload mode 0: auto, 1: fread, 2: mmap, 3: mmap+touch",
    )
    parser.add_argument("--threads", type=int, default=64, help="Number of threads to use.")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO)

    try:
        chunk = parse_chunk(args.chunk)
    except ValueError as e:
        parser.error(str(e))

    if args.base.resolve() == args.store.resolve():
        parser.error("output directory 'base' must differ from 'store'")

    query_fas = args.store.joinpath("query.fas")
    if not query_fas.is_file():
        parser.error(
            f"{args.store} does not look like a colabfold_search --build-store directory (missing query.fas)"
        )

    # the i-th sequence of the store's query.fas is entry i of its databases
    store_seqs, _ = parse_fasta(query_fas.read_text())
    stored = {seq: idx for idx, seq in enumerate(store_seqs)}

    queries, is_complex = _load_chunk_queries(args.query, chunk)
    jobs: List[Tuple[str, List[str], List[int]]] = []
    seen_fnames: Dict[str, str] = {}
    for raw_jobname, seqs, _, _ in queries:
        fname = safe_filename(raw_jobname)
        if fname in seen_fnames:
            raise ValueError(
                f"duplicate complex output name '{fname}' (from '{seen_fnames[fname]}' and '{raw_jobname}')"
            )
        seen_fnames[fname] = raw_jobname
        seqs = [seqs] if isinstance(seqs, str) else list(seqs)
        unique = list(dict.fromkeys(seqs))
        jobs.append((raw_jobname, unique, [seqs.count(seq) for seq in unique]))

    missing = list(dict.fromkeys(seq for _, seqs, _ in jobs for seq in seqs if seq not in stored))
    if missing:
        raise ValueError(
            f"{len(missing)} chain sequence(s) in {args.query} were not found in {args.store} "
            f"(first missing: {missing[0][:30]})"
        )

    keep_paired = args.pair_mode != "unpaired" and is_complex is True
    keep_unpaired = args.pair_mode != "paired"
    if not keep_unpaired and (not is_complex or any(sum(card) <= 1 for _, _, card in jobs)):
        parser.error("--pair-mode paired requires multi-chain complex inputs")

    pair_jobs = [job for job in jobs if sum(job[2]) > 1] if keep_paired else []
    if pair_jobs:
        missing_dbs = [
            db for db in ("qdb", "qdb_h", "res_exp_realign", "prof_res")
            if not args.store.joinpath(f"{db}.dbtype").is_file()
        ]
        if missing_dbs:
            parser.error(
                f"{args.store} is missing pairing database(s) {', '.join(missing_dbs)} "
                "(was it built with --pair-mode unpaired?)"
            )
    if keep_unpaired and not (
        args.store.joinpath("final.a3m").is_file()
        and args.store.joinpath("final.a3m.index").is_file()
    ):
        used_keys = sorted({stored[seq] for _, seqs, _ in jobs for seq in seqs})
        missing_a3m = [k for k in used_keys if not args.store.joinpath(f"{k}.a3m").is_file()]
        if missing_a3m:
            parser.error(
                f"{args.store} is missing unpaired MSA database (final.a3m) or {missing_a3m[0]}.a3m "
                "(was it built with --pair-mode paired?)"
            )

    n_chains = sum(len(seqs) for _, seqs, _ in jobs)
    logger.info(f"Chunk {args.chunk}: {len(jobs)} jobs, {n_chains} chains")

    args.base.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix="pair_tmp_", dir=args.base) as work_dir:
        work = Path(work_dir)
        pair_jobs_from_store(
            pair_jobs,
            stored,
            args.store,
            args.dbbase,
            work,
            mmseqs=args.mmseqs,
            uniref_db=args.db1,
            pair_env=False,
            filter=args.filter == 2,
            threads=args.threads,
            db_load_mode=args.db_load_mode,
            pairing_strategy=args.pairing_strategy,
        )

        for (raw_jobname, _, _), _, _, msa in iter_job_msas(
            jobs,
            stored,
            args.store,
            work,
            keep_unpaired=keep_unpaired,
            keep_paired=keep_paired,
            is_complex=is_complex,
        ):
            if msa is None:
                continue
            fname = f"{safe_filename(raw_jobname)}.a3m"
            tmp_out = work.joinpath(f"out_{fname}")
            tmp_out.write_text(msa)
            os.replace(tmp_out, args.base.joinpath(fname))


if __name__ == "__main__":
    main()
