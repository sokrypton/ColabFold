"""
Functionality for running mmseqs locally. Takes in a fasta file, outputs final.a3m
Pairing for homodimer prediction, to get the best hit per species
"""

import logging
import math
import os
import shutil
import subprocess
import json
import tempfile
from argparse import ArgumentParser, ArgumentDefaultsHelpFormatter
from pathlib import Path
from typing import List, Optional, Union

from colabfold.input import (
    get_queries,
    load_complexes_json,
    msa_to_str,
    safe_filename,
)
from colabfold.utils import AF3Utils

logger = logging.getLogger(__name__)

MODULE_OUTPUT_POS = {
    "align":        4,
    "convertalis":  4,
    "expandaln":    5,
    "filterresult": 4,
    "lndb":         2,
    "mergedbs":     2,
    "mvdb":         2,
    "pairaln":      4,
    "result2msa":   4,
    "search":       3,
}

def run_mmseqs(mmseqs: Path, params: List[Union[str, Path]]):
    module = params[0]
    if module in MODULE_OUTPUT_POS:
        output_pos = MODULE_OUTPUT_POS[module]
        output_path = Path(params[output_pos]).with_suffix('.dbtype')
        if output_path.exists():
            logger.info(f"Skipping {module} because {output_path} already exists")
            return

    params_log = " ".join(str(i) for i in params)
    logger.info(f"Running {mmseqs} {params_log}")
    # hide MMseqs2 verbose paramters list that clogs up the log
    os.environ["MMSEQS_CALL_DEPTH"] = "1"
    subprocess.check_call([mmseqs] + params)


def mmseqs_search_monomer(
    dbbase: Path,
    base: Path,
    uniref_db: Path = Path("uniref30_2302_db"),
    template_db: Path = Path(""),  # Unused by default
    metagenomic_db: Path = Path("colabfold_envdb_202108_db"),
    mmseqs: Path = Path("mmseqs"),
    use_env: bool = True,
    use_templates: bool = False,
    filter: bool = True,
    expand_eval: float = math.inf,
    align_eval: int = 10,
    diff: int = 3000,
    qsc: float = -20.0,
    max_accept: int = 1000000,
    prefilter_mode: int = 0,
    s: float = 8,
    db_load_mode: int = 2,
    threads: int = 32,
    gpu: int = 0,
    gpu_server: int = 0,
    unpack: bool = True,
    keep_search: bool = False,
):
    """Run mmseqs with a local colabfold database set

    db1: uniprot db (UniRef30)
    db2: Template (unused by default)
    db3: metagenomic db (colabfold_envdb_202108 or bfd_mgy_colabfold, the former is preferred)
    """
    if filter:
        # 0.1 was not used in benchmarks due to POSIX shell bug in line above
        #  EXPAND_EVAL=0.1
        align_eval = 10
        qsc = 0.8
        max_accept = 100000

    used_dbs = [uniref_db]
    if use_templates:
        used_dbs.append(template_db)
    if use_env:
        used_dbs.append(metagenomic_db)

    ignore_index = bool(os.environ.get("MMSEQS_IGNORE_INDEX", False))
    indexed = {}
    for db in used_dbs:
        if not dbbase.joinpath(f"{db}.dbtype").is_file():
            raise FileNotFoundError(f"Database {db} does not exist")
        indexed[str(db)] = not ignore_index and (
            dbbase.joinpath(f"{db}.idx").is_file()
            or dbbase.joinpath(f"{db}.idx.index").is_file()
        )

    # one suffix set is used for every database, so a mix would search some of them
    # through the wrong files and with the wrong --db-load-mode
    if len(set(indexed.values())) > 1:
        have = sorted(d for d, ok in indexed.items() if ok)
        lack = sorted(d for d, ok in indexed.items() if not ok)
        raise ValueError(
            f"{have} are indexed and {lack} are not; index the rest or set MMSEQS_IGNORE_INDEX=1"
        )

    if not all(indexed.values()):
        logger.info("Search does not use index")
        db_load_mode = 0
        dbSuffix1, dbSuffix2, dbSuffix3 = "_seq", "_aln", ""
    else:
        dbSuffix1 = dbSuffix2 = dbSuffix3 = ".idx"

    search_param = ["--num-iterations", "3", "--db-load-mode", str(db_load_mode), "-a", "-e", "0.1", "--max-seqs", "10000"]
    template_search_param = []
    if gpu:
        search_param += ["--gpu", str(gpu), "--prefilter-mode", "1"] # gpu version only supports ungapped prefilter currently
        template_search_param += ["--gpu", str(gpu), "--prefilter-mode", "1"]
    else:
        search_param += ["--prefilter-mode", str(prefilter_mode)]
        template_search_param += ["-s", "7.5", "--prefilter-mode", str(prefilter_mode)]
        if s is not None: # sensitivy can only be set for non-gpu version, gpu version runs at max sensitivity
            search_param += ["-s", "{:.1f}".format(s)]
        else:
            search_param += ["--k-score", "'seq:96,prof:80'"]
    if gpu_server:
        search_param += ["--gpu-server", str(gpu_server)]

    filter_param = ["--filter-msa", str(1 if filter else 0), "--filter-min-enable", "1000", "--diff", str(diff), "--qid", "0.0,0.2,0.4,0.6,0.8,1.0", "--qsc", "0", "--max-seq-id", "0.95",]
    expand_param = ["--expansion-mode", "0", "-e", str(expand_eval), "--expand-filter-clusters", str(1 if filter else 0), "--max-seq-id", "0.95",]

    if not base.joinpath("uniref.a3m").with_suffix('.a3m.dbtype').exists():
        run_mmseqs(mmseqs, ["search", base.joinpath("qdb"), dbbase.joinpath(uniref_db), base.joinpath("res"), base.joinpath("tmp"), "--threads", str(threads)] + search_param)
        run_mmseqs(mmseqs, ["mvdb", base.joinpath("tmp/latest/profile_1"), base.joinpath("prof_res")])
        run_mmseqs(mmseqs, ["lndb", base.joinpath("qdb_h"), base.joinpath("prof_res_h")])
        run_mmseqs(mmseqs, ["expandaln", base.joinpath("qdb"), dbbase.joinpath(f"{uniref_db}{dbSuffix1}"), base.joinpath("res"), dbbase.joinpath(f"{uniref_db}{dbSuffix2}"), base.joinpath("res_exp"), "--db-load-mode", str(db_load_mode), "--threads", str(threads)] + expand_param)
        run_mmseqs(mmseqs, ["align", base.joinpath("prof_res"), dbbase.joinpath(f"{uniref_db}{dbSuffix1}"), base.joinpath("res_exp"), base.joinpath("res_exp_realign_mono"), "--db-load-mode", str(db_load_mode), "-e", str(align_eval), "--max-accept", str(max_accept), "--threads", str(threads), "--alt-ali", "10", "-a"])
        run_mmseqs(mmseqs, ["filterresult", base.joinpath("qdb"), dbbase.joinpath(f"{uniref_db}{dbSuffix1}"),
                            base.joinpath("res_exp_realign_mono"), base.joinpath("res_exp_realign_filter"), "--db-load-mode",
                            str(db_load_mode), "--qid", "0", "--qsc", str(qsc), "--diff", "0", "--threads",
                            str(threads), "--max-seq-id", "1.0", "--filter-min-enable", "100"])
        run_mmseqs(mmseqs, ["result2msa", base.joinpath("qdb"), dbbase.joinpath(f"{uniref_db}{dbSuffix1}"),
                            base.joinpath("res_exp_realign_filter"), base.joinpath("uniref.a3m"), "--msa-format-mode",
                            "6", "--db-load-mode", str(db_load_mode), "--threads", str(threads)] + filter_param)
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp_realign_filter")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp_realign_mono")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp")])
        if not keep_search:
            run_mmseqs(mmseqs, ["rmdb", base.joinpath("res")])
    else:
        logger.info(f"Skipping {uniref_db} search because uniref.a3m already exists")

    if use_env and not base.joinpath("bfd.mgnify30.metaeuk30.smag30.a3m").with_suffix('.a3m.dbtype').exists():
        run_mmseqs(mmseqs, ["search", base.joinpath("prof_res"), dbbase.joinpath(metagenomic_db), base.joinpath("res_env"),
                            base.joinpath("tmp3"), "--threads", str(threads)] + search_param)
        run_mmseqs(mmseqs, ["expandaln", base.joinpath("prof_res"), dbbase.joinpath(f"{metagenomic_db}{dbSuffix1}"), base.joinpath("res_env"),
                            dbbase.joinpath(f"{metagenomic_db}{dbSuffix2}"), base.joinpath("res_env_exp"), "-e", str(expand_eval),
                            "--expansion-mode", "0", "--db-load-mode", str(db_load_mode), "--threads", str(threads)])
        run_mmseqs(mmseqs, ["align", base.joinpath("tmp3/latest/profile_1"), dbbase.joinpath(f"{metagenomic_db}{dbSuffix1}"),
                            base.joinpath("res_env_exp"), base.joinpath("res_env_exp_realign"), "--db-load-mode",
                            str(db_load_mode), "-e", str(align_eval), "--max-accept", str(max_accept), "--threads",
                            str(threads), "--alt-ali", "10", "-a"])
        run_mmseqs(mmseqs, ["filterresult", base.joinpath("qdb"), dbbase.joinpath(f"{metagenomic_db}{dbSuffix1}"),
                            base.joinpath("res_env_exp_realign"), base.joinpath("res_env_exp_realign_filter"),
                            "--db-load-mode", str(db_load_mode), "--qid", "0", "--qsc", str(qsc), "--diff", "0",
                            "--max-seq-id", "1.0", "--threads", str(threads), "--filter-min-enable", "100"])
        run_mmseqs(mmseqs, ["result2msa", base.joinpath("qdb"), dbbase.joinpath(f"{metagenomic_db}{dbSuffix1}"),
                            base.joinpath("res_env_exp_realign_filter"),
                            base.joinpath("bfd.mgnify30.metaeuk30.smag30.a3m"), "--msa-format-mode", "6",
                            "--db-load-mode", str(db_load_mode), "--threads", str(threads)] + filter_param)
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_env_exp_realign_filter")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_env_exp_realign")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_env_exp")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_env")])
    elif use_env:
        logger.info(f"Skipping {metagenomic_db} search because bfd.mgnify30.metaeuk30.smag30.a3m already exists")

    if use_templates and not base.joinpath(f"{template_db}.m8").with_suffix('.m8.dbtype').exists():
        run_mmseqs(mmseqs, ["search", base.joinpath("prof_res"), dbbase.joinpath(template_db), base.joinpath("res_pdb"),
                            base.joinpath("tmp2"), "--db-load-mode", str(db_load_mode), "--threads", str(threads), "-a", "-e", "0.1"] + template_search_param)
        run_mmseqs(mmseqs, ["convertalis", base.joinpath("prof_res"), dbbase.joinpath(f"{template_db}{dbSuffix3}"), base.joinpath("res_pdb"),
                            base.joinpath(f"{template_db}"), "--format-output",
                            "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,cigar",
                            "--db-output", "1",
                            "--db-load-mode", str(db_load_mode), "--threads", str(threads)])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_pdb")])
    elif use_templates:
        logger.info(f"Skipping {template_db} search because {template_db}.m8 already exists")

    if use_env:
        run_mmseqs(mmseqs, ["mergedbs", base.joinpath("qdb"), base.joinpath("final.a3m"), base.joinpath("uniref.a3m"), base.joinpath("bfd.mgnify30.metaeuk30.smag30.a3m")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("bfd.mgnify30.metaeuk30.smag30.a3m")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("uniref.a3m")])
    else:
        run_mmseqs(mmseqs, ["mvdb", base.joinpath("uniref.a3m"), base.joinpath("final.a3m")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("uniref.a3m")])

    if unpack:
        run_mmseqs(mmseqs, ["unpackdb", base.joinpath("final.a3m"), base.joinpath("."), "--unpack-name-mode", "0", "--unpack-suffix", ".a3m"])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("final.a3m")])

        if use_templates:
            run_mmseqs(mmseqs, ["unpackdb", base.joinpath(f"{template_db}"), base.joinpath("."), "--unpack-name-mode", "0", "--unpack-suffix", ".m8"])
            if base.joinpath(f"{template_db}").exists():
                run_mmseqs(mmseqs, ["rmdb", base.joinpath(f"{template_db}")])

    if not keep_search:
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("prof_res")])
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("prof_res_h")])
    if base.joinpath("tmp").exists():
        shutil.rmtree(base.joinpath("tmp"))
    if use_templates and base.joinpath("tmp2").exists():
        shutil.rmtree(base.joinpath("tmp2"))
    if use_env and base.joinpath("tmp3").exists():
        shutil.rmtree(base.joinpath("tmp3"))

def mmseqs_search_pair(
    dbbase: Path,
    base: Path,
    uniref_db: Path = Path("uniref30_2302_db"),
    spire_db: Path = Path("spire_ctg10_2401_db"),
    mmseqs: Path = Path("mmseqs"),
    pair_env: bool = True,
    filter: bool = False,
    prefilter_mode: int = 0,
    s: float = 8,
    threads: int = 64,
    gpu: bool = False,
    gpu_server: bool = False,
    db_load_mode: int = 2,
    pairing_strategy: int = 0,
    unpack: bool = True,
    search: bool = True,
    pair: bool = True,
    reuse_search: bool = False,
):
    db = spire_db if pair_env else uniref_db
    output = ".env.paired.a3m" if pair_env else ".paired.a3m"
    if not dbbase.joinpath(f"{db}.dbtype").is_file():
        raise FileNotFoundError(f"Database {db} does not exist")
    if (
        (
            not dbbase.joinpath(f"{db}.idx").is_file()
            and not dbbase.joinpath(f"{db}.idx.index").is_file()
        )
        or os.environ.get("MMSEQS_IGNORE_INDEX", False)
    ):
        logger.info("Search does not use index")
        db_load_mode = 0
        dbSuffix1 = "_seq"
        dbSuffix2 = "_aln"
    else:
        dbSuffix1 = ".idx"
        dbSuffix2 = ".idx"

    # fmt: off
    # @formatter:off
    search_param = ["--num-iterations", "3", "--db-load-mode", str(db_load_mode), "-a", "-e", "0.1", "--max-seqs", "10000",]
    if gpu:
        search_param += ["--gpu", str(gpu), "--prefilter-mode", "1"] # gpu version only supports ungapped prefilter currently
    else:
        search_param += ["--prefilter-mode", str(prefilter_mode)]
        if s is not None: # sensitivy can only be set for non-gpu version, gpu version runs at max sensitivity
            search_param += ["-s", "{:.1f}".format(s)]
        else:
            search_param += ["--k-score", "'seq:96,prof:80'"]
    if gpu_server:
        search_param += ["--gpu-server", str(gpu_server)]
    expand_param = ["--expansion-mode", "0", "-e", "inf", "--expand-filter-clusters", "0", "--max-seq-id", "0.95",]
    filter_param = ["--filter-msa", str(1 if filter else 0), "--filter-min-enable", "1000", "--diff", "3000", "--qid", "0.2,0.4,0.6,0.8,1.0", "--qsc", "0", "--max-seq-id", "0.95",]
    if search:
        reusing = (
            reuse_search
            and not pair_env
            and base.joinpath("res.dbtype").exists()
            and base.joinpath("prof_res.dbtype").exists()
        )
        if not reusing:
            if (
                base.joinpath("res.dbtype").exists()
                and not base.joinpath("prof_res.dbtype").exists()
                and not base.joinpath("tmp/latest/profile_1.dbtype").exists()
            ):
                run_mmseqs(mmseqs, ["rmdb", base.joinpath("res")])
            run_mmseqs(mmseqs, ["search", base.joinpath("qdb"), dbbase.joinpath(db), base.joinpath("res"), base.joinpath("tmp"), "--threads", str(threads),] + search_param,)
            run_mmseqs(mmseqs, ["mvdb", base.joinpath("tmp/latest/profile_1"), base.joinpath("prof_res")])
            run_mmseqs(mmseqs, ["lndb", base.joinpath("qdb_h"), base.joinpath("prof_res_h")])    
        run_mmseqs(mmseqs, ["expandaln", base.joinpath("qdb"), dbbase.joinpath(f"{db}{dbSuffix1}"), base.joinpath("res"), dbbase.joinpath(f"{db}{dbSuffix2}"), base.joinpath("res_exp"), "--db-load-mode", str(db_load_mode), "--threads", str(threads),] + expand_param,)
        run_mmseqs(mmseqs, ["align", base.joinpath("prof_res"), dbbase.joinpath(f"{db}{dbSuffix1}"), base.joinpath("res_exp"), base.joinpath("res_exp_realign"), "--db-load-mode", str(db_load_mode), "--alignment-mode", "1", "-e", "0.001", "--max-accept", "1000000", "--threads", str(threads),],)
        if not pair:
            # keep res_exp_realign and prof_res: colabfold_pair pairs from them
            run_mmseqs(mmseqs, ["rmdb", base.joinpath("res")])
            run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp")])
            if base.joinpath("tmp").exists():
                shutil.rmtree(base.joinpath("tmp"))
            return
    elif not pair:
        return
    run_mmseqs(mmseqs, ["pairaln", base.joinpath("qdb"), dbbase.joinpath(f"{db}"), base.joinpath("res_exp_realign"), base.joinpath("res_exp_realign_pair"), "--db-load-mode", str(db_load_mode), "--pairing-mode", str(pairing_strategy), "--pairing-dummy-mode", "0", "--threads", str(threads), ],)
    run_mmseqs(mmseqs, ["align", base.joinpath("prof_res"), dbbase.joinpath(f"{db}{dbSuffix1}"), base.joinpath("res_exp_realign_pair"), base.joinpath("res_exp_realign_pair_bt"), "--db-load-mode", str(db_load_mode), "-e", "inf", "-a", "--threads", str(threads), ],)
    run_mmseqs(mmseqs, ["pairaln", base.joinpath("qdb"), dbbase.joinpath(f"{db}"), base.joinpath("res_exp_realign_pair_bt"), base.joinpath("res_final"), "--db-load-mode", str(db_load_mode), "--pairing-mode", str(pairing_strategy), "--pairing-dummy-mode", "1", "--threads", str(threads),],)
    run_mmseqs(mmseqs, ["result2msa", base.joinpath("qdb"), dbbase.joinpath(f"{db}{dbSuffix1}"), base.joinpath("res_final"), base.joinpath("pair.a3m"), "--db-load-mode", str(db_load_mode),  "--msa-format-mode", "5", "--threads", str(threads),] + filter_param,)
    if unpack:
        run_mmseqs(mmseqs, ["unpackdb", base.joinpath("pair.a3m"), base.joinpath("."), "--unpack-name-mode", "0", "--unpack-suffix", output,],)
        run_mmseqs(mmseqs, ["rmdb", base.joinpath("pair.a3m")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp_realign_pair")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp_realign_pair_bt")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_final")])
    if not search:
        return
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("res")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("res_exp_realign")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("prof_res")])
    run_mmseqs(mmseqs, ["rmdb", base.joinpath("prof_res_h")])
    if base.joinpath("tmp").exists():
        shutil.rmtree(base.joinpath("tmp"))
    # @formatter:on
    # fmt: on

def main(argv: Optional[List[str]] = None):
    parser = ArgumentParser(formatter_class=ArgumentDefaultsHelpFormatter)
    parser.add_argument(
        "query",
        type=Path,
        help="Input queries (FASTA, CSV/TSV, colabfold_complexes/AF3 JSON, or directory).",
    )
    parser.add_argument(
        "dbbase",
        type=Path,
        help="The path to the database and indices you downloaded and created with setup_databases.sh",
    )
    parser.add_argument(
        "base", type=Path, help="Directory for the results (and intermediate files)"
    )
    parser.add_argument(
        "--prefilter-mode",
        type=int,
        default=0,
        choices=[0, 1, 2],
        help="Prefiltering algorithm to use: 0: k-mer (high-mem), 1: ungapped (high-cpu), 2: exhaustive (no prefilter, very slow). See wiki for more details: https://github.com/sokrypton/ColabFold/wiki#colabfold_search",
    )
    parser.add_argument(
        "-s",
        type=float,
        default=None,
        help="MMseqs2 sensitivity. Lowering this will result in a much faster search but possibly sparser MSAs. By default, the k-mer threshold is directly set to the same one of the server, which corresponds to a sensitivity of ~8.",
    )
    # dbs are uniref, templates and environmental
    # We normally don't use templates
    parser.add_argument(
        "--db1", type=Path, default=Path("uniref30_2302_db"), help="UniRef database"
    )
    parser.add_argument("--db2", type=Path, default=Path(""), help="Templates database")
    parser.add_argument(
        "--db3",
        type=Path,
        default=Path("colabfold_envdb_202108_db"),
        help="Environmental database",
    )
    parser.add_argument("--db4", type=Path, default=Path("spire_ctg10_2401_db"), help="Environmental pairing database")

    # poor man's boolean arguments
    parser.add_argument(
        "--use-env", type=int, default=1, choices=[0, 1], help="Use --db3"
    )
    parser.add_argument(
        "--use-env-pairing", type=int, default=0, choices=[0, 1], help="Use --db4"
    )
    parser.add_argument(
        "--use-templates", type=int, default=0, choices=[0, 1], help="Use --db2"
    )
    parser.add_argument(
        "--filter",
        type=int,
        default=1,
        choices=[0, 1, 2],
        help="Filter the MSA by pre-defined align_eval, qsc, max_accept; 2: also filter paired MSA",
    )

    # mmseqs params
    parser.add_argument(
        "--mmseqs",
        type=Path,
        default=Path("mmseqs"),
        help="Location of the mmseqs binary.",
    )
    parser.add_argument(
        "--expand-eval",
        type=float,
        default=math.inf,
        help="e-val threshold for 'expandaln'.",
    )
    parser.add_argument(
        "--align-eval", type=int, default=10, help="e-val threshold for 'align'."
    )
    parser.add_argument(
        "--diff",
        type=int,
        default=3000,
        help="filterresult - Keep at least this many seqs in each MSA block.",
    )
    parser.add_argument(
        "--qsc",
        type=float,
        default=-20.0,
        help="filterresult - reduce diversity of output MSAs using min score thresh.",
    )
    parser.add_argument(
        "--max-accept",
        type=int,
        default=1000000,
        help="align - Maximum accepted alignments before alignment calculation for a query is stopped.",
    )
    parser.add_argument(
        "--pair-mode",
        help="Multimer MSA pairing mode for complex prediction: unpaired MSA only, paired MSA only, both (default).",
        type=str,
        default="unpaired_paired",
        choices=["unpaired", "paired", "unpaired_paired"],
    )
    parser.add_argument(
        "--pairing_strategy", type=int, default=0, help="pairaln - Pairing strategy."
    )
    parser.add_argument(
        "--db-load-mode",
        type=int,
        default=0,
        help="Database preload mode 0: auto, 1: fread, 2: mmap, 3: mmap+touch",
    )
    parser.add_argument(
        "--unpack", type=int, default=1, choices=[0, 1], help="Unpack results to loose files or keep MMseqs2 databases."
    )
    parser.add_argument(
        "--build-store", action="store_true",
        help="Search every distinct chain of the input once and stop before pairing. 'base' then holds a reusable per-chain store for colabfold_pair.",
    )
    parser.add_argument(
        "--threads", type=int, default=64, help="Number of threads to use."
    )
    parser.add_argument(
        "--gpu", type=int, default=0, choices=[0, 1], help="Whether to use GPU (1) or not (0). Control number of GPUs with CUDA_VISIBLE_DEVICES env var."
    )
    parser.add_argument(
        "--gpu-server", type=int, default=0, choices=[0, 1], help="Whether to use GPU server (1) or not (0)"
    )

    # AlphaFold3 relevant params
    parser.add_argument(
        "--af3-json", action="store_true", help="Generate input JSON for AlphaFold3 from the provided FASTA/A3M file."
    )
    parser.add_argument(
        "--af3-msa-as-path", action="store_true", help="Save MSA as a file path instead of a string in the JSON."
    )
    args = parser.parse_args(argv)

    logging.basicConfig(level = logging.INFO)

    keep_paired = args.pair_mode == "paired" or args.pair_mode == "unpaired_paired"
    keep_unpaired = args.pair_mode == "unpaired" or args.pair_mode == "unpaired_paired"

    if args.af3_json and not args.build_store:
        args.unpack = 1
    if args.build_store and (args.use_templates or args.use_env_pairing or args.af3_json):
        parser.error(
            "--build-store does not support --use-templates 1, --use-env-pairing 1, or --af3-json"
        )
    if args.use_templates and not keep_unpaired:
        parser.error("--use-templates 1 requires --pair-mode unpaired or unpaired_paired")

    manifest = load_complexes_json(args.query) if args.build_store else None
    if manifest is not None:
        seqs = manifest["sequences"]
        unique_chains = list(
            dict.fromkeys(seqs[idx] for _, chains in manifest["complexes"] for idx, _ in chains)
        )
        queries_unique, is_complex = [], True
    else:
        queries, is_complex = get_queries(args.query, None)
        queries_unique = []
        for raw_jobname, query_sequences, _, other_molecules in queries:
            query_sequences = (
                [query_sequences] if isinstance(query_sequences, str) else list(query_sequences)
            )
            query_seqs_unique = list(dict.fromkeys(query_sequences))
            query_seqs_cardinality = [query_sequences.count(seq) for seq in query_seqs_unique]
            queries_unique.append(
                [raw_jobname, query_seqs_unique, query_seqs_cardinality, other_molecules]
            )
        unique_chains = list(
            dict.fromkeys(seq for _, seqs, _, _ in queries_unique for seq in seqs)
        )

    if not unique_chains:
        if args.af3_json and not args.build_store:
            args.base.mkdir(exist_ok=True, parents=True)
            for raw_jobname, query_sequences, query_seqs_cardinality, other_molecules in queries_unique:
                af3 = AF3Utils(raw_jobname, query_sequences, query_seqs_cardinality, None, None, other_molecules)
                args.base.joinpath(f"{safe_filename(raw_jobname)}.json").write_text(
                    json.dumps(af3.content, indent=4)
                )
            return
        parser.error("no protein sequences in input")

    if not args.build_store and not keep_unpaired and (
        not is_complex or any(sum(card) <= 1 for _, _, card, _ in queries_unique)
    ):
        parser.error("--pair-mode paired requires multi-chain complex inputs")

    # Deduplicate chains across queries whenever unpacking or building a store;
    # --unpack 0 keeps per-job qdb indexing for raw MMseqs2 database outputs.
    deduplicate = bool(args.unpack) or args.build_store
    stored = {seq: idx for idx, seq in enumerate(unique_chains)}

    args.base.mkdir(exist_ok=True, parents=True)
    query_file = args.base.joinpath("query.fas")
    db_jobs = (
        [(f"chain{i}", [seq]) for i, seq in enumerate(unique_chains)]
        if deduplicate
        else [(raw_jobname, seqs) for raw_jobname, seqs, _, _ in queries_unique]
    )
    query_fas_text = "".join(
        f">{101 + j}\n{seq}\n" for _, seqs in db_jobs for j, seq in enumerate(seqs)
    )

    if args.build_store and query_file.exists() and query_file.read_text() != query_fas_text:
        parser.error(
            f"{args.base} already contains a store for different sequences; use a fresh directory"
        )

    if not (args.build_store and args.base.joinpath("qdb.dbtype").exists()):
        query_file.write_text(query_fas_text)
        run_mmseqs(
            args.mmseqs,
            ["createdb", query_file, args.base.joinpath("qdb"), "--shuffle", "0", "--dbtype", "1"],
        )
        with args.base.joinpath("qdb.lookup").open("w") as f:
            id = 0
            for file_number, (raw_jobname, seqs) in enumerate(db_jobs):
                raw_jobname_first = raw_jobname.split()[0] if raw_jobname.strip() else f"job{file_number}"
                for _ in seqs:
                    f.write(f"{id}\t{raw_jobname_first}\t{file_number}\n")
                    id += 1

    need_pair_uniref = (is_complex is True or args.build_store) and keep_paired
    have_store_pair = (
        args.build_store
        and args.base.joinpath("res_exp_realign.dbtype").exists()
        and args.base.joinpath("prof_res.dbtype").exists()
    )
    have_store_unpaired = args.build_store and args.base.joinpath("final.a3m.dbtype").exists()

    if keep_unpaired and not (have_store_unpaired and (not need_pair_uniref or have_store_pair)):
        mmseqs_search_monomer(
            mmseqs=args.mmseqs,
            dbbase=args.dbbase,
            base=args.base,
            uniref_db=args.db1,
            template_db=args.db2,
            metagenomic_db=args.db3,
            use_env=args.use_env,
            use_templates=args.use_templates,
            filter=args.filter > 0,
            expand_eval=args.expand_eval,
            align_eval=args.align_eval,
            diff=args.diff,
            qsc=args.qsc,
            max_accept=args.max_accept,
            prefilter_mode=args.prefilter_mode,
            s=args.s,
            db_load_mode=args.db_load_mode,
            threads=args.threads,
            gpu=args.gpu,
            gpu_server=args.gpu_server,
            unpack=bool(args.unpack) and not args.build_store,
            keep_search=need_pair_uniref,
        )

    search_pair_kwargs = dict(
        mmseqs=args.mmseqs,
        dbbase=args.dbbase,
        uniref_db=args.db1,
        filter=args.filter == 2,
        prefilter_mode=args.prefilter_mode,
        s=args.s,
        db_load_mode=args.db_load_mode,
        threads=args.threads,
        gpu=args.gpu,
        gpu_server=args.gpu_server,
        pairing_strategy=args.pairing_strategy,
        unpack=args.unpack,
    )

    if need_pair_uniref and not have_store_pair:
        mmseqs_search_pair(
            **search_pair_kwargs,
            base=args.base,
            pair_env=False,
            pair=not deduplicate,
            reuse_search=keep_unpaired,
        )

    if args.build_store:
        return

    if not deduplicate:
        # --unpack 0 path (keeps MMseqs2 databases indexed per job)
        if is_complex is True and keep_paired and args.use_env_pairing:
            mmseqs_search_pair(**search_pair_kwargs, base=args.base, spire_db=args.db4, pair_env=True)
        query_file.unlink()
        return

    from colabfold.mmseqs.pair import iter_job_msas, pair_jobs_from_store

    pair_jobs = (
        [(name, seqs, card) for name, seqs, card, _ in queries_unique if sum(card) > 1]
        if is_complex is True and keep_paired
        else []
    )
    with tempfile.TemporaryDirectory(prefix="pair_tmp_", dir=args.base) as work_dir:
        work = Path(work_dir)
        pair_work = work / "uniref_pair"
        env_pair_work = work / "env_pair" if args.use_env_pairing else None
        stage_dir = work / "stage"
        stage_dir.mkdir()

        def _pair_and_cleanup(src_store: Path, dest: Path, *, pair_env: bool):
            if pair_jobs:
                dest.mkdir()
                pair_jobs_from_store(
                    pair_jobs,
                    stored,
                    src_store,
                    args.dbbase,
                    dest,
                    mmseqs=args.mmseqs,
                    uniref_db=args.db1,
                    spire_db=args.db4,
                    pair_env=pair_env,
                    filter=args.filter == 2,
                    threads=args.threads,
                    db_load_mode=args.db_load_mode,
                    pairing_strategy=args.pairing_strategy,
                )
            for db in ("res_exp_realign", "prof_res", "prof_res_h"):
                run_mmseqs(args.mmseqs, ["rmdb", src_store.joinpath(db)])

        if need_pair_uniref:
            _pair_and_cleanup(args.base, pair_work, pair_env=False)
        if is_complex is True and keep_paired and args.use_env_pairing:
            env_search_work = work / "env_search"
            env_search_work.mkdir()
            for db in ("qdb", "qdb_h"):
                run_mmseqs(args.mmseqs, ["lndb", args.base.joinpath(db), env_search_work.joinpath(db)])
            mmseqs_search_pair(
                **search_pair_kwargs,
                base=env_search_work,
                spire_db=args.db4,
                pair_env=True,
                pair=False,
            )
            _pair_and_cleanup(env_search_work, env_pair_work, pair_env=True)

        for (raw_jobname, query_sequences, query_seqs_cardinality, other_molecules), unpaired_msa, paired_msa, msa in iter_job_msas(
            queries_unique,
            stored,
            args.base,
            pair_work,
            keep_unpaired=keep_unpaired,
            keep_paired=keep_paired,
            is_complex=is_complex,
            env_pair_work=env_pair_work,
        ):
            fname = safe_filename(raw_jobname)
            if args.af3_json:
                af3 = AF3Utils(
                    raw_jobname,
                    query_sequences,
                    query_seqs_cardinality,
                    unpaired_msa,
                    paired_msa,
                    other_molecules,
                )
                stage_dir.joinpath(f"{fname}.json").write_text(
                    json.dumps(af3.content, indent=4)
                )
            if msa is not None:
                stage_dir.joinpath(f"{fname}.a3m").write_text(msa)

            if args.use_templates and keep_unpaired and query_sequences:
                with stage_dir.joinpath(f"{fname}_{args.db2}.m8").open("w") as f:
                    for j, seq in enumerate(query_sequences):
                        header = 101 + j
                        m8_text = args.base.joinpath(f"{stored[seq]}.m8").read_text()
                        if header != 101:
                            m8_text = "".join(
                                f"{header}\t{line.split(chr(9), 1)[1]}"
                                if line.startswith("101\t")
                                else line
                                for line in m8_text.splitlines(keepends=True)
                            )
                        f.write(m8_text)

        for chain_id in range(len(unique_chains)):
            if keep_unpaired:
                args.base.joinpath(f"{chain_id}.a3m").unlink()
                if args.use_templates:
                    args.base.joinpath(f"{chain_id}.m8").unlink()
        run_mmseqs(args.mmseqs, ["rmdb", args.base.joinpath("qdb")])
        run_mmseqs(args.mmseqs, ["rmdb", args.base.joinpath("qdb_h")])
        query_file.unlink()
        for out_file in stage_dir.iterdir():
            os.replace(out_file, args.base.joinpath(out_file.name))


if __name__ == "__main__":
    main()
