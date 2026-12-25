from pathlib import Path
from unittest import mock

import pytest

from colabfold.mmseqs import search

CHAIN_A = "MKTAYIAKQR"
CHAIN_B = "GSHMLEDPVD"
TEMPLATE_DB = "pdb100_230517"


@pytest.fixture
def run_search(tmp_path):
    """Runs colabfold_search with a stand-in for the MMseqs2 binary

    Every MSA it unpacks has the query and one hit, which is named after the search
    """
    dbbase = tmp_path.joinpath("db")
    dbbase.mkdir()
    for db in ["uniref30_2302_db", TEMPLATE_DB]:
        dbbase.joinpath(f"{db}.dbtype").touch()
    base = tmp_path.joinpath("out")

    def run_mmseqs(_, params):
        if params[0] == "search":
            Path(params[4]).mkdir()
        elif params[0] == "unpackdb":
            suffix = params[-1]
            hit = "paired" if suffix == ".paired.a3m" else "unpaired"
            sequences = base.joinpath("query.fas").read_text().split("\n")[1::2]
            for i, seq in enumerate(sequences):
                text = f">101\n{seq}\n>{hit}\n{seq}\n"
                if suffix == ".m8":
                    text = f"{seq}\ttemplate\n"
                base.joinpath(f"{i}{suffix}").write_text(text)

    def run(fasta, *args):
        query = tmp_path.joinpath("query.fasta")
        query.write_text(fasta)
        argv = ["colabfold_search", query, dbbase, base, *args]
        with mock.patch("sys.argv", [str(arg) for arg in argv]), mock.patch.object(
            search, "run_mmseqs", run_mmseqs
        ):
            search.main()
        return {path.name: path.read_text() for path in base.glob("*.*")}

    return run


def test_paired_mode_single_chain(run_search):
    """A single chain has nothing to pair and gets its unpaired MSA"""
    files = run_search(f">chain\n{CHAIN_A}\n", "--pair-mode", "paired", "--use-env", 0)

    assert set(files) == {"chain.a3m", "qdb.lookup"}
    assert ">unpaired" in files["chain.a3m"]


def test_paired_mode_single_chain_and_complex(run_search):
    files = run_search(
        f">complex\n{CHAIN_A}:{CHAIN_B}\n>chain\n{CHAIN_A}\n",
        *["--pair-mode", "paired", "--use-env", 0],
    )

    assert set(files) == {"chain.a3m", "complex.a3m", "qdb.lookup"}
    assert ">unpaired" in files["chain.a3m"]
    assert ">paired" in files["complex.a3m"]
    assert ">unpaired" not in files["complex.a3m"]


def test_paired_mode_templates(run_search):
    """Needs no environmental database, only the UniRef profile"""
    files = run_search(
        f">complex\n{CHAIN_A}:{CHAIN_B}\n",
        *["--pair-mode", "paired", "--use-templates", 1, "--db2", TEMPLATE_DB],
    )

    m8 = f"complex_{TEMPLATE_DB}.m8"
    assert set(files) == {"complex.a3m", m8, "qdb.lookup"}
    assert files[m8] == f"{CHAIN_A}\ttemplate\n{CHAIN_B}\ttemplate\n"
    assert ">paired" in files["complex.a3m"]
    assert ">unpaired" not in files["complex.a3m"]
