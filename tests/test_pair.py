from pathlib import Path
from unittest import mock

import orjson
import pytest

from colabfold.input import COMPLEXES_DIALECT, get_queries, load_complexes_json
from colabfold.mmseqs import complexes, pair, search


def _write_fake_db(prefix: Path, entries: dict[int, bytes], split: bool = False):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if split:
        data = b"".join(entries.values())
        mid = len(data) // 2
        Path(f"{prefix}.0").write_bytes(data[:mid])
        Path(f"{prefix}.1").write_bytes(data[mid:])
    else:
        Path(f"{prefix}").write_bytes(b"".join(entries.values()))
    offset = 0
    lines = []
    for k, val in entries.items():
        lines.append(f"{k}\t{offset}\t{len(val)}\n")
        offset += len(val)
    Path(f"{prefix}.index").write_text("".join(lines))
    Path(f"{prefix}.dbtype").write_bytes(b"\x00\x00\x00\x00")


def _read_query_fas(path: Path) -> list[str]:
    return [s for s in path.read_text().split("\n")[1::2] if s]


def _make_store(store: Path, chains: list[str], *, with_unpaired: bool = True, with_paired: bool = True):
    store.mkdir(parents=True, exist_ok=True)
    with (store / "query.fas").open("w") as f:
        for seq in chains:
            f.write(f">101\n{seq}\n")
    entries = {i: f"{seq}\n\x00".encode() for i, seq in enumerate(chains)}
    _write_fake_db(store / "qdb", entries)
    (store / "qdb_h.dbtype").write_bytes(b"\x0c\x00\x00\x00")
    if with_paired:
        for db in ("res_exp_realign", "prof_res"):
            _write_fake_db(store / db, entries)
    if with_unpaired:
        a3m_entries = {
            i: f">101\n{seq}\n>UniRef100_u{i}\n{seq}\n>101\n{seq}\n>MGYP_e{i}\n{seq}\n\x00".encode()
            for i, seq in enumerate(chains)
        }
        _write_fake_db(store / "final.a3m", a3m_entries)


def _fake_search_pair(*, base, search, pair_env=False, **kwargs):
    assert search is False
    suffix = ".env.paired.a3m" if pair_env else ".paired.a3m"
    hdr_data = (base / "qdb_h").read_bytes()
    hdr_idx = [tuple(map(int, ln.split("\t"))) for ln in (base / "qdb_h.index").read_text().splitlines()]
    seq_idx = [tuple(map(int, ln.split("\t"))) for ln in (base / "qdb.index").read_text().splitlines()]
    seq_data = (base / "qdb").read_bytes()
    for entry_id, (_, hoff, hlen), (_, soff, slen) in zip(range(len(hdr_idx)), hdr_idx, seq_idx):
        hdr = hdr_data[hoff : hoff + hlen].decode().strip("\x00\n")
        seq = seq_data[soff : soff + slen].decode().strip("\x00\n")
        tag = "envpair" if pair_env else "pair"
        (base / f"{entry_id}{suffix}").write_text(f">{hdr}\n{seq}\n>{tag}_{entry_id}\n{seq}\n")


# --- link_db, write_header_db, rewrite_a3m_header, parse_chunk ---

def test_link_db_unsplit_ignores_non_split_siblings(tmp_path):
    src_dir = tmp_path / "src"
    dst_dir = tmp_path / "dst"
    dst_dir.mkdir()
    _write_fake_db(src_dir / "qdb", {0: b"AAA\n\x00", 1: b"BBB\n\x00", 2: b"CCC\n\x00"})
    (src_dir / "qdb_h").write_bytes(b"hdr")
    (src_dir / "qdb_1").write_bytes(b"not-a-split")
    (src_dir / "qdb.lookup").write_text("0\tchain0\t0\n")

    pair.link_db(src_dir / "qdb", dst_dir / "qdb", [2, 0, 2])

    assert (dst_dir / "qdb").is_symlink()
    assert (dst_dir / "qdb.dbtype").is_symlink()
    assert not (dst_dir / "qdb_h").exists()
    assert not (dst_dir / "qdb_1").exists()
    assert not (dst_dir / "qdb.lookup").exists()
    assert (dst_dir / "qdb.index").read_text().splitlines() == [
        "0\t10\t5",
        "1\t0\t5",
        "2\t10\t5",
    ]


def test_link_db_split(tmp_path):
    src_dir = tmp_path / "src"
    dst_dir = tmp_path / "dst"
    dst_dir.mkdir()
    _write_fake_db(src_dir / "res", {0: b"AAAA\x00", 1: b"BBBB\x00"}, split=True)

    pair.link_db(src_dir / "res", dst_dir / "res", [1, 0])

    assert (dst_dir / "res.0").is_symlink()
    assert (dst_dir / "res.1").is_symlink()
    assert (dst_dir / "res.dbtype").is_symlink()
    assert (dst_dir / "res.index").read_text().splitlines() == ["0\t5\t5", "1\t0\t5"]


def test_write_header_db_deduplicates_and_indexes(tmp_path):
    dbtype = tmp_path / "src.dbtype"
    dbtype.write_bytes(b"\x0c\x00\x00\x00")
    dst = tmp_path / "qdb_h"

    headers = [101, 102, 101, 103, 102]
    pair.write_header_db(dst, headers, dbtype)

    data = dst.read_bytes()
    assert data == b"101\n\x00102\n\x00103\n\x00"
    assert Path(f"{dst}.dbtype").read_bytes() == b"\x0c\x00\x00\x00"

    decoded = []
    for line in Path(f"{dst}.index").read_text().splitlines():
        _, off, length = map(int, line.split("\t"))
        decoded.append(data[off : off + length])
    assert decoded == [f"{h}\n\x00".encode() for h in headers]


def test_rewrite_a3m_header_exact_match_only():
    text = ">101\nAAAA\n>1010\tinfo\nAAAA\n>101\nAAAA\n"
    assert pair.rewrite_a3m_header(text, 101) == text
    assert pair.rewrite_a3m_header(text, 102) == ">102\nAAAA\n>1010\tinfo\nAAAA\n>102\nAAAA\n"
    assert pair.rewrite_a3m_header(">101\nAAAA\n>101", 103) == ">103\nAAAA\n>103"


@pytest.mark.parametrize("spec,expected", [("1/1", (1, 1)), ("1/4", (1, 4)), ("4/4", (4, 4))])
def test_parse_chunk_valid(spec, expected):
    assert pair.parse_chunk(spec) == expected


@pytest.mark.parametrize("spec", ["0/4", "5/4", "1/0", "-1/2", "1", "1/2/3", "a/b"])
def test_parse_chunk_invalid(spec):
    with pytest.raises(ValueError):
        pair.parse_chunk(spec)


# --- colabfold_complexes CLI & manifest loading ---

def test_complexes_all_vs_all_cross_homomers_from_list(tmp_path):
    fa1 = tmp_path / "baits.fasta"
    fa1.write_text(">P1 desc\nAAAAAA\n>P2\nCCCC\n>P3\nDDDDDDDD\n")
    fa2 = tmp_path / "preys.fasta"
    fa2.write_text(">Q1\nEE\n>Q2\nAAAAAA\n>hsa:7157\nGGGG\n")

    # 1. all-vs-all unordered (default) + length sort
    out_ava = tmp_path / "ava.json"
    complexes.main(["all-vs-all", str(fa1), "-o", str(out_ava)])
    m = load_complexes_json(out_ava)
    assert m["dialect"] == COMPLEXES_DIALECT
    assert m["version"] == 1
    assert [c[0] for c in m["complexes"]] == ["P1_P2", "P2_P3", "P1_P3"]
    queries, is_complex = get_queries(out_ava)
    assert is_complex is True
    assert [(q[0], q[1]) for q in queries] == [
        ("P1_P2", ["AAAAAA", "CCCC"]),
        ("P2_P3", ["CCCC", "DDDDDDDD"]),
        ("P1_P3", ["AAAAAA", "DDDDDDDD"]),
    ]

    # 2. all-vs-all with asymmetric copies (2:1) auto-orders + --include-homomers + --max-length
    out_asym = tmp_path / "asym.json"
    complexes.main(
        ["all-vs-all", str(fa1), "--copies", "2", "1", "--include-homomers", "--max-length", "18", "-o", str(out_asym)]
    )
    m_asym = load_complexes_json(out_asym)
    assert [c[0] for c in m_asym["complexes"]] == ["P2x2_P2", "P2x2_P1", "P1x2_P2", "P2x2_P3", "P1x2_P1"]

    # 3. cross with --copies 2 1 deduplicates shared sequence Q2 == P1
    out_cross = tmp_path / "cross.json"
    complexes.main(["cross", str(fa1), str(fa2), "--copies", "2", "1", "-o", str(out_cross)])
    m_cross = load_complexes_json(out_cross)
    assert len(m_cross["sequences"]) == 5
    q_cross = dict(m_cross["complexes"])
    assert len(q_cross["P1x2_Q2"]) == 1 and q_cross["P1x2_Q2"][0][1] == 3

    # 4. homomers
    out_homo = tmp_path / "homo.json"
    complexes.main(["homomers", str(fa1), "--copies", "3", "-o", str(out_homo)])
    queries_h, is_complex_h = get_queries(out_homo)
    assert is_complex_h is True
    assert [(q[0], len(q[1])) for q in queries_h] == [("P2x3", 3), ("P1x3", 3), ("P3x3", 3)]

    # 5. from-list: space, 2-col TSV, 3-col TSV, colon, named TSV, colon-containing IDs
    lst = tmp_path / "pairs.txt"
    lst.write_text(
        "# comment\n"
        "P1 P2\n"
        "P1\tP3\n"
        "P1\tP2\tP3\n"
        "P2:P2:Q1\n"
        "custom_trimer\tP1:P2:Q1\n"
        "named_spaces\tP2 Q1\n"
        "hsa:7157 Q1\n"
    )
    out_list = tmp_path / "list.json"
    complexes.main(["from-list", str(lst), str(fa1), str(fa2), "-o", str(out_list)])
    queries_l, _ = get_queries(out_list)
    by_name = {q[0]: q[1] for q in queries_l}
    assert by_name["P1_P2"] == ["AAAAAA", "CCCC"]
    assert by_name["P1_P3"] == ["AAAAAA", "DDDDDDDD"]
    assert by_name["P1_P2_P3"] == ["AAAAAA", "CCCC", "DDDDDDDD"]
    assert by_name["P2_P2_Q1"] == ["CCCC", "CCCC", "EE"]
    assert by_name["custom_trimer"] == ["AAAAAA", "CCCC", "EE"]
    assert by_name["named_spaces"] == ["CCCC", "EE"]
    assert by_name["hsa:7157_Q1"] == ["GGGG", "EE"]


def test_complexes_and_manifest_validation_errors(tmp_path):
    # Duplicate IDs in a FASTA
    dup = tmp_path / "dup.fasta"
    dup.write_text(">P1\nAAAA\n>P1\nCCCC\n")
    with pytest.raises(SystemExit):
        complexes.main(["homomers", str(dup), "-o", str(tmp_path / "o.json")])

    # Blank FASTA header
    blank_hdr = tmp_path / "blank.fasta"
    blank_hdr.write_text(">\nAAAA\n")
    with pytest.raises(SystemExit):
        complexes.main(["homomers", str(blank_hdr), "-o", str(tmp_path / "o.json")])

    # Stop codon / multi-chain rejected
    multi = tmp_path / "multi.fasta"
    multi.write_text(">AB\nAAAA:CCCC\n")
    with pytest.raises(SystemExit):
        complexes.main(["homomers", str(multi), "-o", str(tmp_path / "o.json")])

    # Typo in 2-col TSV fails instead of silently becoming a monomer
    good = tmp_path / "good.fasta"
    good.write_text(">P1\nAAAA\n>P2\nCCCC\n")
    bad_tsv = tmp_path / "bad.tsv"
    bad_tsv.write_text("P1_typo\tP2\n")
    with pytest.raises(SystemExit):
        complexes.main(["from-list", str(bad_tsv), str(good), "-o", str(tmp_path / "o.json")])

    # Single-protein all-vs-all & single-file cross
    single = tmp_path / "single.fasta"
    single.write_text(">P1\nAAAA\n")
    with pytest.raises(SystemExit):
        complexes.main(["all-vs-all", str(single), "-o", str(tmp_path / "o.json")])
    with pytest.raises(SystemExit):
        complexes.main(["cross", str(single), "-o", str(tmp_path / "o.json")])

    # Conflicting ID across files in cross
    conflict = tmp_path / "conflict.fasta"
    conflict.write_text(">P1\nDDDD\n")
    with pytest.raises(SystemExit):
        complexes.main(["cross", str(single), str(conflict), "-o", str(tmp_path / "o.json")])

    # Malformed manifests: out-of-range index, bool version, newline in sequence, whitespace name, empty complexes
    for payload in (
        {"dialect": COMPLEXES_DIALECT, "version": 1, "sequences": ["AAAA"], "complexes": [["X", [[5, 1]]]]},
        {"dialect": COMPLEXES_DIALECT, "version": True, "sequences": ["AAAA"], "complexes": [["X", [[0, 1]]]]},
        {"dialect": COMPLEXES_DIALECT, "version": 1, "sequences": ["AA\nAA"], "complexes": [["X", [[0, 1]]]]},
        {"dialect": COMPLEXES_DIALECT, "version": 1, "sequences": ["AAAA"], "complexes": [["   ", [[0, 1]]]]},
        {"dialect": COMPLEXES_DIALECT, "version": 1, "sequences": ["AAAA"], "complexes": []},
    ):
        bad = tmp_path / "bad.json"
        bad.write_bytes(orjson.dumps(payload))
        with pytest.raises(ValueError):
            load_complexes_json(bad)

    # Non-colabfold_complexes JSON (small and >1MB AF3-like) returns None without double-parsing
    af3_small = tmp_path / "af3_small.json"
    af3_small.write_text('{"dialect": "alphafold3", "version": 1}')
    assert load_complexes_json(af3_small) is None

    af3_large = tmp_path / "af3_large.json"
    af3_large.write_bytes(b'{"dialect": "alphafold3", "pad": "' + b"A" * 1_100_000 + b'"}')
    with mock.patch("orjson.loads", side_effect=AssertionError("should not parse large AF3 JSON")):
        assert load_complexes_json(af3_large) is None


# --- colabfold_pair ---

def test_pair_main_json_chunking_and_heterodimer_homodimer(tmp_path):
    fa = tmp_path / "proteins.fasta"
    fa.write_text(">A\nAAAA\n>B\nCCCCCC\n>C\nDDDDDDDD\n")
    lst = tmp_path / "list.txt"
    lst.write_text("A_B_C\tA:B:C\nA_A\tA:A\nA_B\tA:B\n")
    manifest = tmp_path / "screen.json"
    complexes.main(["from-list", str(lst), str(fa), "-o", str(manifest)])

    store = tmp_path / "store"
    _make_store(store, ["AAAA", "CCCCCC", "DDDDDDDD"])
    dbbase = tmp_path / "db"
    dbbase.mkdir()

    out1 = tmp_path / "chunk1"
    out2 = tmp_path / "chunk2"
    with mock.patch.object(pair, "run_mmseqs") as mock_lndb, mock.patch.object(
        pair, "mmseqs_search_pair", side_effect=_fake_search_pair
    ):
        pair.main([str(manifest), str(store), str(dbbase), str(out1), "--chunk", "1/2"])
        pair.main([str(manifest), str(store), str(dbbase), str(out2), "--chunk", "2/2"])
        assert mock_lndb.call_count == 2

    assert not list(out1.glob("pair_tmp_*"))
    assert not list(out2.glob("pair_tmp_*"))
    assert sorted(p.name for p in out1.glob("*.a3m")) == ["A_A.a3m"]
    assert sorted(p.name for p in out2.glob("*.a3m")) == ["A_B.a3m", "A_B_C.a3m"]

    aa_lines = (out1 / "A_A.a3m").read_text().splitlines()
    assert aa_lines[0] == "#4\t2"
    assert ">pair_0" in aa_lines

    ab_lines = (out2 / "A_B.a3m").read_text().splitlines()
    assert ab_lines[0] == "#4,6\t1,1"
    assert ab_lines[1] == ">101\t102"
    assert ab_lines.count(">102") == 2
    assert ab_lines.count(">101") == 2


def test_pair_main_cleans_up_tempdir_on_error(tmp_path):
    store = tmp_path / "store"
    _make_store(store, ["AAAA", "CCCC"])
    query = tmp_path / "q.fasta"
    query.write_text(">AB\nAAAA:CCCC\n")
    out = tmp_path / "out"

    with mock.patch.object(pair, "run_mmseqs"), mock.patch.object(
        pair, "mmseqs_search_pair", side_effect=RuntimeError("boom")
    ):
        with pytest.raises(RuntimeError, match="boom"):
            pair.main([str(query), str(store), str(tmp_path), str(out)])

    assert not list(out.glob("pair_tmp_*"))


def test_pair_main_unpaired_only_and_validation(tmp_path):
    store = tmp_path / "store"
    _make_store(store, ["AAAA", "CCCC"])
    query = tmp_path / "q.fasta"
    query.write_text(">AB\nAAAA:CCCC\n")
    out = tmp_path / "out"

    with mock.patch.object(pair, "run_mmseqs") as mock_rm, mock.patch.object(
        pair, "mmseqs_search_pair"
    ) as mock_sp:
        pair.main([str(query), str(store), str(tmp_path), str(out), "--pair-mode", "unpaired"])
        mock_rm.assert_not_called()
        mock_sp.assert_not_called()
    assert (out / "AB.a3m").exists()

    # base == store refused
    with pytest.raises(SystemExit):
        pair.main([str(query), str(store), str(tmp_path), str(store)])

    # missing pairing DBs in store
    unpaired_store = tmp_path / "store_unpaired"
    _make_store(unpaired_store, ["AAAA", "CCCC"], with_paired=False)
    with pytest.raises(SystemExit):
        pair.main([str(query), str(unpaired_store), str(tmp_path), str(tmp_path / "out_mp")])

    # missing unpaired a3m in store
    paired_store = tmp_path / "store_paired"
    _make_store(paired_store, ["AAAA", "CCCC"], with_unpaired=False)
    with pytest.raises(SystemExit):
        pair.main([str(query), str(paired_store), str(tmp_path), str(tmp_path / "out_mu")])

    # duplicate safe_filename refused
    dup_q = tmp_path / "dup_name.fasta"
    dup_q.write_text(">a/b\nAAAA:CCCC\n>a:b\nCCCC:AAAA\n")
    with pytest.raises(ValueError, match="duplicate complex output name"):
        pair.main([str(dup_q), str(store), str(tmp_path), str(tmp_path / "out_dup")])

    # missing sequence in store
    missing_q = tmp_path / "missing.fasta"
    missing_q.write_text(">AX\nAAAA:ZZZZ\n")
    with pytest.raises(ValueError, match="not found in"):
        pair.main([str(missing_q), str(store), str(tmp_path), str(tmp_path / "out2")])

    # --pair-mode paired on monomer-only input
    mono_q = tmp_path / "mono.fasta"
    mono_q.write_text(">A\nAAAA\n")
    with pytest.raises(SystemExit):
        pair.main([str(mono_q), str(store), str(tmp_path), str(tmp_path / "out3"), "--pair-mode", "paired"])

    # invalid --chunk
    with pytest.raises(SystemExit):
        pair.main([str(query), str(store), str(tmp_path), str(tmp_path / "out4"), "--chunk", "0/2"])


# --- colabfold_search: --build-store, automatic deduplication, single UniRef30 search ---

def test_search_build_store_json_resume_and_conflict(tmp_path):
    fa = tmp_path / "proteins.fasta"
    fa.write_text(">A\nAAAA\n>B\nCCCC\n>C\nDDDD\n")
    manifest = tmp_path / "screen.json"
    complexes.main(["all-vs-all", str(fa), "-o", str(manifest)])

    dbbase = tmp_path / "db"
    dbbase.mkdir()
    store = tmp_path / "store"

    with mock.patch.object(search, "run_mmseqs") as mock_rm, mock.patch.object(
        search, "mmseqs_search_monomer"
    ) as mock_mono, mock.patch.object(search, "mmseqs_search_pair") as mock_pair:
        search.main([str(manifest), str(dbbase), str(store), "--build-store"])

    assert (store / "query.fas").read_text() == ">101\nAAAA\n>101\nCCCC\n>101\nDDDD\n"
    assert (store / "qdb.lookup").read_text() == "0\tchain0\t0\n1\tchain1\t1\n2\tchain2\t2\n"
    mock_rm.assert_called_once()
    mock_mono.assert_called_once()
    assert mock_mono.call_args.kwargs["keep_search"] is True
    assert mock_mono.call_args.kwargs["unpack"] is False
    mock_pair.assert_called_once()
    assert mock_pair.call_args.kwargs["pair"] is False
    assert mock_pair.call_args.kwargs["reuse_search"] is True

    # Populate completed store artifacts -> re-running same input skips searches cleanly
    _make_store(store, ["AAAA", "CCCC", "DDDD"])
    with mock.patch.object(search, "run_mmseqs") as mock_rm2, mock.patch.object(
        search, "mmseqs_search_monomer"
    ) as mock_mono2, mock.patch.object(search, "mmseqs_search_pair") as mock_pair2:
        search.main([str(manifest), str(dbbase), str(store), "--build-store"])
    mock_rm2.assert_not_called()
    mock_mono2.assert_not_called()
    mock_pair2.assert_not_called()

    # Different input into existing store is refused
    other = tmp_path / "other.fasta"
    other.write_text(">X\nEEEE\n")
    with pytest.raises(SystemExit):
        search.main([str(other), str(dbbase), str(store), "--build-store"])


def test_search_normal_deduplicates_chains_and_avoids_numeric_job_collision(tmp_path):
    query = tmp_path / "pairs.fasta"
    query.write_text(">0\nAAAA:CCCC\n>1\nCCCC:DDDD\n>2\nAAAA:AAAA\n")
    dbbase = tmp_path / "db"
    dbbase.mkdir()
    out = tmp_path / "msas"

    def fake_createdb(mmseqs_bin, params):
        if params[0] == "createdb":
            qfas, qdb = Path(params[1]), Path(params[2])
            seqs = _read_query_fas(qfas)
            _write_fake_db(qdb, {i: f"{s}\n\x00".encode() for i, s in enumerate(seqs)})
            (qdb.parent / "qdb_h.dbtype").write_bytes(b"\x0c\x00\x00\x00")

    def fake_monomer(*, base, keep_search, use_templates, **kwargs):
        assert keep_search is True
        seqs = _read_query_fas(base / "query.fas")
        assert seqs == ["AAAA", "CCCC", "DDDD"]
        for i, seq in enumerate(seqs):
            (base / f"{i}.a3m").write_text(f">101\n{seq}\n>hit_{i}\n{seq}\n")
            if use_templates:
                (base / f"{i}.m8").write_text("101\t1abc_A\t0.9\t4\t0\t0\t1\t4\t1\t4\t1e-5\t50\t4M\n")

    def fake_pair(*, base, search=True, pair=True, reuse_search=False, pair_env=False, **kwargs):
        if search and not pair:
            assert reuse_search is (not pair_env)
            seqs = _read_query_fas(base / "query.fas")
            entries = {i: f"{s}\n\x00".encode() for i, s in enumerate(seqs)}
            _write_fake_db(base / "res_exp_realign", entries)
            _write_fake_db(base / "prof_res", entries)
        else:
            _fake_search_pair(base=base, search=search, pair_env=pair_env, **kwargs)

    with mock.patch.object(search, "run_mmseqs", side_effect=fake_createdb), mock.patch.object(
        pair, "run_mmseqs"
    ), mock.patch.object(search, "mmseqs_search_monomer", side_effect=fake_monomer), mock.patch.object(
        search, "mmseqs_search_pair", side_effect=fake_pair
    ), mock.patch.object(pair, "mmseqs_search_pair", side_effect=fake_pair):
        search.main([str(query), str(dbbase), str(out), "--use-templates", "1", "--db2", "pdb100"])

    assert sorted(p.name for p in out.glob("*.a3m")) == ["0.a3m", "1.a3m", "2.a3m"]
    assert not (out / "query.fas").exists()
    assert not list(out.glob("pair_tmp_*"))

    lines0 = (out / "0.a3m").read_text().splitlines()
    assert lines0[0] == "#4,4\t1,1"
    assert ">102" in lines0
    m8_0 = (out / "0_pdb100.m8").read_text().splitlines()
    assert m8_0[0].startswith("101\t") and m8_0[1].startswith("102\t")


def test_mmseqs_search_pair_reuses_uniref_search_and_isolates_spire(tmp_path):
    dbbase = tmp_path / "db"
    dbbase.mkdir()
    (dbbase / "uniref30_2302_db.dbtype").write_bytes(b"\x00\x00\x00\x00")
    (dbbase / "spire_ctg10_2401_db.dbtype").write_bytes(b"\x00\x00\x00\x00")
    base = tmp_path / "base"
    base.mkdir()
    (base / "res.dbtype").write_bytes(b"\x00\x00\x00\x00")
    (base / "prof_res.dbtype").write_bytes(b"\x00\x00\x00\x00")

    calls = []
    with mock.patch.object(search, "run_mmseqs", side_effect=lambda _, p: calls.append(p)):
        search.mmseqs_search_pair(
            dbbase=dbbase, base=base, pair_env=False, search=True, pair=False, reuse_search=True
        )
    assert [c[0] for c in calls] == ["expandaln", "align", "rmdb", "rmdb"]

    # pair_env=True never reuses UniRef's res/prof_res
    calls.clear()
    with mock.patch.object(search, "run_mmseqs", side_effect=lambda _, p: calls.append(p)):
        search.mmseqs_search_pair(
            dbbase=dbbase, base=base, pair_env=True, search=True, pair=False, reuse_search=True
        )
    assert [c[0] for c in calls[:3]] == ["search", "mvdb", "lndb"]

    # search=False cleans up pairing intermediates without touching symlinked inputs
    calls.clear()
    with mock.patch.object(search, "run_mmseqs", side_effect=lambda _, p: calls.append(p)):
        search.mmseqs_search_pair(
            dbbase=dbbase, base=base, pair_env=False, search=False, pair=True
        )
    rmdb_targets = [Path(c[1]).name for c in calls if c[0] == "rmdb"]
    assert set(rmdb_targets) == {"pair.a3m", "res_exp_realign_pair", "res_exp_realign_pair_bt", "res_final"}


@pytest.mark.parametrize(
    "extra_flags",
    [
        ["--build-store", "--use-templates", "1"],
        ["--build-store", "--use-env-pairing", "1"],
        ["--build-store", "--af3-json"],
        ["--pair-mode", "paired", "--use-templates", "1"],
    ],
)
def test_search_rejects_incompatible_flags(tmp_path, extra_flags):
    query = tmp_path / "pairs.fasta"
    query.write_text(">AB\nAAAA:CCCC\n")
    with pytest.raises(SystemExit):
        search.main([str(query), str(tmp_path), str(tmp_path / "out")] + extra_flags)


def test_search_build_store_ignores_unpack_zero(tmp_path):
    query = tmp_path / "pairs.fasta"
    query.write_text(">AB\nAAAA:CCCC\n")
    with mock.patch.object(search, "run_mmseqs"), mock.patch.object(
        search, "mmseqs_search_monomer"
    ) as mock_mono, mock.patch.object(search, "mmseqs_search_pair"):
        search.main([str(query), str(tmp_path), str(tmp_path / "store"), "--build-store", "--unpack", "0"])
    assert mock_mono.call_args.kwargs["unpack"] is False


def test_search_rejects_paired_mode_on_mixed_monomer_complex(tmp_path):
    mixed = tmp_path / "mixed.fasta"
    mixed.write_text(">mono\nAAAA\n>dimer\nCCCC:DDDD\n")
    with pytest.raises(SystemExit):
        search.main([str(mixed), str(tmp_path), str(tmp_path / "out"), "--pair-mode", "paired"])
