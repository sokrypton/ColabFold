import pytest

from colabfold.batch import get_queries, convert_pdb_to_mmcif, validate_and_fix_mmcif
from colabfold.input import parse_fasta


def test_get_queries_fasta_dir(pytestconfig, caplog):
    dir_path = pytestconfig.rootpath.joinpath("test-data/batch/input")
    queries, is_complex = get_queries(dir_path)
    assert queries == [("5AWL_1", "YYDPETGTWY", None, None), ("6A5J", "IKKILSKIKKLLK", None, None)]
    assert not is_complex
    assert caplog.messages == [f"{dir_path}/empty.fasta is empty"]


def test_parse_fasta_leading_semicolon_comments():
    fasta = (
        ";~schema: https://w3id.org/fair-bioheaders/v0.3.1\n"
        ";~taxon: Escherichia coli (NCBITaxon:562)\n"
        ">5AWL_1\nYYDPETGTWY\n>6A5J\nIKKILSKIKKLLK\n"
    )
    assert parse_fasta(fasta) == (["YYDPETGTWY", "IKKILSKIKKLLK"], ["5AWL_1", "6A5J"])
    # A ';' line after the first header is still read as sequence, as before.
    assert parse_fasta(">a\nAAA\n;BB\n") == (["AAA;BB"], ["a"])


def test_get_queries_fasta_leading_semicolon_comments(tmp_path, caplog):
    header = (
        ";~schema: https://w3id.org/fair-bioheaders/v0.3.1\n"
        ";~taxon: Escherichia coli (NCBITaxon:562)\n"
    )
    fasta_file = tmp_path.joinpath("queries.fasta")
    fasta_file.write_text(header + ">5AWL_1\nYYDPETGTWY\n>6A5J\nIKKILSKIKKLLK\n")
    queries, is_complex = get_queries(fasta_file)
    assert queries == [
        ("5AWL_1", "YYDPETGTWY", None, None),
        ("6A5J", "IKKILSKIKKLLK", None, None),
    ]
    assert not is_complex

    input_dir = tmp_path.joinpath("input")
    input_dir.mkdir()
    input_dir.joinpath("5AWL_1.fasta").write_text(header + ">5AWL_1\nYYDPETGTWY\n")
    queries, is_complex = get_queries(input_dir)
    assert queries == [("5AWL_1", "YYDPETGTWY", None, None)]
    assert not is_complex
    assert caplog.messages == []


def test_get_queries_empty_a3m(pytestconfig, caplog):
    with pytest.raises(ValueError, match="a3m/empty.a3m is empty"):
        get_queries(pytestconfig.rootpath.joinpath("test-data/a3m/empty.a3m"))
    assert caplog.messages == []


def test_get_queries_csv(pytestconfig, caplog, tmp_path):
    queries, is_complex = get_queries(
        pytestconfig.rootpath.joinpath("test-data/complex/input.csv")
    )

    assert queries == [
        ("5AWL_1", "YYDPETGTWY", None, None),
        (
            "3G5O_A_3G5O_B",
            [
                "MRILPISTIKGKLNEFVDAVSSTQDQITITKNGAPAAVLVGADEWESLQETLYWLAQPGIRESIAEADADIASGRTYGEDEIRAEFGVPRRPH",
                "MPYTVRFTTTARRDLHKLPPRILAAVVEFAFGDLSREPLRVGKPLRRELAGTFSARRGTYRLLYRIDDEHTTVVILRVDHRADIYRR",
            ],
            None,
            None,
        ),
    ]
    assert is_complex
    assert caplog.messages == []


def test_get_queries_fasta_repeated_colons(tmp_path, caplog):
    # Repeated ':' separators add no chains; they used to become empty queries (#734).
    fasta_file = tmp_path.joinpath("complex.fasta")
    fasta_file.write_text(">GET1GET3\nYYDPETGTWY" + ":" * 18 + "IKKILSKIKKLLK\n")
    queries, is_complex = get_queries(fasta_file)
    assert queries == [("GET1GET3", ["YYDPETGTWY", "IKKILSKIKKLLK"], None, None)]
    assert is_complex
    assert caplog.messages == []


def test_get_queries_csv_repeated_colons(tmp_path, caplog):
    # The csv path splits on ':' as well, including leading and trailing ones.
    csv_file = tmp_path.joinpath("input.csv")
    csv_file.write_text("id,sequence\nGET1GET3,:YYDPETGTWY::::IKKILSKIKKLLK:\n")
    queries, is_complex = get_queries(csv_file)
    assert queries == [("GET1GET3", ["YYDPETGTWY", "IKKILSKIKKLLK"], None, None)]
    assert is_complex
    assert caplog.messages == []


def test_a3m_input(pytestconfig, caplog, tmp_path):
    queries, is_complex = get_queries(pytestconfig.rootpath.joinpath("test-data/a3m"))

    assert queries == [
        ("5AWL1", "YYDPETGTWY", [">101\nYYDPETGTWY"], None),
        ("6A5J", "IKKILSKIKKLLK", [">101\nIKKILSKIKKLLK\n>101\nIKKILSKIKKLLK"], None),
    ]
    assert not is_complex

    queries, is_complex = get_queries(
        pytestconfig.rootpath.joinpath("test-data/a3m/6A5J.a3m")
    )

    assert queries == [
        ("6A5J", "IKKILSKIKKLLK", [">101\nIKKILSKIKKLLK\n>101\nIKKILSKIKKLLK"], None)
    ]
    assert not is_complex

    assert caplog.messages == [
        f"{pytestconfig.rootpath}/test-data/a3m/empty.a3m is empty"
    ]


def test_convert_pdb_to_mmcif(pytestconfig, tmp_path):
    base_name = "ERR550519_2213899_unrelaxed_model_1"
    tmp_path.joinpath(f"{base_name}.pdb").write_text(
        pytestconfig.rootpath.joinpath(f"test-data/{base_name}.pdb").read_text()
    )

    convert_pdb_to_mmcif(tmp_path.joinpath(f"{base_name}.pdb"))

    actual = tmp_path.joinpath(f"{base_name}.cif").read_text()
    expected = pytestconfig.rootpath.joinpath(f"test-data/{base_name}.cif").read_text()
    assert actual == expected


def test_validate_and_fix_mmcif(pytestconfig, tmp_path):
    base_name = "ERR550519_2213899_unrelaxed_model_1"
    tmp_path.joinpath(f"{base_name}.cif").write_text(
        pytestconfig.rootpath.joinpath(f"test-data/{base_name}.cif").read_text()
    )

    validate_and_fix_mmcif(tmp_path.joinpath(f"{base_name}.cif"))

    actual = tmp_path.joinpath(f"{base_name}.cif").read_text()
    expected = pytestconfig.rootpath.joinpath(f"test-data/{base_name}.cif").read_text()
    assert actual == expected


def test_validate_and_fix_mmcif_add_revision_date(pytestconfig, tmp_path):
    base_name = "ERR550519_2213899_unrelaxed_model_1"
    cif = pytestconfig.rootpath.joinpath(f"test-data/{base_name}.cif").read_text()
    cif_without_revision_date = "\n".join(cif.split("\n")[:-9]) + "\n"

    tmp_path.joinpath(f"{base_name}.cif").write_text(cif_without_revision_date)

    validate_and_fix_mmcif(tmp_path.joinpath(f"{base_name}.cif"))

    actual = tmp_path.joinpath(f"{base_name}.cif").read_text()
    expected = pytestconfig.rootpath.joinpath(f"test-data/{base_name}.cif").read_text()
    assert actual == expected


def test_validate_and_fix_mmcif_missing_poly_seq(pytestconfig, tmp_path):
    base_name = "ERR550519_2213899_unrelaxed_model_1"
    cif_lines = (
        pytestconfig.rootpath.joinpath(f"test-data/{base_name}.cif")
        .read_text()
        .split("\n")
    )
    del cif_lines[2:138]
    cif_without_poly_seq = "\n".join(cif_lines) + "\n"

    cif_file = tmp_path.joinpath(f"{base_name}.cif")
    cif_file.write_text(cif_without_poly_seq)

    with pytest.raises(ValueError) as e:
        validate_and_fix_mmcif(cif_file)
        assert (
            e.message
            == f"mmCIF file {cif_file} is missing required field _entity_poly_seq.mon_id."
        )


def test_convert_pdb_to_mmcif_parse_with_alphafold(pytestconfig, tmp_path):
    base_name = "ERR550519_2213899_unrelaxed_model_1"
    tmp_path.joinpath(f"{base_name}.pdb").write_text(
        pytestconfig.rootpath.joinpath(f"test-data/{base_name}.pdb").read_text()
    )

    convert_pdb_to_mmcif(tmp_path.joinpath(f"{base_name}.pdb"))

    from alphafold.data.templates import mmcif_parsing

    parsing_result = mmcif_parsing.parse(
        file_id=base_name,
        mmcif_string=tmp_path.joinpath(f"{base_name}.cif").read_text(),
        catch_all_errors=False,
    )

    assert len(parsing_result.errors) == 0
