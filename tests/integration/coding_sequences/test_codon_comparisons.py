"""Checks by hand and with an independent entropy identity."""

import json
from math import log2, sqrt

import pytest


pytestmark = pytest.mark.integration
DISTANCE = "codon_usage_distance"
CONTRAST = "codon_contrast"
ORTHO = "ortholog_codon_usage"
HEADER = "sample_id\tfasta\tgenetic_code\n"


def examples(tmp_path, a, b, code="1"):
    path = tmp_path / "samples.tsv"
    path.write_text(HEADER + f"z\tb.fa\t{code}\na\ta.fa\t{code}\n")
    (tmp_path / "a.fa").write_text(a)
    (tmp_path / "b.fa").write_text(b)
    return path


def table(cli, command, manifest, *args):
    return json.loads(cli(command, "--manifest", manifest, "-f", "json", *args))


@pytest.mark.parametrize("a,b,expected", [
    ("AAA", "AAG", 1.0), ("AAA", "AAAAAA", 0.0), ("AAA", "AAC", None),
    ("AUGUGG", "AUGUGG", None), ("UAA", "UGA", None),
    ("AAANNN", "AAAA", None), ("AAGNNN", "AAA", 1.0),
])
def test_support_cases(tmp_path, cli, a, b, expected):
    manifest = examples(tmp_path, f">one\n{a}\n", f">two\n{b}\n")
    row, = table(cli, DISTANCE, manifest)
    assert [row["sample_a"], row["sample_b"]] == ["a", "z"]
    assert row["families_possible"] == 18
    assert row["distance"] == expected
    assert row["families_used"] == int(expected is not None)
    assert row["status"] == ("ok" if expected is not None else "no_shared_support")


def test_weights_symmetric_and_threshold(tmp_path, cli):
    # Disjoint Lys fractions with harmonic mean count 3, identical Phe with count 1.
    a = ">a\nAAAAAAUUUUGGAACUAA\n"
    b = ">b\n" + "AAG" * 6 + "UUU\n"
    for left, right in ((a, b), (b, a)):
        manifest = examples(tmp_path, left, right)
        equal, = table(cli, DISTANCE, manifest)
        weighted, = table(cli, DISTANCE, manifest, "--weight", "coverage")
        assert sorted((equal["synonymous_a"], equal["synonymous_b"])) == [4, 7]
        assert sorted((equal["used_a"], equal["used_b"])) == [3, 7]
        assert equal["distance"] == pytest.approx(sqrt(0.5))
        assert weighted["distance"] == pytest.approx(sqrt(0.75))
        row, = table(cli, DISTANCE, manifest, "--min-family", 2)
        assert row["families_used"] == 1 and row["distance"] == 1
        row, = table(cli, DISTANCE, manifest, "--min-family", 3)
        assert row["distance"] is None and row["used_b"] == 0


def test_partial_overlap_alternative_code(tmp_path, cli):
    manifest = examples(tmp_path, ">one\nUGGUGA\n", ">two\nUGG\n", "2")
    row, = table(cli, DISTANCE, manifest)
    # In code 2 Trp has two codons. H(3/4, 1/4) - (H(1/2,1/2) + H(1,0))/2.
    expected = sqrt(-0.75 * log2(0.75) - 0.25 * log2(0.25) - 0.5)
    assert row["distance"] == pytest.approx(expected)
    assert row["code_a"] == "2" and row["used_a"] == 2


def test_contrast(tmp_path, cli):
    m = examples(tmp_path, ">x\nAAAAAA\n>y\nAAG\n>z\nAAG\n>other\nAAA\n>partial\nAAAU\n",
                 ">x\nAAA\n>y\nAAG\n>z\nAAG\n")
    p = tmp_path / "groups.tsv"
    p.write_text("group\tsample_id\tgene_id\nL\ta\ty\nL\ta\tx\nR\ta\tz\nL\tz\ty\nR\ta\tpartial\n")
    options = ("--groups", p, "--left", "L", "--right", "R")
    result = table(cli, CONTRAST, m, *options)
    assert len(result) == 2 * 59
    a, z = [r for r in result if r["codon"] == "AAA"]
    assert (a["count_left"], a["count_right"], a["family_left"], a["family_right"]) == (2, 0, 3, 1)
    assert (a["genes_left"], a["genes_right"], a["other_genes"]) == (2, 2, 1)
    assert (a["genes_with_family_left"], a["genes_with_family_right"]) == (2, 1)
    assert a["difference"] == pytest.approx(2 / 3)
    assert z["difference"] is None and z["status"] == "missing_group"
    assert z["fraction_right"] is None and z["fraction_left"] == 0
    k = [r["difference"] for r in result if r["status"] == "ok"]
    assert len(k) == 2 and sum(k) == 0
    assert all(r["difference"] is None for r in table(cli, CONTRAST, m, *options, "--min-family", 2))
    cli(CONTRAST, "--manifest", m, *options[:4], "--right", "L", error="must differ")
    cli(CONTRAST, "--manifest", m, *options[:4], "--right", "X", error="unknown group")


def test_orthologs_with_paralogs_and_missing(tmp_path, cli):
    m = examples(tmp_path, ">x\nAAA\n>y\nAAG\n>b\nAAAA\n>o\nAAA\n", ">q\nAAA\n>r\nAAG\n>s\nUGG\n")
    t = tmp_path / "groups.tsv"
    header = "sample_id\tgene_id\torthogroup\n"
    rows = ["a\tx\tone", "z\tq\tone", "a\ty\tone", "z\tr\ttwo", "a\tb\ttwo", "z\ts\tthree"]
    t.write_text(header + "\n".join(rows) + "\n")
    args = ("--orthogroups", t)
    result = table(cli, ORTHO, m, *args)
    assert [r["orthogroup"] for r in result] == ["one", "three", "two"]
    assert [r["status"] for r in result] == ["multiple_copies", "missing_member", "no_usable_member"]
    assert [r["copies_a"] for r in result] == [2, 0, 1]
    assert [r["usable_a"] for r in result] == [2, 0, 0]
    assert [r["gene_a"] for r in result] == [None, None, "b"]
    assert all(r["distance"] is None and r["families_used"] == 0 for r in result)
    t.write_text(header + "\n".join(reversed(rows)) + "\n")
    assert table(cli, ORTHO, m, *args) == result
    pooled = table(cli, ORTHO, m, *args, "--paralogs", "pool")
    assert pooled[0]["status"] == "ok"
    assert pooled[0]["distance"] == pytest.approx(0.55792305)
    assert pooled[0]["gene_b"] == "q" and pooled[0]["used_a"] == 2
    t.write_text(header + "\n".join(rows + ["a\tmissing\tone"]) + "\n")
    cli(ORTHO, "--manifest", m, *args, error="unknown gene_id")


@pytest.mark.parametrize("cmd", [DISTANCE, ORTHO])
def test_pair_input_requirements(tmp_path, cli, cmd):
    m = examples(tmp_path, ">a\nAAA\n", ">b\nAAG\n")
    m.write_text(HEADER + "a\ta.fa\t1\n")
    options = (cmd, "--manifest", m)
    if cmd == ORTHO:
        options += ("--orthogroups", tmp_path / "unused")
    cli(*options, error="requires at least two samples")
    cli(*options, "--min-family", 0, error="must be positive")
    cli(*options, "--weight", "bad", error="invalid choice")


def test_all_unordered_pairs(tmp_path, cli):
    m = examples(tmp_path, ">a\nAAA\n", ">b\nAAG\n")
    m.write_text(m.read_text() + "c\ta.fa\t11\n")
    data = table(cli, DISTANCE, m)
    assert [(r["sample_a"], r["sample_b"], r["distance"]) for r in data] == [
        ("a", "c", 0.0), ("a", "z", 1.0), ("c", "z", 1.0),
    ]
