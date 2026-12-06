import json
import sys
from io import StringIO

import pytest

from biokit.biokit import Biokit


pytestmark = pytest.mark.integration


def run_skew(monkeypatch, capsys, fasta, *options, command="nt_skew"):
    monkeypatch.setattr(sys, "stdin", StringIO(fasta))
    monkeypatch.setattr(sys, "argv", ["biokit", command, "-", *options])
    Biokit()
    return capsys.readouterr().out


def test_verbose_tsv_and_reverse_complement(monkeypatch, capsys):
    # Same identifier twice. The second record is the reverse complement of the first.
    fasta = ">read forward\naaATg\nCCCn-\n>read reverse\n-NGGGcATtt\n"
    result = run_skew(monkeypatch, capsys, fasta, "--verbose", command="nucleotide_skew")
    assert result.splitlines() == [
        "seq_id\tAT_skew\tGC_skew\tA\tC\tG\tT",
        "read\t0.5\t-0.5\t3\t3\t1\t1",
        "read\t-0.5\t0.5\t1\t1\t3\t3",
    ]


def test_undefined_balanced_and_extreme_skews(monkeypatch, capsys):
    fasta = ">balanced\nATGC\n>positive\nAAG\n>negative\nTC\n>GC_only\nGGCC\n>AT_only\nAT\n>masked\nNRY-?u\n>empty\n"
    result = run_skew(monkeypatch, capsys, fasta)
    assert result.splitlines() == [
        "seq_id\tAT_skew\tGC_skew", "balanced\t0.0\t0.0", "positive\t1.0\t1.0",
        "negative\t-1.0\t-1.0", "GC_only\tNA\t0.0", "AT_only\t0.0\tNA",
        "masked\tNA\tNA", "empty\tNA\tNA",
    ]


@pytest.mark.parametrize("kind,key,value", [("at", "AT_skew", None), ("gc", "GC_skew", 1 / 3)])
def test_json_type_selection(monkeypatch, capsys, kind, key, value):
    result = run_skew(monkeypatch, capsys, ">001\nggC\n", "-t", kind, "-v", "-f", "json")
    assert json.loads(result) == [{"seq_id": "001", key: value, "A": 0, "C": 1, "G": 2, "T": 0}]


def test_yaml_preserves_identifiers_and_nulls(monkeypatch, capsys):
    result = run_skew(monkeypatch, capsys, ">001\nC\n>null\nAAA\n", "--type", "gc", "--format", "yaml")
    assert result.splitlines() == ['- seq_id: "001"', "  GC_skew: -1.0", '- seq_id: "null"', "  GC_skew: null"]


def test_small_nonzero_skew_survives_yaml_output(monkeypatch, capsys):
    fasta = ">almost_balanced\n" + "A" * 100001 + "T" * 99999
    result = run_skew(monkeypatch, capsys, fasta, "-t", "at", "-f", "yaml")
    assert result.splitlines() == ["- seq_id: almost_balanced", "  AT_skew: 1.0e-05"]


@pytest.mark.parametrize("fmt,expected", [("tsv", "seq_id\tAT_skew\tGC_skew"), ("json", "[]"), ("yaml", "[]")])
def test_empty_input(monkeypatch, capsys, fmt, expected):
    assert run_skew(monkeypatch, capsys, "", "-f", fmt).strip() == expected


def test_invalid_type_rejected(monkeypatch, capsys):
    with pytest.raises(SystemExit) as error:
        run_skew(monkeypatch, capsys, ">a\nA\n", "-t", "ac")
    assert error.value.code == 2
