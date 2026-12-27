import csv
import json
from pathlib import Path
import sys

import pytest

from biokit.biokit import Biokit


pytestmark = pytest.mark.integration
DATA = Path(__file__).resolve().parents[3] / "docs" / "data"
COMMANDS = {
    "codon_matrix": [],
    "codon_profile": ["--groups", DATA / "codon-groups.tsv"],
    "codon_contrast": ["--groups", DATA / "codon-groups.tsv", "--left", "first", "--right", "second"],
    "codon_usage_distance": [],
    "ortholog_codon_usage": ["--orthogroups", DATA / "codon-orthogroups.tsv"],
    "codon_report": [],
    "codon_entropy": [],
    "codon_correspondence": [],
    "enc_prime": ["--backgrounds", DATA / "codon-backgrounds.tsv"],
}


@pytest.mark.parametrize("name", COMMANDS)
def test_help_and_structured_output(name, cli, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["biokit", name, "--help"])
    with pytest.raises(SystemExit) as result:
        Biokit()
    assert result.value.code == 0
    help_text = capsys.readouterr().out
    assert "--manifest" in help_text and "--format" in help_text and f"bk_{name}" in help_text
    args = (name, "--manifest", DATA / "codon-samples.tsv", *COMMANDS[name])
    obj = json.loads(cli(*args, "--format", "json"))
    tsv = list(csv.DictReader(cli(*args).splitlines(), delimiter="\t"))
    assert tsv == [{k: str(x) if x is not None else "NA" for k, x in r.items()} for r in obj]
    # The repository does not require PyYAML. Full parse checks run with the
    # optional package in the release validation environment.
    assert cli(*args, "-f", "yaml").count("\n- ") == len(obj) - 1


def test_whitespace_in_sequence_and_special_labels(tmp_path, cli):
    path = tmp_path / "samples.tsv"
    path.write_text("fasta\tsample_id\tgenetic_code\ns.fa\tyes\t1\n")
    fasta = tmp_path / "s.fa"
    fasta.write_text(">0001 label\nA\tTG TAA\n")
    args = ("codon_report", "--manifest", path, "--per-gene")
    row, = json.loads(cli(*args, "-f", "json"))
    assert row["gene_id"] == "0001" and row["sample_id"] == "yes"
    assert row["first_triplet"] == "AUG" and row["complete_cds"] == 1
    assert len(cli(*args).splitlines()[1].split("\t")) == len(row)
    fasta.write_text(">z\nAAA\x00AU\n")
    cli(*args, error="non-printable character")
    fasta.write_text(">z\x00x\nAAACCC\n")
    cli(*args, error="non-printable FASTA identifier")
    path.write_text("fasta\tsample_id\tgenetic_code\ns.fa\tbad\x00name\t1\n")
    cli(*args, error="non-printable character")


def test_explicit_reference_order_is_keyed(tmp_path, cli):
    path = tmp_path / "input.fa"
    path.write_text(">z\nAAA\n>a\nAAG\n")
    args = ("grscu", path, "--reference", path)
    original = cli(*args)
    path.write_text(">a\nAAG\n>z\nAAA\n")
    assert original == cli(*args)
    assert original.splitlines()[1].startswith("a\t")
