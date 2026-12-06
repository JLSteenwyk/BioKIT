import io
import json
import sys

import pytest

from biokit.biokit import Biokit


@pytest.mark.integration
def test_all_site_counters_share_column_definitions(tmp_path, monkeypatch, capsys):
    # Constant, singleton variant, informative, all different, all missing,
    # one observed character, missing N, a singleton beside N, and an IUPAC symbol.
    columns = ["aaAA", "AAAg", "AACC", "ACGT", "-??-", "?t--", "nnNA", "AaGn", "nX*?", "AARR"]
    fasta = tmp_path / "columns.fa"
    fasta.write_text("".join(f">{i}\n{''.join(seq)}\n" for i, seq in enumerate(zip(*columns))))

    def report(command, *options):
        monkeypatch.setattr(sys, "argv", ["biokit", command, str(fasta), "-f", "json", *options])
        Biokit()
        return json.loads(capsys.readouterr().out)

    summary = report("alignment_summary")
    for command, expected in (("constant_sites", 3), ("variable_sites", 5), ("parsimony_informative_sites", 2)):
        assert summary[command] == report(command)[command] == expected
    labels = ["constant_site", "variable_site", "parsimony_informative_site_and_variable_site",
              "variable_site", "Not_pis_vs_cs", "constant_site", "constant_site", "variable_site",
              "Not_pis_vs_cs", "parsimony_informative_site_and_variable_site"]
    for command in ("pis", "vs", "con_sites"):
        assert report(command, "-v") == [
            {"site_index": i, "classification": label} for i, label in enumerate(labels)
        ]


@pytest.mark.integration
@pytest.mark.parametrize(("last_sequence", "options", "expected"), [
    ("gcn", [], (3, 0, 0)),
    ("gcn", ["--sequence-type", "dna"], (3, 0, 0)),
    ("gcn", ["--sequence-type", "protein"], (2, 1, 1)),
    ("ecn", [], (1, 2, 1)),  # Protein-specific E occurs only in the final record.
])
def test_missing_n_depends_on_alignment_type(last_sequence, options, expected, monkeypatch, capsys):
    fasta = f">a\nGCA\n>b\nGCA\n>c\nGCN\n>d\n{last_sequence}\n"

    def run(command):
        monkeypatch.setattr(sys, "stdin", io.StringIO(fasta))
        monkeypatch.setattr(sys, "argv", ["biokit", command, "-", "-f", "json", *options])
        Biokit()
        return json.loads(capsys.readouterr().out)

    summary = run("aln_summary")
    assert summary["alignment_length"] == 3
    assert summary["character_frequencies"]["N"] == 2
    for command, value in zip(("constant_sites", "variable_sites", "parsimony_informative_sites"), expected):
        assert summary[command] == run(command)[command] == value
