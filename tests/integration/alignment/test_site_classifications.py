import json
import sys

import pytest

from biokit.biokit import Biokit


@pytest.mark.integration
def test_all_site_counters_share_column_definitions(tmp_path, monkeypatch, capsys):
    # Constant, singleton variant, informative, all different, all missing,
    # one observed character, and a literal ambiguity symbol.
    columns = ["aaAA", "AAAg", "AACC", "ACGT", "-??-", "?t--", "NNNA"]
    fasta = tmp_path / "columns.fa"
    fasta.write_text("".join(f">{i}\n{''.join(seq)}\n" for i, seq in enumerate(zip(*columns))))

    def report(command, *options):
        monkeypatch.setattr(sys, "argv", ["biokit", command, str(fasta), "-f", "json", *options])
        Biokit()
        return json.loads(capsys.readouterr().out)

    summary = report("alignment_summary")
    for command, expected in (("constant_sites", 2), ("variable_sites", 4), ("parsimony_informative_sites", 1)):
        assert summary[command] == report(command)[command] == expected
    labels = ["constant_site", "variable_site", "parsimony_informative_site_and_variable_site",
              "variable_site", "Not_pis_vs_cs", "constant_site", "variable_site"]
    for command in ("pis", "vs", "con_sites"):
        assert report(command, "-v") == [
            {"site_index": i, "classification": label} for i, label in enumerate(labels)
        ]
