import json
import sys
from pathlib import Path

import pytest
from mock import patch

from biokit.biokit import Biokit

here = Path(__file__)
SAMPLE = f"{here.parent.parent.parent}/sample_files/GCF_000146045.2_R64_cds_from_genomic.small.fna"


def _run(capsys, *args):
    with patch.object(sys, "argv", ["biokit", *args]):
        Biokit()
    return capsys.readouterr().out


@pytest.mark.integration
class TestCodonUsage(object):
    def test_pooled_table(self, capsys):
        lines = _run(capsys, "codon_usage", SAMPLE).strip().split("\n")
        assert lines[0] == "codon\tamino_acid\tcount\tper_thousand\tfraction\trscu"
        assert len(lines) == 65
        counts = [int(line.split("\t")[2]) for line in lines[1:]]
        per_thousand = [float(line.split("\t")[3]) for line in lines[1:]]
        assert sum(per_thousand) == pytest.approx(1000, abs=0.01)
        assert sum(counts) > 0

    def test_rscu_matches_rscu_command(self, capsys):
        table = _run(capsys, "cu", SAMPLE).strip().split("\n")[1:]
        rscu = _run(capsys, "rscu", SAMPLE).strip().split("\n")
        from_table = {line.split("\t")[0]: float(line.split("\t")[5]) for line in table}
        from_rscu = {line.split("\t")[0]: float(line.split("\t")[1]) for line in rscu}
        assert from_table == from_rscu

    def test_per_gene_json(self, capsys):
        data = json.loads(_run(capsys, "codon_usage", SAMPLE, "--per-gene", "-f", "json"))
        assert len(data) == 3 * 64
        assert {row["gene_id"] for row in data} == {
            "lcl|NC_001133.9_cds_NP_009332.1_1",
            "lcl|NC_001133.9_cds_NP_878038.1_2",
            "lcl|NC_001133.9_cds_NP_009333.1_3",
        }

    def test_underscore_option_spelling(self, capsys):
        out = _run(capsys, "codon_usage", SAMPLE, "--per_gene")
        assert out.startswith("gene_id\tcodon")
