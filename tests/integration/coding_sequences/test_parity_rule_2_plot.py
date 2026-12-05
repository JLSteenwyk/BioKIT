import json
import os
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
class TestParityRule2Plot(object):
    def test_summary(self, capsys):
        out = _run(capsys, "parity_rule_2_plot", SAMPLE)
        assert out.strip().split("\n") == [
            "0.3728\tmean_AT_bias",
            "0.425\tmean_GC_bias",
            "3\tn",
        ]

    @pytest.mark.parametrize("alias", ["pr2", "pr2_plot"])
    def test_aliases_verbose(self, capsys, alias):
        out = _run(capsys, alias, SAMPLE, "-v")
        assert "id\tAT_bias\tGC_bias\tfour_fold_sites" in out
        assert "lcl|NC_001133.9_cds_NP_009333.1_3\t0.3775\t0.4921\t214" in out

    def test_json(self, capsys):
        data = json.loads(_run(capsys, "pr2", SAMPLE, "-v", "-f", "json"))
        assert data["summary"]["n"] == 3
        assert len(data["per_gene"]) == 3

    def test_plot(self, capsys, tmp_path):
        out_path = str(tmp_path / "pr2.png")
        _run(capsys, "pr2", SAMPLE, "--plot", "-o", out_path)
        assert os.path.getsize(out_path) > 0
