import json
import os

import pytest
from mock import patch
from pathlib import Path
import sys

from biokit.biokit import Biokit

here = Path(__file__)
SAMPLE = (
    f"{here.parent.parent.parent}/sample_files/"
    "GCF_000146045.2_R64_cds_from_genomic.small.fna"
)


@pytest.mark.integration
class TestEffectiveNumberOfCodons(object):
    def test_enc_basic(self, capsys):
        testargs = ["biokit", "effective_number_of_codons", SAMPLE]
        with patch.object(sys, "argv", testargs):
            Biokit()
        out = capsys.readouterr().out.strip()
        lines = out.split("\n")
        # Each line has 2 columns: gene_id and ENC
        for line in lines:
            fields = line.split("\t")
            assert len(fields) == 2
            # ENC must be a number in [20, 61]
            value = float(fields[1])
            assert 20.0 <= value <= 61.0

    def test_enc_alias(self, capsys):
        testargs = ["biokit", "enc", SAMPLE]
        with patch.object(sys, "argv", testargs):
            Biokit()
        out = capsys.readouterr().out.strip()
        assert out  # non-empty

    def test_enc_verbose(self, capsys):
        testargs = ["biokit", "enc", SAMPLE, "-v"]
        with patch.object(sys, "argv", testargs):
            Biokit()
        out = capsys.readouterr().out.strip()
        # Each line should now have 3 columns
        for line in out.split("\n"):
            assert len(line.split("\t")) == 3

    def test_enc_json(self, capsys):
        testargs = ["biokit", "enc", SAMPLE, "-f", "json"]
        with patch.object(sys, "argv", testargs):
            Biokit()
        data = json.loads(capsys.readouterr().out)
        assert len(data) > 0
        for row in data:
            assert set(row.keys()) == {"gene_id", "ENC"}

    def test_enc_matches_codonw(self, capsys):
        # Reference values from codonW's enc() (codonw-slim), rounded.
        testargs = ["biokit", "enc", SAMPLE]
        with patch.object(sys, "argv", testargs):
            Biokit()
        lines = capsys.readouterr().out.strip().split("\n")
        assert lines == [
            "lcl|NC_001133.9_cds_NP_009332.1_1\t27.8242",
            "lcl|NC_001133.9_cds_NP_878038.1_2\t59.5904",
            "lcl|NC_001133.9_cds_NP_009333.1_3\t45.5943",
        ]

    def test_enc_plot(self, tmp_path):
        out_path = str(tmp_path / "enc.png")
        testargs = [
            "biokit", "enc", SAMPLE, "--plot", "-o", out_path,
        ]
        with patch.object(sys, "argv", testargs):
            Biokit()
        assert os.path.exists(out_path)
        assert os.path.getsize(out_path) > 0


@pytest.mark.integration
class TestEffectiveNumberOfCodonsRatio(object):
    SAMPLE = f"{Path(__file__).parent.parent.parent}/sample_files/GCF_000146045.2_R64_cds_from_genomic.small.fna"

    def test_ratio_columns(self, capsys):
        with patch.object(sys, "argv", ["biokit", "enc", self.SAMPLE, "-r"]):
            Biokit()
        lines = capsys.readouterr().out.strip().split("\n")
        assert lines[0] == "lcl|NC_001133.9_cds_NP_009332.1_1\t27.8242\t0.5043\t60.5\t0.5401"

    def test_ratio_plot(self, capsys, tmp_path):
        out_path = str(tmp_path / "ratio.png")
        with patch.object(sys, "argv", ["biokit", "enc", self.SAMPLE, "--ratio-plot", out_path, "-f", "json"]):
            Biokit()
        data = json.loads(capsys.readouterr().out)
        assert set(data[0]) == {"gene_id", "ENC", "GC3s", "ENC_expected", "ENC_ratio"}
        assert os.path.getsize(out_path) > 0
