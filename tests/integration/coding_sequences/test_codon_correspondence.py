import json
from pathlib import Path

import numpy as np
import pytest


pytestmark = pytest.mark.integration
COMMAND = ("codon_correspondence", "--manifest")
DOC = Path(__file__).resolve().parents[3] / "docs" / "data" / "codon-samples.tsv"


def example(tmp_path, contents):
    path = tmp_path / "m.tsv"
    lines = ["sample_id\tfasta\tgenetic_code"]
    for i, seq in enumerate(contents):
        (tmp_path / f"s{i}.fa").write_text(f">gene\n{seq}\n")
        lines.append(f"s{i}\ts{i}.fa\t1")
    path.write_text("\n".join(lines) + "\n")
    return path


def test_exact_two_by_two(tmp_path, cli):
    path = example(tmp_path, ["AAAUAG", "AAGUAA"])
    data = json.loads(cli(*COMMAND, path, "-f", "json"))
    assert [r["id"] for r in data] == ["s0", "s1", "AAA", "AAG"]
    for i, r in enumerate(data):
        assert r["axis"] == 1 and r["active_codons"] == 2
        assert r["total_inertia"] == pytest.approx(1)
        assert r["ordinary_inertia"] == pytest.approx(1)
        assert r["mass"] == pytest.approx(0.5)
        assert r["contribution"] == pytest.approx(0.5)
        assert r["coordinate"] == pytest.approx((-1) ** i)


def test_aa_composition_alone(tmp_path, cli):
    path = example(tmp_path, ["AAAAAGAAC", "AAAAAGAACAAC"])
    cli(*COMMAND, path, error="no variation for within")
    data = json.loads(cli(*COMMAND, path, "--analysis", "ordinary", "-f", "json"))
    # Pearson chi-square / grand total for [[2,1],[2,2]].
    assert data[0]["ordinary_inertia"] == pytest.approx(1 / 36)
    assert data[0]["inertia_fraction"] == pytest.approx(1)


def test_partial_contribution_and_stable_keys(tmp_path, cli):
    data = json.loads(cli(*COMMAND, DOC, "-f", "json"))
    assert [r["id"] for r in data] == ["A", "B", "AAA", "AAC", "AAG", "UUC", "UUU"]
    assert data[0]["ordinary_inertia"] == pytest.approx(0.25)
    assert data[0]["total_inertia"] == pytest.approx(0.09)
    assert data[3]["amino_acid"] == "N" and data[3]["contribution"] == pytest.approx(0)
    assert data[3]["genetic_code"] is None and data[0]["genetic_code"] == "1"
    path = example(tmp_path, ["UGG", "UGG"])
    cli(*COMMAND, path, "--analysis", "ordinary", error="no variation")
    path = example(tmp_path, ["UGG", "UAA"])
    cli(*COMMAND, path, error="s1: no recognized sense")
    cli(*COMMAND, path, "--axes", "0", error="must be positive")
    path = example(tmp_path, ["AAA"])
    cli(*COMMAND, path, error="requires at least two samples")


def test_axes_and_sorting(tmp_path, cli):
    path = example(tmp_path, ["AAAAAACUUCUG", "AAGCUG", "AAACUU"])
    data = cli(*COMMAND, path, "--axes", 5, "-f", "json")
    lines = path.read_text().splitlines()
    path.write_text("\n".join([lines[0], *reversed(lines[1:])]) + "\n")
    assert cli(*COMMAND, path, "--axes", 5, "-f", "json") == data
    rows = json.loads(data)
    assert sorted({r["axis"] for r in rows}) == [1, 2]
    assert len(json.loads(cli(*COMMAND, path, "--axes", 1, "-f", "json"))) == len(rows) // 2
    for k in [1, 2]:
        for kind in ["sample", "codon"]:
            group = [r for r in rows if r["axis"] == k and r["kind"] == kind]
            assert sum(r["mass"] for r in group) == pytest.approx(1)
            assert sum(r["contribution"] for r in group) == pytest.approx(1)
            assert np.dot([r["mass"] for r in group], [r["coordinate"] for r in group]) == pytest.approx(0)
