import csv
import json
from pathlib import Path

import pytest

from biokit.biokit import codon_profile

pytestmark = pytest.mark.integration
DATA = Path(__file__).resolve().parents[3] / "docs" / "data"
MANIFEST = DATA / "codon-samples.tsv"
COMMAND = ("codon_profile", "--manifest")


def manifest(tmp_path, contents):
    path = tmp_path / "samples.tsv"
    (tmp_path / "cds.fa").write_text(contents)
    path.write_text("sample_id\tfasta\tgenetic_code\ns\tcds.fa\t1\n")
    return path


def test_profiles_use_sample_keys_and_retain_na(cli, capsys):
    args = [*COMMAND, MANIFEST, "--groups", DATA / "codon-groups.tsv", "-f", "json"]
    rows = json.loads(cli(*args))
    assert [(r["sample_id"], r["gene_id"], r["group"]) for r in rows] == [
        ("A", "g1", "first"), ("A", "g2", "second"), ("B", "g1", "first"), ("B", "g2", "second")
    ]
    assert [r["mean_grscu"] for r in rows] == [1.1111, 2.0, 1.0, 1.0]
    assert [r["reference_id"] for r in rows] == ["sample:A"] * 2 + ["sample:B"] * 2
    assert all(r["enc"] is None and r["flags"] == "insufficient_enc" for r in rows)
    codon_profile(list(map(str, args[1:])))
    assert json.loads(capsys.readouterr().out) == rows


def test_separate_denominators_and_qc(cli, tmp_path):
    path = manifest(tmp_path, ">p\nATGGCTNNNTAA\n>x\nTAGTTT\n>z\n\n>a\nNNNNNN\n>short\nATGC\n>single\nATG\n")
    rows = {r["gene_id"]: r for r in json.loads(cli(*COMMAND, path, "-f", "json"))}
    assert sorted(rows) == ["a", "p", "short", "single", "x", "z"]
    p = rows["p"]
    assert (p["gc1"], p["gc2"], p["gc3_all"], p["gc3_sense"], p["gc3s"]) == (0.25, 0.25, 0.25, 0.5, 0.0)
    assert (p["recognized_codons"], p["sense_codons"], p["synonymous_codons"]) == (3, 2, 1)
    assert (p["unknown_triplets"], p["terminal_stop"], p["internal_stops"]) == (1, 1, 0)
    assert "unknown_triplets" in p["flags"]
    assert rows["x"]["internal_stops"] == 1 and "internal_stop" in rows["x"]["flags"]
    assert "empty" in rows["z"]["flags"] and rows["z"]["gc3_all"] is None
    assert rows["single"]["gc3s"] is None and "no_synonymous_codons" in rows["single"]["flags"]
    assert rows["a"]["gc3_sense"] is None and rows["a"]["mean_grscu"] is None
    assert rows["short"]["recognized_codons"] == 0 and "incomplete_frame" in rows["short"]["flags"]


def test_fixed_reference_and_coverage(cli, tmp_path):
    path = manifest(tmp_path, ">rare\nAAG\n>both\nAAACCT\n>missing\nCCC\n>bad\nTT\n")
    ref = tmp_path / "ref.fa"
    ref.write_text(">x\nAAA\n")
    results = json.loads(cli(*COMMAND, path, "--reference", ref, "-f", "json"))
    prof = {r["gene_id"]: r for r in results}
    assert prof["rare"]["mean_grscu"] == 0
    assert prof["both"]["mean_grscu"] == 2 and prof["both"]["scored_codons"] == 1
    assert "missing_reference_family" in prof["both"]["flags"]
    assert prof["missing"]["mean_grscu"] is None
    query = tmp_path / "cds.fa"
    args = ["grscu", query, "-r", ref]
    standalone = json.loads(cli(*args, "-f", "json"))
    for r in standalone:
        p = prof[r["gene_id"]]
        assert r["mean_rscu"] == p["mean_grscu"]
        for key in ["scored_codons", "recognized_codons", "reference_id"]:
            assert r[key] == p[key]
    assert "missing\tNA\tNA\tNA\t1\t0\tfile:ref.fa" in cli(*args)
    assert "mean_rscu: null" in cli(*args, "-f", "yaml")
    assert cli("grscu", ref) == "x\t2.0\t2.0\t0.0\n"
    ref.write_text(">empty\nNNN\n")
    cli(*args, error="no recognized codons")
    cli(*COMMAND, path, "--reference", ref, error="no recognized codons")


def test_group_summary_retains_unassigned(cli, tmp_path):
    path = manifest(tmp_path, ">x\nTTT\n>y\nTTC\n>z\nNNN\n>u\nTTC\n")
    groups = tmp_path / "groups.tsv"
    groups.write_text("group\tgene_id\tsample_id\none\ty\ts\none\tz\ts\none\tx\ts\n")
    args = [*COMMAND, path, "--groups", groups, "--summary"]
    rows = json.loads(cli(*args, "-f", "json"))
    by_key = {(r["group"], r["metric"]): r for r in rows}
    r = by_key[("one", "gc3_sense")]
    assert [r[k] for k in ("n_genes", "n_valid", "q1", "median", "q3")] == [3, 2, 0.25, 0.5, 0.75]
    assert by_key[(None, "gc3_sense")]["q1"] == 1
    assert by_key[("one", "enc")]["median"] is None
    assert set(r["reference_id"] for r in rows) == {"sample:s"}
    assert "NA" in cli(*args)


@pytest.mark.parametrize(("label", "error"), [
    ("s\tx\tone\ns\tx\ttwo", "duplicate assignment"),
    ("t\tx\tone", "unknown sample_id"),
    ("s\ty\tone", "unknown gene_id"),
    ("s\tx\tNA", "missing labels"),
    ("", "no group assignments"),
])
def test_label_errors(cli, tmp_path, label, error):
    path = manifest(tmp_path, ">x\nAAA\n")
    groups = tmp_path / "groups.tsv"
    groups.write_text(f"sample_id\tgene_id\tgroup\n{label}\n")
    cli(*COMMAND, path, "--groups", groups, error=error)


@pytest.mark.slow
def test_yeast_reference_denominators_and_enc(cli, tmp_path):
    ref = DATA / "GCA_000146045.2_R64_cds_from_genomic.fna"
    path = tmp_path / "m.tsv"
    path.write_text(f"sample_id\tfasta\tgenetic_code\ny\t{ref}\t1\n")
    rows = list(csv.DictReader(cli(*COMMAND, path).splitlines(), delimiter="\t"))
    assert len(rows) == 6003
    assert sum(r["gc3_all"] != r["gc3_sense"] for r in rows) == 6002
    assert sum(r["enc"] == "NA" for r in rows) == 31
    ids = [r["gene_id"] for r in rows]
    assert len(set(ids)) == len(rows) and ids == sorted(ids)
    enc = {r["gene_id"]: r for r in json.loads(cli("enc", ref, "-v", "--ratio", "-f", "json"))}
    gr = {r["gene_id"]: r for r in json.loads(cli("grscu", ref, "-f", "json"))}
    gc3 = dict(line.split("\t") for line in cli("gc3", ref, "-v").splitlines())
    for r in rows:
        key = r["gene_id"]
        assert float(r["mean_grscu"]) == gr[key]["mean_rscu"]
        assert float(r["gc3_all"]) == float(gc3[key])
        assert float(r["gc3_sense"]) == enc[key]["GC3"]
        assert float(r["gc3s"]) == enc[key]["GC3s"]
        assert (None if r["enc"] == "NA" else float(r["enc"])) == enc[key]["ENC"]
