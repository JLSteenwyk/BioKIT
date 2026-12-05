import json
import os
from argparse import Namespace

from biokit.services.coding_sequences.parity_rule_2_plot import ParityRule2Plot


def _args(fasta, translation_table=None, verbose=False, plot=False,
          output=None, format=None):
    return Namespace(
        fasta=fasta,
        translation_table=translation_table,
        verbose=verbose,
        plot=plot,
        output=output,
        format=format,
    )


def _write_cds(tmp_path, seqs):
    fa = tmp_path / "cds.fa"
    with open(fa, "w") as fh:
        for name, s in seqs:
            fh.write(f">{name}\n{s}\n")
    return str(fa)


def test_per_gene_bias_counts_only_four_fold_sites(tmp_path, capsys):
    # Four-fold sites (GCN Ala, GGN Gly): A, A, T, G, C, C, C
    # -> AT-bias = 2/3, GC-bias = 1/4.
    # AAA (Lys) and TTT (Phe) are two-fold and must be ignored.
    seq = "GCAGCAGCTGGGGGCGGCGCC" + "AAATTT"
    fa = _write_cds(tmp_path, [("g1", seq)])
    ParityRule2Plot(_args(fa, verbose=True)).run()
    lines = capsys.readouterr().out.strip().split("\n")
    assert lines[0] == "id\tAT_bias\tGC_bias\tfour_fold_sites"
    assert lines[1] == "g1\t0.6667\t0.25\t7"
    assert lines[-3:] == ["0.6667\tmean_AT_bias", "0.25\tmean_GC_bias", "1\tn"]


def test_summary_averages_scored_genes(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("balanced", "GCAGCTGCGGCC"),   # AT 0.5, GC 0.5
        ("skewed", "GCAGCAGCTGCGGCG"),  # AT 2/3, GC 1.0
    ])
    ParityRule2Plot(_args(fa)).run()
    lines = capsys.readouterr().out.strip().split("\n")
    assert lines == ["0.5833\tmean_AT_bias", "0.75\tmean_GC_bias", "2\tn"]


def test_gene_without_both_classes_is_listed_but_not_scored(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("only_at", "GCAGCT"),
        ("both", "GCAGCTGCGGCC"),
    ])
    ParityRule2Plot(_args(fa, verbose=True, format="json")).run()
    data = json.loads(capsys.readouterr().out)
    assert data["summary"] == {"mean_AT_bias": 0.5, "mean_GC_bias": 0.5, "n": 1}
    only_at = next(row for row in data["per_gene"] if row["id"] == "only_at")
    assert only_at["GC_bias"] is None
    assert only_at["AT_bias"] == 0.5


def test_partial_sequences_are_skipped(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("partial", "GCAGC"), ("ok", "GCAGCTGCGGCC")])
    ParityRule2Plot(_args(fa, verbose=True)).run()
    out = capsys.readouterr().out
    assert "partial" not in out
    assert "ok\t0.5\t0.5\t4" in out


def test_no_scored_genes(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("lys", "AAAAAG")])
    ParityRule2Plot(_args(fa, format="json")).run()
    data = json.loads(capsys.readouterr().out)
    assert data == {"summary": {"mean_AT_bias": None, "mean_GC_bias": None, "n": 0}}


def test_translation_table_defines_four_fold_boxes(tmp_path, capsys):
    # In the yeast mitochondrial code (3), CUN encodes Thr, still a
    # four-fold box; AUA encodes Met there and is not four-fold.
    fa = _write_cds(tmp_path, [("g1", "CUACUGAUA")])
    ParityRule2Plot(_args(fa, translation_table="3", verbose=True)).run()
    assert "g1\t1.0\t1.0\t2" in capsys.readouterr().out


def test_yaml_output(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("g1", "GCAGCTGCGGCC")])
    ParityRule2Plot(_args(fa, format="yaml")).run()
    out = capsys.readouterr().out
    assert "summary:" in out
    assert "mean_AT_bias: 0.5" in out


def test_plot_written(tmp_path):
    fa = _write_cds(tmp_path, [
        ("g1", "GCAGCTGCGGCC"),
        ("g2", "GCAGCAGCTGCGGCG"),
    ])
    out_path = str(tmp_path / "pr2.png")
    ParityRule2Plot(_args(fa, plot=True, output=out_path)).run()
    assert os.path.getsize(out_path) > 0


def test_plot_default_name(tmp_path, monkeypatch):
    fa = _write_cds(tmp_path, [("g1", "GCAGCTGCGGCC")])
    monkeypatch.chdir(tmp_path)
    ParityRule2Plot(_args(fa, plot=True)).run()
    assert (tmp_path / "pr2_plot.png").exists()
