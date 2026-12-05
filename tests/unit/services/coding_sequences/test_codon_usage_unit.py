import json
from argparse import Namespace

import pytest

from biokit.services.coding_sequences.codon_usage import CodonUsage


def _args(fasta, per_gene=False, translation_table=None, format=None):
    return Namespace(
        fasta=fasta,
        per_gene=per_gene,
        translation_table=translation_table,
        format=format,
    )


def _write_cds(tmp_path, seqs):
    fa = tmp_path / "cds.fa"
    with open(fa, "w") as fh:
        for name, s in seqs:
            fh.write(f">{name}\n{s}\n")
    return str(fa)


def _rows(capsys):
    lines = capsys.readouterr().out.strip().split("\n")
    header = lines[0].split("\t")
    return header, {
        tuple(line.split("\t")[: header.index("codon") + 1]): dict(zip(header, line.split("\t")))
        for line in lines[1:]
    }


def test_pooled_table_counts_fractions_and_rscu(tmp_path, capsys):
    # Ala: GCT x3, GCC x1; Lys: AAA x2; one stop TAA
    fa = _write_cds(tmp_path, [
        ("g1", "GCTGCTAAATAA"),
        ("g2", "GCTGCCAAA"),
    ])
    CodonUsage(_args(fa)).run()
    header, rows = _rows(capsys)
    assert header == ["codon", "amino_acid", "count", "per_thousand", "fraction", "rscu"]
    # all 64 codons are reported
    assert len(rows) == 64

    gcu = rows[("GCU",)]
    assert gcu["amino_acid"] == "A"
    assert gcu["count"] == "3"
    assert float(gcu["per_thousand"]) == pytest.approx(1000 * 3 / 7, abs=1e-4)
    assert float(gcu["fraction"]) == 0.75
    assert float(gcu["rscu"]) == 3.0  # 3 / (4 / 4 codons)

    assert float(rows[("GCC",)]["rscu"]) == 1.0
    assert float(rows[("GCG",)]["rscu"]) == 0.0
    assert float(rows[("AAA",)]["fraction"]) == 1.0
    assert float(rows[("AAA",)]["rscu"]) == 2.0  # 2 / (2 / 2 codons)
    assert rows[("UAA",)]["amino_acid"] == "*"
    assert rows[("UAA",)]["count"] == "1"


def test_rows_ordered_by_amino_acid_then_codon(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("g1", "ATGGCT")])
    CodonUsage(_args(fa)).run()
    lines = capsys.readouterr().out.strip().split("\n")[1:]
    keys = [(line.split("\t")[1], line.split("\t")[0]) for line in lines]
    assert keys == sorted(keys)


def test_per_gene_tables(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("g1", "GCTGCT"),
        ("g2", "GCCAAA"),
    ])
    CodonUsage(_args(fa, per_gene=True)).run()
    header, rows = _rows(capsys)
    assert header[0] == "gene_id"
    assert len(rows) == 128
    assert rows[("g1", "GCU")]["count"] == "2"
    assert float(rows[("g1", "GCU")]["rscu"]) == 4.0
    assert rows[("g2", "GCU")]["count"] == "0"
    assert float(rows[("g2", "GCC")]["fraction"]) == 1.0
    assert float(rows[("g2", "AAA")]["per_thousand"]) == 500.0


def test_skips_partial_sequences_and_ambiguous_codons(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("partial", "GCTGC"),          # length not divisible by 3
        ("ambiguous", "GCTNNNGCC"),    # NNN is skipped
    ])
    CodonUsage(_args(fa)).run()
    _, rows = _rows(capsys)
    assert rows[("GCU",)]["count"] == "1"
    assert rows[("GCC",)]["count"] == "1"
    assert float(rows[("GCU",)]["per_thousand"]) == 500.0


def test_translation_table_changes_families(tmp_path, capsys):
    # In the vertebrate mitochondrial code (2), UGA encodes Trp
    fa = _write_cds(tmp_path, [("g1", "TGATGG")])
    CodonUsage(_args(fa, translation_table="2")).run()
    _, rows = _rows(capsys)
    assert rows[("UGA",)]["amino_acid"] == "W"
    assert float(rows[("UGA",)]["fraction"]) == 0.5
    assert float(rows[("UGA",)]["rscu"]) == 1.0


def test_json_output(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("g1", "GCTGCT")])
    CodonUsage(_args(fa, per_gene=True, format="json")).run()
    data = json.loads(capsys.readouterr().out)
    assert len(data) == 64
    row = next(r for r in data if r["codon"] == "GCU")
    assert row == {
        "gene_id": "g1",
        "codon": "GCU",
        "amino_acid": "A",
        "count": 2,
        "per_thousand": 1000.0,
        "fraction": 1.0,
        "rscu": 4.0,
    }


def test_empty_input_reports_zero_rows(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("partial", "GC")])
    CodonUsage(_args(fa)).run()
    _, rows = _rows(capsys)
    assert all(row["count"] == "0" for row in rows.values())
    assert all(float(row["rscu"]) == 0.0 for row in rows.values())
