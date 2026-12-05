import json
import os
from argparse import Namespace

from biokit.services.coding_sequences.effective_number_of_codons import (
    EffectiveNumberOfCodons,
)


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


# One codon per amino acid in the standard code, ending in G/C or in A/T.
# Each set covers every degeneracy class: 2-fold (9 aa), 3-fold (Ile),
# 4-fold (5 aa) and 6-fold (Leu, Ser, Arg), plus Met and Trp.
GC_ENDING = {
    "F": "TTC", "Y": "TAC", "H": "CAC", "Q": "CAG", "N": "AAC", "K": "AAG",
    "D": "GAC", "E": "GAG", "C": "TGC", "I": "ATC", "V": "GTG", "P": "CCG",
    "T": "ACC", "A": "GCG", "G": "GGG", "L": "CTG", "S": "TCC", "R": "CGG",
}
AT_ENDING = {
    "F": "TTT", "Y": "TAT", "H": "CAT", "Q": "CAA", "N": "AAT", "K": "AAA",
    "D": "GAT", "E": "GAA", "C": "TGT", "I": "ATT", "V": "GTT", "P": "CCT",
    "T": "ACT", "A": "GCT", "G": "GGT", "L": "TTA", "S": "TCT", "R": "CGT",
}
TWO_FOLD = "FYHQNKDEC"
FOUR_FOLD = "VPTAG"
SIX_FOLD = "LSR"


def _gene(aas, codon_sets, copies=2):
    """Each amino acid in ``aas`` encoded ``copies`` times by each codon set."""
    return "ATGTGG" + "".join(
        codons[aa] * copies for aa in aas for codons in codon_sets
    )


def test_enc_minimum_for_extreme_bias(tmp_path, capsys):
    # One codon per amino acid: every F is 1, so ENC = 2 + 9 + 1 + 5 + 3 = 20.
    seq = _gene(GC_ENDING, [GC_ENDING], copies=5)
    fa = _write_cds(tmp_path, [("biased", seq)])
    EffectiveNumberOfCodons(_args(fa)).run()
    line = capsys.readouterr().out.strip()
    gene_id, enc = line.split("\t")
    assert gene_id == "biased"
    assert float(enc) == 20.0


def test_enc_maximum_when_every_codon_used_equally(tmp_path, capsys):
    # Equal use of every codon gives F slightly below 1/k, so the sum
    # exceeds 61 and is capped at the number of sense codons.
    from biokit.services.coding_sequences.base import CodingSequence

    table = CodingSequence().read_translation_table("1")
    seq = "".join(
        codon.replace("U", "T") * 10 for codon, aa in table.items() if aa != "*"
    )
    fa = _write_cds(tmp_path, [("balanced", seq)])
    EffectiveNumberOfCodons(_args(fa)).run()
    line = capsys.readouterr().out.strip()
    _, enc = line.split("\t")
    assert float(enc) == 61.0


def test_enc_cap_follows_translation_table(tmp_path, capsys):
    # In code 4, UGA encodes Trp, so there are 62 sense codons.
    from biokit.services.coding_sequences.base import CodingSequence

    table = CodingSequence().read_translation_table("4")
    seq = "".join(
        codon.replace("U", "T") * 10 for codon, aa in table.items() if aa != "*"
    )
    fa = _write_cds(tmp_path, [("balanced", seq)])
    EffectiveNumberOfCodons(_args(fa, translation_table="4")).run()
    _, enc = capsys.readouterr().out.strip().split("\t")
    assert float(enc) == 62.0


def test_enc_two_codons_used_equally(tmp_path, capsys):
    # Each amino acid: two codons, twice each (n = 4) -> F = (4 * 0.5 - 1) / 3
    # = 1/3, so ENC = 2 + 9 * 3 + 3 + 5 * 3 + 3 * 3 = 56.
    seq = _gene(GC_ENDING, [GC_ENDING, AT_ENDING])
    fa = _write_cds(tmp_path, [("g1", seq)])
    EffectiveNumberOfCodons(_args(fa)).run()
    _, enc = capsys.readouterr().out.strip().split("\t")
    assert float(enc) == 56.0


def test_enc_ignores_amino_acids_seen_once(tmp_path, capsys):
    # Same gene as above, but Cys appears once. F is undefined for n = 1,
    # so Cys is left out of the two-fold average and ENC stays 56.
    aas = [aa for aa in GC_ENDING if aa != "C"]
    seq = _gene(aas, [GC_ENDING, AT_ENDING]) + "TGC"
    fa = _write_cds(tmp_path, [("g1", seq)])
    EffectiveNumberOfCodons(_args(fa)).run()
    _, enc = capsys.readouterr().out.strip().split("\t")
    assert float(enc) == 56.0


def test_enc_missing_isoleucine_uses_two_and_four_fold_mean(tmp_path, capsys):
    # Two-fold amino acids use one codon (F2 = 1); four- and six-fold use
    # two codons equally (F4 = F6 = 1/3); no Ile. Wright (1990): F3 is the
    # mean of F2 and F4, 2/3, so ENC = 2 + 9 + 1.5 + 15 + 9 = 36.5.
    seq = (
        _gene(TWO_FOLD, [GC_ENDING], copies=4)
        + _gene(FOUR_FOLD + SIX_FOLD, [GC_ENDING, AT_ENDING])[6:]
    )
    fa = _write_cds(tmp_path, [("no_ile", seq)])
    EffectiveNumberOfCodons(_args(fa)).run()
    _, enc = capsys.readouterr().out.strip().split("\t")
    assert float(enc) == 36.5


def test_enc_undefined_when_a_class_is_missing(tmp_path, capsys):
    # No six-fold amino acid is observed, so ENC cannot be calculated.
    seq = _gene(TWO_FOLD + "I" + FOUR_FOLD, [GC_ENDING, AT_ENDING])
    fa = _write_cds(tmp_path, [("no_six_fold", seq)])
    EffectiveNumberOfCodons(_args(fa, format="json")).run()
    assert json.loads(capsys.readouterr().out)[0]["ENC"] is None


def test_enc_skips_zero_homozygosity(tmp_path, capsys):
    # Leu, Ser and Arg each appear twice with two different codons, so
    # F = (2 * 0.5 - 1) / 1 = 0. These are left out, as in codonW, which
    # leaves the six-fold class empty and ENC undefined.
    seq = _gene(TWO_FOLD + "I" + FOUR_FOLD, [GC_ENDING, AT_ENDING]) + "".join(
        GC_ENDING[aa] + AT_ENDING[aa] for aa in SIX_FOLD
    )
    fa = _write_cds(tmp_path, [("zero_f", seq)])
    EffectiveNumberOfCodons(_args(fa, format="json")).run()
    assert json.loads(capsys.readouterr().out)[0]["ENC"] is None


def test_enc_skips_sequences_not_divisible_by_3(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("good", "ATGGCTGCT"),  # 9 nt, divisible by 3
        ("bad", "ATGGCTG"),     # 7 nt, not divisible by 3
    ])
    EffectiveNumberOfCodons(_args(fa)).run()
    out = capsys.readouterr().out
    lines = out.strip().split("\n")
    assert len(lines) == 1
    assert lines[0].startswith("good")


def test_enc_verbose_includes_gc3(tmp_path, capsys):
    # Every third position is G or C, including Met (ATG) and Trp (TGG).
    seq = _gene(GC_ENDING, [GC_ENDING], copies=5)
    fa = _write_cds(tmp_path, [("gc3_high", seq)])
    EffectiveNumberOfCodons(_args(fa, verbose=True)).run()
    fields = capsys.readouterr().out.strip().split("\t")
    assert fields[0] == "gc3_high"
    assert float(fields[1]) == 20.0
    assert float(fields[2]) == 1.0


def test_enc_multiple_genes(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("g1", "ATG" * 30),
        ("g2", "GCT" * 30),
        ("g3", "ATG" * 15 + "GCT" * 15),
    ])
    EffectiveNumberOfCodons(_args(fa)).run()
    lines = capsys.readouterr().out.strip().split("\n")
    assert len(lines) == 3
    ids = [line.split("\t")[0] for line in lines]
    assert ids == ["g1", "g2", "g3"]


def test_enc_json(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("g1", "ATG" * 30),
        ("g2", "GCT" * 30),
    ])
    EffectiveNumberOfCodons(_args(fa, format="json")).run()
    data = json.loads(capsys.readouterr().out)
    assert len(data) == 2
    for row in data:
        assert set(row.keys()) == {"gene_id", "ENC"}


def test_enc_json_verbose(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("g1", "ATG" * 30)])
    EffectiveNumberOfCodons(_args(fa, verbose=True, format="json")).run()
    data = json.loads(capsys.readouterr().out)
    assert set(data[0].keys()) == {"gene_id", "ENC", "GC3"}


def test_enc_plot_output(tmp_path):
    fa = _write_cds(tmp_path, [
        ("g1", "ATG" * 30),
        ("g2", "GCT" * 30),
        ("g3", "CTG" * 20 + "TTA" * 10),
    ])
    out_path = str(tmp_path / "enc.png")
    EffectiveNumberOfCodons(_args(fa, plot=True, output=out_path)).run()
    assert os.path.exists(out_path)
    assert os.path.getsize(out_path) > 0


def test_enc_custom_translation_table(tmp_path, capsys):
    # Use bacterial code (11) — should still work
    seq = "ATG" + "GCG" * 20 + "TAA"
    fa = _write_cds(tmp_path, [("bact", seq)])
    EffectiveNumberOfCodons(_args(fa, translation_table="11")).run()
    out = capsys.readouterr().out.strip()
    # One gene reported
    assert out.startswith("bact\t")


def test_enc_expected_curve_at_known_points():
    # Wright's expected ENC: at GC3=0.5, ENC = 2 + 0.5 + 29/(0.25+0.25) = 60.5
    # at GC3=0 or 1, denom=1, ENC = 2 + s + 29 = 31 + s
    assert abs(EffectiveNumberOfCodons._expected_enc(0.5) - 60.5) < 0.01
    assert abs(EffectiveNumberOfCodons._expected_enc(0.0) - 31.0) < 0.01
    assert abs(EffectiveNumberOfCodons._expected_enc(1.0) - 32.0) < 0.01


def _ratio_args(fasta, ratio=False, ratio_plot=None, verbose=False, format=None):
    args = _args(fasta, verbose=verbose, format=format)
    args.ratio = ratio
    args.ratio_plot = ratio_plot
    return args


def test_enc_ratio_columns_and_values(tmp_path, capsys):
    # Synonymous third positions are half G/C and half A/T, so GC3s = 0.5;
    # Met and Trp are single-codon amino acids and excluded from GC3s.
    seq = _gene(GC_ENDING, [GC_ENDING, AT_ENDING])
    fa = _write_cds(tmp_path, [("g1", seq)])
    EffectiveNumberOfCodons(_ratio_args(fa, ratio=True, format="json")).run()
    row = json.loads(capsys.readouterr().out)[0]
    assert list(row) == ["gene_id", "ENC", "GC3s", "ENC_expected", "ENC_ratio"]
    assert row["GC3s"] == 0.5
    assert row["ENC"] == 56.0
    # Wright (1990): 2 + s + 29 / (s^2 + (1 - s)^2) = 2.5 + 58
    assert row["ENC_expected"] == 60.5
    assert row["ENC_ratio"] == round((60.5 - 56.0) / 60.5, 4)


def test_enc_ratio_with_verbose_keeps_gc3(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("g1", "GCTGCCGCAGCGATG")])
    EffectiveNumberOfCodons(_ratio_args(fa, ratio=True, verbose=True)).run()
    fields = capsys.readouterr().out.strip().split("\t")
    assert len(fields) == 6
    # GC3 counts Met; GC3s does not
    gc3, gc3s = float(fields[2]), float(fields[3])
    assert gc3 == 0.6
    assert gc3s == 0.5


def test_enc_default_output_unchanged_without_ratio(tmp_path, capsys):
    fa = _write_cds(tmp_path, [("g1", "GCTGCCGCAGCGATG")])
    EffectiveNumberOfCodons(_ratio_args(fa)).run()
    assert len(capsys.readouterr().out.strip().split("\t")) == 2


def test_enc_ratio_plot_implies_ratio(tmp_path, capsys):
    fa = _write_cds(tmp_path, [
        ("g1", "GCTGCCGCAGCGAAAAAG" * 3),
        ("g2", "GCTGCTGCTGCTAAAAAA" * 3),
    ])
    out_path = str(tmp_path / "ratio.png")
    EffectiveNumberOfCodons(_ratio_args(fa, ratio_plot=out_path)).run()
    lines = capsys.readouterr().out.strip().split("\n")
    assert all(len(line.split("\t")) == 5 for line in lines)
    assert os.path.getsize(out_path) > 0
