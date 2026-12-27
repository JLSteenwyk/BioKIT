import json

import pytest

from biokit.services.coding_sequences.base import CodingSequence
from biokit.services.coding_sequences.enc_prime import ENC, codon_expectations


pytestmark = pytest.mark.integration


def example(tmp_path, fasta, backgrounds="s\t1\t1\t1\t1\n", code=1):
    path = tmp_path / "m.tsv"
    (tmp_path / "input.fa").write_text(fasta)
    path.write_text(f"sample_id\tfasta\tgenetic_code\ns\tinput.fa\t{code}\n")
    bg = tmp_path / "background.tsv"
    bg.write_text("sample_id\tA\tC\tG\tT\n" + backgrounds)
    return ("enc_prime", "--manifest", path, "--backgrounds", bg, "-f", "json")


def test_threshold_and_pooling(tmp_path, cli):
    args = example(tmp_path, ">x\n" + "AAA" * 5 + "\n>y\nAAA\n>partial\nAAAC\n>empty\n")
    genes = json.loads(cli(*args))
    assert [r["gene_id"] for r in genes] == ["empty", "partial", "x", "y"]
    assert [r["sense_codons"] for r in genes] == [0, 0, 5, 1]
    assert all(r["enc_prime"] is None and r["status"] == "no_supported_family" for r in genes)
    row, = json.loads(cli(*args, "--pooled"))
    assert row["gene_id"] is None and row["unit"] == "sample"
    assert row["families_used"] == 1 and row["used_codons"] == 6
    assert row["status"] == "imputed" and row["imputed_classes"] == "3_equal,4_equal,6_equal"
    # All 9 twofold families use F=1. All other classes contribute 43.
    assert row["enc_prime"] == 52


def test_nucleotide_probabilities(tmp_path, cli):
    args = example(tmp_path, ">x\n" + "AAA" * 6 + "\n", "s\t1\t2\t4\t3\n")
    row, = json.loads(cli(*args))
    assert row["freq_A"] == 0.1 and row["freq_T"] == 0.3
    # Expected P(AAA|Lys)=1/5. Chi-squared is 24, giving F'=(24+6-2)/10.
    assert row["enc_prime"] == round(43 + 9 / 2.8, 4)
    fam = ENC._synonymous_families(CodingSequence().read_translation_table("1"))
    prob = codon_expectations(fam, dict(A=0.1, C=0.2, G=0.4, T=0.3))
    for codons in fam.values():
        assert sum(prob[c] for c in codons) == pytest.approx(1)
    assert prob["UUA"] / prob["CUA"] == pytest.approx(1.5)
    assert prob["UCU"] / prob["AGC"] == pytest.approx(0.3 * 0.2 * 0.3 / (0.1 * 0.4 * 0.2))


def test_class_interpolation_and_bound(tmp_path, cli):
    a = "AAAGCU" * 6
    b = "AAAAAG" * 3
    c = "AAAGCUAUACUU" * 6
    rows = json.loads(cli(*example(tmp_path, f">a\n{a}\n>b\n{b}\n>c\n{c}\n")))
    assert rows[0]["enc_prime"] == 35 and rows[0]["imputed_classes"] == "3_interpolated,6_equal"
    assert rows[1]["enc_prime"] == 61  # lower bound on F' for balanced counts
    assert rows[2]["enc_prime"] == 20 and rows[2]["status"] == "ok"
    assert rows[2]["families_used"] == 4 and rows[2]["imputed_classes"] == "none"


def test_missing_twofold_cannot_support_threefold_interpolation(tmp_path, cli):
    # Only Ala supports a class. Filling the missing twofold class with 1/2
    # must not make it eligible for estimating the missing threefold class.
    row, = json.loads(cli(*example(tmp_path, ">alanine\n" + "GCU" * 6 + "\n")))
    assert row["imputed_classes"] == "2_equal,3_equal,6_equal"
    assert row["enc_prime"] == 46  # 61 minus three for each of five fourfold families.


def test_alternative_mapping(tmp_path, cli):
    args = example(tmp_path, ">x\n" + "UGA" * 6 + "\n", code=2)
    row, = json.loads(cli(*args))
    assert row["sense_codons"] == 6 and row["families_used"] == 1
    assert row["families_possible"] == 20 and row["genetic_code"] == "2"


@pytest.mark.parametrize("bg,error", [
    ("", "no background"),
    ("s\t1\t2\t3\t4\ns\t1\t2\t3\t4", "duplicate background"),
    ("other\t1\t2\t3\t4", "unknown sample"),
    ("s\t0\t1\t2\t3", "finite and positive"),
    ("s\tnan\t1\t2\t3", "finite and positive"),
    ("s\t1\t-1\t2\t3", "finite and positive"),
    ("s\t1\tNA\t2\t3", "numeric"),
    ("s\t1e-110\t2\t2\t3", "too skewed"),
])
def test_invalid_backgrounds(tmp_path, cli, bg, error):
    cli(*example(tmp_path, ">x\nAAG\n", bg), error=error)
