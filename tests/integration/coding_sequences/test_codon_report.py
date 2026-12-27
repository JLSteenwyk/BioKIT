import hashlib
import json

from Bio.Data import CodonTable
from Bio.Seq import Seq
import pytest

from biokit.services.coding_sequences.base import CodingSequence
from biokit.version import __version__


pytestmark = pytest.mark.integration


def manifest(tmp_path, content, code=1):
    path = tmp_path / "samples.tsv"
    (tmp_path / "input.fa").write_text(content)
    path.write_text(f"sample_id\tfasta\tgenetic_code\nexample\tinput.fa\t{code}\n")
    return path


def rows(cli, command, manifest, *args):
    return json.loads(cli(command, "--manifest", manifest, "-f", "json", *args))


def test_qc_and_report(cli, tmp_path):
    fasta = (">good\nATGGCGTAA\n>empty\n>stop\nATGTAGTGA\n"
             ">unknown\nATGNNNTGA\n>short\nATGG\n>no-start\nGGATAG\n>no-stop\nATGTTA\n")
    path = manifest(tmp_path, fasta)
    r, = rows(cli, "codon_report", path)
    assert r["biokit_version"] == __version__
    assert r["input_sha256"] == hashlib.sha256(fasta.encode()).hexdigest()
    assert [r[k] for k in ("records", "empty", "incomplete_frame", "in_frame", "with_unknowns",
                           "with_internal_stops", "with_start", "with_stop", "complete_cds", "with_sense")] == [
        7, 1, 1, 5, 1, 1, 4, 4, 1, 5,
    ]
    assert r["recognized_codons"] == 12 and r["unknown_triplets"] == 1
    assert [r[k] for k in ("sense_codons", "synonymous_codons", "fourfold_sites")] == [7, 3, 2]
    assert [r[k] for k in ("gc3_sense", "gc3s", "gc_fourfold")] == [0.7143, 0.3333, 0.5]
    genes = rows(cli, "codon_report", path, "--per-gene")
    assert [g["gene_id"] for g in genes] == sorted(g["gene_id"] for g in genes)
    assert [g["flags"] for g in genes] == [
        "empty", "ok", "unrecognized_start", "no_terminal_stop", "incomplete_frame",
        "internal_stop", "unknown_triplets",
    ]
    assert genes[1]["first_triplet"] == "AUG" and genes[1]["last_triplet"] == "UAA"
    assert genes[4]["first_triplet"] is None and genes[4]["internal_stops"] is None
    profile = rows(cli, "codon_profile", path)
    for g, p in zip(genes, profile, strict=True):
        for field in ("gene_id", "length_nt", "terminal_stop", "internal_stops", "unknown_triplets", "sense_codons"):
            assert g[field] == p[field]


@pytest.mark.parametrize("code", [1, 2, 11])
def test_boundary_checks_against_biopython(cli, tmp_path, code):
    sequences = ["ATGGCGTAA", "GTGGCGTAA", "ATGTGA", "ATGAGG", "ATG", "AGTAA", "ATGTAATAG"]
    path = manifest(tmp_path, "".join(f">{i}\n{seq}\n" for i, seq in enumerate(sequences)), code)
    for g, seq in zip(rows(cli, "codon_report", path, "--per-gene"), sequences, strict=True):
        try:
            Seq(seq).translate(table=code, cds=True)
            valid = True
        except CodonTable.TranslationError:
            valid = False
        assert bool(g["complete_cds"]) == valid


@pytest.mark.parametrize("code", [27, 28, 31, 50])
def test_conditional_boundaries(cli, tmp_path, code):
    path = manifest(tmp_path, ">x\nATGTAA\n", code)
    r, = rows(cli, "codon_report", path)
    g, = rows(cli, "codon_report", path, "--per-gene")
    assert g["complete_cds"] is None and r["complete_cds"] is None
    assert r["with_start"] is None and g["allowed_start"] is None
    assert "context_or_start_unknown" in g["flags"]


def test_bundled_tables_have_expected_assignments():
    for code, reference in CodonTable.unambiguous_rna_by_id.items():
        if code in (15, 32):  # Not bundled in this BioKIT release.
            continue
        table = CodingSequence().read_translation_table(str(code), allow_custom=False)
        assert table == {**reference.forward_table, **dict.fromkeys(reference.stop_codons, "*")}


def test_amino_acid_matrices(cli, tmp_path):
    path = manifest(tmp_path, ">a\nGCAUUCUUAUGA\n>b\nUGGNNU\n>partial\nUGGUC\n")
    counts, = rows(cli, "codon_matrix", path, "--metric", "aa-count")
    fractions, = rows(cli, "codon_matrix", path, "--metric", "aa-fraction")
    for row, expected in [(counts, 1), (fractions, 0.25)]:
        assert len(row) == 22 and "aa_*" not in row
        assert [row["aa_" + aa] for aa in "AFLW"] == [expected] * 4
        assert row["aa_M"] == 0
    m = manifest(tmp_path, ">x\nUAA\n")
    r, = rows(cli, "codon_matrix", m, "--metric", "aa-fraction")
    assert all(v is None for k, v in r.items() if k.startswith("aa_"))
    r, = rows(cli, "codon_report", m)
    assert r["sense_codons"] == 0 and r["gc3_sense"] is None


def test_entropy_and_degeneracy(cli, tmp_path):
    # Leu has six synonyms. Only CU* has a fourfold third site.
    path = manifest(tmp_path, ">x\nCUAUUAGCUGCCGCAGCGAUGAAAUAG\n")
    data = {r["amino_acid"]: r for r in rows(cli, "codon_entropy", path)}
    assert len(data) == 20 and "*" not in data
    assert data["L"]["fourfold_sites"] == 1 and data["L"]["family_size"] == 6
    assert data["L"]["family_total"] == 2 and data["L"]["observed_codons"] == 2
    assert data["L"]["entropy_bits"] == 1
    assert data["L"]["normalized_entropy"] == pytest.approx(0.38685281)
    assert data["A"]["entropy_bits"] == 2 and data["A"]["normalized_entropy"] == 1
    assert data["K"]["entropy_bits"] == 0 and data["K"]["status"] == "ok"
    assert data["M"]["entropy_bits"] is None and data["M"]["status"] == "single_codon"
    assert data["S"]["normalized_entropy"] is None and data["S"]["status"] == "absent"
    filtered = {r["amino_acid"]: r for r in rows(cli, "codon_entropy", path, "--min-family", 2)}
    assert filtered["K"]["entropy_bits"] is None and filtered["K"]["status"] == "insufficient_family"
    cli("codon_entropy", "--manifest", path, "--min-family", 0, error="must be positive")
