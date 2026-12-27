import csv
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import random

from Bio.Data import CodonTable
from Bio import SeqIO
import pytest

from biokit.biokit import codon_matrix


pytestmark = pytest.mark.integration
DATA = Path(__file__).resolve().parents[3] / "docs" / "data"
HEADER = "sample_id\tfasta\tgenetic_code\n"
COMMAND = ("codon_matrix", "--manifest")


def test_hand_counts(cli, monkeypatch, tmp_path, capsys):
    monkeypatch.chdir(tmp_path)
    manifest = DATA / "codon-samples.tsv"
    result = cli(*COMMAND, manifest)
    rows = list(csv.DictReader(result.splitlines(), delimiter="\t"))
    assert list(rows[0]) == ["sample_id", "genetic_code", *map("".join, product("ACGU", repeat=3))]
    assert [r["sample_id"] for r in rows] == ["A", "B"]
    # A contains two AAA and one AAG. AAC is the only observed Asn codon.
    assert [rows[0][k] for k in ("AAA", "AAG", "AAC", "AAU")] == ["1.3333", "0.6667", "2.0", "0.0"]
    assert [rows[1][k] for k in ("AAA", "AAG", "AAC", "AAU")] == ["1.0", "1.0", "NA", "NA"]
    counts = json.loads(cli(*COMMAND, manifest, "--metric", "count", "-f", "json"))
    assert [r["AAA"] for r in counts] == [2, 1]
    assert counts[1]["AAU"] == 0
    long = json.loads(cli(*COMMAND, manifest, "--long", "-f", "json"))
    assert len(long) == 128
    assert long[0] == dict(sample_id="A", genetic_code="1", codon="AAA", amino_acid="K",
                           count=2, family_total=3, rscu=1.3333)
    assert long[3]["family_total"] == 1 and long[3]["rscu"] == 0
    assert long[67]["family_total"] == 0 and long[67]["rscu"] is None
    codon_matrix(["--manifest", str(manifest)])
    assert capsys.readouterr().out == result


def test_compatible_tables_and_yaml(cli, tmp_path):
    path = tmp_path / "manifest.tsv"
    path.write_text("fasta\tgenetic_code\tsample_id\none.fa.gz\t11\t001\none.fa.gz\t1\tyes\n")
    with gzip.open(tmp_path / "one.fa.gz", "wt") as handle:
        handle.write(">one desc\naaatttNNNtaa\n>partial\nGCTC\n")
    result = cli(*COMMAND, path, "-f", "yaml")
    assert 'sample_id: "001"' in result and 'sample_id: "yes"' in result
    assert 'AAA: 2.0' in result and 'AAC: null' in result and 'UAA: 3.0' in result
    obj = json.loads(cli(*COMMAND, path, "-f", "json"))
    assert [x["UUU"] for x in obj] == [2.0, 2.0]


def test_alternative_code(cli, tmp_path):
    (tmp_path / "one.fa").write_text(">id\nUGAUGG\n")
    path = tmp_path / "m.tsv"
    path.write_text(HEADER + "a\tone.fa\t2\n")
    rows = json.loads(cli(*COMMAND, path, "--long", "-f", "json"))
    assert [(r["codon"], r["rscu"]) for r in rows if r["amino_acid"] == "W"] == [("UGA", 1), ("UGG", 1)]


@pytest.mark.parametrize(("contents", "message"), [
    ("sample_id\tgenetic_code\n", "header"),
    (HEADER, "no samples"),
    (HEADER + "x\tf\t\n", "nonempty"),
    (HEADER + "x\tf\t1\nx\tf\t1\n", "duplicate sample_id"),
    (HEADER + "x\tf\t1\ny\tf\t2\n", "incompatible genetic codes"),
    (HEADER + "x\tnofile\t1\n", "no FASTA"),
    (HEADER + "x\tf\t99\n", "unsupported built-in"),
    (HEADER + "x\tf\tf\n", "unsupported built-in"),
])
def test_invalid_manifest(cli, tmp_path, contents, message):
    (tmp_path / "f").write_text(">g\nAAA\n")
    path = tmp_path / "manifest"
    path.write_text(contents)
    cli(*COMMAND, path, error=message)


@pytest.mark.parametrize(("seq", "message"), [
    ("", "expected a FASTA"), ("abc", "expected a FASTA"),
    (">   \nCCC\n", "missing FASTA identifier"),
    (">x\nAAA\n>x other\nCCC\n", "duplicate gene_id"),
])
def test_bad_last_sample_has_no_partial_output(cli, tmp_path, seq, message):
    path = tmp_path / "manifest"
    path.write_text(HEADER + "a\tfirst\t1\nb\tsecond\t1\n")
    (tmp_path / "first").write_text(">x\nAAA\n")
    (tmp_path / "second").write_text(seq)
    cli(*COMMAND, path, error=message)


@pytest.mark.slow
def test_r64_aggregation_and_order(cli, tmp_path):
    records = list(SeqIO.parse(DATA / "GCA_000146045.2_R64_cds_from_genomic.fna", "fasta"))
    assert len(records) == 6003
    manifest = tmp_path / "manifest.tsv"
    entries = ["odd\todd.fa\t1\n", "even\teven.fa\t1\n"]
    manifest.write_text(HEADER + "".join(entries))
    table = CodonTable.unambiguous_rna_by_id[1].forward_table
    labels = {"".join(c): table.get("".join(c), "*") for c in product("ACGU", repeat=3)}
    sizes = Counter(labels.values())
    expected = {}
    ranks = []
    for index, sample in enumerate(("odd", "even")):
        subset = records[index::2]
        path = tmp_path / (sample + ".fa")
        SeqIO.write(subset, path, "fasta")
        counts = Counter()
        for record in subset:
            seq = str(record.seq).replace("T", "U")
            counts.update(a + b + c for a, b, c in zip(seq[::3], seq[1::3], seq[2::3]))
        families = Counter()
        for c, aa in labels.items():
            families[aa] += counts[c]
        expected[sample] = {c: round(counts[c] * sizes[aa] / families[aa], 4) for c, aa in labels.items()}
        legacy = dict(line.split("\t") for line in cli("rscu", path).splitlines())
        ranks.append(list(legacy))
        assert {k: float(v) for k, v in legacy.items()} == expected[sample]
        usage = json.loads(cli("cu", path, "-f", "json"))
        assert {r["codon"]: r["rscu"] for r in usage} == expected[sample]
    assert sum(a != b for a, b in zip(*ranks)) == 26
    before = cli(*COMMAND, manifest, "-f", "json")
    for row in json.loads(before):
        sample = row.pop("sample_id")
        assert row.pop("genetic_code") == "1"
        assert row == expected[sample]
    manifest.write_text(HEADER + "".join(reversed(entries)))
    for path in tmp_path.glob("*.fa"):
        subset = list(SeqIO.parse(path, "fasta"))
        random.Random(7919).shuffle(subset)
        SeqIO.write(subset, path, "fasta")
    assert cli(*COMMAND, manifest, "-f", "json") == before
