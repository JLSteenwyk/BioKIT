"""Recompute published distances from FASTA counts without BioKIT's distance code."""
from collections import Counter, defaultdict
import csv
import gzip
from io import StringIO
from itertools import combinations
from math import log2, sqrt
from pathlib import Path
import random
from statistics import median

from Bio.Data.CodonTable import unambiguous_dna_by_id
from Bio.SeqIO.FastaIO import SimpleFastaParser
import pytest

from docs.data.flies import compare


pytestmark = pytest.mark.integration
DATA = Path(__file__).resolve().parents[3] / "docs/data/flies"
CODE = unambiguous_dna_by_id[1].forward_table


def entropy(p):
    return -sum(x * log2(x) for x in p if x)


def independent_distance(left, right, minimum):
    """JSD from the entropy of a mixture minus the mean entropy."""
    families = defaultdict(list)
    for codon, aa in CODE.items():
        families[aa].append(codon)
    divergences = []
    for family in families.values():
        if len(family) == 1:
            continue
        a, b = ([counts[c] for c in family] for counts in (left, right))
        n, m = sum(a), sum(b)
        if min(n, m) >= minimum:
            p, q = [x / n for x in a], [x / m for x in b]
            mix = [(x + y) / 2 for x, y in zip(p, q)]
            divergences.append(entropy(mix) - (entropy(p) + entropy(q)) / 2)
    return sqrt(max(0, sum(divergences) / len(divergences))), len(divergences)


def read_counts():
    counts = defaultdict(dict)
    pooled = defaultdict(Counter)
    groups = {(r["sample_id"], r["gene_id"]): r["orthogroup"]
              for r in compare.rows(DATA / "orthogroups.tsv")}
    for sample in compare.rows(DATA / "samples.tsv"):
        name = sample["sample_id"]
        with gzip.open(DATA / sample["fasta"], "rt") as handle:
            for gene, seq in SimpleFastaParser(handle):
                group = groups.pop((name, gene))
                assert group not in counts[name]
                assert len(seq) % 3 == 0
                triplets = Counter(seq[i:i + 3] for i in range(0, len(seq), 3))
                counts[name][group] = triplets
                pooled[name].update(triplets)
    assert not groups and len(pooled) == 12
    assert all(len(v) == 96 for v in counts.values())
    assert sum(n for c in pooled.values() for k, n in c.items() if k in CODE) == 561336
    assert sum(n for c in pooled.values() for k, n in c.items() if k not in CODE) == 8
    assert not any(c[stop] for c in pooled.values() for stop in unambiguous_dna_by_id[1].stop_codons)
    return counts, pooled


def test_distances_and_aggregation(cli):
    counts, pooled = read_counts()
    lys = pooled["melanogaster"]
    assert (lys["AAA"], lys["AAG"]) == (624, 1912)
    report = cli("codon_matrix", "--manifest", DATA / "samples.tsv", "--long")
    aaa, = [r for r in csv.DictReader(StringIO(report), delimiter="\t")
            if (r["sample_id"], r["codon"]) == ("melanogaster", "AAA")]
    assert int(aaa["family_total"]) == lys["AAA"] + lys["AAG"]
    assert float(aaa["rscu"]) == round(2 * lys["AAA"] / (lys["AAA"] + lys["AAG"]), 4)
    expected = {(r["sample_a"], r["sample_b"], int(r["min_family"])): r
                for r in compare.rows(DATA / "pairs.tsv")}
    for n in (4, 1):
        pool_distances, group_medians = {}, []
        for a, b in combinations(sorted(counts), 2):
            row = expected.pop((a, b, n))
            d, k = independent_distance(pooled[a], pooled[b], n)
            assert k == int(row["pooled_families"]) == 18
            assert d == pytest.approx(float(row["pooled"]), abs=5.1e-9)
            per_gene, support = zip(*(
                independent_distance(left, counts[b][g], n) for g, left in counts[a].items()
            ))
            assert min(support) == int(row["min_families"])
            assert max(support) == int(row["max_families"])
            assert len(per_gene) == int(row["valid_groups"]) == 96
            assert all(int(row[x]) == 0 for x in ("missing", "multicopy", "unusable", "unsupported"))
            assert median(per_gene) == pytest.approx(float(row["group_median"]), abs=5.1e-9)
            assert d < median(per_gene)
            if n == 4 and (a, b) == ("melanogaster", "simulans"):
                assert (min(support), max(support)) == (11, 18)
                assert round(d, 8) == 0.01771408
                assert round(median(per_gene), 5) == 0.08925
            pool_distances[a, b] = d
            group_medians.append(median(per_gene))
        assert len(pool_distances) == 66
        assert round(median(pool_distances.values()), 5) == 0.08563
        assert min(pool_distances, key=pool_distances.get) == ("persimilis", "pseudoobscura")
        assert max(pool_distances, key=pool_distances.get) == ("erecta", "willistoni")
        assert round(min(pool_distances.values()), 5) == 0.00369
        assert round(max(pool_distances.values()), 5) == 0.22964
        assert round(median(group_medians), 5) == {4: 0.23877, 1: 0.24656}[n]
    assert not expected


def test_reordered_inputs_and_gene_identity(cli, tmp_path):
    rng = random.Random(1234)
    for name in ("samples.tsv", "orthogroups.tsv"):
        header, *data = (DATA / name).read_text().splitlines()
        rng.shuffle(data)
        (tmp_path / name).write_text("\n".join([header, *data]) + "\n")
    for file in DATA.glob("*.fa.gz"):
        with gzip.open(file, "rt") as source, gzip.open(tmp_path / file.name, "wt") as out:
            records = list(SimpleFastaParser(source))
            rng.shuffle(records)
            for gene, sequence in records:
                out.write(f">{gene}\n{sequence}\n")
    samples = [r["sample_id"] for r in compare.rows(tmp_path / "samples.tsv")]
    assignments = list(compare.rows(tmp_path / "orthogroups.tsv"))
    for minimum in (4, 1):
        options = ["--manifest", tmp_path / "samples.tsv", "--min-family", minimum, "--weight", "equal"]
        pooled = cli("codon_usage_distance", *options)
        matched = cli("ortholog_codon_usage", *options, "--orthogroups", tmp_path / "orthogroups.tsv")
        pools = list(csv.DictReader(StringIO(pooled), delimiter="\t"))
        groups = list(csv.DictReader(StringIO(matched), delimiter="\t"))
        rng.shuffle(pools)
        rng.shuffle(groups)
        actual = [{k: str(v) for k, v in row.items()}
                  for row in compare.summarize(pools, groups, assignments, samples, minimum)]
        assert actual == [r for r in compare.rows(DATA / "pairs.tsv") if int(r["min_family"]) == minimum]
