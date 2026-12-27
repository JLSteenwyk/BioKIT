"""Descriptive contrasts of two labeled gene sets, stratified by sample."""

from argparse import Namespace
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field

from .codon_usage import count_codons
from .codon_usage_distance import multi_families
from .comparative import Row, Table, amino_counts, labeled_genes, read_labels, read_manifest, write_rows


@dataclass
class GroupCounts:
    genes: int = 0
    counts: Counter[str] = field(default_factory=Counter)
    genes_per_family: Counter[str] = field(default_factory=Counter)

    def add(self, sequence: str, table: Table) -> None:
        self.genes += 1
        if len(sequence) % 3 == 0:
            counts = count_codons(sequence, table)
            self.counts.update(counts)
            self.genes_per_family.update({table[c] for c in counts})


class CodonContrast:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        labels = read_labels(self.args.groups, samples, "group")
        left, right = self.args.left, self.args.right
        if left == right:
            raise ValueError("--left and --right must differ")
        present = {v for mapping in labels.values() for v in mapping.values()}
        for name in (left, right):
            if name not in present:
                raise ValueError(f"unknown group {name!r}")
        families = multi_families(table)
        for sample in samples:
            a, b = GroupCounts(), GroupCounts()
            other = 0
            for _, seq, group in labeled_genes(sample, labels[sample.sample_id]):
                if group == left:
                    a.add(seq, table)
                elif group == right:
                    b.add(seq, table)
                else:
                    other += 1
            totals_a, totals_b = amino_counts(a.counts, table), amino_counts(b.counts, table)
            for aa, codons in families.items():
                n, m = totals_a[aa], totals_b[aa]
                status = "ok"
                if not a.genes or not b.genes:
                    status = "missing_group"
                elif min(n, m) < self.args.min_family:
                    status = "insufficient_family"
                for c in codons:
                    yield {
                        "sample_id": sample.sample_id, "genetic_code": sample.genetic_code,
                        "left": left, "right": right, "amino_acid": aa, "codon": c,
                        "genes_left": a.genes, "genes_right": b.genes, "other_genes": other,
                        "genes_with_family_left": a.genes_per_family[aa],
                        "genes_with_family_right": b.genes_per_family[aa],
                        "count_left": a.counts[c], "count_right": b.counts[c],
                        "family_left": n, "family_right": m,
                        "fraction_left": round(a.counts[c] / n, 8) if n else None,
                        "fraction_right": round(b.counts[c] / m, 8) if m else None,
                        "difference": round(a.counts[c] / n - b.counts[c] / m, 8) if status == "ok" else None,
                        "min_family": self.args.min_family, "status": status,
                    }

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
