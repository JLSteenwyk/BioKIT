"""Within-orthogroup comparisons with explicit missing and multicopy states."""

from argparse import Namespace
from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import dataclass, field
from itertools import combinations

from .codon_usage import count_codons
from .codon_usage_distance import compare_counts, multi_families
from .comparative import Row, Table, labeled_genes, read_labels, read_manifest, write_rows


@dataclass
class Copies:
    n: int = 0
    usable: int = 0
    gene_id: str | None = None
    counts: Counter[str] = field(default_factory=Counter)

    def add(self, gene: str, seq: str, table: Table) -> None:
        self.n += 1
        self.gene_id = gene if self.n == 1 else None
        if len(seq) % 3 == 0:
            counts = count_codons(seq, table)
            if any(table[c] != "*" for c in counts):
                self.usable += 1
            self.counts.update(counts)


class OrthologCodonUsage:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        if len(samples) < 2:
            raise ValueError("ortholog comparison requires at least two samples")
        labels = read_labels(self.args.orthogroups, samples, "orthogroup")
        families = multi_families(table)
        groups: dict[str, dict[str, Copies]] = defaultdict(dict)
        for sample in samples:
            for gene, seq, group in labeled_genes(sample, labels[sample.sample_id]):
                if group is not None:
                    groups[group].setdefault(sample.sample_id, Copies()).add(gene, seq, table)
        empty = Copies()
        for group, members in sorted(groups.items()):
            for a, b in combinations(samples, 2):
                x, y = members.get(a.sample_id, empty), members.get(b.sample_id, empty)
                comparison = compare_counts(x.counts, y.counts, families, self.args.min_family, self.args.weight)
                if not x.n or not y.n:
                    comparison["status"] = "missing_member"
                elif max(x.n, y.n) > 1 and self.args.paralogs == "exclude":
                    comparison["status"] = "multiple_copies"
                    comparison.update(distance=None, used_a=0, used_b=0, families_used=0)
                elif not x.usable or not y.usable:
                    comparison["status"] = "no_usable_member"
                yield {
                    "orthogroup": group, "sample_a": a.sample_id, "sample_b": b.sample_id,
                    "code_a": a.genetic_code, "code_b": b.genetic_code,
                    "gene_a": x.gene_id, "gene_b": y.gene_id,
                    "copies_a": x.n, "copies_b": y.n, "usable_a": x.usable, "usable_b": y.usable,
                    "paralogs": self.args.paralogs, **comparison,
                }

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
