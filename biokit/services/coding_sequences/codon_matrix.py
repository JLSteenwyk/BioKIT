"""Assemble codon summaries by key, never by the rank of a codon in a sample."""

from argparse import Namespace
from collections.abc import Iterator

from .codon_usage import CodonUsage
from .comparative import Row, amino_counts, pooled_counts, read_manifest, write_rows


class CodonMatrix:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        for sample in samples:
            counts = pooled_counts(sample.fasta, table)
            totals = amino_counts(counts, table)
            identity: Row = {"sample_id": sample.sample_id, "genetic_code": sample.genetic_code}
            if self.args.metric in ("aa-count", "aa-fraction"):
                total = totals.total() - totals["*"]
                for aa in sorted(set(table.values()) - {"*"}):
                    if self.args.metric == "aa-count":
                        identity[f"aa_{aa}"] = totals[aa]
                    else:
                        identity[f"aa_{aa}"] = round(totals[aa] / total, 8) if total else None
                yield identity
                continue
            usage = CodonUsage.usage_rows(counts, table)
            for entry in sorted(usage, key=lambda item: item["codon"]):
                codon = entry["codon"]
                aa = entry["amino_acid"]
                family_total = totals[aa]
                rscu = entry["rscu"] if family_total else None
                if self.args.long:
                    yield {
                        **identity, "codon": codon, "amino_acid": aa,
                        "count": entry["count"], "family_total": family_total, "rscu": rscu,
                    }
                else:
                    identity[codon] = rscu if self.args.metric == "rscu" else entry["count"]
            if not self.args.long:
                yield identity

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
