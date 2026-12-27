"""Pooled within-family diversity and codon degeneracy summaries."""

from argparse import Namespace
from collections.abc import Iterator
from math import fsum, log2

from .base import CodingSequence
from .comparative import Row, pooled_counts, read_manifest, write_rows
from .effective_number_of_codons import EffectiveNumberOfCodons as ENC


class CodonEntropy:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        families = ENC._synonymous_families(table)
        prefixes = CodingSequence.get_four_fold_degenerate_prefixes(table)
        for sample in samples:
            counts = pooled_counts(sample.fasta, table)
            for aa, codons in sorted(families.items()):
                observed = [counts[c] for c in codons if counts[c]]
                n = sum(observed)
                k = len(codons)
                entropy = normalized = None
                if not n:
                    status = "absent"
                elif k == 1:
                    status = "single_codon"
                elif n < self.args.min_family:
                    status = "insufficient_family"
                else:
                    status = "ok"
                    entropy = fsum((v / n) * log2(n / v) for v in observed)
                    normalized = round(entropy / log2(k), 8)
                    entropy = round(entropy, 8)
                yield {
                    "sample_id": sample.sample_id, "genetic_code": sample.genetic_code,
                    "amino_acid": aa, "family_size": k, "family_total": n,
                    "observed_codons": len(observed),
                    "fourfold_sites": sum(counts[c] for c in codons if c[:2] in prefixes),
                    "entropy_bits": entropy, "normalized_entropy": normalized,
                    "min_family": self.args.min_family, "status": status,
                }

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
