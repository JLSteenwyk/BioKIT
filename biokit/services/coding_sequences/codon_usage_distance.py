"""Frequency distances conditioned on the amino acid, with explicit support."""

from argparse import Namespace
from collections import Counter
from collections.abc import Iterator
from itertools import combinations
from math import fsum, log2, sqrt

from .comparative import Row, Table, pooled_counts, read_manifest, write_rows
from .effective_number_of_codons import EffectiveNumberOfCodons as ENC


type Families = dict[str, list[str]]


def multi_families(table: Table) -> Families:
    """Sense families with at least two synonymous codons, in amino acid order."""
    return {aa: sorted(cs) for aa, cs in sorted(ENC._synonymous_families(table).items()) if len(cs) > 1}


def js_bits(p: list[float], q: list[float]) -> float:
    """Jensen-Shannon divergence of two discrete probability distributions, in bits."""
    terms = []
    for a, b in zip(p, q, strict=True):
        mid = (a + b) / 2
        if a:
            terms.append(a * log2(a / mid))
        if b:
            terms.append(b * log2(b / mid))
    return max(0.0, min(1.0, 0.5 * fsum(terms)))


def compare_counts(
    left: Counter[str], right: Counter[str], families: Families, minimum: int, weight: str,
) -> Row:
    """Square root of the weighted mean of family divergences over shared support."""
    weighted: list[float] = []
    weights: list[float] = []
    total_a = total_b = used_a = used_b = 0
    for codons in families.values():
        n = sum(left[c] for c in codons)
        m = sum(right[c] for c in codons)
        total_a += n
        total_b += m
        if min(n, m) < minimum:
            continue
        used_a += n
        used_b += m
        js = js_bits([left[c] / n for c in codons], [right[c] / m for c in codons])
        w = 2 * n * m / (n + m) if weight == "coverage" else 1.0
        weighted.append(w * js)
        weights.append(w)
    distance = sqrt(fsum(weighted) / fsum(weights)) if weights else None
    return {
        "synonymous_a": total_a, "synonymous_b": total_b,
        "used_a": used_a, "used_b": used_b, "families_used": len(weights),
        "families_possible": len(families), "min_family": minimum, "weight": weight,
        "distance": round(distance, 8) if distance is not None else None,
        "status": "ok" if weights else "no_shared_support",
    }


class CodonUsageDistance:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        if len(samples) < 2:
            raise ValueError("distance requires at least two samples")
        families = multi_families(table)
        pooled = {s.sample_id: pooled_counts(s.fasta, table) for s in samples}
        for a, b in combinations(samples, 2):
            yield {
                "sample_a": a.sample_id, "sample_b": b.sample_id,
                "code_a": a.genetic_code, "code_b": b.genetic_code,
                **compare_counts(pooled[a.sample_id], pooled[b.sample_id], families,
                                 self.args.min_family, self.args.weight),
            }

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
