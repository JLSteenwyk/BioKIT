"""Novembre's composition-adjusted ENC with explicit nucleotide backgrounds."""

from argparse import Namespace
from collections import Counter, defaultdict
from collections.abc import Iterator
from math import fsum, isfinite, prod
from pathlib import Path

from .codon_usage import count_codons
from .comparative import Row, Sample, Table, pooled_counts, read_genes, read_manifest, read_tsv, write_rows
from .effective_number_of_codons import EffectiveNumberOfCodons as ENC


type Frequencies = dict[str, float]
type Families = dict[str, list[str]]
BASES = "ACGT"
MIN_OBSERVATIONS = 6


def read_backgrounds(filename: str, samples: list[Sample]) -> dict[str, Frequencies]:
    """Require one explicitly chosen, positive nucleotide composition per sample."""
    path = Path(filename)
    result: dict[str, Frequencies] = {}
    keys = {s.sample_id for s in samples}
    for line, row in read_tsv(path, ("sample_id", *BASES)):
        key = row["sample_id"]
        if key not in keys:
            raise ValueError(f"{path}:{line}: unknown sample_id {key!r}")
        if key in result:
            raise ValueError(f"{path}:{line}: duplicate background for {key!r}")
        try:
            values = [float(row[b]) for b in BASES]
        except ValueError as exc:
            raise ValueError(f"{path}:{line}: expected numeric base counts or frequencies") from exc
        total = sum(values)
        if not isfinite(total) or any(n <= 0 for n in values):
            raise ValueError(f"{path}:{line}: background entries and sum must be finite and positive")
        frequencies = {b: n / total for b, n in zip(BASES, values, strict=True)}
        if min(frequencies.values()) < 1e-90:
            raise ValueError(f"{path}:{line}: background too skewed for stable codon expectations")
        result[key] = frequencies
    if missing := keys - result.keys():
        raise ValueError(f"{path}: no background for sample {min(missing)!r}")
    return result


def codon_expectations(families: Families, background: Frequencies) -> Frequencies:
    """Condition independent base probabilities on the encoded amino acid."""
    expected: Frequencies = {}
    for codons in families.values():
        weights = {c: prod(background[b] for b in c.replace("U", "T")) for c in codons}
        total = fsum(weights.values())
        expected.update({c: w / total for c, w in weights.items()})
    return expected


def adjusted_enc(counts: Counter[str], families: Families, expected: Frequencies) -> Row:
    """Follow ENCprime's family threshold, class lower bound and missing-class rule."""
    sizes: Counter[int] = Counter()
    values: dict[int, list[float]] = defaultdict(list)
    sense = used = 0
    for codons in families.values():
        k = len(codons)
        sizes[k] += 1
        n = sum(counts[c] for c in codons)
        sense += n
        if k == 1 or n < MIN_OBSERVATIONS:
            continue
        used += n
        chi2 = fsum((counts[c] - n * expected[c]) ** 2 / (n * expected[c]) for c in codons)
        values[k].append((chi2 + n - k) / (k * (n - 1)))

    means = {k: fsum(v) / len(v) for k, v in values.items()}
    filled: list[str] = []
    for k in sorted(sizes.keys() - means.keys() - {1}):
        if k == 3 and 2 in values and 4 in values:
            means[k] = (means[2] + means[4]) / 2
            filled.append("3_interpolated")
        else:
            means[k] = 1 / k
            filled.append(f"{k}_equal")
    result = sizes[1] + fsum(sizes[k] / max(1 / k, mean) for k, mean in means.items())
    return {
        "sense_codons": sense, "used_codons": used, "families_used": sum(map(len, values.values())),
        "families_possible": len(families) - sizes[1], "imputed_classes": ",".join(filled) or "none",
        "enc_prime": round(result, 4) if used else None,
        "status": ("imputed" if filled else "ok") if used else "no_supported_family",
    }


class EncPrime:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def observations(self, sample: Sample, table: Table) -> Iterator[tuple[str | None, Counter[str]]]:
        if self.args.pooled:
            yield None, pooled_counts(sample.fasta, table)
        else:
            for gene, seq in read_genes(sample.fasta):
                yield gene, count_codons(seq, table) if len(seq) % 3 == 0 else Counter()

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        backgrounds = read_backgrounds(self.args.backgrounds, samples)
        families = ENC._synonymous_families(table)
        for sample in samples:
            bg = backgrounds[sample.sample_id]
            expected = codon_expectations(families, bg)
            rows: list[Row] = []
            for gene, counts in self.observations(sample, table):
                rows.append({
                    "sample_id": sample.sample_id, "genetic_code": sample.genetic_code, "gene_id": gene,
                    "unit": "sample" if self.args.pooled else "gene",
                    **{f"freq_{b}": bg[b] for b in BASES},
                    **adjusted_enc(counts, families, expected),
                })
            yield from sorted(rows, key=lambda row: str(row["gene_id"]))

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
