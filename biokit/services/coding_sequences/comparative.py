"""Input contracts and table output shared by the comparative CDS commands."""

from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
import csv
from dataclasses import dataclass
import gzip
import json
from math import isqrt
from pathlib import Path
import shutil
import sys
from tempfile import SpooledTemporaryFile
from typing import TextIO

from Bio.SeqIO.FastaIO import SimpleFastaParser

from .base import CodingSequence, count_codons


type Row = dict[str, str | int | float | None]
type Table = dict[str, str]


@dataclass(frozen=True)
class Sample:
    sample_id: str
    fasta: Path
    genetic_code: str


def read_tsv(path: Path, fields: tuple[str, ...]) -> Iterator[tuple[int, dict[str, str]]]:
    """Read exact headers in any order. Do not coerce IDs or drop leading zeros."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if sorted(header) != sorted(fields):
            raise ValueError(f"{path}: expected tab-separated header with {', '.join(fields)}")
        for line, values in enumerate(reader, 2):
            if not values:
                continue
            if len(values) != len(fields) or any(not v or v != v.strip() for v in values):
                raise ValueError(f"{path}:{line}: expected {len(fields)} nonempty fields without padding")
            if any(not field.isprintable() for field in values):
                raise ValueError(f"{path}:{line}: non-printable character in a field")
            yield line, dict(zip(header, values, strict=True))


def read_manifest(filename: str) -> tuple[list[Sample], Table]:
    """Return samples in stable ID order and the shared translation mapping."""
    path = Path(filename)
    samples: dict[str, Sample] = {}
    common: Table = {}
    tables: dict[str, Table] = {}
    for line, row in read_tsv(path, ("sample_id", "fasta", "genetic_code")):
        sample_id = row["sample_id"]
        if sample_id in samples:
            raise ValueError(f"{path}:{line}: duplicate sample_id {sample_id!r}")
        code = row["genetic_code"]
        if code not in tables:
            try:
                tables[code] = CodingSequence().read_translation_table(code, allow_custom=False)
            except ValueError as exc:
                raise ValueError(f"{path}:{line}: {exc}") from exc
        if common and tables[code] != common:
            raise ValueError(f"{path}:{line}: incompatible genetic codes. Use separate manifests.")
        common = tables[code]
        fasta = path.parent / row["fasta"]
        if not fasta.is_file():
            raise ValueError(f"{path}:{line}: no FASTA file at {fasta}")
        samples[sample_id] = Sample(sample_id, fasta, code)
    if not samples:
        raise ValueError(f"{path}: manifest has no samples")
    return [samples[key] for key in sorted(samples)], common


def read_genes(path: Path) -> Iterator[tuple[str, str]]:
    """Use the first FASTA header token as key. A key must occur once per file."""
    handle: TextIO
    if path.suffix == ".gz":
        handle = gzip.open(path, "rt", encoding="utf-8-sig")
    else:
        handle = path.open(encoding="utf-8-sig")
    seen: set[str] = set()
    with handle:
        if not handle.readline().startswith(">"):
            raise ValueError(f"{path}: expected a FASTA file starting with >")
        handle.seek(0)
        for number, (title, sequence) in enumerate(SimpleFastaParser(handle), 1):
            fields = title.split(None, 1)
            if not fields:
                raise ValueError(f"{path}: missing FASTA identifier at record {number}")
            gene_id = fields[0]
            if not gene_id.isprintable():
                raise ValueError(f"{path}: non-printable FASTA identifier at record {number}")
            if gene_id in seen:
                raise ValueError(f"{path}: duplicate gene_id {gene_id!r}")
            seen.add(gene_id)
            # SimpleFastaParser removes spaces but can leave embedded tabs.
            # They must not shift the frame or escape into a TSV boundary field.
            seq = "".join(sequence.split())
            if not seq.isprintable():
                raise ValueError(f"{path}: non-printable character in record {gene_id!r}")
            yield gene_id, seq.upper().replace("T", "U")


@dataclass
class CodonObservations:
    """Measurements that require an intact frame, shared by profiles and audits."""

    counts: Counter[str]
    sense: Counter[str]
    unknown: int | None
    terminal_stop: int | None
    internal_stops: int | None

    @classmethod
    def from_sequence(cls, seq: str, table: Table) -> "CodonObservations":
        if not seq or len(seq) % 3:
            return cls(Counter(), Counter(), None, None, None)
        counts = count_codons(seq, table)
        sense = Counter({c: n for c, n in counts.items() if table[c] != "*"})
        terminal = int(table.get(seq[-3:]) == "*")
        total = counts.total()
        return cls(counts, sense, len(seq) // 3 - total, terminal, total - sense.total() - terminal)


def pooled_counts(path: Path, table: Table) -> Counter[str]:
    """Pool each triplet once, using the same frame policy as codon_usage."""
    counts: Counter[str] = Counter()
    skipped = 0
    unknown = 0
    for _, seq in read_genes(path):
        if not seq or len(seq) % 3:
            skipped += 1
            continue
        current = count_codons(seq, table)
        counts.update(current)
        unknown += len(seq) // 3 - current.total()
    if skipped or unknown:
        print(f"{path}: excluded {skipped} empty or incomplete records and "
              f"{unknown} unrecognized triplets in remaining records", file=sys.stderr)
    return counts


def amino_counts(counts: Counter[str], table: Table) -> Counter[str]:
    totals: Counter[str] = Counter()
    for codon, count in counts.items():
        totals[table[codon]] += count
    return totals


def write_rows(rows: Iterable[Row], output_format: str) -> None:
    """Validate the entire input before printing, spooling larger tables to disk."""
    fields: tuple[str, ...] = ()
    with SpooledTemporaryFile(mode="w+", encoding="utf-8", max_size=8 * 1024 * 1024) as stream:
        if output_format == "json":
            stream.write("[")
        for row in rows:
            first = not fields
            if first:
                fields = tuple(row)
                if output_format == "tsv":
                    stream.write("\t".join(fields) + "\n")
            if tuple(row) != fields:
                raise ValueError("Inconsistent output columns")
            if output_format == "json":
                if not first:
                    stream.write(",")
                stream.write("\n  " + json.dumps(row, allow_nan=False))
            elif output_format == "yaml":
                stream.write(CodingSequence.format_rows([row], "yaml") + "\n")
            else:
                stream.write("\t".join("NA" if v is None else str(v) for v in row.values()) + "\n")
        if output_format == "json":
            stream.write("\n]\n" if fields else "]\n")
        elif output_format == "yaml" and not fields:
            stream.write("[]\n")
        stream.seek(0)
        shutil.copyfileobj(stream, sys.stdout)


def read_labels(filename: str, samples: list[Sample], column: str) -> dict[str, dict[str, str]]:
    """Map (sample, gene) to one label. Check gene keys while reading the CDS."""
    path = Path(filename)
    labels: dict[str, dict[str, str]] = {s.sample_id: {} for s in samples}
    for line, row in read_tsv(path, ("sample_id", "gene_id", column)):
        sample_id, gene_id = row["sample_id"], row["gene_id"]
        if sample_id not in labels:
            raise ValueError(f"{path}:{line}: unknown sample_id {sample_id!r}")
        if gene_id in labels[sample_id]:
            raise ValueError(f"{path}:{line}: duplicate assignment for {sample_id!r}, {gene_id!r}")
        if row[column] == "NA":
            raise ValueError(f"{path}:{line}: NA denotes missing labels. Omit that row.")
        labels[sample_id][gene_id] = row[column]
    if not any(labels.values()):
        raise ValueError(f"{path}: no {column} assignments")
    return labels


def labeled_genes(
    sample: Sample, labels: dict[str, str],
) -> Iterator[tuple[str, str, str | None]]:
    """Retain unassigned records. Detect orphan IDs even at the end of a file."""
    unmatched = set(labels)
    for gene, sequence in read_genes(sample.fasta):
        unmatched.discard(gene)
        yield gene, sequence, labels.get(gene)
    if unmatched:
        raise ValueError(f"{sample.sample_id}: unknown gene_id {min(unmatched)!r} in assignments")


def reference_scores(counts: Counter[str], table: Table) -> dict[str, float]:
    """Only observed families have a denominator. Preserve legacy gRSCU rounding."""
    totals = amino_counts(counts, table)
    sizes = Counter(table.values())
    return {
        c: round(counts[c] / (totals[aa] / sizes[aa]), 4)
        for c, aa in table.items() if totals[aa]
    }


def external_reference(filename: str, table: Table) -> tuple[str, dict[str, float]]:
    path = Path(filename)
    if any(c in path.name for c in "\t\r\n"):
        raise ValueError("invalid reference filename")
    scores = reference_scores(pooled_counts(path, table), table)
    if not scores:
        raise ValueError(f"{path}: no recognized codons in reference")
    return "file:" + path.name, scores


@dataclass
class ScoreSummary:
    """Unrounded statistics of the scores of every scored codon in a gene."""

    n: int
    mean: float | None = None
    median: float | None = None
    stdev: float | None = None


class CodonScores:
    """Summarize codon scores from counts, without listing one score per triplet.

    A float is an integer divided by a power of two. Scaling all scores to one
    denominator makes the sums exact, so results equal those of the statistics
    module for the full list of scores.
    """

    def __init__(self, scores: Mapping[str, float]) -> None:
        self.scores = {codon: float(score) for codon, score in scores.items()}
        ratios = {codon: score.as_integer_ratio() for codon, score in self.scores.items()}
        self.denominator = max((d for _, d in ratios.values()), default=1)
        self.scaled = {codon: n * (self.denominator // d) for codon, (n, d) in ratios.items()}

    def summarize(self, counts: Counter[str]) -> ScoreSummary:
        """Weight each scored codon by its number of occurrences."""
        scored = [(self.scores[c], self.scaled[c], n) for c, n in counts.items() if c in self.scores]
        size = sum(n for _, _, n in scored)
        if not size:
            return ScoreSummary(0)
        total = sum(value * n for _, value, n in scored)
        summary = ScoreSummary(size, mean=total / (size * self.denominator))

        scored.sort()
        middle: list[float] = []
        for position in ((size - 1) // 2, size // 2):
            for score, _, n in scored:
                if position < n:
                    middle.append(score)
                    break
                position -= n
        summary.median = middle[0] if size % 2 else (middle[0] + middle[1]) / 2

        if size > 1:
            squares = sum(value * value * n for _, value, n in scored)
            summary.stdev = _sqrt_ratio(
                size * squares - total * total, size * (size - 1) * self.denominator ** 2,
            )
        return summary


def _sqrt_ratio(n: int, d: int) -> float:
    """Correctly rounded square root of n / d, as used by statistics.stdev."""
    # Keep well over the 53 bits of a float, and mark any remainder in the last
    # bit, so that the division below is the only rounding.
    shift = max(0, (130 - n.bit_length() + d.bit_length()) // 2)
    n <<= 2 * shift
    root = isqrt(n // d)
    if root * root * d != n:
        root |= 1
    return root / (1 << shift)
