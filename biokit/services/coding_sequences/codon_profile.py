"""Gene-level measurements with explicit denominators and optional group summaries."""

from argparse import Namespace
from collections import Counter, defaultdict
from collections.abc import Iterator
import statistics

from .comparative import (
    CodonObservations, CodonScores, Row, Table, external_reference, labeled_genes, pooled_counts, read_labels,
    read_manifest, reference_scores, write_rows,
)
from .effective_number_of_codons import EffectiveNumberOfCodons as ENC


METRICS = ("gc1", "gc2", "gc3_all", "gc3_sense", "gc3s", "mean_grscu", "enc")


def gc(seq: str) -> float | None:
    return round((seq.count("C") + seq.count("G")) / len(seq), 4) if seq else None


def gc_thirds(counts: Counter[str]) -> float | None:
    total = counts.total()
    return round(sum(n for c, n in counts.items() if c[-1] in "GC") / total, 4) if total else None


def gene_measurements(
    seq: str, table: Table, families: dict[str, list[str]], scores: CodonScores,
) -> Row:
    """GC by position includes all characters. Codon metrics require a complete frame."""
    flags: list[str] = []
    if not seq:
        flags.append("empty")
    if len(seq) % 3:
        flags.append("incomplete_frame")
    obs = CodonObservations.from_sequence(seq, table)
    counts, sense = obs.counts, obs.sense
    synonymous = Counter({c: n for c, n in sense.items() if len(families[table[c]]) > 1})
    unrecognized, terminal, internal = obs.unknown, obs.terminal_stop, obs.internal_stops
    if unrecognized:
        flags.append("unknown_triplets")
    if internal:
        flags.append("internal_stop")
    if not sense:
        flags.append("no_sense_codons")
    elif not synonymous:
        flags.append("no_synonymous_codons")

    scored = scores.summarize(counts)
    if scored.n < counts.total():
        flags.append("missing_reference_family")
    if not scored.n:
        flags.append("no_scored_codons")
    enc = ENC._compute_enc(sense, families) if sense else None
    if enc is None:
        flags.append("insufficient_enc")
    return {
        "length_nt": len(seq), "recognized_codons": counts.total(),
        "sense_codons": sense.total(), "synonymous_codons": synonymous.total(),
        "scored_codons": scored.n, "unknown_triplets": unrecognized,
        "internal_stops": internal, "terminal_stop": terminal,
        "gc1": gc(seq[::3]), "gc2": gc(seq[1::3]), "gc3_all": gc(seq[2::3]),
        "gc3_sense": gc_thirds(sense), "gc3s": gc_thirds(synonymous),
        "mean_grscu": round(scored.mean, 4) if scored.mean is not None else None,
        "enc": round(enc, 4) if enc is not None else None,
        "flags": ",".join(flags) or "ok",
    }


def summarize(rows: list[Row]) -> Iterator[Row]:
    """Inclusive quartiles over genes, keeping unassigned records in their own stratum."""
    by_group: dict[str | None, list[Row]] = defaultdict(list)
    for row in rows:
        label = row["group"]
        assert isinstance(label, str) or label is None
        by_group[label].append(row)
    for label in sorted(by_group, key=lambda value: value or ""):
        members = by_group[label]
        first = members[0]
        for metric in METRICS:
            values = [v for row in members if isinstance(v := row[metric], (float, int))]
            if len(values) > 1:
                quartiles = statistics.quantiles(values, n=4, method="inclusive")
            else:
                quartiles = values * 3
            yield {
                "sample_id": first["sample_id"], "genetic_code": first["genetic_code"],
                "reference_id": first["reference_id"], "group": label, "metric": metric,
                "n_genes": len(members), "n_valid": len(values),
                "q1": round(quartiles[0], 6) if values else None,
                "median": round(quartiles[1], 6) if values else None,
                "q3": round(quartiles[2], 6) if values else None,
            }


class CodonProfile:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        labels = read_labels(self.args.groups, samples, "group") if self.args.groups else {}
        external = None
        if self.args.reference:
            external_id, external_scores = external_reference(self.args.reference, table)
            external = external_id, CodonScores(external_scores)
        families = ENC._synonymous_families(table)
        for sample in samples:
            if external is None:
                reference_id = "sample:" + sample.sample_id
                scores = CodonScores(reference_scores(pooled_counts(sample.fasta, table), table))
            else:
                reference_id, scores = external

            rows: list[Row] = []
            for gene, seq, label in labeled_genes(sample, labels.get(sample.sample_id, {})):
                rows.append({
                    "sample_id": sample.sample_id, "gene_id": gene, "genetic_code": sample.genetic_code,
                    "group": label, "reference_id": reference_id,
                    **gene_measurements(seq, table, families, scores),
                })
            if self.args.summary:
                yield from summarize(rows)
            else:
                yield from sorted(rows, key=lambda row: str(row["gene_id"]))

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
