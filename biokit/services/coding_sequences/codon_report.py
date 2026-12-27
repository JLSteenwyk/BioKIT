"""Audit intact CDS assumptions without removing, rewriting or reorienting records."""

from argparse import Namespace
from collections import Counter
from collections.abc import Iterator
from hashlib import file_digest

from Bio.Data import CodonTable

from .base import CodingSequence
from .codon_profile import gc_thirds
from .comparative import CodonObservations, Row, Sample, Table, read_genes, read_manifest, write_rows
from ...version import __version__


def initiation_set(code: str) -> set[str] | None:
    """Avoid asserting completeness for context-dependent or non-NCBI assignments."""
    mapping = CodonTable.unambiguous_rna_by_id.get(int(code))
    if mapping is None or set(mapping.stop_codons).intersection(mapping.forward_table):
        return None
    return set(mapping.start_codons)


def audit_record(seq: str, obs: CodonObservations, starts: set[str] | None) -> Row:
    in_frame = obs.unknown is not None
    start = seq[:3] if in_frame else None
    end = seq[-3:] if in_frame else None
    allowed = int(start in starts) if starts is not None and in_frame else None
    flags: list[str] = []
    if not seq:
        flags.append("empty")
    elif not in_frame:
        flags.append("incomplete_frame")
    else:
        if obs.unknown:
            flags.append("unknown_triplets")
        if not obs.sense:
            flags.append("no_sense_codons")
        if obs.internal_stops:
            flags.append("internal_stop")
        if starts is None:
            flags.append("context_or_start_unknown")
        else:
            if not allowed:
                flags.append("unrecognized_start")
            if not obs.terminal_stop:
                flags.append("no_terminal_stop")
    return {
        "length_nt": len(seq), "in_frame": int(in_frame), "first_triplet": start, "last_triplet": end,
        "allowed_start": allowed, "terminal_stop": obs.terminal_stop, "internal_stops": obs.internal_stops,
        "unknown_triplets": obs.unknown, "sense_codons": obs.sense.total(),
        "complete_cds": int(not flags) if starts is not None else None, "flags": ",".join(flags) or "ok",
    }


def audit_sample(sample: Sample, table: Table, per_gene: bool) -> Iterator[Row]:
    starts = initiation_set(sample.genetic_code)
    prefix: Row = {"sample_id": sample.sample_id, "genetic_code": sample.genetic_code}
    totals: Counter[str] = Counter()
    sense: Counter[str] = Counter()
    records: list[Row] = []
    for gene, seq in read_genes(sample.fasta):
        obs = CodonObservations.from_sequence(seq, table)
        record = audit_record(seq, obs, starts)
        if per_gene:
            records.append({**prefix, "gene_id": gene, **record})
            continue
        totals["records"] += 1
        totals["empty"] += int(not seq)
        totals["incomplete_frame"] += int(len(seq) % 3 != 0)
        totals["in_frame"] += int(obs.unknown is not None)
        totals["with_unknowns"] += int(bool(obs.unknown))
        totals["with_internal_stops"] += int(bool(obs.internal_stops))
        totals["with_sense"] += int(bool(obs.sense))
        totals["with_start"] += int(bool(record["allowed_start"]))
        totals["with_stop"] += obs.terminal_stop or 0
        totals["complete"] += int(bool(record["complete_cds"]))
        totals["recognized_codons"] += obs.counts.total()
        totals["unknown_triplets"] += obs.unknown or 0
        sense.update(obs.sense)
    if per_gene:
        yield from sorted(records, key=lambda row: str(row["gene_id"]))
        return

    family_sizes = Counter(table.values())
    prefixes = CodingSequence.get_four_fold_degenerate_prefixes(table)
    synonymous = Counter({c: n for c, n in sense.items() if family_sizes[table[c]] > 1})
    fourfold = Counter({c: n for c, n in sense.items() if c[:2] in prefixes})
    with sample.fasta.open("rb") as handle:
        digest = file_digest(handle, "sha256").hexdigest()
    yield {
        **prefix, "biokit_version": __version__, "input_sha256": digest,
        "records": totals["records"], "empty": totals["empty"],
        "incomplete_frame": totals["incomplete_frame"], "in_frame": totals["in_frame"],
        "with_unknowns": totals["with_unknowns"], "with_internal_stops": totals["with_internal_stops"],
        "with_start": totals["with_start"] if starts is not None else None, "with_stop": totals["with_stop"],
        "complete_cds": totals["complete"] if starts is not None else None, "with_sense": totals["with_sense"],
        "recognized_codons": totals["recognized_codons"], "unknown_triplets": totals["unknown_triplets"],
        "sense_codons": sense.total(), "synonymous_codons": synonymous.total(), "fourfold_sites": fourfold.total(),
        "gc3_sense": gc_thirds(sense), "gc3s": gc_thirds(synonymous), "gc_fourfold": gc_thirds(fourfold),
    }


class CodonReport:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def rows(self) -> Iterator[Row]:
        samples, table = read_manifest(self.args.manifest)
        for sample in samples:
            yield from audit_sample(sample, table, self.args.per_gene)

    def run(self) -> None:
        write_rows(self.rows(), self.args.format)
