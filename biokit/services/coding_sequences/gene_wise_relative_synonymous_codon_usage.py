from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from .base import CodingSequence
from .codon_usage import count_codons
from .comparative import CodonScores, Row, Table, external_reference, read_genes, write_rows
from ...helpers.files import iter_fasta_entries


class GeneWiseRelativeSynonymousCodonUsage(CodingSequence):
    def __init__(self, args: Any) -> None:
        super().__init__(**self.process_args(args))
        self.reference: str | None = getattr(args, "reference", None)

    def reference_rows(self, table: Table, reference: str) -> Iterator[Row]:
        """An explicit reference uses the same coverage rules as codon_profile."""
        assert self.fasta is not None
        reference_id, reference_scores = external_reference(reference, table)
        scores = CodonScores(reference_scores)
        for gene, seq in read_genes(Path(self.fasta)):
            counts = count_codons(seq, table) if len(seq) % 3 == 0 else Counter()
            scored = scores.summarize(counts)
            yield {
                "gene_id": gene,
                "mean_rscu": round(scored.mean, 4) if scored.mean is not None else None,
                "median_rscu": round(scored.median, 4) if scored.median is not None else None,
                "stddev_rscu": round(scored.stdev, 4) if scored.stdev is not None else (0.0 if scored.n else None),
                "recognized_codons": counts.total(), "scored_codons": scored.n, "reference_id": reference_id,
            }

    def run(self) -> None:
        output_format = self.normalize_output_format(self.output_format)
        translation_table = self.read_translation_table(self.translation_table)  # noqa

        if self.reference is not None:
            scored = self.reference_rows(translation_table, self.reference)
            write_rows(sorted(scored, key=lambda row: str(row["gene_id"])), output_format)
            return

        # get rscu values
        rscu = CodonScores(self.calculate_rscu(translation_table))

        gw_rscu: list[tuple[str, float, float, float]] = []
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        for seq_id, seq in iter_fasta_entries(self.fasta):
            sequence = seq.upper().replace("T", "U")
            if len(sequence) % 3 != 0:
                continue
            summary = rscu.summarize(count_codons(sequence, translation_table))
            if summary.mean is None or summary.median is None:
                continue
            std_dev = round(summary.stdev, 4) if summary.stdev is not None else 0.0
            gw_rscu.append(
                (
                    seq_id,
                    round(summary.mean, 4),
                    round(summary.median, 4),
                    std_dev,
                )
            )

        if output_format == "tsv":
            print(
                "\n".join(
                    f"{gene_stats[0]}\t{gene_stats[1]}\t{gene_stats[2]}\t{gene_stats[3]}"
                    for gene_stats in gw_rscu
                )
            )
            return

        rows: list[dict[str, str | float]] = [
            {
                "gene_id": gene_id,
                "mean_rscu": mean_rscu,
                "median_rscu": median_rscu,
                "stddev_rscu": stddev_rscu,
            }
            for gene_id, mean_rscu, median_rscu, stddev_rscu in gw_rscu
        ]
        rows.sort(key=lambda row: str(row["gene_id"]))
        print(self.format_rows(rows, output_format))

    def process_args(self, args: Any) -> dict[str, str | None]:
        if args.translation_table is None:
            translation_table = "1"
        else:
            translation_table = args.translation_table

        return dict(
            fasta=args.fasta,
            translation_table=translation_table,
            output_format=getattr(args, "format", None),
        )
