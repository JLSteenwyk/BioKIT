from collections import Counter
from collections.abc import Iterator
from typing import Any

from .base import CodingSequence
from ...helpers.files import iter_fasta_entries


FIELD_ORDER = ["codon", "amino_acid", "count", "per_thousand", "fraction", "rscu"]


def count_codons(sequence: str, table: dict[str, str]) -> Counter[str]:
    """Count recognized triplets in an in-frame, uppercase RNA sequence."""
    counts: Counter[str] = Counter()
    for position in range(0, len(sequence), 3):
        codon = sequence[position:position + 3]
        if codon in table:
            counts[codon] += 1
    return counts


class CodonUsage(CodingSequence):
    """Codon usage table: counts, frequency per thousand, fraction within
    the encoded amino acid, and RSCU, pooled across all sequences or per gene.
    """

    def __init__(self, args: Any) -> None:
        self.per_gene: bool = bool(getattr(args, "per_gene", False))
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        output_format = self.normalize_output_format(self.output_format)
        translation_table = self.read_translation_table(self.translation_table)

        if self.per_gene:
            rows: list[dict[str, Any]] = []
            for seq_id, counts in self.count_codons_per_gene(translation_table):
                for row in self.usage_rows(counts, translation_table):
                    rows.append({"gene_id": seq_id, **row})
            field_order = ["gene_id", *FIELD_ORDER]
        else:
            pooled: Counter[str] = Counter()
            for _, counts in self.count_codons_per_gene(translation_table):
                pooled.update(counts)
            rows = self.usage_rows(pooled, translation_table)
            field_order = FIELD_ORDER

        print(self.format_rows(rows, output_format, field_order=field_order))

    def count_codons_per_gene(
        self, translation_table: dict[str, str]
    ) -> Iterator[tuple[str, Counter[str]]]:
        """Yield (gene_id, codon counts) for each sequence whose length is a
        multiple of three. Codons absent from the translation table, such as
        those with ambiguous characters, are skipped."""
        assert self.fasta is not None
        for seq_id, seq in iter_fasta_entries(self.fasta):
            sequence = seq.upper().replace("T", "U")
            if len(sequence) % 3 != 0:
                continue
            yield seq_id, count_codons(sequence, translation_table)

    @staticmethod
    def usage_rows(
        counts: Counter[str], translation_table: dict[str, str]
    ) -> list[dict[str, Any]]:
        """One row per codon in the translation table, ordered by amino acid
        and then codon. Stop codons are grouped under ``*``."""
        family_totals: Counter[str] = Counter()
        family_sizes: Counter[str] = Counter()
        for codon, aa in translation_table.items():
            family_totals[aa] += counts.get(codon, 0)
            family_sizes[aa] += 1
        total = sum(counts.get(codon, 0) for codon in translation_table)

        rows: list[dict[str, Any]] = []
        for codon, aa in sorted(translation_table.items(), key=lambda kv: (kv[1], kv[0])):
            count = counts.get(codon, 0)
            family_total = family_totals[aa]
            if family_total:
                fraction = count / family_total
                rscu = count * family_sizes[aa] / family_total
            else:
                fraction = 0.0
                rscu = 0.0
            rows.append({
                "codon": codon,
                "amino_acid": aa,
                "count": count,
                "per_thousand": round(1000 * count / total, 4) if total else 0.0,
                "fraction": round(fraction, 4),
                "rscu": round(rscu, 4),
            })
        return rows

    def process_args(self, args: Any) -> dict[str, Any]:
        translation_table = args.translation_table if args.translation_table else "1"
        return dict(
            fasta=args.fasta,
            translation_table=translation_table,
            output_format=getattr(args, "format", None),
        )
