from typing import Any

from .base import CodingSequence
from ...helpers.files import iter_fasta_entries


class ParityRule2Plot(CodingSequence):
    """Parity rule 2 (PR2) analysis of third positions at four-fold
    degenerate sites (Sueoka 1995).

    For each gene, AT-bias is A3/(A3+U3) and GC-bias is G3/(G3+C3). Under
    PR2, with no mutation or selection bias between complementary strands,
    both equal 0.5.
    """

    def __init__(self, args: Any) -> None:
        self.plot: bool = bool(getattr(args, "plot", False))
        self.output_file: str | None = getattr(args, "output", None)
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        output_format = self.normalize_output_format(self.output_format)
        translation_table = self.read_translation_table(self.translation_table)

        per_gene = self._per_gene_bias(translation_table)
        summary = self._summary(per_gene)

        if self.plot:
            self._make_plot(per_gene)

        per_gene = [
            {
                **row,
                "AT_bias": None if row["AT_bias"] is None else round(row["AT_bias"], 4),
                "GC_bias": None if row["GC_bias"] is None else round(row["GC_bias"], 4),
            }
            for row in per_gene
        ]

        if output_format == "tsv":
            if self.verbose:
                print("id\tAT_bias\tGC_bias\tfour_fold_sites")
                for row in per_gene:
                    print(
                        f"{row['id']}\t{row['AT_bias']}\t{row['GC_bias']}"
                        f"\t{row['four_fold_sites']}"
                    )
                print()
            for label, value in summary.items():
                print(f"{value}\t{label}")
            return

        payload: dict[str, Any] = {"summary": summary}
        if self.verbose:
            payload["per_gene"] = per_gene
        print(self.format_object(payload, output_format))

    def _per_gene_bias(self, translation_table: dict[str, str]) -> list[dict[str, Any]]:
        assert self.fasta is not None
        four_fold_prefixes = self.get_four_fold_degenerate_prefixes(translation_table)
        rows: list[dict[str, Any]] = []
        for seq_id, seq in iter_fasta_entries(self.fasta):
            sequence = seq.upper().replace("T", "U")
            if len(sequence) % 3 != 0:
                continue
            third = {"A": 0, "U": 0, "G": 0, "C": 0}
            for i in range(0, len(sequence), 3):
                codon = sequence[i:i + 3]
                if codon in translation_table and codon[:2] in four_fold_prefixes:
                    third[codon[2]] += 1
            at = third["A"] + third["U"]
            gc = third["G"] + third["C"]
            rows.append({
                "id": seq_id,
                "AT_bias": third["A"] / at if at else None,
                "GC_bias": third["G"] / gc if gc else None,
                "four_fold_sites": at + gc,
            })
        return rows

    @staticmethod
    def _summary(per_gene: list[dict[str, Any]]) -> dict[str, Any]:
        scored = [
            row for row in per_gene
            if row["AT_bias"] is not None and row["GC_bias"] is not None
        ]
        n = len(scored)
        if not n:
            return {"mean_AT_bias": None, "mean_GC_bias": None, "n": 0}
        return {
            "mean_AT_bias": round(sum(row["AT_bias"] for row in scored) / n, 4),
            "mean_GC_bias": round(sum(row["GC_bias"] for row in scored) / n, 4),
            "n": n,
        }

    def _make_plot(self, per_gene: list[dict[str, Any]]) -> None:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        scored = [
            row for row in per_gene
            if row["AT_bias"] is not None and row["GC_bias"] is not None
        ]
        gc_bias = [row["GC_bias"] for row in scored]
        at_bias = [row["AT_bias"] for row in scored]

        fig, ax = plt.subplots()
        ax.axhline(0.5, color="black", linewidth=1)
        ax.axvline(0.5, color="black", linewidth=1)
        ax.scatter(gc_bias, at_bias, s=18, alpha=0.6, edgecolor="none")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xlabel("G3/(G3+C3)")
        ax.set_ylabel("A3/(A3+T3)")
        ax.set_title("PR2 plot (four-fold degenerate sites)")
        fig.tight_layout()

        out = self.output_file if self.output_file else "pr2_plot.png"
        fig.savefig(out, dpi=150)
        plt.close(fig)

    def process_args(self, args: Any) -> dict[str, Any]:
        translation_table = args.translation_table if args.translation_table else "1"
        return dict(
            fasta=args.fasta,
            translation_table=translation_table,
            verbose=bool(getattr(args, "verbose", False)),
            output_format=getattr(args, "format", None),
        )
