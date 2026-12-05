from collections import Counter, defaultdict
from typing import Any

from .base import CodingSequence
from ...helpers.files import iter_fasta_entries


ENC_MAX = 61.0  # cap for Wright's expected curve (standard code)


class EffectiveNumberOfCodons(CodingSequence):
    def __init__(self, args: Any) -> None:
        self.plot: bool = bool(getattr(args, "plot", False))
        self.output_file: str | None = getattr(args, "output", None)
        self.ratio_plot: str | None = getattr(args, "ratio_plot", None)
        self.ratio: bool = bool(getattr(args, "ratio", False)) or self.ratio_plot is not None
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        output_format = self.normalize_output_format(self.output_format)
        translation_table = self.read_translation_table(self.translation_table)
        synonymous_families = self._synonymous_families(translation_table)

        per_gene = self._compute_per_gene(translation_table, synonymous_families)

        if self.plot:
            self._make_plot(per_gene, synonymous_families)
        if self.ratio_plot is not None:
            self._make_ratio_plot(per_gene)

        field_order = ["gene_id", "ENC"]
        if self.verbose:
            field_order.append("GC3")
        if self.ratio:
            field_order.extend(["GC3s", "ENC_expected", "ENC_ratio"])

        if output_format == "tsv":
            for row in per_gene:
                print("\t".join(str(row[k]) for k in field_order))
            return

        rows = [{k: row[k] for k in field_order} for row in per_gene]
        print(self.format_rows(rows, output_format, field_order=field_order))

    @staticmethod
    def _synonymous_families(
        translation_table: dict[str, str],
    ) -> dict[str, list[str]]:
        """Map amino acid → list of synonymous codons (excludes stops)."""
        families: dict[str, list[str]] = defaultdict(list)
        for codon, aa in translation_table.items():
            if aa == "*":
                continue
            families[aa].append(codon)
        return dict(families)

    def _compute_per_gene(
        self,
        translation_table: dict[str, str],
        synonymous_families: dict[str, list[str]],
    ) -> list[dict[str, Any]]:
        assert self.fasta is not None
        valid_codons = set(translation_table.keys())
        family_sizes = {aa: len(codons) for aa, codons in synonymous_families.items()}
        results: list[dict[str, Any]] = []
        for seq_id, seq in iter_fasta_entries(self.fasta):
            sequence = seq.upper().replace("T", "U")
            if len(sequence) % 3 != 0:
                continue
            codon_counts: Counter[str] = Counter()
            pos3_chars: list[str] = []
            synonymous_pos3_chars: list[str] = []
            for i in range(0, len(sequence), 3):
                codon = sequence[i:i + 3]
                if codon in valid_codons and translation_table[codon] != "*":
                    codon_counts[codon] += 1
                    pos3_chars.append(codon[2])
                    if family_sizes[translation_table[codon]] > 1:
                        synonymous_pos3_chars.append(codon[2])
            if not codon_counts:
                continue
            enc = self._compute_enc(codon_counts, synonymous_families)
            # GC3 here is computed only over codons that pass our filter
            # (skip non-translatable and stop codons) to stay consistent
            # with the gene's contribution to ENC.
            pos3 = "".join(pos3_chars)
            gc3 = self._gc_fraction(pos3)
            # Wright's expected ENC and the ENC plot use GC3s: third positions
            # of synonymous codons only (excludes stops and single-codon
            # amino acids such as Met and Trp in the standard code).
            gc3s = self._gc_fraction("".join(synonymous_pos3_chars))
            row: dict[str, Any] = {
                "gene_id": seq_id,
                "ENC": round(enc, 4) if enc is not None else None,
                "GC3": round(gc3, 4),
                "GC3s": round(gc3s, 4),
            }
            if self.ratio:
                expected = self._expected_enc(gc3s)
                row["ENC_expected"] = round(expected, 4)
                row["ENC_ratio"] = (
                    round((expected - enc) / expected, 4) if enc is not None else None
                )
            results.append(row)
        return results

    @staticmethod
    def _gc_fraction(seq: str) -> float:
        if not seq:
            return 0.0
        # treat both DNA and RNA G/C
        gc = sum(1 for c in seq if c in ("G", "C"))
        return gc / len(seq)

    @classmethod
    def _compute_enc(
        cls,
        codon_counts: Counter[str],
        synonymous_families: dict[str, list[str]],
    ) -> float | None:
        """Wright's (1990) effective number of codons, following codonW.

        F = (n * sum(p_i^2) - 1) / (n - 1) is estimated for each amino acid
        observed at least twice, then averaged within each degeneracy class
        (amino acids with the same number of synonymous codons). Amino acids
        seen fewer than twice, or with F of zero, are left out of the average.
        ENC = K1 + sum(K_k / mean F_k), where K_k is the number of amino acids
        with k codons. If Ile, the only three-fold amino acid, is missing,
        its F is the mean of the two- and four-fold averages. If any other
        class has no usable amino acid, ENC is undefined and None is returned.
        """
        class_sizes: Counter[int] = Counter()
        f_values: dict[int, list[float]] = defaultdict(list)
        for codons in synonymous_families.values():
            size = len(codons)
            class_sizes[size] += 1
            if size == 1:
                continue
            n = sum(codon_counts.get(c, 0) for c in codons)
            if n < 2:
                continue
            squared_sum = sum((codon_counts.get(c, 0) / n) ** 2 for c in codons)
            f = (n * squared_sum - 1) / (n - 1)
            # codonW's threshold; F of zero (every codon used equally
            # often in a small sample) would divide by zero.
            if f > 1e-7:
                f_values[size].append(f)

        mean_f = {size: sum(fs) / len(fs) for size, fs in f_values.items()}
        enc = float(class_sizes[1])
        for size in sorted(class_sizes):
            if size == 1:
                continue
            if size in mean_f:
                f_bar = mean_f[size]
            elif size == 3 and class_sizes[3] == 1 and 2 in mean_f and 4 in mean_f:
                f_bar = (mean_f[2] + mean_f[4]) / 2
            else:
                return None
            enc += class_sizes[size] / f_bar

        max_enc = float(sum(len(codons) for codons in synonymous_families.values()))
        return min(enc, max_enc)

    @staticmethod
    def _expected_enc(s: float) -> float:
        # Wright (1990) expected ENC under mutation-only bias:
        # ENC = 2 + s + 29 / (s² + (1-s)²)
        denom = s ** 2 + (1 - s) ** 2
        if denom == 0:
            return ENC_MAX
        return min(2 + s + 29 / denom, ENC_MAX)

    def _make_plot(
        self,
        per_gene: list[dict[str, Any]],
        synonymous_families: dict[str, list[str]],
    ) -> None:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np

        gc3s = [row["GC3s"] for row in per_gene if row["ENC"] is not None]
        enc = [row["ENC"] for row in per_gene if row["ENC"] is not None]

        xs = np.linspace(0.0, 1.0, 200)
        expected = [self._expected_enc(float(x)) for x in xs]

        fig, ax = plt.subplots()
        ax.scatter(gc3s, enc, s=18, alpha=0.6, edgecolor="none", label="genes")
        ax.plot(xs, expected, color="black", linewidth=1.5, label="expected (no selection)")
        ax.set_xlabel("GC3s")
        ax.set_ylabel("ENC")
        ax.set_title("ENC vs. GC3s")
        ax.set_xlim(0, 1)
        ax.set_ylim(20, 65)
        ax.legend(loc="best")
        fig.tight_layout()

        out = self.output_file if self.output_file else "enc_plot.png"
        fig.savefig(out, dpi=150)
        plt.close(fig)

    def _make_ratio_plot(self, per_gene: list[dict[str, Any]]) -> None:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        ratios = [row["ENC_ratio"] for row in per_gene if row["ENC_ratio"] is not None]

        fig, ax = plt.subplots()
        ax.hist(ratios, bins=30, edgecolor="white")
        ax.axvline(0, color="black", linewidth=1)
        ax.set_xlabel("(ENC expected - ENC observed) / ENC expected")
        ax.set_ylabel("Number of genes")
        ax.set_title("ENC ratio")
        fig.tight_layout()

        out = self.ratio_plot if self.ratio_plot else "enc_ratio_plot.png"
        fig.savefig(out, dpi=150)
        plt.close(fig)

    def process_args(self, args: Any) -> dict[str, Any]:
        if args.translation_table is None:
            translation_table = "1"
        else:
            translation_table = args.translation_table
        return dict(
            fasta=args.fasta,
            translation_table=translation_table,
            verbose=bool(getattr(args, "verbose", False)),
            output_format=getattr(args, "format", None),
        )
