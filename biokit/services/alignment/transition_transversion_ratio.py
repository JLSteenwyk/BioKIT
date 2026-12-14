from typing import Any

import numpy as np

from ._columns import column_counts
from .base import Alignment
from ...helpers.files import read_alignment_alignio


class TransitionTransversionRatio(Alignment):
    def __init__(self, args: Any) -> None:
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        output_format = self.normalize_output_format(self.output_format)
        alignment = read_alignment_alignio(self.fasta)
        aln_len = alignment.get_alignment_length()

        transitions, transversions, site_classifications = self._scan_alignment(
            alignment, aln_len, include_sites=bool(self.verbose)
        )
        ratio = self._compute_ratio(transitions, transversions)

        if self.verbose:
            self._emit_verbose(site_classifications, output_format)
            return

        self._emit_summary(transitions, transversions, ratio, output_format)

    @staticmethod
    def _scan_alignment(
        alignment: Any, aln_len: int, *, include_sites: bool = True
    ) -> tuple[int, int, list[tuple[int, str]]]:
        transitions = 0
        transversions = 0
        site_classifications: list[tuple[int, str]] = []

        rows = [bytes(record.seq) for record in alignment]
        for start, symbols, counts in column_counts(rows, aln_len):
            by_base = dict(zip(symbols, counts.astype(np.int64, copy=False).T))
            zeros = np.zeros(len(counts), dtype=np.int64)
            a, c, g, t, dash, question = (by_base.get(base, zeros) for base in b"ACGT-?")
            gap = (dash + question) > 0

            # Every occurrence of one base pairs with every occurrence of
            # each different base. Skip the entire column if it has a gap.
            ti = a * g + c * t
            tv = (a + g) * (c + t)
            ti[gap] = tv[gap] = 0
            transitions += int(ti.sum())
            transversions += int(tv.sum())

            if include_sites:
                labels = np.full(len(counts), "constant", dtype=object)
                labels[gap] = "gap"
                labels[ti > 0] = "transition"
                # A mixed column has always been reported as a transversion.
                labels[tv > 0] = "transversion"
                site_classifications.extend(enumerate(labels, start + 1))

        return transitions, transversions, site_classifications

    @staticmethod
    def _compute_ratio(transitions: int, transversions: int) -> float | None:
        if transversions == 0:
            return None
        return round(transitions / transversions, 4)

    def _emit_summary(
        self, transitions: int, transversions: int,
        ratio: float | None, output_format: str,
    ) -> None:
        if output_format == "tsv":
            print(f"{transitions}\t{transversions}\t{ratio}")
            return
        print(self.format_object(
            {
                "transitions": transitions,
                "transversions": transversions,
                "ratio": ratio,
            },
            output_format,
        ))

    def _emit_verbose(
        self,
        site_classifications: list[tuple[int, str]],
        output_format: str,
    ) -> None:
        if output_format == "tsv":
            for position, label in site_classifications:
                print(f"{position}\t{label}")
            return
        rows = [
            {"position": position, "classification": label}
            for position, label in site_classifications
        ]
        print(self.format_rows(
            rows, output_format, field_order=["position", "classification"]
        ))

    def process_args(self, args: Any) -> dict[str, Any | None]:
        return dict(
            fasta=args.fasta,
            verbose=args.verbose,
            output_format=getattr(args, "format", None),
        )
