from argparse import Namespace
from collections.abc import Iterator

from .base import Text
from ...helpers.files import read_and_parse_fasta_seqio


class NucleotideSkew(Text):
    """Report compositional skew on the strand supplied for each FASTA record."""

    def __init__(self, args: Namespace) -> None:
        super().__init__(fasta=args.fasta, output_format=args.format)
        self.pairs = {"both": ("AT", "GC"), "at": ("AT",), "gc": ("GC",)}[args.type]
        self.verbose = args.verbose

    def _rows(self, fasta: str) -> Iterator[dict[str, str | float | int | None]]:
        for record in read_and_parse_fasta_seqio(fasta):
            sequence = str(record.seq).upper()
            counts = {base: sequence.count(base) for base in "ACGT"}
            row: dict[str, str | float | int | None] = {"seq_id": record.id}
            for pair in self.pairs:
                first, second = (counts[base] for base in pair)
                total = first + second
                row[f"{pair}_skew"] = (first - second) / total if total else None
            if self.verbose:
                row.update(counts)
            yield row

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        output_format = self.normalize_output_format(self.output_format)
        rows = self._rows(self.fasta)
        if output_format == "tsv":
            fields = ["seq_id", *(f"{pair}_skew" for pair in self.pairs)]
            if self.verbose:
                fields.extend("ACGT")
            print(*fields, sep="\t")
            for row in rows:
                print(*("NA" if value is None else value for value in row.values()), sep="\t")
        else:
            print(self.format_rows(list(rows), output_format))
