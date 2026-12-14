from typing import Any

from .base import Alignment
from ...helpers.files import read_alignment_alignio


class VariableSites(Alignment):
    def __init__(self, args: Any) -> None:
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        output_format = self.normalize_output_format(self.output_format)
        alignment = read_alignment_alignio(self.fasta)

        counts = self._count_sites(
            alignment, alignment.get_alignment_length(), include_sites=bool(self.verbose)
        )
        vs = counts.variable

        if output_format == "tsv" and self.verbose:
            for i in counts.sites:
                print(f"{i[0]}\t{i[1]}")
        elif output_format == "tsv":
            print(vs)
        elif self.verbose:
            rows = [{"site_index": i[0], "classification": i[1]} for i in counts.sites]
            print(self.format_rows(rows, output_format))
        else:
            print(self.format_object({"variable_sites": vs}, output_format))

    def process_args(self, args: Any) -> dict[str, Any | None]:
        return dict(
            fasta=args.fasta,
            verbose=args.verbose,
            sequence_type=getattr(args, "sequence_type", "auto"),
            output_format=getattr(args, "format", None),
        )
