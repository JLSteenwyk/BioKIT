from collections import Counter

from .base import Genome, called_base_counts, gc_fraction
from ...helpers.files import read_and_parse_fasta_seqio


class GCContent(Genome):
    def __init__(self, args) -> None:
        super().__init__(**self.process_args(args))

    def run(self):
        output_format = self.normalize_output_format(self.output_format)
        records = read_and_parse_fasta_seqio(self.fasta)

        if not self.verbose:
            pooled = Counter()
            for record in records:
                pooled.update(called_base_counts(str(record.seq)))
            value = gc_fraction(pooled)
            if output_format == "tsv":
                print("NA" if value is None else value)
            else:
                print(self.format_object({"gc_content": value}, output_format))
            return

        rows = []
        for record in records:
            value = gc_fraction(called_base_counts(str(record.seq)))
            if output_format == "tsv":
                print(f"{record.id}\t{'NA' if value is None else value}")
            else:
                rows.append({"entry": record.id, "gc_content": value})
        if output_format != "tsv":
            print(self.format_rows(rows, output_format))

    def process_args(self, args):
        return dict(
            fasta=args.fasta,
            verbose=args.verbose,
            output_format=getattr(args, "format", None),
        )
