from collections import Counter
from typing import Any

from ..base import BaseService


NUCLEOTIDE_SYMBOLS = frozenset("ACGTURYSWKMBDHVN-?*X")


class Alignment(BaseService):
    def __init__(self, *args: Any, **kwargs: Any) -> None:
        self.sequence_type: str = kwargs.get("sequence_type", "auto")
        self.code: str | None = kwargs.get("code")
        self.fasta: str | None = kwargs.get("fasta")
        self.ambiguous_character: str | None = kwargs.get("ambiguous_character")
        self.threshold: str | float | None = kwargs.get("threshold")
        self.verbose: bool | None = kwargs.get("verbose")
        self.output_format: str | None = kwargs.get("output_format")

    def determine_pis_vs_cs(self, alignment: Any, alignment_length: int) -> tuple[int, int, int, list[list[Any]]]:
        """
        determine number of parsimony informative,
        variable, and constant sites in an alignment
        """
        parsimony_informative_sites = 0
        variable_sites = 0
        constant_sites = 0
        site_summary: list[list[Any]] = []

        is_nucleotide = self.sequence_type == "dna" or (
            self.sequence_type == "auto"
            and all(NUCLEOTIDE_SYMBOLS.issuperset(str(record.seq).upper()) for record in alignment)
        )
        missing = "-?*XN" if is_nucleotide else "-?*X"
        for index in range(alignment_length):
            counts = Counter(alignment[:, index].upper())
            for symbol in missing:
                counts.pop(symbol, None)

            if len(counts) > 1:
                variable_sites += 1
                if sum(count >= 2 for count in counts.values()) >= 2:
                    parsimony_informative_sites += 1
                    label = "parsimony_informative_site_and_variable_site"
                else:
                    label = "variable_site"
            elif counts:
                constant_sites += 1
                label = "constant_site"
            else:
                label = "Not_pis_vs_cs"

            site_summary.append([index, label])

        return parsimony_informative_sites, variable_sites, constant_sites, site_summary
