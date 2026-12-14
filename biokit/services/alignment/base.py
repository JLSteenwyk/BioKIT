from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ..base import BaseService
from ._columns import column_counts


NUCLEOTIDE_SYMBOLS = frozenset("ACGTURYSWKMBDHVN-?*X")
_NUCLEOTIDE_BYTES = "".join(NUCLEOTIDE_SYMBOLS).encode("ascii")
_NUCLEOTIDE_BYTES += _NUCLEOTIDE_BYTES.lower()


@dataclass
class SiteCounts:
    informative: int = 0
    variable: int = 0
    constant: int = 0
    sites: list[list[Any]] = field(default_factory=list)
    frequencies: dict[str, int] = field(default_factory=dict)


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
        """Return all three counts and the original zero-based site list."""
        counts = self._count_sites(alignment, alignment_length, include_sites=True)
        return counts.informative, counts.variable, counts.constant, counts.sites

    def _count_sites(
        self, alignment: Any, length: int, *, include_sites: bool = False
    ) -> SiteCounts:
        rows = [bytes(record.seq) for record in alignment]
        # Classify the entire alignment before interpreting N in any block.
        is_nucleotide = self.sequence_type == "dna" or (
            self.sequence_type == "auto"
            and all(not row.translate(None, _NUCLEOTIDE_BYTES) for row in rows)
        )
        missing = b"-?*XN" if is_nucleotide else b"-?*X"
        result = SiteCounts()
        frequencies = np.zeros(256, dtype=np.int64)
        for start, symbols, counts in column_counts(rows, length):
            # The summary includes the missing symbols even though they do
            # not contribute to the site classifications.
            frequencies[symbols] += counts.sum(axis=0)
            counts[:, np.isin(symbols, list(missing))] = 0
            observed = np.count_nonzero(counts, axis=1)
            constant = observed == 1
            variable = observed > 1
            informative = np.count_nonzero(counts >= 2, axis=1) >= 2
            result.constant += int(np.count_nonzero(constant))
            result.variable += int(np.count_nonzero(variable))
            result.informative += int(np.count_nonzero(informative))

            if include_sites:
                labels = np.full(len(observed), "Not_pis_vs_cs", dtype=object)
                labels[constant] = "constant_site"
                labels[variable] = "variable_site"
                labels[informative] = "parsimony_informative_site_and_variable_site"
                result.sites.extend([i, label] for i, label in enumerate(labels, start))

        result.frequencies = {chr(c): int(frequencies[c]) for c in np.flatnonzero(frequencies)}
        return result
