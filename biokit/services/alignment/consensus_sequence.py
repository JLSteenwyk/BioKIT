import re
from typing import Any

import numpy as np
from Bio.Seq import Seq

from ._columns import column_counts
from .base import Alignment
from ...helpers.files import read_alignment_alignio


def _dumb_consensus(
    alignment: Any,
    threshold: float = 0.7,
    ambiguous: str = "X",
    require_multiple: bool = False,
) -> Seq:
    length = alignment.get_alignment_length()
    # The original per-record scan ignored absent positions and both gap
    # characters. Keep the case of every other character, including "?".
    rows = [bytes(record.seq).ljust(length, b"-") for record in alignment]
    if not rows:
        return Seq(ambiguous * length)

    consensus: list[str] = []
    for _, symbols, counts in column_counts(rows, length, uppercase=False):
        counts[:, np.isin(symbols, [ord("-"), ord(".")])] = 0
        totals = counts.sum(axis=1)
        maxima = counts.max(axis=1)
        unique = np.count_nonzero(counts == maxima[:, None], axis=1) == 1
        # Avoid division by zero at all-gap sites.
        supported = maxima / np.maximum(totals, 1) >= threshold
        accepted = unique & supported & (totals >= (2 if require_multiple else 1))
        winners = symbols[counts.argmax(axis=1)]
        consensus.extend(
            chr(code) if ok else ambiguous
            for code, ok in zip(winners.tolist(), accepted.tolist())
        )
    return Seq("".join(consensus))


class ConsensusSequence(Alignment):
    def __init__(self, args: Any) -> None:
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        alignment = read_alignment_alignio(self.fasta)

        if not self.ambiguous_character:
            ambiguous_character = "N"
        else:
            ambiguous_character = self.ambiguous_character

        if not self.threshold:
            threshold = 0.7
        else:
            threshold = float(self.threshold)

        consensus = _dumb_consensus(
            alignment,
            threshold=threshold, ambiguous=ambiguous_character
        )

        header = ">" + re.sub("^.*/", "", str(self.fasta)) + ".consensus"
        print(f"{header}\n{consensus}")

    def process_args(self, args: Any) -> dict[str, Any]:
        return dict(
            fasta=args.fasta,
            threshold=args.threshold,
            ambiguous_character=args.ambiguous_character,
        )
