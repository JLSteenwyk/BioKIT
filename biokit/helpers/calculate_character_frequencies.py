from collections import Counter
from collections.abc import Iterable

from ..helpers.files import iter_fasta_sequences


def calculate_character_frequencies(fasta: str) -> dict[str, int]:
    """
    determine the frequency of characters in a
    FASTA file
    """
    return count_sequence_characters(iter_fasta_sequences(fasta))


def count_sequence_characters(sequences: Iterable[str]) -> dict[str, int]:
    counts: Counter[str] = Counter()
    for seq in sequences:
        counts.update(seq.upper())
    return dict(counts)
