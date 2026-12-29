from collections import Counter
from random import Random
import statistics

import pytest

from biokit.services.coding_sequences.codon_usage import count_codons
from biokit.services.coding_sequences.comparative import CodonScores


@pytest.mark.parametrize("draw", [
    lambda rng: round(rng.uniform(0, 6), 4),
    lambda rng: rng.choice([0.0, 0.1, 0.3, 1.0]),
    lambda rng: rng.random() * 10 ** rng.randint(-8, 8),
], ids=["rscu", "tied", "wide_range"])
def test_summary_equals_statistics_of_every_score(draw):
    rng = Random(3)
    for _ in range(300):
        scores = {f"codon{i}": draw(rng) for i in range(rng.randint(1, 64))}
        # include codons without a score and scored codons that do not occur
        counts = Counter({f"codon{i}": rng.randint(0, 5) for i in range(rng.randint(1, 70))})
        values = [scores[c] for c, n in counts.items() if c in scores for _ in range(n)]

        summary = CodonScores(scores).summarize(counts)

        assert summary.n == len(values)
        assert summary.mean == (statistics.mean(values) if values else None)
        assert summary.median == (statistics.median(values) if values else None)
        assert summary.stdev == (statistics.stdev(values) if len(values) > 1 else None)


def test_no_scores():
    assert CodonScores({}).summarize(Counter({"AAA": 2})).n == 0


def test_count_codons_keeps_recognized_triplets_in_order():
    table = {"AUG": "M", "GCU": "A", "UAA": "*"}
    counts = count_codons("GCUAUGNNNGCUUAAGG", table)
    assert list(counts.items()) == [("GCU", 2), ("AUG", 1), ("UAA", 1)]
    assert count_codons("", table) == Counter()
